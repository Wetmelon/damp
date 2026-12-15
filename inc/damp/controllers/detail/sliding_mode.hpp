// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file sliding_mode.hpp
 * @brief What the sliding-mode runtimes (SMCController, STSMCController) tick on: their gains at
 *        the fixed sample period, with the coefficients computed once when the gains are set, as
 *        members or as the constants of a `constexpr` design's Law<kRes, T>
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/law_detail.hpp"
#include "damp/controllers/detail/siso_command.hpp"
#include "damp/math/math.hpp"

namespace damp::detail {

/** @brief A sliding-mode law's boundary layer: its thickness φ and 1/φ, formed where φ is set (SMC's sat(s/φ), STSMC's smoothed sign). */
template<typename T>
struct SMCBoundaryLayer {
    T phi{T{0}};     ///< Boundary-layer thickness φ (0: the hard relay, or the true sign)
    T inv_phi{T{0}}; ///< 1/φ, 0 for φ = 0
};

/**
 * @brief The boundary layer of thickness @p phi (finite, ≥ 0) with its 1/φ, or nullopt for a φ > 0
 *        too small to invert (subnormal: invertible()): the layer both sliding-mode laws' gain sets hold
 */
template<typename T>
[[nodiscard]] constexpr damp::optional<SMCBoundaryLayer<T>> boundary_layer_of(T phi) {
    SMCBoundaryLayer<T> layer{.phi = phi};
    // Test zero on the bits, through opaque_bits: under -ffast-math with DAZ/FTZ (e.g. MinGW
    // crtfastmath.o), a subnormal phi compares equal to 0 in `phi > 0` (and LLVM folds an unfenced
    // bit_cast mask back into `ucomisd`), slipping past invertible() as if it were the hard relay.
    using Bits = damp::conditional_t<sizeof(T) == 4, uint32_t, uint64_t>;
    constexpr Bits mag_mask = (Bits{1} << ((sizeof(T) * 8) - 1)) - Bits{1};
    const bool     nonzero = opaque_bits(damp::bit_cast<Bits>(phi) & mag_mask) != Bits{0};
    if (nonzero) {
        if (!invertible(phi)) {
            return damp::nullopt;
        }
        layer.inv_phi = T{1} / phi;
    }
    return layer;
}

/**
 * @brief An SMCController's gains, its fixed sample period and the coefficients at it: the
 *        members an SMCController holds, or the constants of a `constexpr` design's Law<kRes, T>
 *
 * @tparam Layer Whether it holds a boundary layer: the runtime does; a `constexpr` design's Law
 *               designed with φ = 0, the hard relay, leaves it out (no member, no code)
 * @tparam Shape The command's limits held and whether the design was checked (SisoShape)
 */
template<typename T, bool Layer = true, SisoShape Shape = SisoShape{}>
struct SMCGainSet {
    static constexpr bool      constant = false;       ///< Members of the runtime, settable
    static constexpr bool      boundary_layer = Layer; ///< The boundary layer is held
    static constexpr SisoShape siso = Shape;           ///< The command's limits held, and whether the design was checked

    T                                                                                lambda{T{0}}; ///< [1/s] Sliding-surface slope λ
    T                                                                                k{T{0}};      ///< Switching gain
    T                                                                                b0{T{0}};     ///< Input gain b₀
    T                                                                                Ts{T{0}};     ///< [s] The tick's period
    T                                                                                relay{T{0}};  ///< k/b₀: the relay's magnitude
    T                                                                                inv_ts{T{0}}; ///< 1/T_s: the backward difference's scale
    [[no_unique_address]] maybe<Layer, SMCBoundaryLayer<T>, OffSlot::boundary_layer> layer{};      ///< φ and 1/φ: none on a law designed with the hard relay
};

/**
 * @brief The gain set of λ, k, b₀, φ at the period @p Ts, or nullopt when a gain is outside its
 *        domain (λ, k finite and positive, b₀ finite and non-zero, < 0 for a reverse-acting plant,
 *        φ finite and ≥ 0), φ ≠ 0 where @p Layer leaves the boundary layer out, Ts is not finite
 *        and positive, a coefficient (k/b₀, 1/T_s) overflows, or a φ > 0 is too small to invert
 */
template<bool Layer = true, SisoShape Shape = SisoShape{}, typename T>
[[nodiscard]] constexpr damp::optional<SMCGainSet<T, Layer, Shape>> smc_gain_set(T lambda, T k, T b0, T phi, T Ts) {
    const bool in_domain = damp::finite_positive(lambda) && damp::finite_positive(k) && damp::finite_positive(damp::abs(b0))
                        && damp::finite_non_negative(phi) && damp::finite_positive(Ts);
    if (!in_domain || (!Layer && phi != T{0})) {
        return damp::nullopt;
    }
    SMCGainSet<T, Layer, Shape> set{.lambda = lambda, .k = k, .b0 = b0, .Ts = Ts, .relay = k / b0, .inv_ts = T{1} / Ts};
    const auto                  layer = boundary_layer_of(phi);
    if (!damp::isfinite(set.relay) || !damp::isfinite(set.inv_ts) || !layer) {
        return damp::nullopt;
    }
    if constexpr (Layer) {
        set.layer = *layer;
    }
    return set;
}

/**
 * @brief A `constexpr` SMC design's gains as constants of the type: what an SMCController reads
 *        in place of its gain members, in the runtime's scalar
 *
 * Each member is static, so Law<kRes, T> stores none of them: they sit in flash and fold into the
 * tick. The boundary layer is held as the design gives it, none at φ = 0. A result whose gains are
 * refused has no set, which Law<kRes, T>'s static_assert reports.
 */
template<const auto& Res, typename T>
struct ConstantSMCGains {
    static constexpr bool      constant = true;                                                                    ///< The gains are the type's: set_gains is absent
    static constexpr bool      boundary_layer = Res.gains.phi != damp::remove_cvref_t<decltype(Res.gains.phi)>{0}; ///< The design has a boundary layer
    static constexpr SisoShape siso = siso_shape_of(Res.limits);                                                   ///< The limits the design gives, checked
    using Limits = ConstantSisoLimits<Res, T>;                                                                     ///< The limits are the type's too: set_limits is absent

    static constexpr auto design = Res.template as<T>();                                                                                         ///< The design, in the runtime's scalar
    static constexpr auto opt = smc_gain_set<boundary_layer>(design.gains.lambda, design.gains.k, design.gains.b0, design.gains.phi, design.Ts); ///< The gains at the design's T_s, if they are in their domain
    static constexpr bool ok = opt.has_value();                                                                                                  ///< The gains are in their domain at T_s
    static constexpr auto set = ok ? *opt : SMCGainSet<T, boundary_layer>{};                                                                     ///< The gains at the design's T_s

    static constexpr T    lambda = set.lambda; ///< [1/s] Sliding-surface slope λ
    static constexpr T    k = set.k;           ///< Switching gain
    static constexpr T    b0 = set.b0;         ///< Input gain b₀
    static constexpr T    Ts = set.Ts;         ///< [s] The tick's period
    static constexpr T    relay = set.relay;   ///< k/b₀
    static constexpr T    inv_ts = set.inv_ts; ///< 1/T_s
    static constexpr auto layer = set.layer;   ///< φ and 1/φ (none: the hard relay)
};

/**
 * @brief An STSMCController's gains, its fixed sample period and the coefficients at it: the
 *        members an STSMCController holds, or the constants of a `constexpr` design's Law<kRes, T>
 *
 * @tparam Linear   Whether it holds the generalized algorithm's k_lin: the runtime does; a
 *                  `constexpr` design's Law designed with the classic algorithm, k_lin = 0, leaves
 *                  it out (no member, no code)
 * @tparam Smoothed Whether it holds the smoothed sign's half-width φ: the same, at φ = 0, the true sign
 * @tparam Shape    The command's limits held and whether the design was checked (SisoShape)
 */
template<typename T, bool Linear = true, bool Smoothed = true, SisoShape Shape = SisoShape{}>
struct STSMCGainSet {
    static constexpr bool      constant = false;    ///< Members of the runtime, settable
    static constexpr bool      linear = Linear;     ///< k_lin is held
    static constexpr bool      smoothed = Smoothed; ///< φ is held
    static constexpr SisoShape siso = Shape;        ///< The command's limits held, and whether the design was checked

    T                                                                                    k1{T{0}};     ///< Gain on |s|^½·sign(s)
    T                                                                                    k2{T{0}};     ///< Integral gain on sign(s)
    T                                                                                    lambda{T{0}}; ///< [1/s] Slope of the (r, y) form's surface
    T                                                                                    Ts{T{0}};     ///< [s] The tick's period
    T                                                                                    inv_ts{T{0}}; ///< 1/T_s: the (r, y) form's backward difference
    [[no_unique_address]] maybe<Linear, T, OffSlot::stsmc_linear>                        k_lin{};      ///< Generalized-STA linear gain (0: the classic algorithm): none on a law designed with the classic one
    [[no_unique_address]] maybe<Smoothed, SMCBoundaryLayer<T>, OffSlot::stsmc_smoothing> layer{};      ///< Half-width φ of the smoothed sign (0: the true sign) and 1/φ, which the tick scales s by: none on a law designed with the true sign
};

/**
 * @brief The gain set of k₁, k₂, λ, k_lin, φ at the period @p Ts, or nullopt when a gain is
 *        outside its domain (k₁, k₂ finite and positive; λ, k_lin, φ finite and ≥ 0), a k_lin or a
 *        φ ≠ 0 where @p Linear or @p Smoothed leaves it out, Ts is not finite and positive, 1/T_s
 *        overflows, or a φ > 0 is too small to invert (boundary_layer_of)
 */
template<bool Linear = true, bool Smoothed = true, SisoShape Shape = SisoShape{}, typename T>
[[nodiscard]] constexpr damp::optional<STSMCGainSet<T, Linear, Smoothed, Shape>> stsmc_gain_set(T k1, T k2, T lambda, T k_lin, T phi, T Ts) {
    const bool in_domain = damp::finite_positive(k1) && damp::finite_positive(k2) && damp::finite_non_negative(lambda)
                        && damp::finite_non_negative(k_lin) && damp::finite_non_negative(phi) && damp::finite_positive(Ts);
    if (!in_domain || (!Linear && k_lin != T{0}) || (!Smoothed && phi != T{0})) {
        return damp::nullopt;
    }
    STSMCGainSet<T, Linear, Smoothed, Shape> set{.k1 = k1, .k2 = k2, .lambda = lambda, .Ts = Ts, .inv_ts = T{1} / Ts};
    const auto                               layer = boundary_layer_of(phi);
    if (!damp::isfinite(set.inv_ts) || !layer) {
        return damp::nullopt;
    }
    if constexpr (Linear) {
        set.k_lin = k_lin;
    }
    if constexpr (Smoothed) {
        set.layer = *layer;
    }
    return set;
}

/**
 * @brief A `constexpr` super-twisting design's gains as constants of the type: what an
 *        STSMCController reads in place of its gain members, in the runtime's scalar, k_lin and φ
 *        held as the design gives them (none at 0)
 */
template<const auto& Res, typename T>
struct ConstantSTSMCGains {
    using U = damp::remove_cvref_t<decltype(Res.gains.phi)>; ///< The design's scalar

    static constexpr bool      constant = true;                  ///< The gains are the type's: set_gains is absent
    static constexpr bool      linear = Res.gains.k_lin != U{0}; ///< The design runs the generalized algorithm
    static constexpr bool      smoothed = Res.gains.phi != U{0}; ///< The design smooths the sign
    static constexpr SisoShape siso = siso_shape_of(Res.limits); ///< The limits the design gives, checked
    using Limits = ConstantSisoLimits<Res, T>;                   ///< The limits are the type's too: set_limits is absent

    static constexpr auto design = Res.template as<T>();                                                                                                                  ///< The design, in the runtime's scalar
    static constexpr auto opt = stsmc_gain_set<linear, smoothed>(design.gains.k1, design.gains.k2, design.gains.lambda, design.gains.k_lin, design.gains.phi, design.Ts); ///< The gains at the design's T_s, if they are in their domain
    static constexpr bool ok = opt.has_value();                                                                                                                           ///< The gains are in their domain at T_s
    static constexpr auto set = ok ? *opt : STSMCGainSet<T, linear, smoothed>{};                                                                                          ///< The gains at the design's T_s

    static constexpr T    k1 = set.k1;         ///< Gain on |s|^½·sign(s)
    static constexpr T    k2 = set.k2;         ///< Integral gain on sign(s)
    static constexpr T    lambda = set.lambda; ///< [1/s] Slope of the (r, y) form's surface
    static constexpr T    Ts = set.Ts;         ///< [s] The tick's period
    static constexpr T    inv_ts = set.inv_ts; ///< 1/T_s
    static constexpr auto k_lin = set.k_lin;   ///< Generalized-STA linear gain (none: the classic algorithm)
    static constexpr auto layer = set.layer;   ///< Half-width φ of the smoothed sign and 1/φ (none: the true sign)
};

} // namespace damp::detail

/** @brief The gain sets under the designs' own detail: design::smc and design::stsmc check their gains as the runtimes' set_gains do. */
namespace damp::design::detail {

using ::damp::detail::smc_gain_set;
using ::damp::detail::stsmc_gain_set;

} // namespace damp::design::detail
