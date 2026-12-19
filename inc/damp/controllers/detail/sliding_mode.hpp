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
#include "damp/controllers/detail/siso_command.hpp"
#include "damp/detail/law.hpp"
#include "damp/detail/parts.hpp"
#include "damp/math/math.hpp"

namespace damp {
namespace detail {

/** @brief Which of the sliding-mode laws' optional members an Off stands in for (Off, maybe). */
enum class SmcSlot : uint8_t {
    boundary_layer,  ///< SMCGainSet's boundary layer (a law designed with the hard relay, φ = 0)
    stsmc_linear,    ///< STSMCGainSet's k_lin (a law designed with the classic algorithm, k_lin = 0)
    stsmc_smoothing, ///< STSMCGainSet's φ (a law designed with the true sign, φ = 0)
};

/** @brief What a sliding-mode law's gain set holds beyond its gains: the runtime holds both, a `constexpr` design's Law only those its design uses. */
enum class SmcParts : uint8_t {
    none = 0,         ///< Its gains alone: the hard relay or the true sign, and the classic super-twisting algorithm
    layer = 1U << 0,  ///< The boundary layer φ and 1/φ: SMC's, or the super-twisting law's smoothed sign
    linear = 1U << 1, ///< The generalized super-twisting algorithm's linear gain k_lin
};

/** @brief SmcParts is a set of parts. */
template<>
inline constexpr bool is_parts<SmcParts> = true;

} // namespace detail

namespace design {
namespace detail {

using ::damp::detail::SmcSlot;

} // namespace detail
} // namespace design
} // namespace damp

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
 * @tparam Parts Whether it holds a boundary layer (SmcParts::layer): the runtime does; a `constexpr`
 *               design's Law designed with φ = 0, the hard relay, leaves it out (no member, no code)
 * @tparam Shape The command's limits held and whether the design was checked (SisoShape)
 */
template<typename T, SmcParts Parts = SmcParts::layer, SisoShape Shape = SisoShape{}>
struct SMCGainSet {
    static constexpr SmcParts  parts = Parts;                                ///< What it holds beyond its gains
    static constexpr bool      boundary_layer = has(Parts, SmcParts::layer); ///< The boundary layer is held
    static constexpr SisoShape siso = Shape;                                 ///< The command's limits held, and whether the design was checked

    T                                                                                         lambda{T{0}}; ///< [1/s] Sliding-surface slope λ
    T                                                                                         k{T{0}};      ///< Switching gain
    T                                                                                         b0{T{0}};     ///< Input gain b₀
    T                                                                                         Ts{T{0}};     ///< [s] The tick's period
    T                                                                                         relay{T{0}};  ///< k/b₀: the relay's magnitude
    T                                                                                         inv_ts{T{0}}; ///< 1/T_s: the backward difference's scale
    [[no_unique_address]] maybe<boundary_layer, SMCBoundaryLayer<T>, SmcSlot::boundary_layer> layer{};      ///< φ and 1/φ: none on a law designed with the hard relay
};

/**
 * @brief The gain set of λ, k, b₀, φ at the period @p Ts, or nullopt when a gain is outside its
 *        domain (λ, k finite and positive, b₀ finite and non-zero, < 0 for a reverse-acting plant,
 *        φ finite and ≥ 0), φ ≠ 0 where @p Parts leaves the boundary layer out, Ts is not finite
 *        and positive, a coefficient (k/b₀, 1/T_s) overflows, or a φ > 0 is too small to invert
 */
template<SmcParts Parts = SmcParts::layer, SisoShape Shape = SisoShape{}, typename T>
[[nodiscard]] constexpr damp::optional<SMCGainSet<T, Parts, Shape>> smc_gain_set(T lambda, T k, T b0, T phi, T Ts) {
    constexpr bool kLayer = has(Parts, SmcParts::layer);
    const bool     in_domain = damp::finite_positive(lambda) && damp::finite_positive(k) && damp::finite_positive(damp::abs(b0))
                            && damp::finite_non_negative(phi) && damp::finite_positive(Ts);
    if (!in_domain || (!kLayer && phi != T{0})) {
        return damp::nullopt;
    }
    SMCGainSet<T, Parts, Shape> set{.lambda = lambda, .k = k, .b0 = b0, .Ts = Ts, .relay = k / b0, .inv_ts = T{1} / Ts};
    const auto                  layer = boundary_layer_of(phi);
    if (!damp::isfinite(set.relay) || !damp::isfinite(set.inv_ts) || !layer) {
        return damp::nullopt;
    }
    if constexpr (kLayer) {
        set.layer = *layer;
    }
    return set;
}

/**
 * @brief An STSMCController's gains, its fixed sample period and the coefficients at it: the
 *        members an STSMCController holds, or the constants of a `constexpr` design's Law<kRes, T>
 *
 * @tparam Parts Whether it holds the generalized algorithm's k_lin (SmcParts::linear): the runtime
 *               does; a `constexpr` design's Law designed with the classic algorithm, k_lin = 0,
 *               leaves it out (no member, no code); and the smoothed sign's half-width φ
 *               (SmcParts::layer): the same, at φ = 0, the true sign
 * @tparam Shape The command's limits held and whether the design was checked (SisoShape)
 */
template<typename T, SmcParts Parts = SmcParts::layer | SmcParts::linear, SisoShape Shape = SisoShape{}>
struct STSMCGainSet {
    static constexpr SmcParts  parts = Parts;                          ///< What it holds beyond its gains
    static constexpr bool      linear = has(Parts, SmcParts::linear);  ///< k_lin is held
    static constexpr bool      smoothed = has(Parts, SmcParts::layer); ///< φ is held
    static constexpr SisoShape siso = Shape;                           ///< The command's limits held, and whether the design was checked

    T                                                                                    k1{T{0}};     ///< Gain on |s|^½·sign(s), in units of ṡ
    T                                                                                    k2{T{0}};     ///< Integral gain on sign(s), in units of ṡ per second
    T                                                                                    b0{T{0}};     ///< Input gain b₀ in ṡ = b₀u + d
    T                                                                                    g1{T{0}};     ///< k₁/b₀: what the tick multiplies |s|^½·sign(s) by, in u's units
    T                                                                                    g2{T{0}};     ///< k₂/b₀: what the tick integrates sign(s) by, in u's units per second
    T                                                                                    lambda{T{0}}; ///< [1/s] Slope of the (r, y) form's surface
    T                                                                                    Ts{T{0}};     ///< [s] The tick's period
    T                                                                                    inv_ts{T{0}}; ///< 1/T_s: the (r, y) form's backward difference
    [[no_unique_address]] maybe<linear, T, SmcSlot::stsmc_linear>                        k_lin{};      ///< Generalized-STA linear gain (0: the classic algorithm): none on a law designed with the classic one
    [[no_unique_address]] maybe<smoothed, SMCBoundaryLayer<T>, SmcSlot::stsmc_smoothing> layer{};      ///< Half-width φ of the smoothed sign (0: the true sign) and 1/φ, which the tick scales s by: none on a law designed with the true sign
};

/**
 * @brief The gain set of k₁, k₂, b₀, λ, k_lin, φ at the period @p Ts, or nullopt when a gain is
 *        outside its domain (k₁, k₂ finite and positive; b₀ finite and non-zero, < 0 for a
 *        reverse-acting plant; λ, k_lin, φ finite and ≥ 0), a k_lin or a φ ≠ 0 where @p Parts
 *        leaves it out, Ts is not finite and positive, a coefficient (k₁/b₀, k₂/b₀,
 *        1/T_s) overflows, or a φ > 0 is too small to invert (boundary_layer_of)
 */
template<SmcParts Parts = SmcParts::layer | SmcParts::linear, SisoShape Shape = SisoShape{}, typename T>
[[nodiscard]] constexpr damp::optional<STSMCGainSet<T, Parts, Shape>> stsmc_gain_set(T k1, T k2, T b0, T lambda, T k_lin, T phi, T Ts) {
    constexpr bool kLinear = has(Parts, SmcParts::linear);
    constexpr bool kSmoothed = has(Parts, SmcParts::layer);
    const bool     in_domain = damp::finite_positive(k1) && damp::finite_positive(k2) && damp::finite_positive(damp::abs(b0)) && damp::finite_non_negative(lambda)
                            && damp::finite_non_negative(k_lin) && damp::finite_non_negative(phi) && damp::finite_positive(Ts);
    if (!in_domain || (!kLinear && k_lin != T{0}) || (!kSmoothed && phi != T{0})) {
        return damp::nullopt;
    }
    STSMCGainSet<T, Parts, Shape> set{.k1 = k1, .k2 = k2, .b0 = b0, .g1 = k1 / b0, .g2 = k2 / b0, .lambda = lambda, .Ts = Ts, .inv_ts = T{1} / Ts};
    const auto                    layer = boundary_layer_of(phi);
    if (!damp::isfinite(set.g1) || !damp::isfinite(set.g2) || !damp::isfinite(set.inv_ts) || !layer) {
        return damp::nullopt;
    }
    if constexpr (kLinear) {
        set.k_lin = k_lin;
    }
    if constexpr (kSmoothed) {
        set.layer = *layer;
    }
    return set;
}

} // namespace damp::detail

/** @brief The gain sets under the designs' own detail: design::smc and design::stsmc check their gains as the runtimes' set_gains do. */
namespace damp::design::detail {

using ::damp::detail::smc_gain_set;
using ::damp::detail::stsmc_gain_set;

} // namespace damp::design::detail
