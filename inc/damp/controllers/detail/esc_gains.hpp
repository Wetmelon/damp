// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/controllers/esc.hpp"

/**
 * @file esc_gains.hpp
 * @brief What ExtremumSeekingController ticks on: its dither, adaptation gain and filter corners
 *        at the fixed sample period, with the rotation and the filter coefficients computed once
 *        when they are set, as members or as the constants of a `constexpr` design's Law<kRes, T>
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/siso_command.hpp"
#include "damp/controllers/law.hpp"
#include "damp/math/math.hpp"

namespace damp::detail {

/** @brief First-order discrete low-pass coefficient ω_cT_s/(1 + ω_cT_s) for the corner @p wc [rad/s] at @p Ts; 1 (pass-through) for ω_c = 0. */
template<typename T>
[[nodiscard]] constexpr T esc_lpf_alpha(T wc, T Ts) {
    if (!(wc > T{0})) {
        return T{1};
    }
    return (wc * Ts) / (T{1} + (wc * Ts));
}

/**
 * @brief What an extremum-seeking law holds: the limits it clamps into and the gradient's low-pass
 *
 * The runtime holds all of them, the default. A `constexpr` design's Law<kRes, T> and its
 * ::Tunable take theirs from the design (esc_structure): a limit it leaves out (an ActuatorLimits or
 * OperatingPointLimits that bounds nothing, or none) is no clamp and no RAM, and set_limits refuses
 * to add it; a low-pass corner at 0 is no filter (the gradient is the demodulated one), and
 * set_gains refuses one other than 0.
 */
struct ESCStructure {
    SisoShape siso{.actuator = true, .actuator_rate = false, .checked = false}; ///< The ActuatorLimits' box on the applied input (no move limit), and whether the design was checked
    bool      operating_point{true};                                            ///< The OperatingPointLimits' box on û
    bool      low_pass{true};                                                   ///< The gradient's low-pass: left out at lp_omega = 0
};

/** @brief The structure of the `constexpr` extremum-seeking design `r`: the limits it bounds, its low-pass where its corner is not 0, checked. */
template<typename Result>
[[nodiscard]] constexpr ESCStructure esc_structure(const Result& r) {
    using U = damp::remove_cvref_t<decltype(r.gains.lp_omega)>;
    return {
        .siso = {.actuator = bounds_anything(r.limits.actuator), .actuator_rate = false, .checked = true},
        .operating_point = bounds_anything(r.limits.operating_point),
        .low_pass = r.gains.lp_omega != U{0},
    };
}

/**
 * @brief An ExtremumSeekingController's gains, its fixed sample period and what it ticks on at
 *        it: the members an ExtremumSeekingController holds, or the constants of a `constexpr`
 *        design's Law<kRes, T> (ConstantESCGains)
 *
 * The low-pass has storage only where the structure @p S holds it.
 */
template<typename T, ESCStructure S = ESCStructure{}>
struct ESCGainSet {
    static constexpr bool         constant = false; ///< Members of the runtime, settable
    static constexpr ESCStructure structure = S;    ///< The limits and the low-pass held
    static constexpr SisoShape    siso = S.siso;    ///< The actuator limit held (no move limit: actuator_rate unused), and whether the design was checked

    /** @brief The gradient low-pass's corner and its coefficient at T_s. */
    struct LowPass {
        T omega{T{0}}; ///< [rad/s] The corner
        T alpha{T{1}}; ///< ω_cT_s/(1 + ω_cT_s): the coefficient at T_s
    };

    T dither_amplitude{T{0}}; ///< a, the dither's amplitude (input units)
    T dither_omega{T{0}};     ///< [rad/s] ω, the dither's frequency
    T gain{T{0}};             ///< k, the adaptation (integrator) gain
    T hp_omega{T{0}};         ///< [rad/s] The high-pass corner in force
    T direction{T{1}};        ///< +1 maximize, −1 minimize
    T demod_phase{T{0}};      ///< [rad] φ, the demodulation phase offset
    T u_init{T{0}};           ///< The initial operating point û₀, which reset() returns to
    T Ts{T{0}};               ///< [s] The tick's period
    T hp_alpha{T{0}};         ///< The high-pass's coefficient at T_s
    T rot_c{T{1}};            ///< cos(ωT_s): the dither phasor's rotation per tick
    T rot_s{T{0}};            ///< sin(ωT_s)
    T demod_c{T{1}};          ///< cos φ
    T demod_s{T{0}};          ///< sin φ
    T k_ts{T{0}};             ///< ±k·T_s: the operating point's step per unit gradient, signed by the direction

    [[no_unique_address]] maybe<S.low_pass, LowPass, OffSlot::esc_low_pass> lp{}; ///< The gradient low-pass: none where the structure leaves it out (lp_omega = 0)
};

/**
 * @brief The gain set of the gains @p g (dither_amplitude, dither_omega, gain, hp_omega, lp_omega)
 *        with the direction, demodulation phase and initial point of a design, at the period @p Ts
 *
 * A high-pass corner of 0 is ω/5, as design::esc takes it. Trigonometry runs here, once: the
 * tick rotates the dither's phasor by (cos ωT_s, sin ωT_s) and demodulates with (cos φ, sin φ).
 *
 * @return The set, or nullopt when a, ω or k is not finite and positive, a corner is below 0 or
 *         not finite, Ts is not finite and positive, the dither has fewer than 8 samples per
 *         period (ω·T_s > π/4), the direction, φ or û₀ is not finite, a coefficient overflows, or
 *         the low-pass corner is not 0 where the structure @p S leaves the low-pass out
 */
template<ESCStructure S = ESCStructure{}, typename T, typename Gains>
[[nodiscard]] constexpr damp::optional<ESCGainSet<T, S>> esc_gain_set(const Gains& g, T direction, T demod_phase, T u_init, T Ts) {
    const bool in_domain = damp::finite_positive(g.dither_amplitude) && damp::finite_positive(g.dither_omega) && damp::finite_positive(g.gain)
                        && damp::finite_non_negative(g.hp_omega) && damp::finite_non_negative(g.lp_omega) && damp::finite_positive(Ts)
                        && damp::isfinite(direction) && damp::isfinite(demod_phase) && damp::isfinite(u_init);
    if (!in_domain || !(g.dither_omega * Ts <= damp::numbers::pi_v<T> / T{4}) || (!S.low_pass && g.lp_omega != T{0})) {
        return damp::nullopt;
    }
    ESCGainSet<T, S> set{
        .dither_amplitude = g.dither_amplitude,
        .dither_omega = g.dither_omega,
        .gain = g.gain,
        .hp_omega = (g.hp_omega > T{0}) ? g.hp_omega : (g.dither_omega / T{5}),
        .direction = direction,
        .demod_phase = demod_phase,
        .u_init = u_init,
        .Ts = Ts,
    };
    set.hp_alpha = esc_lpf_alpha(set.hp_omega, Ts);
    set.rot_c = damp::cos(g.dither_omega * Ts);
    set.rot_s = damp::sin(g.dither_omega * Ts);
    set.demod_c = damp::cos(demod_phase);
    set.demod_s = damp::sin(demod_phase);
    set.k_ts = direction * g.gain * Ts;
    bool finite = damp::isfinite(set.hp_alpha) && damp::isfinite(set.k_ts);
    if constexpr (S.low_pass) {
        set.lp = {.omega = g.lp_omega, .alpha = esc_lpf_alpha(g.lp_omega, Ts)};
        finite = finite && damp::isfinite(set.lp.alpha);
    }
    if (!finite) {
        return damp::nullopt;
    }
    return set;
}

/**
 * @brief A `constexpr` extremum-seeking design's gains as constants of the type: what an
 *        ExtremumSeekingController reads in place of its gain members, in the runtime's scalar
 *
 * Each member is static, so Law<kRes, T> stores none of them: the dither's rotation, the filters'
 * coefficients and ±k·T_s sit in flash and fold into the tick. A result whose gains are refused
 * has no set, which Law<kRes, T>'s static_assert reports.
 *
 * @tparam Res design::esc's or design::esc_mppt's result, `constexpr`
 * @tparam T   The runtime's scalar
 */
template<const auto& Res, typename T>
struct ConstantESCGains {
    static constexpr bool         constant = true;                ///< The gains are the type's: set_gains is absent
    static constexpr ESCStructure structure = esc_structure(Res); ///< The limits and the low-pass the design holds
    static constexpr SisoShape    siso = structure.siso;          ///< The actuator limit the design gives, checked
    using Limits = ConstantSisoLimits<Res, T>;                    ///< The limits are the type's too: set_limits is absent

    static constexpr auto design = Res.template as<T>();                                                                               ///< The design, in the runtime's scalar
    static constexpr auto opt = esc_gain_set<structure>(design.gains, design.direction, design.demod_phase, design.u_init, design.Ts); ///< The gains at T_s, if they are in their domain
    static constexpr bool ok = opt.has_value();                                                                                        ///< The gains are in their domain at T_s
    static constexpr auto set = ok ? *opt : ESCGainSet<T, structure>{};                                                                ///< The gains at T_s

    static constexpr T    dither_amplitude = set.dither_amplitude; ///< a
    static constexpr T    dither_omega = set.dither_omega;         ///< [rad/s] ω
    static constexpr T    gain = set.gain;                         ///< k
    static constexpr T    hp_omega = set.hp_omega;                 ///< [rad/s] The high-pass corner
    static constexpr T    direction = set.direction;               ///< +1 maximize, −1 minimize
    static constexpr T    demod_phase = set.demod_phase;           ///< [rad] φ
    static constexpr T    u_init = set.u_init;                     ///< û₀
    static constexpr T    Ts = set.Ts;                             ///< [s] The tick's period
    static constexpr T    hp_alpha = set.hp_alpha;                 ///< The high-pass's coefficient
    static constexpr auto lp = set.lp;                             ///< The low-pass's corner and coefficient (empty where the design has none)
    static constexpr T    rot_c = set.rot_c;                       ///< cos(ωT_s)
    static constexpr T    rot_s = set.rot_s;                       ///< sin(ωT_s)
    static constexpr T    demod_c = set.demod_c;                   ///< cos φ
    static constexpr T    demod_s = set.demod_s;                   ///< sin φ
    static constexpr T    k_ts = set.k_ts;                         ///< ±k·T_s
};

} // namespace damp::detail

/** @brief The gain set under the designs' own detail: design::esc checks its gains with it as the runtime's set_gains does. */
namespace damp::design::detail {

using ::damp::detail::esc_gain_set;

} // namespace damp::design::detail
