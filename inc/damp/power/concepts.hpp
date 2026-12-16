// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file concepts.hpp
 * @brief The power pack's shared types and the concepts of its maps and stages
 *
 * Three layers:
 *
 * - Layer 1, the application: examples / firmware compose bus PI, @f$ G\cdot|v_{\mathrm{ac}}| @f$, PLL,
 *   soft-start: the outer laws.
 * - Layer 2, the current law: CurrentRegulatedStage (`step(i_ref, y[, v_ff])` → duties), a PI on the residual
 *   plant after the feedforward and the map, with anti-windup on @c v_sat.
 * - Layer 3, the map: HardSwitchingConverter (`modulate(cmd, fb)` → duties). It only modulates: the CCM plant
 *   inverse of a DC-DC converter, the PWM, dead time and neutral point of a bridge.
 *
 * PFC is not a current law of its own. It is an application's composition (bus and template) over
 * a current stage on BoostMap (classic PFC: @c v_in = @f$ |v_{\mathrm{ac}}| @f$) or TotemPoleMap
 * (bridgeless, with the slow leg).
 *
 * Every map satisfies HardSwitchingConverter. Two kinds add what their caller reads:
 *
 * - SingleCurrentConverter: one voltage command, one current and the voltage applied. CurrentStage
 *   regulates it (BoostMap, NpcMap, …).
 * - VoltageSourceStage: the voltage it can apply, which a machine's current loop stays inside
 *   (ThreePhaseVsi, BipolarHBridges).
 *
 * A map is an aggregate of its settings without a state. The command, the measurements and the
 * duties are VoltageCommand, DcDcFeedback or BridgeFeedback, and SwitchDuties; a topology that
 * reads or reports more has its own @c Feedback or @c Output with the same names for these.
 */

#include "damp/backend.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp::power {

namespace detail {
using ::damp::detail::convert; ///< The core's as<U>() conversion, named once in the power pack
} // namespace detail

/** @brief The command of a map with one voltage: a DC-DC map's averaged inductor voltage, a bridge's AC-side voltage. */
template<typename T = float>
struct VoltageCommand {
    T v{}; ///< Averaged voltage command for this PWM period [V]
};

/** @brief The measurements of a DC-DC map. */
template<typename T = float>
struct DcDcFeedback {
    T i{};     ///< Period-average inductor current [A]
    T v_in{};  ///< Input voltage [V]
    T v_out{}; ///< Output voltage [V]
};

/** @brief The measurements of a single-phase bridge map. */
template<typename T = float>
struct BridgeFeedback {
    T i{};    ///< Period-average current, positive out of the pole [A]
    T v_dc{}; ///< DC bus voltage [V]
};

/**
 * @brief The duties of a map with one voltage, and what a current law needs to know of them
 *
 * @tparam N Duty channels
 * @tparam T Scalar type
 */
template<size_t N, typename T = float>
struct SwitchDuties {
    ColVec<N, T> duties{};       ///< Duty of each channel, in [0, 1]
    bool         clipped{false}; ///< True if the command was not realized: a duty limit, or a plant state where the duty has no authority
    T            v_sat{};        ///< Voltage applied when clipped, for the current law's anti-windup [V]; 0 otherwise
};

namespace detail {

/** @brief Duty limits a map can run: finite and 0 ≤ lower < upper ≤ 1. An end left out is unbounded, so it is not one. */
template<typename T>
[[nodiscard]] constexpr bool duty_limits_valid(const Bounds<1, T>& lim) {
    const T lo = lim.lower[0];
    const T hi = lim.upper[0];
    return damp::isfinite(lo) && damp::isfinite(hi) && !(lo < T{0}) && (lo < hi) && !(hi > T{1});
}

/** @brief A duty inside a map's limits, and whether the command was cut. */
template<typename T>
struct LimitedDuty {
    T    duty{};         ///< The duty to run, in [0, 1]
    bool clipped{false}; ///< The duty asked for was not realized
};

/**
 * @brief Whether a clamp that took @p raw, a normalized command of order 1, to @p clamped cut it, by
 *        more than the roundoff @p raw was formed with
 *
 * A command exactly on its limit, as ½ + v/V_dc at v = V_dc/2, may land an ulp past it where the
 * multiply and add fuse: that is not a clip.
 */
template<typename T>
[[nodiscard]] constexpr bool clamp_cut(T clamped, T raw) {
    return damp::abs(clamped - raw) > T{2} * eps<T>() * (T{1} + damp::abs(raw));
}

/**
 * @brief The duty @p d of a map inside @p lim; or @p parked and clipped where the duty has
 *        no authority (@p usable false), the limits are not usable or @p d is not finite
 *
 * @p parked is the duty that applies no voltage: 0, the switch off, on a DC-DC map, ½ on a bridge leg.
 */
template<typename T>
[[nodiscard]] constexpr LimitedDuty<T> limited_duty(T d, const Bounds<1, T>& lim, bool usable, T parked = T{0}) {
    if (!usable || !detail::duty_limits_valid(lim) || !damp::isfinite(d)) {
        return {.duty = parked, .clipped = true};
    }
    const T duty = lim.saturate(d);
    return {.duty = duty, .clipped = clamp_cut(duty, d)};
}

/**
 * @brief Leg A's duty for the bridge voltage @p v, ½ + v/(2·V_dc), given @p inv_2vdc = 1/(2·V_dc),
 *        which serves every bridge on one bus. Leg B's is its complement.
 */
template<typename T>
[[nodiscard]] constexpr T bridge_duty(T v, T inv_2vdc) {
    return static_cast<T>(0.5) + (v * inv_2vdc);
}

/** @brief The voltage @p v a map reports for anti-windup, or 0 where a reading it is formed from is not finite: a current law's integral never takes a NaN from it. */
template<typename T>
[[nodiscard]] constexpr T finite_or_zero(T v) {
    return damp::isfinite(v) ? v : T{0};
}

} // namespace detail

/**
 * @brief Switch duties and the flag of a command not realized
 *
 * Satisfied by SwitchDuties and by a topology's own @c Output with @c duties and @c clipped (no
 * inheritance required).
 */
template<typename O>
concept HasSwitchDuties = requires(const O& o) {
    o.duties;
    { o.clipped } -> damp::convertible_to<bool>;
};

/**
 * @brief A map from a voltage command to switch duties
 *
 * Maps must provide:
 * - @c scalar, the arithmetic type, and @c num_duties, the duty channels
 * - @c Command and @c Feedback, the voltage command and the measurements it is realized with
 * - @c Output, with HasSwitchDuties
 * - `modulate(cmd, fb)` → Output. A map of yours with a closed loop inside may keep a state here.
 * - @c valid(): whether its settings can be run. Check it next to the design's @c success:
 *   `static_assert(BuckMap<float>{…}.valid())`.
 */
template<typename P>
concept HardSwitchingConverter = requires(P p, const P cp, const typename P::Command& cmd, const typename P::Feedback& fb) {
    typename P::scalar;
    typename P::Output;
    { P::num_duties } -> damp::convertible_to<size_t>;
    { p.modulate(cmd, fb) } -> damp::same_as<typename P::Output>;
    requires HasSwitchDuties<typename P::Output>;
    { cp.valid() } -> damp::convertible_to<bool>;
};

/**
 * @brief A HardSwitchingConverter of one voltage and one current: the map CurrentStage regulates
 *
 * It adds @c Command::v, the averaged voltage command [V], @c Feedback::i, the period-average
 * current [A], and @c Output::v_sat, the voltage applied when clipped [V], for anti-windup. A
 * missing one fails here, with a clearer error than in CurrentStage's tick.
 */
template<typename P>
concept SingleCurrentConverter = HardSwitchingConverter<P> && requires(const typename P::Command& cmd, const typename P::Feedback& fb, const typename P::Output& out) {
    { cmd.v } -> damp::convertible_to<typename P::scalar>;
    { fb.i } -> damp::convertible_to<typename P::scalar>;
    { out.v_sat } -> damp::convertible_to<typename P::scalar>;
};

/**
 * @brief A HardSwitchingConverter that says what voltage it can apply: what a machine's current loop holds
 *
 * It adds `vmax(v_dc)`, the voltage-vector magnitude [V] the loop may command at that bus, which
 * its saturation and field weakening share.
 */
template<typename S>
concept VoltageSourceStage = HardSwitchingConverter<S> && requires(const S cs, typename S::scalar v_dc) {
    { cs.vmax(v_dc) } -> damp::convertible_to<typename S::scalar>;
};

/**
 * @brief Current-regulated stage: step(r, y) → switch duties
 *
 * A current compensator over a map. Associated API:
 * - @c scalar, the arithmetic type, and @c num_duties, the duty channels (the map's)
 * - @c Feedback, the type of @c y, and @c Output, with HasSwitchDuties
 * - `step(r, y)` → Output, @c r the current reference
 * - @c reset()
 *
 * @tparam S Stage type
 */
template<typename S>
concept CurrentRegulatedStage = requires(S s, typename S::scalar r, const typename S::Feedback& y) {
    typename S::scalar;
    typename S::Feedback;
    typename S::Output;
    { S::num_duties } -> damp::convertible_to<size_t>;
    { s.step(r, y) } -> damp::same_as<typename S::Output>;
    requires HasSwitchDuties<typename S::Output>;
    { s.reset() };
};

} // namespace damp::power
