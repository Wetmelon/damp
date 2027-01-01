// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file concepts.hpp
 * @brief Says what a converter's map from a voltage command to switch duties must provide, as concepts your own map can satisfy.
 *
 * A map turns the voltage a law commands into the duties that apply it, from the measurements of the
 * same tick. It holds its settings and no state, and it does not regulate: the law in front of it does.
 * Every map is a HardSwitchingConverter. One with a single voltage and a single current, such as a DC-DC
 * converter's, is a SingleCurrentConverter, and one that says what voltage it can apply, which a machine's
 * or a grid converter's current loop stays inside, is a VoltageSourceStage.
 */

#include "damp/backend.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp::power {

/** @brief Commands a map with one voltage: the averaged inductor voltage of a DC-DC converter, or the voltage of a bridge. */
template<typename T = float>
struct VoltageCommand {
    T v{}; ///< Voltage to apply, averaged over this PWM period [V]
};

/** @brief Holds the measurements that a DC-DC converter's map reads. */
template<typename T = float>
struct DCDCFeedback {
    T i{};     ///< Inductor current, averaged over the period [A]: no map reads it, a current law does
    T v_in{};  ///< Input voltage [V]
    T v_out{}; ///< Output voltage [V]
};

/**
 * @brief Holds the duties of a map with one voltage, and what the current law in front of it needs to know of them.
 *
 * @tparam N Duty channels
 * @tparam T Scalar type
 */
template<size_t N, typename T = float>
struct SwitchDuties {
    ColVec<N, T> duties{};       ///< Duty of each channel, in [0, 1]
    bool         clipped{false}; ///< True if the command was not realized: a duty limit, or readings at which the duty has no authority
    T            v_sat{};        ///< Voltage applied [V], for the current law's `back_calculate`: the command, or what the duty gives where it clipped
};

namespace detail {

using ::damp::detail::convert; ///< The core's as<U>() conversion, named once in the power pack

/** @brief Duty limits a map can run: finite and 0 ≤ lower < upper ≤ 1. An end left out is unbounded, so it is not one. */
template<typename T>
[[nodiscard]] constexpr bool duty_limits_valid(const Bounds<1, T>& lim) {
    const T lo = lim.lower[0];
    const T hi = lim.upper[0];
    return damp::isfinite(lo) && damp::isfinite(hi) && !(lo < T{0}) && (lo < hi) && !(hi > T{1});
}

/** @brief Holds a duty inside a map's limits, and whether the command was cut. */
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
 * @brief Returns the output of a map with one voltage: the duties, and the voltage applied, @p v_cmd or
 *        @p v_at_duty where the duty clipped
 *
 * A reading that is not finite gives a clipped duty and a voltage of 0, so a current law's integral never
 * takes a NaN from a map.
 */
template<size_t N, typename T>
[[nodiscard]] constexpr SwitchDuties<N, T> switch_duties(const ColVec<N, T>& duties, bool clipped, T v_cmd, T v_at_duty) {
    const T v = clipped ? v_at_duty : v_cmd;
    return {.duties = duties, .clipped = clipped, .v_sat = damp::isfinite(v) ? v : T{0}};
}

/**
 * @brief Leg A's duty for the bridge voltage @p v, ½ + v/(2·V_dc), given @p inv_2vdc = 1/(2·V_dc),
 *        which serves every bridge on one bus. Leg B's is its complement.
 */
template<typename T>
[[nodiscard]] constexpr T bridge_duty(T v, T inv_2vdc) {
    return static_cast<T>(0.5) + (v * inv_2vdc);
}

} // namespace detail

/** @brief Requires an output with the switch duties, `duties`, and `clipped`, which tells that the command was not realized. */
template<typename O>
concept HasSwitchDuties = requires(const O& o) {
    o.duties;
    { o.clipped } -> damp::convertible_to<bool>;
};

/**
 * @brief Requires a map from a voltage command to switch duties.
 *
 * A map provides:
 * - @c scalar, the arithmetic type, and @c num_duties, the duty channels;
 * - @c Command and @c Feedback, the voltage command and the measurements it is realized with;
 * - @c Output, with HasSwitchDuties;
 * - `modulate(cmd, fb)`, which returns an Output;
 * - `valid()`, whether its settings can be run.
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
 * @brief Requires a HardSwitchingConverter with one voltage and one current, which a single current loop drives.
 *
 * It adds `Command::v`, the averaged voltage command [V], `Feedback::i`, the period-average current [A],
 * and `Output::v_sat`, the voltage applied [V], for the loop's anti-windup.
 */
template<typename P>
concept SingleCurrentConverter = HardSwitchingConverter<P> && requires(const typename P::Command& cmd, const typename P::Feedback& fb, const typename P::Output& out) {
    { cmd.v } -> damp::convertible_to<typename P::scalar>;
    { fb.i } -> damp::convertible_to<typename P::scalar>;
    { out.v_sat } -> damp::convertible_to<typename P::scalar>;
};

/**
 * @brief Requires a HardSwitchingConverter that says what voltage it can apply.
 *
 * It adds `vmax(v_dc)`, the magnitude of the voltage vector [V] that a current loop may command at
 * that bus voltage, which the loop's saturation and its field weakening share.
 */
template<typename S>
concept VoltageSourceStage = HardSwitchingConverter<S> && requires(const S cs, typename S::scalar v_dc) {
    { cs.vmax(v_dc) } -> damp::convertible_to<typename S::scalar>;
};

} // namespace damp::power
