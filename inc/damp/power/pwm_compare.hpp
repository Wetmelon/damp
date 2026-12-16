// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file pwm_compare.hpp
 * @brief Duties → centre-aligned PWM timer compares
 *
 * Embeddable, allocation-free firmware helpers: duty → centre-aligned
 * counter-compare levels (CCR / CMPA–CMPB), including optional software
 * delayed-rise dead-time on the compare edges.
 *
 * Host SIL pole / phase voltages and PWM event schedules live outside the
 * library.
 *
 * @see modulation.hpp for continuous SVPWM duty generation
 * @see dead_time.hpp for average volt-second compensation
 * @see D. G. Holmes, T. A. Lipo, "Pulse Width Modulation for Power Converters,"
 *      IEEE Press, 2003, ch. 6 (dead-time / blanking).
 */

#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"

namespace damp::power {

namespace detail {

/**
 * @brief Non-negative tick position → register type: nearest tick for integer @p C
 * (truncation would bias every compare by −½ LSB), unchanged for floating @p C. A position
 * that rounds past the register's range (a 32-bit @p C with T = float) saturates at its maximum.
 */
template<typename C, typename T>
[[nodiscard]] constexpr C to_counts(T x) {
    if constexpr (damp::is_integral_v<C>) {
        const T y = x + static_cast<T>(0.5);
        if (!(y < static_cast<T>(damp::numeric_limits<C>::max()))) {
            return damp::numeric_limits<C>::max();
        }
        return static_cast<C>(y);
    } else {
        return static_cast<C>(x);
    }
}

/** @brief Duty clamped to [0, 1]; a non-finite duty (bit-pattern test, safe under -ffast-math) is 0. */
template<typename T>
[[nodiscard]] constexpr T finite_duty(T duty) {
    return damp::isfinite(duty) ? damp::clamp(duty, T{0}, T{1}) : T{0};
}

} // namespace detail

/**
 * @brief Centre-aligned ideal high window for duty @p d in period @p Ts
 *
 * Continuous-time dual of @ref pwm_center_aligned_compare (seconds, not ticks).
 * Used by host hybrid SILs to place mode-change events.
 *
 * @param duty Half-bridge duty in [0, 1]
 * @param Ts   [s] carrier period
 * @return {t_on, t_off} with high on [t_on, t_off) (ideal, no dead-time)
 */
template<typename T = double>
[[nodiscard]] constexpr damp::pair<T, T> pwm_center_aligned_edges(T duty, T Ts) {
    const T d = detail::finite_duty(duty);
    const T t_on = (T{1} - d) * (Ts * static_cast<T>(0.5));
    const T t_off = Ts - t_on;
    return {t_on, t_off};
}

/**
 * @brief Dual-edge centre-aligned compare levels (full carrier period in ticks)
 *
 * Ideal active-high window on @f$ [c_{\mathrm{on}}, c_{\mathrm{off}}) @f$:
 * @f[
 *   c_{\mathrm{on}}  = \tfrac{1-d}{2}\,N,\qquad
 *   c_{\mathrm{off}} = \tfrac{1+d}{2}\,N
 * @f]
 * with @p period_counts @f$ = N @f$ = ticks per full PWM period
 * (valley→peak→valley, or equivalent wrap length).
 *
 * Positions are times within the period in ticks, for a free-running
 * edge-scheduled channel or a hybrid SIL. On an up-down counter with peak
 * @f$ A = N/2 @f$ both edges fall on the same counter value: the falling edge
 * at time @f$ c_{\mathrm{off}} @f$ is count @f$ N - c_{\mathrm{off}} = c_{\mathrm{on}} @f$
 * on the down slope, so one compare register (@ref pwm_center_aligned_ccr)
 * suffices there.
 *
 * Integer @p C rounds @f$ c_{\mathrm{on}} @f$ to the nearest tick and sets
 * @f$ c_{\mathrm{off}} = N - c_{\mathrm{on}} @f$, so the window stays centred,
 * its width is within one tick of @f$ dN @f$, duty 0 gives an empty window
 * (@f$ c_{\mathrm{off}} \le c_{\mathrm{on}} @f$) and duty 1 gives @f$ [0, N) @f$.
 * Floating @p C returns exact positions.
 *
 * @param duty          Half-bridge duty in [0, 1]
 * @param period_counts Full carrier period in timer ticks (must be > 0)
 * @return {c_on, c_off}
 */
template<typename T = double, typename C = T>
[[nodiscard]] constexpr damp::pair<C, C> pwm_center_aligned_compare(T duty, C period_counts) {
    const T d = detail::finite_duty(duty);
    const T N = static_cast<T>(period_counts);
    const C c_on = detail::to_counts<C>((T{1} - d) * (N * static_cast<T>(0.5)));
    const C c_off = static_cast<C>(period_counts - c_on);
    return {c_on, c_off};
}

/**
 * @brief Single CCR for up-down centre-aligned PWM (ARR = peak count)
 *
 * Timer model (STM32-style centre-aligned / many GTM up-down carriers):
 * counter runs @f$ 0 \rightarrow A \rightarrow 0 @f$; full PWM period is
 * @f$ 2A @f$ ticks. With OCxREF active-high while @f$ \mathrm{CNT} < \mathrm{CCR} @f$
 * (PWM mode 1), duty maps as:
 * @f[
 *   \mathrm{CCR} = d \cdot A
 * @f]
 * so CCR = 0 holds the output low and CCR = A holds it high for the whole
 * @f$ 2A @f$-tick period. Integer @p C rounds to the nearest tick, so the
 * realized duty is within @f$ 1/(2A) @f$ of @p duty;
 * @f$ 0 \le \mathrm{CCR} \le A @f$.
 *
 * @param duty Half-bridge duty in [0, 1] (a non-finite duty holds the output low)
 * @param arr  Peak / auto-reload value A (must be > 0)
 * @return Compare register level
 */
template<typename T = double, typename C = T>
[[nodiscard]] constexpr C pwm_center_aligned_ccr(T duty, C arr) {
    const T d = detail::finite_duty(duty);
    return detail::to_counts<C>(d * static_cast<T>(arr));
}

/**
 * @brief Dual-edge compares for three legs (full-period tick count)
 *
 * @param duties        Half-bridge duties in [0, 1]
 * @param period_counts Full carrier period in timer ticks (must be > 0)
 * @return {c_on, c_off}, one entry per leg
 */
template<typename T = double, typename C = T>
[[nodiscard]] constexpr damp::pair<damp::array<C, 3>, damp::array<C, 3>> pwm_center_aligned_compares(
    const ColVec<3, T>& duties,
    C                   period_counts
) {
    damp::array<C, 3> c_on{};
    damp::array<C, 3> c_off{};
    for (size_t i = 0; i < 3; ++i) {
        const auto [on, off] = pwm_center_aligned_compare(duties[i], period_counts);
        c_on[i] = on;
        c_off[i] = off;
    }
    return {c_on, c_off};
}

/**
 * @brief Three single-CCR levels for up-down centre-aligned PWM
 *
 * @param duties Half-bridge duties in [0, 1]
 * @param arr    Peak / auto-reload value A (must be > 0)
 * @return One compare level per leg
 *
 * @see pwm_center_aligned_ccr
 */
template<typename T = double, typename C = T>
[[nodiscard]] constexpr damp::array<C, 3> pwm_center_aligned_ccrs(const ColVec<3, T>& duties, C arr) {
    return damp::array<C, 3>{
        pwm_center_aligned_ccr(duties[0], arr),
        pwm_center_aligned_ccr(duties[1], arr),
        pwm_center_aligned_ccr(duties[2], arr),
    };
}

/** @brief Compare levels of a leg whose turn-on is delayed: pwm_center_aligned_compare_deadtime. */
template<typename C>
struct DeadTimeCompare {
    C c_on{};   ///< Ideal rising edge, where the blanking starts [ticks]
    C c_high{}; ///< Delayed rising edge, where the high side turns on [ticks]
    C c_off{};  ///< Falling edge [ticks]
};

/**
 * @brief Dual-edge compares with delayed turn-on (software dead-time on rise)
 *
 * Ideal edges from @ref pwm_center_aligned_compare; rising edge delayed by
 * @p dead_counts ticks (falling edge unchanged). If the blanking swallows the
 * pulse, the high start is the high end.
 *
 * @param duty          Half-bridge duty in [0, 1]
 * @param dead_counts   Dead time in timer ticks (≥ 0)
 * @param period_counts Full carrier period in timer ticks (must be > 0)
 * @return The blanking's start, the high side's start and its end
 */
template<typename T = double, typename C = T>
[[nodiscard]] constexpr DeadTimeCompare<C> pwm_center_aligned_compare_deadtime(
    T duty,
    C dead_counts,
    C period_counts
) {
    const auto edges = pwm_center_aligned_compare(duty, period_counts);
    const C    c_on = edges.first;
    const C    c_off = edges.second;
    // Compared as a width: c_on + dead_counts could wrap a narrow register type.
    const bool survives = c_on < c_off && dead_counts < c_off - c_on;
    return {.c_on = c_on, .c_high = survives ? static_cast<C>(c_on + dead_counts) : c_off, .c_off = c_off};
}

} // namespace damp::power