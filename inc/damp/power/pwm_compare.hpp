// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file pwm_compare.hpp
 * @brief Turns duties into the compare levels of a center-aligned PWM timer.
 *
 * An up-down counter takes one level per leg (pwm_center_aligned_ccr), and a free-running one the
 * two edges of the pulse (pwm_center_aligned_compare), which can hold the dead time of a timer that
 * has no generator for it (pwm_center_aligned_compare_deadtime).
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
 * @brief Returns a non-negative tick position in the register type: the nearest tick for an integer @p C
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

/** @brief Returns the duty clamped to [0, 1]; a non-finite duty (bit-pattern test, safe under -ffast-math) is 0. */
template<typename T>
[[nodiscard]] constexpr T finite_duty(T duty) {
    return damp::isfinite(duty) ? damp::clamp(duty, T{0}, T{1}) : T{0};
}

} // namespace detail

/**
 * @brief Returns the two edges of a center-aligned pulse, in timer ticks from the period's start.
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
 * @f$ c_{\mathrm{off}} = N - c_{\mathrm{on}} @f$, so the window stays centerd,
 * its width is within one tick of @f$ dN @f$, duty 0 gives an empty window
 * (@f$ c_{\mathrm{off}} \le c_{\mathrm{on}} @f$) and duty 1 gives @f$ [0, N) @f$.
 * A floating @p C returns exact positions: with the period in seconds, the edges are in seconds,
 * where a switched simulation changes its mode.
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
 * @brief Returns the compare level of an up-down timer whose peak count is @p arr.
 *
 * Timer model (STM32-style center-aligned / many GTM up-down carriers):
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
 * @brief Returns one compare level per leg for an up-down timer.
 *
 * @param duties Half-bridge duties in [0, 1]
 * @param arr    Peak / auto-reload value A (must be > 0)
 * @return One compare level per leg
 *
 * @see pwm_center_aligned_ccr
 */
template<size_t N, typename T, typename C>
[[nodiscard]] constexpr damp::array<C, N> pwm_center_aligned_ccrs(const ColVec<N, T>& duties, C arr) {
    damp::array<C, N> ccrs{};
    for (size_t k = 0; k < N; ++k) {
        ccrs[k] = pwm_center_aligned_ccr(duties[k], arr);
    }
    return ccrs;
}

/** @brief Holds the compare levels of a leg whose turn-on is delayed. */
template<typename C>
struct DeadTimeCompare {
    C c_on{};   ///< Ideal rising edge, where the blanking starts [ticks]
    C c_high{}; ///< Delayed rising edge, where the high side turns on [ticks]
    C c_off{};  ///< Falling edge [ticks]
};

/**
 * @brief Returns the edges of a center-aligned pulse whose turn-on waits out a dead time.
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