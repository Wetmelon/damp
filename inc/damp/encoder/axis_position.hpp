// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file damp/encoder/axis_position.hpp
 * @brief Represents the position of a rotary or linear axis as an exact count with its own scale.
 */

#include "damp/backend.hpp"
#include "damp/math/math.hpp"       // damp::floor
#include "damp/math/split_real.hpp" // SplitReal

namespace damp {

/**
 * @brief Holds the position of a rotary or linear axis as an exact count together with its scale.
 *
 * The count is exact, an integer count plus a fractional one (a SplitReal). The scale is a period:
 * `counts_per_period` counts make one period, and one period is `period_length` in the axis's units. The
 * same type covers every axis:
 *
 * | Axis | Period | counts_per_period | period_length |
 * | --- | --- | --- | --- |
 * | motor shaft, in turns | a turn | 2²³ | 1 |
 * | the same shaft as belt travel | a turn | 2²³ | 0.040 (m, the pulley lead) |
 * | glass scale, 50 nm counts | a count | 1 | 50e-9 (m) |
 * | glass scale by grating line | a 20 µm line | 400 | 20e-6 (m) |
 * | linear motor | a pole pitch | counts per pitch | the pitch (m) |
 *
 * Every other quantity is computed on the call: `phase()`, where in the period the axis is, such as the
 * commutation angle; `periods()`, the whole periods and the rest; and `distance_to()`, an exact
 * displacement in the axis's units. The scale travels with the value, so the code that reads it needs no
 * encoder configuration of its own.
 *
 * The position is in counts because a float holds 24 significant bits. An encoder of 40M counts per turn
 * needs 25.3 bits for a turn, so a float position in turns cannot resolve every count near half a turn,
 * and a tracker that adds corrections below a count there loses them to rounding. In counts, the float
 * part never exceeds half a count. Differences stay exact, and a single absolute number (`value()`)
 * cannot.
 *
 * @tparam T Scalar type of the fractional count and the units.
 */
template<typename T = float>
struct AxisPosition {
    SplitReal<T> counts{};             ///< Exact position [counts]
    int64_t      counts_per_period{1}; ///< Counts in one period, > 0 (default 1)
    T            period_length{T{1}};  ///< Length of one period in the axis's units, such as 1 turn or 0.04 m of belt (default 1)

    /**
     * @brief Returns where in the period the axis is, as a fraction from −0.5 to below 0.5.
     *
     * On a rotary or linear motor it is the commutation angle. Whole periods are removed exactly, in integers,
     * before the conversion to T.
     */
    [[nodiscard]] constexpr T phase() const { return wrapped(counts.whole, counts.frac, counts_per_period); }

    /**
     * @brief Returns the position in periods, with the whole periods exact.
     *
     * These are the turns of a rotary axis, which make a MultiTurn: `MultiTurn{axis.periods()}`. The result is
     * 0 when `counts_per_period` is not positive.
     */
    [[nodiscard]] constexpr SplitReal<T> periods() const {
        if (counts_per_period <= 0) {
            return {}; // invalid scale; never divide by zero
        }
        return {counts.whole / counts_per_period, (static_cast<T>(counts.whole % counts_per_period) + counts.frac) / static_cast<T>(counts_per_period)};
    }

    /**
     * @brief Returns the displacement from here to `target`, in the axis's units.
     *
     * The difference is taken exactly in counts, then scaled.
     *
     * @param target Position to measure to [counts].
     */
    [[nodiscard]] constexpr T distance_to(const SplitReal<T>& target) const {
        return (target - counts) * (period_length / static_cast<T>(counts_per_period));
    }

    /**
     * @brief Returns the shortest displacement from here to `target` on a circular axis, in the axis's units.
     *
     * Whole wraps are removed exactly, in integers.
     *
     * @param target      Position to measure to [counts].
     * @param wrap_counts Counts in one wrap of the axis, > 0.
     * @return The displacement, from −½ to below ½ of a wrap.
     */
    [[nodiscard]] constexpr T distance_to(const SplitReal<T>& target, int64_t wrap_counts) const {
        const T wrap_length = static_cast<T>(wrap_counts) * (period_length / static_cast<T>(counts_per_period));
        return wrapped(target.whole - counts.whole, target.frac - counts.frac, wrap_counts) * wrap_length;
    }

    /**
     * @brief Returns the position as one number in the axis's units.
     *
     * It rounds far from zero: a float holds about 7 significant digits. Use `distance_to()` for a difference.
     */
    [[nodiscard]] constexpr T value() const { return counts.value() * (period_length / static_cast<T>(counts_per_period)); }

private:
    /** @brief (whole + frac) / period, wrapped to [−0.5, 0.5); the integer part is reduced first. */
    [[nodiscard]] static constexpr T wrapped(int64_t whole, T frac, int64_t period) {
        if (period <= 0) {
            return T{0}; // invalid scale; never divide by zero
        }
        int64_t r = whole % period;
        if (r > period / 2) {
            r -= period;
        } else if (r < -(period / 2)) {
            r += period;
        }
        const T x = (static_cast<T>(r) + frac) / static_cast<T>(period);
        return x - damp::floor(x + static_cast<T>(0.5));
    }
};

} // namespace damp
