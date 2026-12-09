// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file delay_split.hpp
 * @brief A time in whole sample periods: an InputDelay's θ split into whole periods and a remainder
 *        (split_delay), and a time rounded to the nearest whole number of periods (nearest_samples)
 *        for the parameters that count samples (a repetitive law's lead, an impulse's width)
 */

#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix_traits.hpp" // eps

namespace damp::detail {

/** @brief A delay written as d·Ts + τ. */
template<typename T>
struct DelaySplit {
    size_t whole{0};       ///< d, the whole periods
    T      fraction{T{0}}; ///< [s]τ, 0 ≤ τ < Ts: when the held input switches within the period
};

/**
 * @brief A delay of @p seconds as whole periods and a remainder, the remainder snapped to 0 or Ts
 *        within 16·eps·max(θ, Ts).
 * @return The split, or nullopt if the delay is negative, not finite or longer than @p capacity
 *         samples, or Ts is not finite and positive.
 */
template<typename T>
[[nodiscard]] constexpr damp::optional<DelaySplit<T>> split_delay(T seconds, T sampling_time, size_t capacity) {
    if (!damp::isfinite(seconds) || !(seconds >= T{0}) || !damp::finite_positive(sampling_time)) {
        return damp::nullopt;
    }
    const T tol = T{16} * eps<T>() * damp::max(seconds, sampling_time);
    if (seconds > (static_cast<T>(capacity) * sampling_time) + tol) {
        return damp::nullopt;
    }
    DelaySplit<T> out{static_cast<size_t>(seconds / sampling_time), T{0}}; // at most capacity: checked above
    const T       rest = seconds - (static_cast<T>(out.whole) * sampling_time);
    if (rest > sampling_time - tol) {
        ++out.whole;
    } else if (rest > tol && out.whole < capacity) {
        out.fraction = rest;
    }
    return out;
}

/**
 * @brief A time of @p seconds as the nearest whole number of periods of @p sampling_time, a half
 *        period rounded up
 *
 * split_delay's whole periods, plus one when its remainder is half a period or more, so a time
 * within 16·eps·max(θ, Ts) of a whole number of periods is that number, as an InputDelay's θ is
 * read: 0.003 s at 1 kHz is 3 samples, though 0.003/0.001 rounds below 3 in double.
 *
 * @return The count, at most @p capacity, or nullopt if the time is negative, not finite or longer
 *         than @p capacity periods, or Ts is not finite and positive
 */
template<typename T>
[[nodiscard]] constexpr damp::optional<size_t> nearest_samples(T seconds, T sampling_time, size_t capacity) {
    const auto split = split_delay(seconds, sampling_time, capacity);
    if (!split) {
        return damp::nullopt;
    }
    return split->whole + ((T{2} * split->fraction >= sampling_time) ? size_t{1} : size_t{0}); // a fraction is left only below capacity
}

} // namespace damp::detail

/**
 * @brief The designs name the split as the runtimes do, `detail::split_delay` (design::smith_predictor
 *        and the delayed laws), and the rounding as `detail::nearest_samples` (design::repetitive,
 *        design::impulse)
 */
namespace damp::design::detail {

using ::damp::detail::DelaySplit;
using ::damp::detail::nearest_samples;
using ::damp::detail::split_delay;

} // namespace damp::design::detail
