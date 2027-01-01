// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

// IWYU pragma: private, include "damp/controllers/mpc.hpp"

/**
 * @file integer_values.hpp
 * @brief Rounding to integers in a tick's scalar, and the limits of an input that takes integer
 *        values: what the branch and bound and an MPC with an IntegerInputs share
 */

#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {

namespace detail {

/**
 * @brief constexpr floor for branch-and-bound bounds. A value at or past 1/ε in magnitude is
 *        already an integer and is returned as is, as is a NaN: the integer cast never sees them.
 */
template<typename T>
[[nodiscard]] constexpr T floor_scalar(T v) {
    using Whole = damp::conditional_t<(sizeof(T) < sizeof(double)), int32_t, int64_t>; // holds 1/ε: a float's 2²³ needs no 64-bit cast, a library call on a Cortex-M
    if (!damp::isfinite(v) || !(damp::abs(v) < T{1} / eps<T>())) {
        return v;
    }
    T fl = static_cast<T>(static_cast<Whole>(v));
    if (fl > v) {
        fl -= T{1};
    }
    return fl;
}

/** @brief constexpr round-to-nearest for integrality checks */
template<typename T>
[[nodiscard]] constexpr T round_scalar(T v) {
    return floor_scalar(v + static_cast<T>(0.5));
}

/** @brief The largest integer at or below @p v; one that @p v is under by no more than roundoff, 4ε of it and at least 4ε, counts: a rate of 290 per second over 0.1 s is 29, and −1e-17 is 0. */
template<typename T>
[[nodiscard]] constexpr T integer_below(T v) {
    const T nearest = round_scalar(v);
    return (damp::abs(v - nearest) <= T{4} * eps<T>() * damp::max(damp::abs(nearest), T{1})) ? nearest : floor_scalar(v);
}

/**
 * @brief The box @p b with the ends of the inputs @p integers lists moved in to the integers inside
 *        them: an interval that holds none comes out with its lower end above its upper one, which
 *        Bounds::valid refuses. An unbounded end stays one, and an index past the box is left out
 *        (the design refuses it).
 */
template<size_t N, size_t NUI, typename T>
[[nodiscard]] constexpr Bounds<N, T> integers_inside(const Bounds<N, T>& b, const damp::array<size_t, NUI>& integers) {
    Bounds<N, T> out{.lower = b.lower, .upper = b.upper};
    for (const size_t j : integers) {
        if (j < N) {
            out.lower(j) = -integer_below(-b.lower(j));
            out.upper(j) = integer_below(b.upper(j));
        }
    }
    return out;
}

/**
 * @brief Whether the moves a rate box @p rate per second allows over @p h seconds let each input
 *        @p integers lists move by a whole step wherever it lets it move at all: an end that is
 *        not 0 but allows less than one step a tick would hold the input there for good
 */
template<size_t N, size_t NUI, typename T>
[[nodiscard]] constexpr bool integer_steps_fit(const Bounds<N, T>& rate, T h, const damp::array<size_t, NUI>& integers) {
    const Bounds<N, T> move = integers_inside(move_box(rate, h), integers);
    for (const size_t j : integers) {
        if (j < N && ((rate.lower(j) != T{0} && move.lower(j) == T{0}) || (rate.upper(j) != T{0} && move.upper(j) == T{0}))) {
            return false;
        }
    }
    return move.valid();
}

} // namespace detail

namespace design::detail {

using ::damp::detail::integer_steps_fit;
using ::damp::detail::integers_inside;

} // namespace design::detail

} // namespace damp
