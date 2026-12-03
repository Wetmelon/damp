// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file ring.hpp
 * @brief A ring buffer's index arithmetic, a compare and a wrap with no division: the slot after
 *        one (ring_next) and the slot some samples before it (ring_back)
 *
 * Every ring in Damp steps with these: Delay, MovingAverage, MedianFilter, FirFilter and NlmsFilter
 * (their write index), RepetitiveController (its internal model) and SmithPredictor (its commands
 * in flight). An index taken modulo a run-time length is a UDIV and an MLS on a Cortex-M, and modulo
 * a capacity that is not a power of two a multiply and a shift: these are one compare and a select.
 */

#include "damp/backend.hpp"

namespace damp::detail {

/** @brief The slot after @p i in a ring of @p last + 1 slots (i ≤ last). */
[[nodiscard]] constexpr size_t ring_next(size_t i, size_t last) {
    return (i < last) ? (i + 1) : 0;
}

/** @brief The slot @p j samples before @p newest in a ring of @p last + 1 slots (newest ≤ last, j ≤ last + 1). */
[[nodiscard]] constexpr size_t ring_back(size_t newest, size_t j, size_t last) {
    return (newest >= j) ? (newest - j) : (newest + last + 1 - j);
}

} // namespace damp::detail
