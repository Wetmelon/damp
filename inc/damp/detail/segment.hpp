// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file segment.hpp
 * @brief The bounded binary search of a piecewise evaluator: which segment holds a value
 */

#include "damp/backend.hpp"

namespace damp::detail {

/** @brief ⌈log₂ n⌉, 0 for n ≤ 1: the halvings a binary search over n candidates needs. */
[[nodiscard]] consteval size_t ceil_log2(size_t n) {
    size_t bits = 0;
    while (bits < damp::numeric_limits<size_t>::digits && (size_t{1} << bits) < n) {
        ++bits;
    }
    return bits;
}

/**
 * @brief Index of the segment that holds `t`: the largest k < @p count with start(k) ≤ t,
 *        or 0 when there is none.
 *
 * For non-decreasing segment starts this is the index the scan "advance k from 0 while
 * start(k + 1) ≤ t" stops at, found by binary search in at most ⌈log₂ NMax⌉ halvings (a
 * fixed bound: NMax is a template size). start(0) is never read, so segment 0 also holds
 * every t before the first start. A NaN @p t compares false and returns 0.
 *
 * @tparam NMax  Most segments the caller can hold (≥ 1); @p count is clamped to it
 * @param count  Segments in use
 * @param t      Query time
 * @param start  Callable `size_t k → T`, the start time of segment k (called for 1 ≤ k < count)
 */
template<size_t NMax, typename T, typename Start>
[[nodiscard]] constexpr size_t segment_at(size_t count, T t, Start start) {
    static_assert(NMax >= 1, "a piecewise evaluator holds at least one segment");
    constexpr size_t kHalvings = ceil_log2(NMax);
    const size_t     n = (count < NMax) ? count : NMax;
    size_t           lo = 0;
    size_t           hi = (n > 0) ? (n - 1) : 0;
    for (size_t step = 0; step < kHalvings && lo < hi; ++step) {
        const size_t mid = lo + ((hi - lo + 1) / 2); // upper middle: lo < mid ≤ hi
        if (start(mid) <= t) {
            lo = mid;
        } else {
            hi = mid - 1;
        }
    }
    return lo;
}

} // namespace damp::detail

/** @brief segment_at under the designs' own detail: the motion profiles find their segments by it too. */
namespace damp::design::detail {
using ::damp::detail::segment_at;
} // namespace damp::design::detail
