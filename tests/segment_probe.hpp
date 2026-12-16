// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file segment_probe.hpp
 * @brief Test probe: the times that exercise a piecewise evaluator's segment lookup.
 */

#include <cmath>
#include <cstddef>
#include <vector>

namespace damp::test {

/**
 * @brief Query times for a piecewise evaluator whose segments start at @p starts and end at
 *        @p end: before the start, every segment start and one ulp either side of it, three
 *        points inside every segment, the end, one ulp before it, and past it.
 */
template<typename T>
[[nodiscard]] std::vector<T> segment_probe_times(const std::vector<T>& starts, T end) {
    const T        before = starts.front() - T{1};
    const T        after = end + T{1};
    std::vector<T> ts{before, end, std::nextafter(end, before), after};
    for (size_t k = 0; k < starts.size(); ++k) {
        const T a = starts[k];
        const T b = (k + 1 < starts.size()) ? starts[k + 1] : end;
        ts.push_back(a);
        ts.push_back(std::nextafter(a, before));
        ts.push_back(std::nextafter(a, after));
        ts.push_back(a + (static_cast<T>(0.25) * (b - a)));
        ts.push_back(a + (static_cast<T>(0.5) * (b - a)));
        ts.push_back(a + (static_cast<T>(0.75) * (b - a)));
    }
    return ts;
}

} // namespace damp::test
