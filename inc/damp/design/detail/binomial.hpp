// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file binomial.hpp
 * @brief The binomial coefficient, for the polynomial designs and the binomial filter's taps
 */

#include "damp/backend.hpp"

namespace damp::design::detail {

/** @brief Binomial coefficient C(n, k), exact while it fits the mantissa of @p T. */
template<typename T>
[[nodiscard]] constexpr T binomial(size_t n, size_t k) {
    T c{1};
    for (size_t i = 0; i < k; ++i) {
        c = c * static_cast<T>(n - i) / static_cast<T>(i + 1);
    }
    return c;
}

} // namespace damp::design::detail
