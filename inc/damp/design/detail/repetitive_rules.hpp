// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/controllers/repetitive.hpp"

/**
 * @file repetitive_rules.hpp
 * @brief The binomial robustness filter's taps of design::repetitive
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/repetitive_gains.hpp"
#include "damp/design/detail/binomial.hpp"
#include "damp/math/math.hpp"

namespace damp::design::detail {

/** @brief Tap @p i of the unity-DC-gain binomial filter of half-width `M`: C(2M, M + i)/4^M (i = 0 the center). */
[[nodiscard]] constexpr double binomial_tap(size_t M, size_t i) {
    double norm = 1.0; // Σ row of C(2M,·) = 2^{2M} = 4^M
    for (size_t j = 0; j < 2 * M; ++j) {
        norm *= 2.0;
    }
    return binomial<double>(2 * M, M + i) / norm;
}

} // namespace damp::design::detail
