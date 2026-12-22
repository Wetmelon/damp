// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file loop_poles.hpp
 * @brief Where a design's closed loop has its poles as the firmware runs it, against the ones asked for
 */

#include <algorithm>
#include <complex>
#include <cstddef>
#include <initializer_list>
#include <limits>
#include <vector>

#include "damp/design/close_loop.hpp"
#include "damp/matrix/eigen.hpp"

namespace damp::test {

/**
 * @brief How far the eigenvalues of @p A, a loop ticked every @p Ts, are from the s-plane poles
 *        @p asked at z = e^{s·Ts}: the largest |Δz|/|1 − z| of a nearest match, each eigenvalue used once
 */
template<std::size_t N, typename T>
[[nodiscard]] double poles_miss(const Matrix<N, N, T>& A, std::initializer_list<std::complex<double>> asked, double Ts) {
    const auto e = mat::compute_eigenvalues(damp::as<double>(A));
    if (!e.success) {
        return std::numeric_limits<double>::max();
    }
    std::vector<std::complex<double>> left;
    for (const auto& v : e.values) {
        left.emplace_back(v.real(), v.imag());
    }
    double worst = 0.0;
    for (const auto& s : asked) {
        const auto z = std::exp(s * Ts);
        const auto nearest = std::min_element(left.begin(), left.end(), [z](const auto& a, const auto& b) { return std::abs(a - z) < std::abs(b - z); });
        if (nearest == left.end()) {
            return std::numeric_limits<double>::max();
        }
        worst = std::max(worst, std::abs(*nearest - z) / std::abs(1.0 - z));
        left.erase(nearest);
    }
    return worst;
}

/** @brief poles_miss of the law @p res closed on the continuous @p plant sampled at its period (design::close_loop). */
template<typename Plant, typename Result>
[[nodiscard]] double loop_poles_miss(const Plant& plant, const Result& res, std::initializer_list<std::complex<double>> asked) {
    const auto closed = design::close_loop(plant, res);
    return closed.success ? poles_miss(closed.loop.A, asked, static_cast<double>(res.Ts)) : std::numeric_limits<double>::max();
}

} // namespace damp::test
