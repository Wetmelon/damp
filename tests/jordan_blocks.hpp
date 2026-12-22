// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file jordan_blocks.hpp
 * @brief Random matrices with several Jordan blocks at one eigenvalue, for the tests of the QR and QZ iterations.
 *
 * Such a matrix splits its Hessenberg form where its minimal polynomial ends, and an iteration that
 * misses the split in the roundoff stalls on it now and then (#543).
 */

#include <random>

#include "damp/backend.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"

namespace damp::test {

/** @brief A random N×N matrix, 2 added to its diagonal so that it is seldom ill-conditioned; the same on every platform. */
template<size_t N>
Matrix<N, N> diagonally_heavy(std::mt19937& gen) {
    Matrix<N, N> out{};
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = 0; j < N; ++j) {
            out(i, j) = (static_cast<double>(gen() % 2001U) / 1000.0) - 1.0 + (i == j ? 2.0 : 0.0);
        }
    }
    return out;
}

/** @brief S·J·S⁻¹ for a random S and J the Jordan blocks of order @p m at @p lambda, the last one cut at N. */
template<size_t N>
Matrix<N, N> repeated_jordan_blocks(std::mt19937& gen, size_t m, double lambda) {
    Matrix<N, N> J{};
    for (size_t i = 0; i < N; ++i) {
        J(i, i) = lambda;
        if (i + 1 < N && (i + 1) % m != 0) {
            J(i, i + 1) = 1.0;
        }
    }
    for (;;) {
        const Matrix<N, N> S = diagonally_heavy<N>(gen);
        const auto         Si = mat::solve(S, Matrix<N, N>::identity());
        if (Si && S.norm() * Si->norm() < 200.0) {
            return S * J * *Si;
        }
    }
}

} // namespace damp::test
