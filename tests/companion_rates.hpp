// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

#include <cstddef>

#include "damp/matrix/core.hpp"
#include "damp/matrix/matrix.hpp"

namespace damp::test {

/// A sixth-order companion matrix, near a Butterworth filter's, with its poles at a rate of 2^shift rad/s:
/// 2^shift·D·A₁·D⁻¹ with D = diag(2^(shift·i)) and A₁ the one at 1 rad/s, exact in float and in double.
/// So a result at one rate is the result at 1 rad/s in other units, digit for digit but for its roundoff.
template<typename T>
Matrix<6, 6, T> companion_at_rate(int shift) {
    constexpr double coeffs[6] = {1.0, 3.875, 7.5, 9.125, 7.5, 3.875};
    Matrix<6, 6, T>  A{};
    for (size_t j = 0; j < 6; ++j) {
        if (j + 1 < 6) {
            A(j, j + 1) = T{1};
        }
        A(5, j) = mat::detail::scale_by_pow2(static_cast<T>(-coeffs[j]), shift * static_cast<int>(6 - j));
    }
    return A;
}

} // namespace damp::test
