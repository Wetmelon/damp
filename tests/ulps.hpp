// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file ulps.hpp
 * @brief Agreement to a few ulps of the operands, for a test that compares two computations of one value.
 *
 * The test runner builds with -O3 -ffast-math, and the library must hold where multiply-adds fuse
 * (x86-64-v3, Cortex-M4F/M7). Two inlined copies of one formula, two instantiations of it, or two
 * paths to one value may fuse a multiply-add or reassociate a sum differently, so they agree to
 * rounding, not bit for bit. within_ulps compares to n ulps of the operands' magnitude, or of a
 * larger scale when the value is a difference of larger terms; a matrix is held to the rounding of
 * its largest entry, as a product with it rounds. A non-finite operand never agrees: the test is on
 * the bits (damp::isfinite), which -ffinite-math-only cannot fold away.
 *
 * A test keeps an exact compare where exactness holds by construction: a value copied, or stored
 * and read back, a constant-evaluated design, integer arithmetic.
 */

#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/matrix_traits.hpp"

namespace damp::test {

/**
 * @brief |a − b| ≤ n·ε·(scale + |a| + |b|): a and b agree to @p ulps ulps of the larger of them,
 *        or of @p scale when they are what is left of larger terms.
 */
template<damp::floating_point T>
[[nodiscard]] constexpr bool within_ulps(T a, T b, damp::type_identity_t<T> ulps = T{8}, damp::type_identity_t<T> scale = T{0}) {
    return damp::isfinite(a) && damp::isfinite(b) && (damp::abs(a - b) <= ulps * damp::eps<T>() * (scale + damp::abs(a) + damp::abs(b)));
}

/**
 * @brief Every entry of @p a and @p b within @p ulps ulps of the largest entry of either (or of
 *        @p scale): an entry is held to the rounding of the matrix it sits in.
 */
template<size_t R, size_t C, typename T>
[[nodiscard]] constexpr bool within_ulps(
    const Matrix<R, C, T>& a, const Matrix<R, C, T>& b, damp::type_identity_t<T> ulps = T{8}, damp::type_identity_t<T> scale = T{0}
) {
    T largest_a{0};
    T largest_b{0};
    for (size_t r = 0; r < R; ++r) {
        for (size_t c = 0; c < C; ++c) {
            if (!damp::isfinite(a(r, c)) || !damp::isfinite(b(r, c))) {
                return false;
            }
            largest_a = damp::max(largest_a, damp::abs(a(r, c)));
            largest_b = damp::max(largest_b, damp::abs(b(r, c)));
        }
    }
    const T tol = ulps * damp::eps<T>() * (scale + largest_a + largest_b);
    for (size_t r = 0; r < R; ++r) {
        for (size_t c = 0; c < C; ++c) {
            if (!(damp::abs(a(r, c) - b(r, c)) <= tol)) {
                return false;
            }
        }
    }
    return true;
}

} // namespace damp::test
