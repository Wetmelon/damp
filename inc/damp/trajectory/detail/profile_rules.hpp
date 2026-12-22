// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file profile_rules.hpp
 * @brief What the designs of the motion profiles share
 */

#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/trajectory/trajectory_types.hpp"

namespace damp::design::detail {

/** @brief k!, exact while it fits the mantissa of @p T. */
template<typename T>
[[nodiscard]] constexpr T factorial(size_t k) {
    T f{1};
    for (size_t i = 2; i <= k; ++i) {
        f *= static_cast<T>(i);
    }
    return f;
}

/**
 * @brief The derivatives 0 … NOut − 1 of the polynomial of ascending coefficients @p c at @p t, by
 *        Horner's rule on the Taylor coefficients (repeated synthetic division); 0 past its order
 */
template<size_t NOut, size_t N, typename T>
[[nodiscard]] constexpr trajectory::Jet<NOut, T> polynomial_jet(const damp::array<T, N>& c, T t) {
    trajectory::Jet<NOut, T> b{}; // b[k] gathers p⁽ᵏ⁾(t)/k!
    b[0] = c[N - 1];
    for (size_t i = N - 1; i-- > 0;) {
        for (size_t k = NOut - 1; k > 0; --k) {
            b[k] = (b[k] * t) + b[k - 1];
        }
        b[0] = (b[0] * t) + c[i];
    }
    for (size_t k = 2; k < NOut; ++k) {
        b[k] *= factorial<T>(k);
    }
    return b;
}

/** @brief @p jet held outside its move: the position and the velocity stay, and what is above them is 0. */
template<size_t N, typename T>
[[nodiscard]] constexpr trajectory::Jet<N, T> held_outside(trajectory::Jet<N, T> jet, bool outside) {
    for (size_t k = 2; k < N; ++k) {
        jet[k] = outside ? T{0} : jet[k];
    }
    return jet;
}

/**
 * @brief Whether an end of a move is one its design can hold: finite, with nothing in the derivatives from
 *        order @p Held on, for which it has no condition
 */
template<size_t Held, typename T>
[[nodiscard]] constexpr bool holds_boundary(const trajectory::TrajectoryBoundary<T>& end) {
    const auto d = trajectory::as_jet<4>(end);
    bool       ok = true;
    for (size_t k = 0; k < 4; ++k) {
        ok = ok && damp::isfinite(d[k]) && (k < Held || !(damp::abs(d[k]) > T{0}));
    }
    return ok;
}

/** @brief The shorter of two candidate plans, the first on a tie (one that is not `ok` never wins). */
template<typename Plan>
[[nodiscard]] constexpr Plan faster(const Plan& a, const Plan& b) {
    if (!a.ok) {
        return b;
    }
    if (!b.ok) {
        return a;
    }
    return (a.duration() <= b.duration()) ? a : b;
}

} // namespace damp::design::detail
