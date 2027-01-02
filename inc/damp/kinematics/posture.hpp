// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file posture.hpp
 * @brief Says where an arm with more joints than its task needs keeps the spare ones: `Posture`, for `SerialArm::inverse` and `SerialArm::follow`.
 */

#include "damp/backend.hpp"
#include "damp/detail/convert.hpp"
#include "damp/kinematics/detail/shared.hpp"
#include "damp/math/math.hpp"

namespace damp::kinematics {

/**
 * @brief Says where an arm with spare joints keeps them: the joint values to stay near, and what it costs each joint to be away from them.
 *
 * An arm with more joints than its task needs reaches a target in many ways: a six-axis arm on a rail, an arm beside a
 * rotating bed, or a six-axis arm whose tool may turn about itself (a ToolAim). Of them all, SerialArm::inverse takes the one
 * that costs the least, the sum of each joint's weight times the square of its distance from the posture, inside the joints' limits.
 *
 * @code
 * // A rail [m], then six joints [rad]: the elbow bent, and 0.3 m of the rail costs as much as 1 rad
 * constexpr kinematics::Posture kAtWork{.joints = {0.0, 0.0, 0.6, -0.9, 0.0, 0.8, 0.0}, .weights = {11.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0}};
 * const auto q = arm.inverse(target, q_now, kAtWork);
 * @endcode
 *
 * Only the ratios of the weights matter. To compare a slide with an angle, give each joint 1/d², with d the distance that is as
 * bad on one joint as on another. A heavier weight leaves more of the work to the other joints.
 *
 * The weights say which joints move, and not how long a move takes: design::topp finds the least time for the joints that the
 * inverse gives it.
 *
 * @tparam N Number of joints, deduced
 * @tparam T Scalar type
 */
template<size_t N, typename T = double>
struct Posture {
    damp::array<T, N> joints{};                           ///< The joint values to stay near, [rad] or a length. They may be outside the limits
    damp::array<T, N> weights = detail::all_ones<N, T>(); ///< What each joint's distance from them costs, squared [1/rad² or 1/length²], > 0 (default 1, a unit of length then costing as much as 1 rad)

    /** @brief Returns true when every value is finite and every weight positive. */
    [[nodiscard]] constexpr bool valid() const {
        for (size_t i = 0; i < N; ++i) {
            if (!damp::isfinite(joints[i]) || !damp::finite_positive(weights[i])) {
                return false;
            }
        }
        return true;
    }

    /** @brief Converts to another scalar type. */
    template<typename U>
    [[nodiscard]] constexpr Posture<N, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/** @brief `Posture{.joints = {…}, .weights = {…}}` deduces the count from the joints, and the scalar both convert to; `.joints` also takes joint values as an array. */
template<size_t N, typename V>
Posture(const V (&)[N]) -> Posture<N, V>;
template<size_t N, typename V, typename W>
Posture(const V (&)[N], const W (&)[N]) -> Posture<N, damp::common_type_t<V, W>>;
template<size_t N, typename V>
Posture(const damp::array<V, N>&) -> Posture<N, V>;
template<size_t N, typename V, typename W>
Posture(const damp::array<V, N>&, const W (&)[N]) -> Posture<N, V>;

} // namespace damp::kinematics
