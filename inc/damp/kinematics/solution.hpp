// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file solution.hpp
 * @brief Defines what a kinematic solve returns: its values, and whether they answer it.
 *
 * Every inverse returns a JointSolution, and every forward map that can fail a Solution. Test it before you command
 * the joints: `if (const auto q = arm.inverse(target, seed)) { drive(q.values); }`.
 *
 * An inverse kinematics of your own, for a path planner, returns one too:
 * @code
 * const auto ik = [](const Vec3<double>& p) -> kinematics::JointSolution<2> {
 *     return {.values = {p[0] + p[1], p[0] - p[1]}, .status = kinematics::SolutionStatus::ok};
 * };
 * @endcode
 */

#include "damp/backend.hpp"

namespace damp::kinematics {

/** @brief Names how a kinematic solve ended. */
enum class SolutionStatus : uint8_t {
    ok,             ///< The values answer it, inside the machine's limits
    out_of_reach,   ///< No values do: the target is past the links, or the links do not close. The values are not an answer
    outside_limits, ///< The values answer it, and one is outside its actuator's limits
    not_converged,  ///< An iterative solve ended short of its tolerance: the values are the best it found
    invalid,        ///< Not solved: the machine is not valid(), or an input is not finite or not in its range
};

/**
 * @brief Holds the answer of a kinematic solve, true where its status is ok.
 * @tparam V What was solved for: a damp::array of joint values, a Vec2 or Vec3 point, a Pose
 * @tparam T Scalar type
 */
template<typename V, typename T>
struct [[nodiscard]] Solution {
    V              values{};                        ///< The values found, read by what status says of them
    SolutionStatus status{SolutionStatus::invalid}; ///< How the solve ended
    T              residual{};                      ///< The error an iterative solve left, in its tolerance's unit; 0 for a closed form

    /** @brief Returns true when the values answer the solve: status is ok. */
    [[nodiscard]] constexpr explicit operator bool() const { return status == SolutionStatus::ok; }
};

/**
 * @brief Holds the answer of an inverse, one value per joint or actuator: an angle [rad] or a length.
 * @tparam N Number of joints or actuators
 * @tparam T Scalar type
 */
template<size_t N, typename T = double>
using JointSolution = Solution<damp::array<T, N>, T>;

} // namespace damp::kinematics
