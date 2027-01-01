// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file joint_limits.hpp
 * @brief Test helpers of the path planners: joint limits from two lists, a move under a tool's limits, and the use a move makes of its joints'.
 */

#include <algorithm>
#include <cmath>
#include <cstddef>

#include "damp/backend.hpp"
#include "damp/trajectory/cartesian_move.hpp"
#include "damp/trajectory/detail/axis_limits.hpp"
#include "damp/trajectory/move_limits.hpp"

namespace damp::test {

/** @brief The JointLimits of two lists, a velocity and an acceleration for each joint. */
template<typename T, size_t N>
[[nodiscard]] constexpr design::JointLimits<N, T> joint_limits(const T (&velocity)[N], const T (&acceleration)[N]) {
    design::JointLimits<N, T> out{};
    for (size_t j = 0; j < N; ++j) {
        out.velocity[j] = velocity[j];
        out.acceleration[j] = acceleration[j];
    }
    return out;
}

/** @brief design::cartesian_move with the tool's four limits @p tool. */
template<size_t NGrid, size_t N, typename T>
[[nodiscard]] constexpr auto cartesian_move(const auto& path, const auto& ik, T length, const damp::detail::AxisLimits<T>& tool, const design::JointLimits<N, T>& joints) {
    return design::cartesian_move<NGrid>(
        path, ik, length, design::VelocityLimit{tool.max_velocity}, design::AccelerationLimit{tool.max_acceleration}, design::DecelerationLimit{tool.max_deceleration},
        design::JerkLimit{tool.max_jerk}, joints
    );
}

/** @brief The greatest |q̇| and |q̈| of a move over their limits, 1 at the limit. */
struct LimitUse {
    double velocity{0.0};
    double acceleration{0.0};
};

/** @brief What @p move uses of @p limits at @p samples + 1 times, evenly spread over it. */
template<typename Move, typename T, size_t N>
[[nodiscard]] LimitUse limit_use(const Move& move, const design::JointLimits<N, T>& limits, int samples) {
    LimitUse use{};
    for (int k = 0; k <= samples; ++k) {
        const auto joints = move.eval(move.duration() * static_cast<T>(k) / static_cast<T>(samples));
        for (size_t j = 0; j < N; ++j) {
            use.velocity = std::max(use.velocity, static_cast<double>(std::abs(joints[j].velocity)) / static_cast<double>(limits.velocity[j]));
            use.acceleration = std::max(use.acceleration, static_cast<double>(std::abs(joints[j].acceleration)) / static_cast<double>(limits.acceleration[j]));
        }
    }
    return use;
}

} // namespace damp::test
