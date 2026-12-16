// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file joint_limits.hpp
 * @brief Test helpers of the path planners: joint limits from two lists, and the use a move makes of them.
 */

#include <algorithm>
#include <cmath>
#include <cstddef>

#include "damp/backend.hpp"
#include "damp/trajectory/trajectory_types.hpp"

namespace damp::test {

/** @brief One TrajectoryLimits per joint: its velocity, and one acceleration both ways. */
template<typename T, size_t N>
[[nodiscard]] constexpr damp::array<trajectory::TrajectoryLimits<T>, N> joint_limits(const T (&velocity)[N], const T (&acceleration)[N]) {
    damp::array<trajectory::TrajectoryLimits<T>, N> out{};
    for (size_t j = 0; j < N; ++j) {
        out[j] = {.max_velocity = velocity[j], .max_acceleration = acceleration[j], .max_deceleration = acceleration[j]};
    }
    return out;
}

/** @brief The greatest |q̇| and |q̈| of a move over their limits, 1 at the limit. */
struct LimitUse {
    double velocity{0.0};
    double acceleration{0.0};
};

/** @brief What @p move uses of @p limits at @p samples + 1 times, evenly spread over it. */
template<typename Move, typename T, size_t N>
[[nodiscard]] LimitUse limit_use(const Move& move, const damp::array<trajectory::TrajectoryLimits<T>, N>& limits, int samples) {
    LimitUse use{};
    for (int k = 0; k <= samples; ++k) {
        const auto joints = move.eval(move.duration() * static_cast<T>(k) / static_cast<T>(samples));
        for (size_t j = 0; j < N; ++j) {
            use.velocity = std::max(use.velocity, static_cast<double>(std::abs(joints[j].velocity)) / static_cast<double>(limits[j].max_velocity));
            use.acceleration = std::max(use.acceleration, static_cast<double>(std::abs(joints[j].acceleration)) / static_cast<double>(limits[j].max_acceleration));
        }
    }
    return use;
}

} // namespace damp::test
