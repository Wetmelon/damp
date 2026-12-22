// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file moves.hpp
 * @brief The moves of design::trajectory by name, for the tests of one kind of them: from positions through the design's call, and from states straight to the solver under it.
 */

#include <cstddef>

#include "damp/backend.hpp"
#include "damp/trajectory/trajectory_design.hpp"
#include "damp/trajectory/trajectory_types.hpp"

namespace damp::test {

using design::detail::MoveEnd;
using design::detail::poly_trajectory;
using design::detail::scurve;
using design::detail::snap_limited;
using design::detail::trapezoidal;

/// From rest to rest, in the least time.
template<typename T>
[[nodiscard]] constexpr design::TrapezoidalResult<T> trapezoidal(T from, T to, const trajectory::TrajectoryLimits<T>& lim) {
    return design::trajectory(
        design::StartBoundary{from}, design::EndBoundary{to}, design::VelocityLimit{lim.max_velocity}, design::AccelerationLimit{lim.max_acceleration},
        design::DecelerationLimit{lim.max_deceleration}
    );
}
template<typename T>
[[nodiscard]] constexpr design::ScurveResult<T> scurve(T from, T to, const trajectory::TrajectoryLimits<T>& lim) {
    return design::trajectory(
        design::StartBoundary{from}, design::EndBoundary{to}, design::VelocityLimit{lim.max_velocity}, design::AccelerationLimit{lim.max_acceleration},
        design::DecelerationLimit{lim.max_deceleration}, design::JerkLimit{lim.max_jerk}
    );
}
template<typename T, typename S>
[[nodiscard]] constexpr design::SnapLimitedResult<T> snap_limited(T from, T to, const trajectory::TrajectoryLimits<T>& lim, S max_snap) {
    return design::trajectory(
        design::StartBoundary{from}, design::EndBoundary{to}, design::VelocityLimit{lim.max_velocity}, design::AccelerationLimit{lim.max_acceleration},
        design::DecelerationLimit{lim.max_deceleration}, design::JerkLimit{lim.max_jerk}, design::SnapLimit{max_snap}
    );
}

/// From rest to rest, in a time given.
template<typename T>
[[nodiscard]] constexpr design::PolyTrajectoryResult<3, T> min_accel(T from, T to, T duration) {
    return design::trajectory(design::StartBoundary{from, design::kZero}, design::EndBoundary{to, design::kZero}, design::Duration{duration});
}
template<typename T>
[[nodiscard]] constexpr design::PolyTrajectoryResult<5, T> min_jerk(T from, T to, T duration) {
    return design::trajectory(
        design::StartBoundary{from, design::kZero, design::kZero}, design::EndBoundary{to, design::kZero, design::kZero}, design::Duration{duration}
    );
}
template<typename T>
[[nodiscard]] constexpr design::PolyTrajectoryResult<7, T> min_snap(T from, T to, T duration) {
    return design::trajectory(
        design::StartBoundary{from, design::kZero, design::kZero, design::kZero}, design::EndBoundary{to, design::kZero, design::kZero, design::kZero},
        design::Duration{duration}
    );
}

/// A move's own points and times, its ends and the points between them apart.
template<size_t N, typename T>
[[nodiscard]] constexpr auto through(const damp::array<T, N>& times, const damp::array<T, N>& points, const auto& start, const auto& end) {
    if constexpr (N == 2) {
        return design::trajectory(start, end, design::Times{times});
    } else {
        damp::array<T, N - 2> between{};
        for (size_t i = 0; i + 2 < N; ++i) {
            between[i] = points[i + 1];
        }
        return design::trajectory(start, design::Waypoints{between}, end, design::Times{times});
    }
}
template<size_t N, typename T>
[[nodiscard]] constexpr design::SplineResult<N, 3, T>
cubic_spline(const damp::array<T, N>& times, const damp::array<T, N>& points, const MoveEnd<T>& start = {}, const MoveEnd<T>& end = {}) {
    return through(times, points, design::StartBoundary{points[0], start.velocity}, design::EndBoundary{points[N - 1], end.velocity});
}
template<size_t N, typename T>
[[nodiscard]] constexpr design::SplineResult<N, 5, T>
quintic_spline(const damp::array<T, N>& times, const damp::array<T, N>& points, const MoveEnd<T>& start = {}, const MoveEnd<T>& end = {}) {
    return through(times, points, design::StartBoundary{points[0], start.velocity, start.acceleration}, design::EndBoundary{points[N - 1], end.velocity, end.acceleration});
}

template<size_t Order, size_t N, typename T>
[[nodiscard]] constexpr design::SplineResult<N, Order, T>
spline(const damp::array<T, N>& times, const damp::array<T, N>& points, const MoveEnd<T>& start = {}, const MoveEnd<T>& end = {}) {
    return design::detail::spline<Order>(times, points, start, end);
}

} // namespace damp::test
