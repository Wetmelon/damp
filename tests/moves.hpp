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
    return design::trajectory(design::StartBoundary{from, design::kZero}, design::EndBoundary{to, design::kZero}, design::Times{duration});
}
template<typename T>
[[nodiscard]] constexpr design::PolyTrajectoryResult<5, T> min_jerk(T from, T to, T duration) {
    return design::trajectory(
        design::StartBoundary{from, design::kZero, design::kZero}, design::EndBoundary{to, design::kZero, design::kZero}, design::Times{duration}
    );
}
template<typename T>
[[nodiscard]] constexpr design::PolyTrajectoryResult<7, T> min_snap(T from, T to, T duration) {
    return design::trajectory(
        design::StartBoundary{from, design::kZero, design::kZero, design::kZero}, design::EndBoundary{to, design::kZero, design::kZero, design::kZero},
        design::Times{duration}
    );
}

/// The spline through points at times, the first of them its start's. design::trajectory makes the same one, but for two points, which
/// it joins by a polynomial, and for a start at another time than 0, which it does not take.
template<size_t Order, size_t N, typename T>
[[nodiscard]] constexpr design::SplineResult<N, Order, T>
spline(const damp::array<T, N>& times, const damp::array<T, N>& points, const MoveEnd<T>& start = {}, const MoveEnd<T>& end = {}) {
    return design::detail::spline<Order>(times, points, start, end);
}
template<size_t N, typename T>
[[nodiscard]] constexpr auto through(const damp::array<T, N>& times, const damp::array<T, N>& points, const auto& start, const auto& end) {
    damp::array<T, N - 2> between{};
    damp::array<T, N - 1> arrivals{};
    for (size_t i = 0; i + 1 < N; ++i) {
        arrivals[i] = times[i + 1];
        if (i + 2 < N) {
            between[i] = points[i + 1];
        }
    }
    return design::trajectory(start, end, design::Waypoints{between}, design::Times{arrivals});
}
template<size_t N, typename T>
[[nodiscard]] constexpr design::SplineResult<N, 3, T>
cubic_spline(const damp::array<T, N>& times, const damp::array<T, N>& points, const MoveEnd<T>& start = {}, const MoveEnd<T>& end = {}) {
    if constexpr (N > 2) {
        if (times[0] == T{0}) {
            return through(times, points, design::StartBoundary{points[0], start.velocity}, design::EndBoundary{points[N - 1], end.velocity});
        }
    }
    return test::spline<3>(times, points, start, end);
}
template<size_t N, typename T>
[[nodiscard]] constexpr design::SplineResult<N, 5, T>
quintic_spline(const damp::array<T, N>& times, const damp::array<T, N>& points, const MoveEnd<T>& start = {}, const MoveEnd<T>& end = {}) {
    if constexpr (N > 2) {
        if (times[0] == T{0}) {
            return through(times, points, design::StartBoundary{points[0], start.velocity, start.acceleration}, design::EndBoundary{points[N - 1], end.velocity, end.acceleration});
        }
    }
    return test::spline<5>(times, points, start, end);
}

} // namespace damp::test
