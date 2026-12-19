// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file trajectory_types.hpp
 * @brief Defines the value type a motion profile is written in: its position, velocity, acceleration, and jerk at one time.
 *
 * Damp has no profile generator yet (no trapezoid, S-curve, or polynomial planner): a
 * planner of your own fills a `TrajectoryState` per axis and sample, and the Actuators
 * blocks read it: `ServoAxis` and `ServoBank` turn it into drive setpoints.
 *
 * It is a `constexpr` aggregate in your own length unit (rad, m, or counts), with time
 * in seconds.
 *
 * @see ServoBank, ServoAxis
 */

namespace damp {

/**
 * @brief Holds the commanded position, velocity, acceleration, and jerk of a motion profile at one time.
 *
 * It is a time-domain servo command for the feedforward inputs, and it stops at jerk,
 * which is enough for a trapezoidal profile, an S-curve, and cascade feedforward.
 *
 * Units are the caller's length unit LU: position [LU], velocity [LU/s], acceleration
 * [LU/s²], and jerk [LU/s³].
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct TrajectoryState {

    T position{T{0}};     ///< Commanded position [LU]
    T velocity{T{0}};     ///< Commanded velocity [LU/s]
    T acceleration{T{0}}; ///< Commanded acceleration [LU/s²]
    T jerk{T{0}};         ///< Commanded jerk [LU/s³] (meaningful for poly / S-curve)
};

} // namespace damp
