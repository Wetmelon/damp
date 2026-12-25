// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file trajectory.hpp
 * @brief Includes every trajectory header, outside `control.hpp`: `damp/motion_pack.hpp` includes it with the robot kinematics.
 *
 * Each header stands alone, for a build that needs one:
 *
 * | Header | What it has |
 * | --- | --- |
 * | trajectory_design.hpp | `design::trajectory`: a move of one axis or several, in the least time under limits, or in a time given |
 * | trapezoidal.hpp, scurve.hpp | its least-time moves, and their results: a trapezoidal one, an S-curve, and a snap-limited one |
 * | polynomial.hpp | its polynomials, and `design::poly_rise` for a cam |
 * | spline.hpp | its splines, and `design::periodic_spline` for a cam |
 * | cartesian_move.hpp | `design::cartesian_move`: a tool's path under joint limits, slowed as a whole |
 * | topp.hpp | `design::topp`: a tool's path under joint limits, in the least time |
 * | move_group.hpp | `design::MoveGroupResult`: the moves of several axes that start and finish together |
 * | trajectory_player.hpp | `Trajectory` plays any of these on a clock |
 * | jerk_limited_axis.hpp | `JerkLimitedAxis`: an axis that follows a moving target, with nothing planned |
 * | cam.hpp | `design::cam_profile`, `CamFollower`, and `ElectronicGear`: an axis that follows another |
 * | input_shaper.hpp | `design::input_shaper`: a command filter that leaves a flexible mode at rest |
 * | move_limits.hpp | the limits these take: `VelocityLimit`, `AccelerationLimit`, `DecelerationLimit`, `JerkLimit`, `SnapLimit`, and `JointLimits` |
 * | trajectory_types.hpp | `TrajectoryState` and `Jet` |
 * | joint_path.hpp | `LinearPath`, and the joints along a path as the two path planners store them |
 *
 * The runtimes and the shared types are in `damp::trajectory`, and the design calls and their results in
 * `damp::design`. `TrajectoryState` is in `damp::`, since the drives of toolbox/actuator.hpp take it too.
 */

#include "damp/trajectory/cam.hpp"               // IWYU pragma: export
#include "damp/trajectory/cartesian_move.hpp"    // IWYU pragma: export
#include "damp/trajectory/input_shaper.hpp"      // IWYU pragma: export
#include "damp/trajectory/jerk_limited_axis.hpp" // IWYU pragma: export
#include "damp/trajectory/joint_path.hpp"        // IWYU pragma: export
#include "damp/trajectory/move_group.hpp"        // IWYU pragma: export
#include "damp/trajectory/move_limits.hpp"       // IWYU pragma: export
#include "damp/trajectory/polynomial.hpp"        // IWYU pragma: export
#include "damp/trajectory/scurve.hpp"            // IWYU pragma: export
#include "damp/trajectory/spline.hpp"            // IWYU pragma: export
#include "damp/trajectory/topp.hpp"              // IWYU pragma: export
#include "damp/trajectory/trajectory_design.hpp" // IWYU pragma: export
#include "damp/trajectory/trajectory_player.hpp" // IWYU pragma: export
#include "damp/trajectory/trajectory_types.hpp"  // IWYU pragma: export
#include "damp/trajectory/trapezoidal.hpp"       // IWYU pragma: export
