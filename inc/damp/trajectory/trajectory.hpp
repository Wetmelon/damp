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
 * | trapezoidal.hpp | `design::trapezoidal`: the least-time move under velocity and acceleration limits |
 * | scurve.hpp | `design::scurve`: the same, under a jerk limit too |
 * | polynomial.hpp | `design::min_jerk`, `min_accel`, `min_snap`, and `poly_trajectory`: moves of a given duration |
 * | spline.hpp | `design::cubic_spline`, `quintic_spline`, and the periodic ones: moves through waypoints |
 * | cartesian_move.hpp | `design::cartesian_move`: a tool's path under joint limits, slowed as a whole |
 * | topp.hpp | `design::topp`: a tool's path under joint limits, in the least time |
 * | move_group.hpp | `design::MoveGroupResult`: the moves of several axes that finish together, from `design::trapezoidal` or `design::scurve` |
 * | trajectory_player.hpp | `Trajectory` plays any of these on a clock, and `TrajectoryBank` plays one per axis |
 * | jerk_limited_axis.hpp | `JerkLimitedAxis`: an axis that follows a moving target, with nothing planned |
 * | cam.hpp | `design::cam_profile`, `CamFollower`, and `ElectronicGear`: an axis that follows another |
 * | input_shaper.hpp | `design::input_shaper`: a command filter that leaves a flexible mode at rest |
 * | trajectory_types.hpp | `TrajectoryLimits`, `TrajectoryState`, `TrajectoryBoundary`, and `Jet` |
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
#include "damp/trajectory/polynomial.hpp"        // IWYU pragma: export
#include "damp/trajectory/scurve.hpp"            // IWYU pragma: export
#include "damp/trajectory/spline.hpp"            // IWYU pragma: export
#include "damp/trajectory/topp.hpp"              // IWYU pragma: export
#include "damp/trajectory/trajectory_player.hpp" // IWYU pragma: export
#include "damp/trajectory/trajectory_types.hpp"  // IWYU pragma: export
#include "damp/trajectory/trapezoidal.hpp"       // IWYU pragma: export
