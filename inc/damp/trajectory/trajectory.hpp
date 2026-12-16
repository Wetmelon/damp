// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file trajectory.hpp
 * @brief Every trajectory generator in one include: opt-in, outside control.hpp.
 *
 * The runtimes and the shared types are in damp::trajectory, the designs and their results in
 * damp::design; TrajectoryState, which the drives of toolbox/actuator.hpp take too, is in damp::.
 *
 * Each header also stands alone, for a build that needs one family:
 * - trajectory_types.hpp: the shared types, TrajectoryLimits, TrajectoryState, TrajectoryBoundary and Jet
 * - profile_trajectory.hpp: Trajectory, the runtime clock over any planned profile, and TrajectoryBank, several axes in together
 * - trapezoidal.hpp, scurve.hpp: minimum-time moves under velocity and acceleration limits, or jerk too
 * - polynomial.hpp: fixed-time polynomials (min_jerk, min_accel, min_snap)
 * - spline.hpp: cubic and quintic splines through waypoints, clamped or periodic
 * - cam.hpp: cam tables, gearing and the standard rise laws, in a leader's position
 * - joint_path.hpp: a straight tool path, and the joints along a path as both path planners store them
 * - cartesian_move.hpp, topp.hpp: a task-space path under joint limits, slowed as a whole or timed at every point
 * - online_otg.hpp: a moving target followed tick by tick under velocity, acceleration and jerk limits
 * - input_shaper.hpp: a command shaped to leave a flexible mode at rest
 *
 * A planned profile is a design:: value with a `success` flag, made at compile time or at run
 * time; Trajectory plays it with `step(dt)`.
 */

#include "damp/trajectory/cam.hpp"                // IWYU pragma: export
#include "damp/trajectory/cartesian_move.hpp"     // IWYU pragma: export
#include "damp/trajectory/input_shaper.hpp"       // IWYU pragma: export
#include "damp/trajectory/joint_path.hpp"         // IWYU pragma: export
#include "damp/trajectory/online_otg.hpp"         // IWYU pragma: export
#include "damp/trajectory/polynomial.hpp"         // IWYU pragma: export
#include "damp/trajectory/profile_trajectory.hpp" // IWYU pragma: export
#include "damp/trajectory/scurve.hpp"             // IWYU pragma: export
#include "damp/trajectory/spline.hpp"             // IWYU pragma: export
#include "damp/trajectory/topp.hpp"               // IWYU pragma: export
#include "damp/trajectory/trajectory_types.hpp"   // IWYU pragma: export
#include "damp/trajectory/trapezoidal.hpp"        // IWYU pragma: export
