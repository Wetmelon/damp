// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file motion_pack.hpp
 * @brief Includes the motion pack, the trajectories and the robot kinematics: opt-in, outside `control.hpp`.
 *
 * Every header of damp/kinematics/ and damp/trajectory/. Embeddable, as control.hpp is; each header
 * also stands alone, for a build that needs one.
 *
 * A path planner (design::cartesian_move, design::topp) takes the inverse kinematics as a callable
 * from a tool position to a kinematics::JointSolution, what every inverse here returns. For a SerialArm
 * that is its numerical inverse, from a seed that fixes the branch and at an orientation of your
 * choice. It runs at design only: the move that Trajectory plays calls none.
 *
 * @code
 * #include "damp/control.hpp"
 * #include "damp/motion_pack.hpp"
 *
 * using namespace damp;
 * using namespace damp::trajectory;
 *
 * const auto ik = [arm, seed, orientation](const Vec3<double>& p) {
 *     return arm.inverse({.orientation = orientation, .translation = Translation3<double>(p)}, seed, kinematics::TaskAxes::position_yaw());
 * };
 * Trajectory move{design::topp<64>(path, ik, path.length(), joint_limits)};
 * @endcode
 */

// Kinematics
#include "damp/kinematics/motion_maps.hpp"     // IWYU pragma: export
#include "damp/kinematics/pose.hpp"            // IWYU pragma: export
#include "damp/kinematics/scara.hpp"           // IWYU pragma: export
#include "damp/kinematics/serial_arm.hpp"      // IWYU pragma: export
#include "damp/kinematics/serial_arm_pose.hpp" // IWYU pragma: export
#include "damp/kinematics/solution.hpp"        // IWYU pragma: export
#include "damp/kinematics/stewart.hpp"         // IWYU pragma: export

// Trajectories
#include "damp/trajectory/trajectory.hpp" // IWYU pragma: export
