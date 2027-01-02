// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file motion_pack.hpp
 * @brief Includes the motion pack, the trajectories and the robot kinematics, outside `control.hpp`.
 *
 * It holds every header of `damp/trajectory/` (trajectory/trajectory.hpp lists them) and of `damp/kinematics/`:
 *
 * | Header | What it has |
 * | --- | --- |
 * | serial_arm.hpp | `design::serial_arm`, `design::arm_spherical_wrist`, and `SerialArm`: an arm of any number of joints |
 * | scara.hpp | `design::scara_arm`: a SCARA, as a SerialArm |
 * | five_bar.hpp | `design::five_bar` and `FiveBar`: a planar five-bar linkage |
 * | delta.hpp | `design::rotary_delta`, `design::linear_delta`, `RotaryDelta`, and `LinearDelta` |
 * | stewart.hpp | `design::stewart`, `design::stewart_symmetric`, and `StewartPlatform`: a hexapod |
 * | machine_maps.hpp | `CartesianMap`, `CoreXY`, and `PolarMap`: machines with one closed form |
 * | serial_arm_pose.hpp | `design::serial_arm_pose` and `SerialArmPoseFilter`: an arm's joints from an IMU on each link |
 * | pose.hpp, solution.hpp | `Pose`, and what every solve returns |
 * | posture.hpp | `Posture`: where an arm with spare joints, such as one on a rail, keeps them |
 *
 * Each header stands alone, for a build that needs one. The types are in `damp::trajectory` and
 * `damp::kinematics`, and the design calls in `damp::design`.
 *
 * @code
 * #include "damp/control.hpp"
 * #include "damp/motion_pack.hpp"
 * @endcode
 */

// Kinematics
#include "damp/kinematics/delta.hpp"           // IWYU pragma: export
#include "damp/kinematics/five_bar.hpp"        // IWYU pragma: export
#include "damp/kinematics/machine_maps.hpp"    // IWYU pragma: export
#include "damp/kinematics/pose.hpp"            // IWYU pragma: export
#include "damp/kinematics/posture.hpp"         // IWYU pragma: export
#include "damp/kinematics/scara.hpp"           // IWYU pragma: export
#include "damp/kinematics/serial_arm.hpp"      // IWYU pragma: export
#include "damp/kinematics/serial_arm_pose.hpp" // IWYU pragma: export
#include "damp/kinematics/solution.hpp"        // IWYU pragma: export
#include "damp/kinematics/stewart.hpp"         // IWYU pragma: export

// Trajectories
#include "damp/trajectory/trajectory.hpp" // IWYU pragma: export
