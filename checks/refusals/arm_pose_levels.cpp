// expect-error: LinkLevels holds one position per DH frame
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A LinkLevels with another count of positions than the arm's frames (kinematics/serial_arm_pose.hpp, levels_fit).
#include "damp/control.hpp"
#include "damp/motion_pack.hpp"

using namespace damp;

constexpr auto                 kArm = design::scara_arm(kinematics::SCARAGeometry{.link1 = 0.4, .link2 = 0.3, .base_height = 0.2, .z_stroke = 0.15});
constexpr design::ArmPoseNoise kNoise{.angle_walk = 0.02, .length_walk = 0.05, .initial_length_std = 0.1};

#ifdef FIXED
constexpr auto kPose = design::serial_arm_pose(kArm.chain, kNoise, design::LinkLevels<5>{.angle_std = 0.1});
#else
constexpr auto kPose = design::serial_arm_pose(kArm.chain, kNoise, design::LinkLevels<4>{.angle_std = 0.1});
#endif
