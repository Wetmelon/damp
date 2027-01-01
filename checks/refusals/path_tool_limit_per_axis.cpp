// expect-error: the tool's limits are along its path, so each is a number
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A velocity limit per axis on a tool's path, where the joints' go in JointLimits (trajectory/cartesian_move.hpp).
#include "damp/control.hpp"
#include "damp/motion_pack.hpp"

using namespace damp;
using namespace damp::design;

constexpr trajectory::LinearPath<double> kPath{{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}};
constexpr JointLimits                    kJoints{.velocity = 1.0, .acceleration = 4.0};

constexpr auto kIk = [](const Vec3<double>& p) { return kinematics::JointSolution<1, double>{.values = {p[0]}, .status = kinematics::SolutionStatus::ok}; };

#ifdef FIXED
constexpr auto kMove = cartesian_move<8>(kPath, kIk, kPath.length(), VelocityLimit{0.5}, AccelerationLimit{2.0}, JerkLimit{40.0}, kJoints);
#else
constexpr auto kMove = cartesian_move<8>(kPath, kIk, kPath.length(), VelocityLimit{ColVec{0.5, 0.5}}, AccelerationLimit{2.0}, JerkLimit{40.0}, kJoints);
#endif
