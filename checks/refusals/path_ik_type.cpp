// expect-error: the inverse kinematics of a path planner returns a kinematics::JointSolution
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// An inverse kinematics that returns bare joint values, with no status (trajectory/joint_path.hpp).
#include "damp/control.hpp"
#include "damp/motion_pack.hpp"

using namespace damp;

constexpr trajectory::LinearPath<double> kPath{{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}};
constexpr damp::array<trajectory::TrajectoryLimits<double>, 1> kLimits{{{.max_velocity = 1.0, .max_acceleration = 4.0, .max_deceleration = 4.0}}};

#ifdef FIXED
constexpr auto kIk = [](const Vec3<double>& p) { return kinematics::JointSolution<1, double>{.values = {p[0]}, .status = kinematics::SolutionStatus::ok}; };
#else
constexpr auto kIk = [](const Vec3<double>& p) { return damp::array<double, 1>{p[0]}; };
#endif
constexpr auto kMove = design::topp<8>(kPath, kIk, kPath.length(), kLimits);
