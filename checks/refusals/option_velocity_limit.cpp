// expect-error: The joints of a path take JointLimits
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A tool's speed limit on design::topp, which limits the joints alone (design/options.hpp, refuse_known_option).
#include "damp/control.hpp"
#include "damp/motion_pack.hpp"

using namespace damp;
using namespace damp::design;

constexpr trajectory::LinearPath<double> kPath{{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}};
constexpr JointLimits                    kJoints{.velocity = 1.0, .acceleration = 4.0};

constexpr auto kIk = [](const Vec3<double>& p) { return kinematics::JointSolution<1, double>{.values = {p[0]}, .status = kinematics::SolutionStatus::ok}; };

#ifdef FIXED
constexpr auto kMove = topp<8>(kPath, kIk, kPath.length(), kJoints);
#else
constexpr auto kMove = topp<8>(kPath, kIk, kPath.length(), kJoints, VelocityLimit{0.5});
#endif
