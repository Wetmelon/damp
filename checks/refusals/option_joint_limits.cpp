// expect-error: JointLimits is an option of design::cartesian_move and design::topp
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A path's joint limits on a move of the axes themselves (design/options.hpp, refuse_known_option).
#include "damp/control.hpp"
#include "damp/motion_pack.hpp"

using namespace damp;
using namespace damp::design;

#ifdef FIXED
constexpr auto kMove = design::trajectory(StartBoundary{0.0}, EndBoundary{0.2}, VelocityLimit{0.5}, AccelerationLimit{2.0});
#else
constexpr auto kMove = design::trajectory(StartBoundary{0.0}, EndBoundary{0.2}, JointLimits{.velocity = 0.5, .acceleration = 2.0});
#endif
