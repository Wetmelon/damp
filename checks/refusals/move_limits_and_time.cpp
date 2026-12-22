// expect-error: limits, for the least time, or a Duration or Times, and not both
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A move with limits and a time (trajectory/trajectory_design.hpp, refuse_move).
#include "damp/motion_pack.hpp"

using namespace damp;
using namespace damp::design;

#ifdef FIXED
constexpr auto kMove = design::trajectory(StartBoundary{0.0}, EndBoundary{0.2}, VelocityLimit{0.5}, AccelerationLimit{2.0});
#else
constexpr auto kMove = design::trajectory(StartBoundary{0.0}, EndBoundary{0.2}, VelocityLimit{0.5}, AccelerationLimit{2.0}, Duration{0.8});
#endif
