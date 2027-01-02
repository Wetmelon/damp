// expect-error: a move through Waypoints under limits goes in straight lines, from rest to rest
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Waypoints of one axis under limits, which have no corners (trajectory/detail/move_design.hpp, MoveFault::via_limits).
#include "damp/motion_pack.hpp"

using namespace damp;
using namespace damp::design;

#ifdef FIXED
constexpr auto kMove = design::trajectory(StartBoundary{ColVec{0.0, 0.0}}, EndBoundary{ColVec{0.2, 0.1}}, Waypoints{ColVec{0.2, 0.0}}, VelocityLimit{0.5}, AccelerationLimit{2.0});
#else
constexpr auto kMove = design::trajectory(StartBoundary{0.0}, EndBoundary{0.2}, Waypoints{0.1}, VelocityLimit{0.5}, AccelerationLimit{2.0});
#endif
