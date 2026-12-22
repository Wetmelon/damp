// expect-error: Waypoints go with Times
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Waypoints under limits, which have no design (trajectory/trajectory_design.hpp, refuse_move).
#include "damp/motion_pack.hpp"

using namespace damp;
using namespace damp::design;

#ifdef FIXED
constexpr auto kMove = design::trajectory(StartBoundary{0.0, kZero}, Waypoints{0.1}, EndBoundary{0.2, kZero}, Times{0.0, 0.4, 0.8});
#else
constexpr auto kMove = design::trajectory(StartBoundary{0.0}, Waypoints{0.1}, EndBoundary{0.2}, VelocityLimit{0.5}, AccelerationLimit{2.0});
#endif
