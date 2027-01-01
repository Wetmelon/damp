// expect-error: one time for each waypoint
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A time short of the points (trajectory/detail/move_design.hpp, refuse_move).
#include "damp/motion_pack.hpp"

using namespace damp;
using namespace damp::design;

#ifdef FIXED
constexpr auto kMove = design::trajectory(StartBoundary{0.0, kZero}, EndBoundary{0.2, kZero}, Waypoints{0.1}, Times{0.4, 0.8});
#else
constexpr auto kMove = design::trajectory(StartBoundary{0.0, kZero}, EndBoundary{0.2, kZero}, Waypoints{0.1}, Times{0.8});
#endif
