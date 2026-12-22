// expect-error: with Waypoints give Times
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Waypoints with a Duration alone, which does not say when each is passed (trajectory/trajectory_design.hpp, refuse_move).
#include "damp/motion_pack.hpp"

using namespace damp;
using namespace damp::design;

#ifdef FIXED
constexpr auto kMove = design::trajectory(StartBoundary{0.0, kZero}, Waypoints{0.1}, EndBoundary{0.2, kZero}, Times{0.0, 0.4, 0.8});
#else
constexpr auto kMove = design::trajectory(StartBoundary{0.0, kZero}, Waypoints{0.1}, EndBoundary{0.2, kZero}, Duration{0.8});
#endif
