// expect-error: both ends give the same derivatives
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A velocity at one end of a curve alone (trajectory/trajectory_design.hpp, refuse_move).
#include "damp/motion_pack.hpp"

using namespace damp;
using namespace damp::design;

#ifdef FIXED
constexpr auto kMove = design::trajectory(StartBoundary{0.0, 0.1}, EndBoundary{0.2, kZero}, Duration{0.8});
#else
constexpr auto kMove = design::trajectory(StartBoundary{0.0, 0.1}, EndBoundary{0.2}, Duration{0.8});
#endif
