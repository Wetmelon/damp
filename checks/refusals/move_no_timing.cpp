// expect-error: needs to know when
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A move with neither limits nor a time (trajectory/trajectory_design.hpp, refuse_move).
#include "damp/motion_pack.hpp"

using namespace damp;
using namespace damp::design;

#ifdef FIXED
constexpr auto kMove = design::trajectory(StartBoundary{0.0}, EndBoundary{0.2}, Duration{0.8});
#else
constexpr auto kMove = design::trajectory(StartBoundary{0.0}, EndBoundary{0.2});
#endif
