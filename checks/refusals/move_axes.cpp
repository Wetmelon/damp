// expect-error: a ColVec with an entry per axis
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A target of another number of axes than the start (trajectory/detail/move_design.hpp, refuse_move).
#include "damp/motion_pack.hpp"

using namespace damp;
using namespace damp::design;

#ifdef FIXED
constexpr auto kMove = design::trajectory(StartBoundary{ColVec{0.0, 0.0}}, EndBoundary{ColVec{0.2, 0.1}}, VelocityLimit{0.5}, AccelerationLimit{2.0});
#else
constexpr auto kMove = design::trajectory(StartBoundary{ColVec{0.0, 0.0}}, EndBoundary{0.2}, VelocityLimit{0.5}, AccelerationLimit{2.0});
#endif
