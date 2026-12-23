// expect-error: the limits are all numbers
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A limit along the line beside one for each axis (trajectory/detail/move_design.hpp, refuse_move).
#include "damp/motion_pack.hpp"

using namespace damp;
using namespace damp::design;

#ifdef FIXED
constexpr auto kMove = design::trajectory(StartBoundary{ColVec{0.0, 0.0}}, EndBoundary{ColVec{0.2, 0.1}}, VelocityLimit{ColVec{0.5, 1.0}}, AccelerationLimit{ColVec{2.0, 2.0}});
#else
constexpr auto kMove = design::trajectory(StartBoundary{ColVec{0.0, 0.0}}, EndBoundary{ColVec{0.2, 0.1}}, VelocityLimit{0.5}, AccelerationLimit{ColVec{2.0, 2.0}});
#endif
