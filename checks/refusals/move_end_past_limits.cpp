// expect-error: an end gives more than the limits can hold
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// An acceleration at the start of a trapezoidal move (trajectory/detail/move_design.hpp, refuse_move).
#include "damp/motion_pack.hpp"

using namespace damp;
using namespace damp::design;

#ifdef FIXED
constexpr auto kMove = design::trajectory(StartBoundary{0.0, 0.1, 1.0}, EndBoundary{0.2}, VelocityLimit{0.5}, AccelerationLimit{2.0}, JerkLimit{40.0});
#else
constexpr auto kMove = design::trajectory(StartBoundary{0.0, 0.1, 1.0}, EndBoundary{0.2}, VelocityLimit{0.5}, AccelerationLimit{2.0});
#endif
