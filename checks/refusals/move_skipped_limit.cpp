// expect-error: takes a VelocityLimit and an AccelerationLimit together
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A jerk limit without a velocity limit, which would be no limit on the speed (design/options.hpp, refuse_unmet).
#include "damp/motion_pack.hpp"

using namespace damp;
using namespace damp::design;

#ifdef FIXED
constexpr auto kMove = design::trajectory(StartBoundary{0.0}, EndBoundary{0.2}, VelocityLimit{0.5}, AccelerationLimit{2.0}, JerkLimit{40.0});
#else
constexpr auto kMove = design::trajectory(StartBoundary{0.0}, EndBoundary{0.2}, AccelerationLimit{2.0}, JerkLimit{40.0});
#endif
