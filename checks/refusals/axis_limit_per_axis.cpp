// expect-error: JerkLimitedAxis is one axis
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A velocity limit for two axes on one (trajectory/jerk_limited_axis.hpp, limits_from).
#include "damp/control.hpp"
#include "damp/motion_pack.hpp"

using namespace damp;
using namespace damp::design;

#ifdef FIXED
constexpr trajectory::JerkLimitedAxis kAxis{1e-3, {.bandwidth = 5.0}, VelocityLimit{1.0}, AccelerationLimit{2.0}, JerkLimit{20.0}};
#else
constexpr trajectory::JerkLimitedAxis kAxis{1e-3, {.bandwidth = 5.0}, VelocityLimit{ColVec{1.0, 2.0}}, AccelerationLimit{2.0}, JerkLimit{20.0}};
#endif
