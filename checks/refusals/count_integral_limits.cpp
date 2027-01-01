// expect-error: This law has one input: IntegralLimits{.lower = lo, .upper = hi}
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// IntegralLimits on two inputs, on a PID, which has one (design/detail/siso_actuator_limits.hpp).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kSpeed = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, kTs, design::IntegralLimits{.lower = -1.0, .upper = 1.0});
#else
constexpr auto kSpeed = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, kTs, design::IntegralLimits{.lower = {-1.0, -1.0}, .upper = {1.0, 1.0}});
#endif
