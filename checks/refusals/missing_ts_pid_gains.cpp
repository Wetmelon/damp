// expect-error: The sample time is missing
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A PID's own gains without their Ts, an option after them (design/detail/pid_tuning.hpp, pid_needs_ts).
#include "plants.hpp"

constexpr design::ActuatorLimits kLimits{.lower = {-1.0}, .upper = {1.0}};
#ifdef FIXED
constexpr auto kPid = design::pid(design::Parallel{.Kp = 4.0, .Ki = 8.0}, kTs, kLimits);
#else
constexpr auto kPid = design::pid(design::Parallel{.Kp = 4.0, .Ki = 8.0}, kLimits);
#endif
