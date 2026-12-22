// expect-error: inverts what its options describe
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// An actuator's map without the actuator's curve or its dead zone (design::detail::actuator_mapped).
#include "plants.hpp"

constexpr auto kPid = design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs);
constexpr auto kCoil = design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}};
#ifdef FIXED
constexpr auto kLoop = design::actuator_map(kPid, design::DeadZone{.lower = -0.2, .upper = 0.2}, kCoil);
#else
constexpr auto kLoop = design::actuator_map(kPid, kCoil);
#endif
