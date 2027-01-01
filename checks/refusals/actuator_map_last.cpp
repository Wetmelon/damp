// expect-error: Put design::actuator_map last
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0

// A filter after an actuator's map, where the command is in the actuator's unit (design::detail::has_actuator_map).
#include "plants.hpp"

constexpr auto kPid = design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs);
constexpr auto kSmooth = design::lowpass_1st({.cutoff = 2.0}, kTs);
constexpr auto kZone = design::DeadZone{.lower = -0.2, .upper = 0.2};
#ifdef FIXED
constexpr auto kLoop = design::actuator_map(design::series(kPid, kSmooth), kZone);
#else
constexpr auto kLoop = design::series(design::actuator_map(kPid, kZone), kSmooth);
#endif
