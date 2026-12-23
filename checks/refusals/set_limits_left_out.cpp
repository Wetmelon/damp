// expect-error: This law has no place for a limit of this kind: its design left the option out
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A limit set at run time on a ::Tunable whose design left it out, so it has no RAM for one (#701).
#include "damp/control.hpp"

using namespace damp;

constexpr double kTs = 0.01;
constexpr auto   kSpeed = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, kTs, design::ActuatorLimits{.lower = -1.0, .upper = 1.0});

bool slow_down(Law<kSpeed, float>::Tunable& law) {
#ifdef FIXED
    return law.set_limits(design::ActuatorLimits{.lower = -0.5f, .upper = 0.5f});
#else
    return law.set_limits(design::ActuatorRateLimits{.lower = -20.0f, .upper = 20.0f});
#endif
}
