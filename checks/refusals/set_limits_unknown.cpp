// expect-error: DisturbanceLimits bounds a disturbance estimate
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// set_limits of a law with an option of a kind the law has not: the message a design call gives (#701).
#include "damp/control.hpp"

using namespace damp;

bool derate(PIDController<float>& law) {
#ifdef FIXED
    return law.set_limits(design::IntegralLimits{.lower = -0.5f, .upper = 0.5f});
#else
    return law.set_limits(design::DisturbanceLimits{.lower = -0.5f, .upper = 0.5f});
#endif
}
