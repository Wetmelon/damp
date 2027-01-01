// expect-error: A limit given to set_limits has one entry for each that the law bounds
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// set_limits of an estimator of two parameters with a limit on one (#701).
#include "damp/control.hpp"

using namespace damp;

bool narrow(RLS<2, float>& rls) {
#ifdef FIXED
    return rls.set_limits(design::ParameterLimits{.lower = {0.0f, 0.0f}});
#else
    return rls.set_limits(design::ParameterLimits{.lower = 0.0f});
#endif
}
