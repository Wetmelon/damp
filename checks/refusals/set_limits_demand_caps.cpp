// expect-error: A demand limit has as many caps as the design's.
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// set_limits of an LQ law whose design nested two caps, with a demand limit of one (#701).
#include "damp/control.hpp"

using namespace damp;

using Balance = LQR<LqShape{.nx = 3, .nu = 1, .nc = 2}, float>;

bool lean_less(Balance& law) {
    constexpr design::DemandLimit kLean{.state = 2, .outer = {0, 1}, .lower = -0.2f, .upper = 0.2f};
#ifdef FIXED
    return law.set_limits(design::DemandLimits{kLean, design::DemandLimit{.state = 2, .outer = {0}, .lower = -0.1f, .upper = 0.1f}});
#else
    return law.set_limits(kLean);
#endif
}
