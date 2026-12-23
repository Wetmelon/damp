// expect-error: An LQ law's StateLimits lists one state.
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// set_limits of an LQ law with a StateLimits on two states (#701): it clamps the reference of one.
#include "damp/control.hpp"

using namespace damp;

using Balance = LQR<LqShape{.nx = 3, .nu = 1}, float>;

bool lean_less(Balance& law) {
#ifdef FIXED
    return law.set_limits(design::StateLimits{.states = {2}, .outer = {0, 1}, .lower = -0.2f, .upper = 0.2f});
#else
    return law.set_limits(design::StateLimits{.states = {2, 1}, .lower = {-0.2, -1.0}, .upper = {0.2, 1.0}});
#endif
}
