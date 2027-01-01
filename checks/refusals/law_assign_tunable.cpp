// expect-error: This is Law<kRes, T>::Tunable, on the design's structure
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A redesign assigned to a Law's ::Tunable, which retunes in place (detail/law.hpp, TunableLaw).
#include "plants.hpp"

static constexpr auto kLqr = design::state_feedback(kCart, kTs, kCost);

void retune() {
    static constinit Law<kLqr, float>::Tunable lqr;
#ifdef FIXED
    lqr.set_gains(kLqr.as<float>());
#else
    lqr = kLqr.as<float>();
#endif
}
