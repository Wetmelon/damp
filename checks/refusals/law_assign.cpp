// expect-error: holds its gains and limits as constants of the type, so there is nothing to replace
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A redesign assigned to a Law of constants (detail/law.hpp, ConstantLaw).
#include "plants.hpp"

static constexpr auto kLqr = design::state_feedback(kCart, kTs, kCost);

void retune() {
    static constinit Law<kLqr, float> lqr;
#ifdef FIXED
    static constinit Law<kLqr, float>::Tunable tunable;
    tunable.set_gains(kLqr.as<float>());
#else
    lqr = kLqr.as<float>();
#endif
    static_cast<void>(lqr);
}
