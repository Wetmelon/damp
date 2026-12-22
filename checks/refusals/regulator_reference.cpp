// expect-error: a regulator takes no y_ref
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A y_ref on a regulator, refused by the comment on the deleted tick's line, which the compiler
// quotes (controllers/detail/tick_forms.hpp).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kLqr = design::state_feedback(kCart, kTs, kCost, design::TrackedOutputs{});
#else
constexpr auto kLqr = design::state_feedback(kCart, kTs, kCost);
#endif
float tick(Law<kLqr, float>& law, float y_ref, const ColVec<2, float>& x) {
    return law.step(y_ref, x);
}
