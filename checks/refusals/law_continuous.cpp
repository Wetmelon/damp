// expect-error: kRes is a continuous design, with no sample time to run at
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// The Law of a continuous design (detail/law.hpp, constant_design_checked).
#include "plants.hpp"

#ifdef FIXED
static constexpr auto kLqr = design::state_feedback(kCart, kTs, kCost);
#else
static constexpr auto kLqr = design::state_feedback(kCart, kCost);
#endif
static constinit Law<kLqr, float> lqr;
