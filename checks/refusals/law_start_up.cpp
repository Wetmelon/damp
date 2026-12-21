// expect-error: kRes is initialized at start-up, so it has no structure or constants
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// The Law of a design made at start-up (detail/law.hpp, StartUpLaw).
#include "plants.hpp"

static const auto kLqr = design::state_feedback(kCart, kTs, kCost);
#ifdef FIXED
Law<kLqr, float>::Dense lqr{kLqr.as<float>()};
#else
Law<kLqr, float> lqr;
#endif
