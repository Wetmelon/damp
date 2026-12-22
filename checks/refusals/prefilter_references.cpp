// expect-error: design::prefilter filters one reference
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A prefilter on a law that takes no reference, or several (design::detail::prefilter_takes_law).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kLaw = design::state_feedback(kCart, kTs, kCost, design::IntegralAction{.Q = 10.0});
#else
constexpr auto kLaw = design::state_feedback(kCart, kTs, kCost);
#endif
constexpr auto kLoop = design::prefilter(design::lowpass_1st({.cutoff = 2.0}, kTs), kLaw);
