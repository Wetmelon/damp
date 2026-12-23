// expect-error: IntegralLimits, AntiWindup, and SetpointWeights act on a law's integrators
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// An option on an LQ law's integrators, on a law that has none (controllers/detail/state_feedback_design.hpp,
// integral_options_apply).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kLaw = design::state_feedback(kCart, kTs, kCost, design::IntegralAction{.Q = 80.0}, design::AntiWindup{.tracking_time = 0.05});
#else
constexpr auto kLaw = design::state_feedback(kCart, kTs, kCost, design::AntiWindup{.tracking_time = 0.05});
#endif
