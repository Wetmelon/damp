// expect-error: IntegralAction::outputs lists one output per integrator
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// An IntegralAction whose outputs and integrators differ in count (controllers/detail/state_feedback_design.hpp).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kLqi = design::state_feedback(kCartBoth, kTs, kCost, design::IntegralAction{.Q = 80.0, .outputs = {0}});
#else
constexpr auto kLqi = design::state_feedback(kCartBoth, kTs, kCost, design::IntegralAction{.Q = 80.0, .outputs = {0, 1}});
#endif
