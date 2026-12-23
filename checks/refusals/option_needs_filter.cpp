// expect-error: InitialEstimate starts the law's filter
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// An option that needs another: InitialEstimate on a law without a filter
// (controllers/detail/state_feedback_design.hpp).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kLqg = design::state_feedback(kCart, kTs, kCost, design::KalmanNoise{.Q = diag(0.1, 0.1), .R = 1e-4}, design::InitialEstimate{1.0, 0.0});
#else
constexpr auto kLqg = design::state_feedback(kCart, kTs, kCost, design::InitialEstimate{1.0, 0.0});
#endif
