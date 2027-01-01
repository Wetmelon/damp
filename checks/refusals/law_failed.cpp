// expect-error: Law<kRes, T>: kRes failed, DesignStatus::bad_weights
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// The Law of a constexpr design that failed, named by its status (detail/law.hpp,
// constant_design_runs).
#include "plants.hpp"

#ifdef FIXED
static constexpr auto kLqr = design::state_feedback(kCart, kTs, design::LQRCost{.Q = diag(10.0, 1.0), .R = 0.1});
#else
static constexpr auto kLqr = design::state_feedback(kCart, kTs, design::LQRCost{.Q = diag(10.0, 1.0), .R = -0.1});
#endif
static constinit Law<kLqr, float> lqr;
