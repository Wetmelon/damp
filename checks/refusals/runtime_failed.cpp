// expect-error: refuse_failed_design
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A runtime constant-initialized from a design that failed (backend.hpp, refuse_failed_design).
#include "plants.hpp"

#ifdef FIXED
static constexpr auto kLqr = design::state_feedback(kCart, kTs, design::LQRCost{.Q = diag(10.0, 1.0), .R = 0.1});
#else
static constexpr auto kLqr = design::state_feedback(kCart, kTs, design::LQRCost{.Q = diag(10.0, 1.0), .R = -0.1});
#endif
static constinit LQR lqr{kLqr};
