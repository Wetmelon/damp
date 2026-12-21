// expect-error: design::state_feedback's spec, after the plant (and Ts), names its type
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Bare braces in a spec slot (design/options.hpp, spec_set).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kLqr = design::state_feedback(kCart, kTs, design::LQRCost{.Q = diag(10.0, 1.0), .R = 0.1});
#else
constexpr auto kLqr = design::state_feedback(kCart, kTs, {.Q = diag(10.0, 1.0), .R = 0.1});
#endif
