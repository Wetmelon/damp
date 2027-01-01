// expect-error: The spec given twice
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A second gain spec among the options (controllers/detail/state_feedback_design.hpp).
#include "plants.hpp"

constexpr auto kLqr = design::state_feedback(kCart, kTs, kCost
#ifndef FIXED
                                             , design::Poles{-2.0, -3.0}
#endif
);
