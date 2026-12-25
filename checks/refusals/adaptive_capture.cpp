// expect-error: takes a design function that holds nothing, a lambda without a capture
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A design function with a capture, whose value the law's type would not hold (controllers/adaptive.hpp, adaptive).
#include "plants.hpp"

constexpr double kGain = 2.0;
#ifdef FIXED
constexpr auto kLoop = design::adaptive(kCart, [](const auto& plant) { return design::state_feedback(plant, kTs, design::LQRCost{.Q = diag(kGain, 1.0), .R = 0.1}); });
#else
constexpr auto kLoop = design::adaptive(kCart, [q = kGain](const auto& plant) { return design::state_feedback(plant, kTs, design::LQRCost{.Q = diag(q, 1.0), .R = 0.1}); });
#endif
