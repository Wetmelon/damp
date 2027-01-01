// expect-error: Gain::K is the law's gain on its model
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A Gain not sized to the law (controllers/detail/placed_design.hpp, controller_gain_size).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kLaw = design::state_feedback(kCart, kTs, design::Gain{.K = Matrix{{1.0, 2.0}}});
#else
constexpr auto kLaw = design::state_feedback(kCart, kTs, design::Gain{.K = Matrix{{1.0, 2.0, 3.0}}});
#endif
