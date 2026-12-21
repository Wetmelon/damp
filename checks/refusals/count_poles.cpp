// expect-error: Poles lists one pole per plant state and per integrator
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Poles that do not list one pole per state (controllers/detail/placed_design.hpp,
// controller_pole_count).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kLaw = design::state_feedback(kCart, kTs, design::Poles{-2.0, -3.0});
#else
constexpr auto kLaw = design::state_feedback(kCart, kTs, design::Poles{-2.0, -3.0, -4.0});
#endif
