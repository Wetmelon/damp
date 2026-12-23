// expect-error: takes a law with one command and one reference first
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Terms beside an MPC, which plans its inputs without them (design::detail::sum_takes_law).
#include "plants.hpp"

constexpr auto kTerm = design::pr(design::PRSpec{.Kp = 0.0, .Ki = 2.0, .frequency = 5.0}, kTs);
#ifdef FIXED
constexpr auto kLaw = design::state_feedback(kCart, kTs, kCost, design::TrackedOutputs{});
#else
constexpr auto kLaw = design::mpc<10, 2>(kCart, kTs, design::MPCCost{.Qy = {}, .Rdu = 0.1}, design::TrackedOutputs{});
#endif
constexpr auto kLoop = design::augment(kLaw, kTerm);
