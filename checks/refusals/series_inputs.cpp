// expect-error: give a part for each, in the channels' order
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// One filter on a law with two commands (design::detail::check_channels).
#include "plants.hpp"

constexpr StateSpace kAxes{.A = Matrix{{-1.0, 0.0}, {0.0, -2.0}}, .B = Matrix{{1.0, 0.0}, {0.0, 1.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
constexpr auto       kLaw = design::state_feedback(kAxes, kTs, design::LQRCost{.Q = diag(1.0, 1.0), .R = diag(1.0, 1.0)}, design::TrackedOutputs{});
constexpr auto       kSmooth = design::lowpass_1st({.cutoff = 2.0}, kTs);
#ifdef FIXED
constexpr auto kLoop = design::series(kLaw, design::per_channel(kSmooth, design::Through{}));
#else
constexpr auto kLoop = design::series(kLaw, kSmooth);
#endif
