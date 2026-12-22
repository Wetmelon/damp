// expect-error: takes a law with one command first
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A series on a law with two inputs (design::detail::one_command).
#include "plants.hpp"

constexpr StateSpace kAxes{.A = Matrix{{-1.0, 0.0}, {0.0, -2.0}}, .B = Matrix{{1.0, 0.0}, {0.0, 1.0}}, .C = Matrix{{1.0, 0.0}}};
#ifdef FIXED
constexpr auto kLaw = design::state_feedback(kCart, kTs, kCost);
#else
constexpr auto kLaw = design::state_feedback(kAxes, kTs, design::LQRCost{.Q = diag(1.0, 1.0), .R = diag(1.0, 1.0)});
#endif
constexpr auto kLoop = design::series(kLaw, design::lowpass_1st({.cutoff = 2.0}, kTs));
