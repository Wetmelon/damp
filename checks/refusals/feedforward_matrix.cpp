// expect-error: with a row for each command and a column for each reference
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A number as the feedforward of a law with two commands and two references (design::detail::feedforward_matrix).
#include "plants.hpp"

constexpr StateSpace kAxes{.A = Matrix{{-1.0, 0.0}, {0.0, -2.0}}, .B = Matrix{{1.0, 0.0}, {0.0, 1.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
constexpr auto       kLaw = design::state_feedback(kAxes, kTs, design::LQRCost{.Q = diag(1.0, 1.0), .R = diag(1.0, 1.0)}, design::TrackedOutputs{});
#ifdef FIXED
constexpr auto kLoop = design::feedforward(kLaw, Matrix{{2.0, 0.0}, {0.1, 1.5}});
#else
constexpr auto kLoop = design::feedforward(kLaw, 2.0);
#endif
