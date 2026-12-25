// expect-error: bound each input of the plant
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A clamp for one command on a series with two (design::detail::command_limits_of).
#include "plants.hpp"

constexpr StateSpace kAxes{.A = Matrix{{-1.0, 0.0}, {0.0, -2.0}}, .B = Matrix{{1.0, 0.0}, {0.0, 1.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
constexpr auto       kLaw = design::state_feedback(kAxes, kTs, design::LQRCost{.Q = diag(1.0, 1.0), .R = diag(1.0, 1.0)}, design::TrackedOutputs{});
constexpr auto       kSmooth = design::lowpass_1st({.cutoff = 2.0}, kTs);
#ifdef FIXED
constexpr auto kLoop = design::series(kLaw, design::per_channel(kSmooth, kSmooth), design::ActuatorLimits{.lower = {-1.0, -2.0}, .upper = {1.0, 2.0}});
#else
constexpr auto kLoop = design::series(kLaw, design::per_channel(kSmooth, kSmooth), design::ActuatorLimits{.lower = -1.0, .upper = 1.0});
#endif
