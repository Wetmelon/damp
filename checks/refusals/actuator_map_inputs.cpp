// expect-error: give a part for each, in the channels' order
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// One curve on a law with two commands (design::detail::check_actuators).
#include "plants.hpp"

constexpr StateSpace       kAxes{.A = Matrix{{-1.0, 0.0}, {0.0, -2.0}}, .B = Matrix{{1.0, 0.0}, {0.0, 1.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
constexpr auto             kLaw = design::state_feedback(kAxes, kTs, design::LQRCost{.Q = diag(1.0, 1.0), .R = diag(1.0, 1.0)}, design::TrackedOutputs{});
constexpr design::DeadZone kZone{.lower = -0.2, .upper = 0.2};
#ifdef FIXED
constexpr auto kLoop = design::actuator_map(kLaw, design::per_channel(kZone, kZone));
#else
constexpr auto kLoop = design::actuator_map(kLaw, kZone);
#endif
