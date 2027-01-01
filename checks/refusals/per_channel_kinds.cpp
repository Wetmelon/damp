// expect-error: lists parts of one kind
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A curve and a dead zone in one list (design::detail::channel_parts_agree).
#include "plants.hpp"

constexpr StateSpace            kAxes{.A = Matrix{{-1.0, 0.0}, {0.0, -2.0}}, .B = Matrix{{1.0, 0.0}, {0.0, 1.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
constexpr auto                  kLaw = design::state_feedback(kAxes, kTs, design::LQRCost{.Q = diag(1.0, 1.0), .R = diag(1.0, 1.0)}, design::TrackedOutputs{});
constexpr design::ActuatorCurve kCurve{.command = {-1.0, 0.0, 1.0}, .output = {-3.0, 0.0, 3.0}};
constexpr design::DeadZone      kZone{.lower = -0.2, .upper = 0.2};
#ifdef FIXED
constexpr auto kLoop = design::actuator_map(kLaw, design::per_channel(kCurve, design::Through{}), design::per_channel(design::Through{}, kZone));
#else
constexpr auto kLoop = design::actuator_map(kLaw, design::per_channel(kCurve, kZone));
#endif
