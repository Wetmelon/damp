// expect-error: An IntegralAction and a disturbance model each remove the offset
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// An IntegralAction and a disturbance model that both take every tracked output
// (design/detail/target_design.hpp, check_held_outputs).
#include "plants.hpp"

inline constexpr StateSpace kTwo{.A = {{-1.0, 0.0}, {0.0, -2.0}}, .B = {{1.0, 0.0}, {0.0, 1.0}}, .C = {{1.0, 0.0}, {0.0, 1.0}}};

#ifdef FIXED
constexpr auto kLaw = design::state_feedback(kTwo, kTs, design::LQRCost{.Q = diag(1.0, 1.0), .R = diag(0.1, 0.1)}, design::KalmanNoise{.Q = diag(0.1, 0.1), .R = diag(1e-4, 1e-4)},
                                             design::TrackedOutputs{}, design::IntegralAction{.Q = 1.0, .outputs = {0}}, design::InputDisturbance{.outputs = {1}, .walk = diag(1e-2, 1e-2)});
#else
constexpr auto kLaw = design::state_feedback(kTwo, kTs, design::LQRCost{.Q = diag(1.0, 1.0), .R = diag(0.1, 0.1)}, design::KalmanNoise{.Q = diag(0.1, 0.1), .R = diag(1e-4, 1e-4)},
                                             design::TrackedOutputs{}, design::IntegralAction{.Q = diag(1.0, 1.0)}, design::InputDisturbance{.walk = diag(1e-2, 1e-2)});
#endif
