// expect-error: a bare number for one input alone
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A bare number as an ActuatorLimits' end on a plant of two inputs (design/actuator_limits.hpp).
#include "plants.hpp"

constexpr StateSpace      kTwoInputs{.A = {{0.0, 1.0}, {0.0, 0.0}}, .B = {{0.0, 1.0}, {1.0, 0.0}}, .C = {{1.0, 0.0}}};
constexpr design::LQRCost kTwoCost{.Q = diag(10.0, 1.0), .R = diag(0.1, 0.1)};

#ifdef FIXED
constexpr auto kLaw = design::state_feedback(kTwoInputs, kTs, kTwoCost, design::ActuatorLimits{.upper = {24.0, 12.0}});
#else
constexpr auto kLaw = design::state_feedback(kTwoInputs, kTs, kTwoCost, design::ActuatorLimits{.upper = 24.0});
#endif
