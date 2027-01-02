// expect-error: A control allocation needs the range of every actuator
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A control allocation without the actuators' limits
// (controllers/control_allocation.hpp, allocation_bounded).
#include "damp/control.hpp"

using namespace damp;

constexpr Matrix                 kStage{{1.0, 1.0, 0.0, 0.0}, {0.0, 0.0, 1.0, 1.0}, {-0.2, 0.2, -0.2, 0.2}};
constexpr design::ActuatorLimits kMotors{.lower = {-20.0, -20.0, -20.0, -20.0}, .upper = {20.0, 20.0, 20.0, 20.0}};

#ifdef FIXED
constexpr auto kShare = design::control_allocation(kStage, kMotors);
#else
constexpr auto kShare = design::control_allocation(kStage);
#endif
