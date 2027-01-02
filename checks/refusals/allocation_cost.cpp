// expect-error: AllocationCost's .Qy weighs each axis
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// An AllocationCost with a weight for each actuator where one for each axis goes
// (controllers/control_allocation.hpp, allocation_cost_fits).
#include "damp/control.hpp"

using namespace damp;

constexpr Matrix                 kStage{{1.0, 1.0, 0.0, 0.0}, {0.0, 0.0, 1.0, 1.0}, {-0.2, 0.2, -0.2, 0.2}};
constexpr design::ActuatorLimits kMotors{.lower = {-20.0, -20.0, -20.0, -20.0}, .upper = {20.0, 20.0, 20.0, 20.0}};

#ifdef FIXED
constexpr auto kShare = design::control_allocation(kStage, kMotors, design::AllocationCost{.Qy = diag(1.0, 1.0, 20.0)});
#else
constexpr auto kShare = design::control_allocation(kStage, kMotors, design::AllocationCost{.Qy = diag(1.0, 1.0, 1.0, 20.0)});
#endif
