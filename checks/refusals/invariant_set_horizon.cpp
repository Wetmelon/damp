// expect-error: An InvariantSet needs a free move at every step
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// An InvariantSet with NC < NP (controllers/detail/mpc_design.hpp, check_mpc_options).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kMpc = design::mpc<8, 8>(kCart, kTs, design::MPCCost{}, design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}}, design::InvariantSet<128>{});
#else
constexpr auto kMpc = design::mpc<8, 3>(kCart, kTs, design::MPCCost{}, design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}}, design::InvariantSet<128>{});
#endif
