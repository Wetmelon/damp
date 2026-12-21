// expect-error: An InvariantSet's rows do not cover a StateLimits
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// An InvariantSet beside a StateLimits (controllers/detail/mpc_design.hpp, check_mpc_options).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kMpc = design::mpc<8, 8>(kCart, kTs, design::MPCCost{}, design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}}, design::InvariantSet<128>{});
#else
constexpr auto kMpc = design::mpc<8, 8>(kCart, kTs, design::MPCCost{}, design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}}, design::InvariantSet<128>{},
                                        design::StateLimits{.states = {1}, .lower = {-2.0}, .upper = {2.0}});
#endif
