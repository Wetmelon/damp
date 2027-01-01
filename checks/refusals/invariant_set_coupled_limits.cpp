// expect-error: An InvariantSet's rows do not cover a CoupledLimits
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// An InvariantSet beside a CoupledLimits (controllers/detail/mpc_design.hpp, check_mpc_options).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kMpc = design::mpc<8, 8>(kCart, kTs, design::MPCCost{}, design::CoupledLimits{.Eu = 1.0, .Ey = 0.5, .lower = {-1.0}, .upper = {1.0}});
#else
constexpr auto kMpc = design::mpc<8, 8>(kCart, kTs, design::MPCCost{}, design::CoupledLimits{.Eu = 1.0, .Ey = 0.5, .lower = {-1.0}, .upper = {1.0}}, design::InvariantSet<128>{});
#endif
