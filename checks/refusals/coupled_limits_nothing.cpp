// expect-error: CoupledLimits limits a combination of the inputs
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A CoupledLimits with ends and no matrix (controllers/detail/mpc_design.hpp, check_mpc_options).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kMpc = design::mpc<8, 3>(kCart, kTs, design::MPCCost{}, design::CoupledLimits{.Eu = 1.0, .Ey = 0.5, .upper = {5.0}});
#else
constexpr auto kMpc = design::mpc<8, 3>(kCart, kTs, design::MPCCost{}, design::CoupledLimits{.upper = {5.0}});
#endif
