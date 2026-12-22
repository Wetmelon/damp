// expect-error: design::mpc takes its horizons as template arguments
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// An MPC without its horizons (controllers/mpc.hpp, mpc_horizons).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, design::MPCCost{});
#else
constexpr auto kMpc = design::mpc(kCart, kTs, design::MPCCost{});
#endif
