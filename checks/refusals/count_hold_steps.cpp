// expect-error: HoldSteps gives the periods each planned move is held, one entry per move
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A HoldSteps with a hold for each of 3 moves on an MPC that plans 4 (controllers/detail/mpc_design.hpp, check_mpc_options).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kMpc = design::mpc<10, 4>(kCart, kTs, design::MPCCost{}, design::HoldSteps{1, 1, 2, 6});
#else
constexpr auto kMpc = design::mpc<10, 4>(kCart, kTs, design::MPCCost{}, design::HoldSteps{1, 2, 7});
#endif
