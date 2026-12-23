// expect-error: BrysonWeights::x_max weighs the states
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A tolerance on the states on an MPC, whose cost is on the outputs (controllers/detail/mpc_design.hpp, mpc_bryson_size) (#702).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, design::BrysonWeights{.y_max = {0.1}, .u_max = {5.0}});
#else
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, design::BrysonWeights{.x_max = {0.1, 0.5}, .u_max = {5.0}});
#endif
