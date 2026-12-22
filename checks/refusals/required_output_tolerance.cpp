// expect-error: MPCBrysonWeights' .y_max is required
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A required field left out: MPCBrysonWeights' y_max (controllers/mpc_types.hpp, required_output_tolerance).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, design::MPCBrysonWeights{.y_max = {0.1}, .u_max = {5.0}});
#else
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, design::MPCBrysonWeights{.u_max = {5.0}});
#endif
