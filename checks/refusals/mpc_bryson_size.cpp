// expect-error: MPCBrysonWeights::y_max lists one tolerance per output of the plant
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// An MPCBrysonWeights not sized to the plant (controllers/detail/mpc_design.hpp, mpc_bryson_size).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, design::MPCBrysonWeights{.y_max = {0.1}, .du_max = {5.0}});
#else
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, design::MPCBrysonWeights{.y_max = {0.1, 0.5}, .du_max = {5.0}});
#endif
