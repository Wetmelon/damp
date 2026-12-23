// expect-error: write {} for a weight left out ahead of one given
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// An MPCCost's weight given after one left out: the fields' types are deduced in order (controllers/mpc_types.hpp).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, design::MPCCost{.Qy = {}, .Rdu = 0.1});
#else
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, design::MPCCost{.Rdu = 0.1});
#endif
