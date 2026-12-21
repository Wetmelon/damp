// expect-error: MPCCost weighs every output and input of the plant
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// An MPCCost not sized to the plant (controllers/detail/mpc_design.hpp).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, design::MPCCost{.Qy = 1.0});
#else
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, design::MPCCost{.Qy = diag(1.0, 1.0)});
#endif
