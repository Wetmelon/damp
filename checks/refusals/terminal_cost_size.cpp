// expect-error: TerminalCost::Qy weighs every output of the plant
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A TerminalCost not sized to the plant's outputs (controllers/detail/mpc_design.hpp).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, design::MPCCost{}, design::TerminalCost{.Qy = 2.0});
#else
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, design::MPCCost{}, design::TerminalCost{.Qy = diag(2.0, 2.0)});
#endif
