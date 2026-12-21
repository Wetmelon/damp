// expect-error: No steady state holds more outputs than the plant has inputs
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A target that holds more outputs than the plant has inputs (design/detail/target_design.hpp,
// check_held_outputs).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kMpc = design::mpc<10, 5>(kCartBoth, kTs, design::MPCCost{.Qy = diag(1.0, 1.0)}, design::TrackedOutputs{0});
#else
constexpr auto kMpc = design::mpc<10, 5>(kCartBoth, kTs, design::MPCCost{.Qy = diag(1.0, 1.0)}, design::TrackedOutputs{});
#endif
