// expect-error: design::mpc's cost, after the plant (and Ts), names its type
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Bare braces in design::mpc's cost slot (design/options.hpp, spec_set).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, design::MPCCost{.Qy = 1.0, .Rdu = 0.1});
#else
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, {.Qy = 1.0, .Rdu = 0.1});
#endif
