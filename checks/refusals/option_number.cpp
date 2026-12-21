// expect-error: A number is not an option
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A bool where a count goes, in the trailing pack: a number is not an option (design/options.hpp,
// option_set::check).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, design::MPCCost{}, design::QPIterations{20});
#else
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, design::MPCCost{}, true);
#endif
