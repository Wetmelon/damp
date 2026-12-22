// expect-error: MPCBrysonWeights{.y_max = {...}, .du_max = {...}} with its weights from tolerances
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Tolerances in bare braces in design::mpc's cost slot (design/options.hpp, Unspelled).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, design::MPCBrysonWeights{.y_max = {0.1}, .du_max = {5.0}});
#else
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, {.y_max = {0.1}, .du_max = {5.0}});
#endif
