// expect-error: BrysonWeights weighs the states or the outputs: give .x_max or .y_max
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A BrysonWeights on the inputs alone, neither .x_max nor .y_max given (design/bryson_weights.hpp, bryson_spelled).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, design::BrysonWeights{.y_max = {0.1}, .u_max = {5.0}});
#else
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, design::BrysonWeights{.u_max = {5.0}});
#endif
