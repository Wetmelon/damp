// expect-error: The point is the loop's input and output
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A spec-designed law about an operating point given its u alone (design/detail/siso_point.hpp,
// is_loop_point): with no model to give y there, the point needs its .y.
#include "plants.hpp"

#ifdef FIXED
constexpr design::OperatingPoint kPoint{.x = {}, .u = {0.4}, .y = {48.0}};
#else
constexpr design::OperatingPoint kPoint{.x = {}, .u = {0.4}};
#endif
constexpr auto kRes = design::lead({.phase_boost = 45.0, .crossover = 20.0}, kTs, kPoint);
static_assert(kRes.Ts >= 0.0);
