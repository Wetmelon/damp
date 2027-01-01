// expect-error: A single-loop law's point is the loop's input and output
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A single-loop law moved to a point with no y (systems/operating_point.hpp, loop_point_fits).
#include "plants.hpp"

static constexpr auto kRes = design::lead({.phase_boost = 45.0, .crossover = 20.0}, kTs, design::OperatingPoint{.x = {}, .u = {0.4}, .y = {48.0}});

bool moved(Law<kRes, float>::Tunable& law) {
#ifdef FIXED
    return law.set_operating_point(design::OperatingPoint{.x = {}, .u = {0.5}, .y = {60.0}});
#else
    return law.set_operating_point(design::OperatingPoint{.x = {}, .u = {0.5}});
#endif
}
