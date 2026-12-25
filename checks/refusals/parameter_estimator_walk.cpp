// expect-error: ParameterWalk gives each parameter its walk
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A walk for one of two parameters (identification/parameter_estimator.hpp, parameter_walk_of).
#include "plants.hpp"

constexpr auto                lag = [](const auto& p) { return StateSpace{.A = {{-p[0]}}, .B = {{p[1]}}, .C = {{1.0}}}; };
constexpr design::KalmanNoise kNoise{.Q = 1e-3, .R = 1e-4};
#ifdef FIXED
constexpr auto kFit = design::parameter_estimator(lag, ColVec{1.0, 1.0}, kTs, kNoise, design::ParameterWalk{.walk = {1e-3, 1e-3}});
#else
constexpr auto kFit = design::parameter_estimator(lag, ColVec{1.0, 1.0}, kTs, kNoise, design::ParameterWalk{.walk = 1e-3});
#endif
