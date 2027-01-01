// expect-error: InitialEstimate is the plant's state, one entry per state
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A start that gives the parameters too, which start from the nominal ones (identification/parameter_estimator.hpp, parameter_start_fits).
#include "plants.hpp"

constexpr auto                lag = [](const auto& p) { return StateSpace{.A = {{-p[0]}}, .B = {{p[0]}}, .C = {{1.0}}}; };
constexpr design::KalmanNoise kNoise{.Q = 1e-3, .R = 1e-4};
#ifdef FIXED
constexpr auto kFit = design::parameter_estimator(lag, ColVec{1.0}, kTs, kNoise, design::InitialEstimate{0.5});
#else
constexpr auto kFit = design::parameter_estimator(lag, ColVec{1.0}, kTs, kNoise, design::InitialEstimate{0.5, 1.0});
#endif
