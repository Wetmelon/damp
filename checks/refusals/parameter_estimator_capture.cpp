// expect-error: takes a model function that holds nothing, a lambda without a capture
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A model function with a capture, whose value the estimator's type would not hold (identification/parameter_estimator.hpp, parameter_estimator).
#include "plants.hpp"

constexpr double              kArea = 2.0;
constexpr design::KalmanNoise kNoise{.Q = 1e-3, .R = 1e-4};
#ifdef FIXED
constexpr auto kFit = design::parameter_estimator([](const auto& p) { return StateSpace{.A = {{-kArea * p[0]}}, .B = {{1.0}}, .C = {{1.0}}}; }, ColVec{1.0}, kTs, kNoise);
#else
constexpr auto kFit = design::parameter_estimator([a = kArea](const auto& p) { return StateSpace{.A = {{-a * p[0]}}, .B = {{1.0}}, .C = {{1.0}}}; }, ColVec{1.0}, kTs, kNoise);
#endif
