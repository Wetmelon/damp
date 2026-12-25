// expect-error: design::parameter_estimator reads where a disturbance enters from your model function
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A disturbance's channel as a value, which the parameters do not move (identification/parameter_estimator.hpp, channel_of_model).
#include "plants.hpp"

constexpr design::KalmanNoise kNoise{.Q = 1e-3, .R = 1e-4};
#ifdef FIXED
constexpr auto lag = [](const auto& p) { return StateSpace<1, 1, 1, double, 1, 1>{.A = {{-p[0]}}, .B = {{p[0]}}, .C = {{1.0}}, .G = {{0.5 * p[0]}}, .H = {{0.0}}}; };
constexpr auto kFit = design::parameter_estimator(lag, ColVec{1.0}, kTs, kNoise, design::PlantDisturbance{.walk = 1.0});
#else
constexpr auto lag = [](const auto& p) { return StateSpace{.A = {{-p[0]}}, .B = {{p[0]}}, .C = {{1.0}}}; };
constexpr auto kFit = design::parameter_estimator(lag, ColVec{1.0}, kTs, kNoise, design::CustomDisturbance{.Bd = Matrix{{0.5}}, .walk = 1.0});
#endif
