// expect-error: InitialCovariance's .P0 is required
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A required field left out: InitialCovariance's P0 (estimation/kalman_filter.hpp,
// required_initial_covariance).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kKalman = design::kalman(kCart, kTs, design::KalmanNoise{.Q = diag(0.1, 0.1), .R = 1e-4}, design::InitialCovariance{.P0 = diag(1.0, 1.0)});
#else
constexpr auto kKalman = design::kalman(kCart, kTs, design::KalmanNoise{.Q = diag(0.1, 0.1), .R = 1e-4}, design::InitialCovariance<2>{});
#endif
