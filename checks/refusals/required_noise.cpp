// expect-error: KalmanNoise's .R is required
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A required field left out: KalmanNoise's R (estimation/kalman_filter.hpp, required_noise).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kKalman = design::kalman(kCart, kTs, design::KalmanNoise{.Q = diag(0.1, 0.1), .R = 1e-4});
#else
constexpr auto kKalman = design::kalman(kCart, kTs, design::KalmanNoise<2, 1>{.Q = diag(0.1, 0.1)});
#endif
