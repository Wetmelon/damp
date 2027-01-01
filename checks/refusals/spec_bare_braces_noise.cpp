// expect-error: The noise, after the plant (and Ts), names its type
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Bare braces in design::kalman's noise slot (design/options.hpp, spec_set).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kKalman = design::kalman(kCart, kTs, design::KalmanNoise{.Q = diag(0.1, 0.1), .R = 1e-4});
#else
constexpr auto kKalman = design::kalman(kCart, kTs, {.Q = diag(0.1, 0.1), .R = 1e-4});
#endif
