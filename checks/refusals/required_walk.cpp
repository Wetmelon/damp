// expect-error: A Kalman filter on [x; d] reads d's random walk from the disturbance model
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A disturbance model without the walk its Kalman filter reads (design/detail/disturbance_design.hpp).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kLqg = design::state_feedback(kCart, kTs, kCost, design::KalmanNoise{.Q = diag(0.1, 0.1), .R = 1e-4}, design::InputDisturbance{.walk = 1e-2});
#else
constexpr auto kLqg = design::state_feedback(kCart, kTs, kCost, design::KalmanNoise{.Q = diag(0.1, 0.1), .R = 1e-4}, design::InputDisturbance{});
#endif
