// expect-error: One filter: a KalmanNoise for the Kalman gain
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Two filter specs of one group (design/options.hpp, refuse_together).
#include "plants.hpp"

constexpr auto kLqg = design::state_feedback(kCart, kTs, kCost, design::KalmanNoise{.Q = diag(0.1, 0.1), .R = 1e-4}
#ifndef FIXED
                                             , design::ObserverPoles{-20.0, -25.0}
#endif
);
