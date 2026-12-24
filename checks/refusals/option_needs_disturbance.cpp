// expect-error: DisturbanceLimits bounds a disturbance model's estimate
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// An option without the one that it needs, on a filter: DisturbanceLimits without a disturbance model
// (design/options.hpp, refuse_unmet).
#include "plants.hpp"

constexpr auto kFilter = design::kalman(kCart, kTs, design::KalmanNoise{.Q = diag(0.1, 0.1), .R = 1e-4}, design::DisturbanceLimits{.lower = -1.0, .upper = 1.0}
#ifdef FIXED
                                        ,
                                        design::InputDisturbance{.walk = 0.1}
#endif
);
