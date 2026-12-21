// expect-error: ActuatorLimits bounds a law's command: an option of design::state_feedback
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// An option of a library kind a design does not take, named with the designs that take it
// (design/options.hpp, refuse_known_option).
#include "plants.hpp"

constexpr auto kKalman = design::kalman(kCart, kTs, design::KalmanNoise{.Q = diag(0.1, 0.1), .R = 1e-4}
#ifndef FIXED
                                        , design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}}
#endif
);
