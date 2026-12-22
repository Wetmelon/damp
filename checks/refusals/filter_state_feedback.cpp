// expect-error: MeasurementFilter puts the filter on the reading in the loop a law is tuned on
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A MeasurementFilter on a design that does not take one, which takes a continuous filter in its
// plant (design/options.hpp, refuse_known_option).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kKf = design::kalman(*series(kCart, *design::lowpass<1>({.cutoff = 5.0}).tf.to_state_space()), kTs, design::KalmanNoise{.Q = diag(0.1, 0.1, 0.1), .R = 1e-4});
#else
constexpr auto kKf = design::kalman(kCart, kTs, design::KalmanNoise{.Q = diag(0.1, 0.1), .R = 1e-4}, design::MeasurementFilter{design::lowpass<1>({.cutoff = 5.0})});
#endif
