// expect-error: InnovationGate compares a reading's innovation with the covariance that the noise gives it
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// An InnovationGate on an LQG whose filter's gain is given: no noise, so no covariance of the innovation
// (design/options.hpp, needs<kind::InnovationGate, kind::KalmanNoise>).
#include "plants.hpp"

constexpr StateSpace kMotor{.A = Matrix{{-2.0}}, .B = Matrix{{2.0}}, .C = Matrix{{1.0}}};
constexpr auto       kLaw = design::state_feedback(
    kMotor, kTs, design::LQRCost{.Q = 1.0, .R = 1.0},
#ifdef FIXED
    design::KalmanNoise{.Q = 1.0, .R = 0.01},
#else
    design::ObserverGain{Matrix{{0.5}}},
#endif
    design::InnovationGate{.max_nis = 6.63}
);
