// expect-error: SnapLimit is an option of design::scurve
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// An S-curve's option on another design (design/options.hpp, refuse_known_option).
#include "damp/control.hpp"
#include "damp/motion_pack.hpp"

using namespace damp;

constexpr StateSpace          kCart{.A = Matrix{{0.0, 1.0}, {0.0, -0.5}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
constexpr design::KalmanNoise kNoise{.Q = diag(0.1, 0.1), .R = 1e-4};

#ifdef FIXED
constexpr auto kObs = design::kalman(kCart, 0.01, kNoise);
#else
constexpr auto kObs = design::kalman(kCart, 0.01, kNoise, design::SnapLimit{.max_snap = 1.0});
#endif
