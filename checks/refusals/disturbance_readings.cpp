// expect-error: Estimating ND disturbances needs at least ND independent readings
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A load on each of two inputs from one reading, which cannot tell them apart (design/detail/disturbance_design.hpp, check_disturbance_count).
#include "plants.hpp"

#ifdef FIXED
constexpr StateSpace<2, 2, 2> kTwo{.A = {{-1.0, 0.0}, {0.0, -2.0}}, .B = {{1.0, 0.0}, {0.0, 1.0}}, .C = {{1.0, 0.0}, {0.0, 1.0}}};
constexpr auto                kRes = design::kalman(kTwo, kTs, design::KalmanNoise{.Q = diag(1e-3, 1e-3), .R = diag(1e-4, 1e-4)}, design::InputDisturbance{.walk = diag(1.0, 1.0)});
#else
constexpr StateSpace<2, 2, 1> kTwo{.A = {{-1.0, 0.0}, {0.0, -2.0}}, .B = {{1.0, 0.0}, {0.0, 1.0}}, .C = {{1.0, 1.0}}};
constexpr auto                kRes = design::kalman(kTwo, kTs, design::KalmanNoise{.Q = diag(1e-3, 1e-3), .R = 1e-4}, design::InputDisturbance{.walk = diag(1.0, 1.0)});
#endif
