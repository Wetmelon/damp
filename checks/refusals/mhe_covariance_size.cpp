// expect-error: An MHE's InitialCovariance has one row per state of its model
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// An MHE's InitialCovariance of another size than its model, whose delay state counts (estimation/detail/mhe_design.hpp, mhe_covariance_fits).
#include "plants.hpp"

constexpr design::KalmanNoise kNoise{.Q = diag(0.1, 0.1), .R = 1e-4};
#ifdef FIXED
constexpr design::InitialCovariance kStart{.P0 = diag(1.0, 1.0, 0.0)};
#else
constexpr design::InitialCovariance kStart{.P0 = diag(1.0, 1.0)};
#endif
constexpr auto kWindow = design::mhe<2>(kCart, kTs, kNoise, design::InputDelay{0.5 * kTs}, design::RecursiveArrival{}, kStart);
