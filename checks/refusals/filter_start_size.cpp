// expect-error: A filter's start has the size of its model
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A UKF's InitialCovariance of another size than its model (estimation/kalman_filter.hpp, filter_start_fits).
#include "plants.hpp"

constexpr auto   kModel = [](const ColVec<2>& x, const ColVec<1>& u) { return ColVec{x(1), u(0)}; };
constexpr ColVec kX0{0.1, 0.0};
#ifdef FIXED
static constinit UnscentedKalmanFilter ukf{kModel, kTs, {.Q = diag(1e-4, 1e-2)}, design::InitialEstimate{kX0}, design::InitialCovariance{.P0 = diag(1.0, 1.0)}};
#else
static constinit UnscentedKalmanFilter ukf{kModel, kTs, {.Q = diag(1e-4, 1e-2)}, design::InitialEstimate{kX0}, design::InitialCovariance{.P0 = 1.0}};
#endif
