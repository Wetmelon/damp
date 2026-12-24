// expect-error: What follows a filter's model and noise are options
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// An EKF's start given as a bare ColVec, by position (estimation/kalman_filter.hpp, filter_options_named).
#include "plants.hpp"

constexpr auto   kModel = [](const ColVec<2>& x, const ColVec<1>& u) { return ColVec{x(1), u(0)}; };
constexpr ColVec kX0{0.1, 0.0};
#ifdef FIXED
static constinit ExtendedKalmanFilter ekf{kModel, kTs, {.Q = diag(1e-4, 1e-2)}, design::InitialEstimate{kX0}};
#else
static constinit ExtendedKalmanFilter ekf{kModel, kTs, {.Q = diag(1e-4, 1e-2)}, kX0};
#endif
