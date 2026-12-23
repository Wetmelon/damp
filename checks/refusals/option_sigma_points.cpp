// expect-error: SigmaPoints is an option of an UnscentedKalmanFilter
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// The unscented filter's option on an EKF, which draws no sigma points (design/options.hpp, refuse_known_option).
#include "plants.hpp"

constexpr auto   kModel = [](const ColVec<2>& x, const ColVec<1>& u) { return ColVec{x(1), u(0)}; };
constexpr ColVec kX0{0.1, 0.0};
#ifdef FIXED
static constinit UnscentedKalmanFilter ukf{kModel, kTs, {.Q = diag(1e-4, 1e-2)}, design::InitialEstimate{kX0}, design::SigmaPoints{.alpha = 0.5}};
#else
static constinit ExtendedKalmanFilter ekf{kModel, kTs, {.Q = diag(1e-4, 1e-2)}, design::InitialEstimate{kX0}, design::SigmaPoints{.alpha = 0.5}};
#endif
