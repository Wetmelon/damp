// expect-error: The filter's process noise .Q is NX x NX
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A UKF on a discrete model in float whose .Q is in double (estimation/kalman_filter.hpp,
// process_noise_fits).
#include "plants.hpp"

constexpr auto kModel = [](const ColVec<2, float>& x, const ColVec<1, float>& u) { return ColVec{x(1), u(0)}; };
constexpr auto kQ = diag(1e-4, 1e-2);
#ifdef FIXED
static constinit UnscentedKalmanFilter ukf{DiscreteModel{kModel, 0.01F}, {.Q = kQ.as<float>()}};
#else
static constinit UnscentedKalmanFilter ukf{DiscreteModel{kModel, 0.01F}, {.Q = kQ}};
#endif
