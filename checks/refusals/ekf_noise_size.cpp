// expect-error: The filter's process noise .Q is NX x NX
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// An EKF whose .Q is not sized to its model (estimation/kalman_filter.hpp, process_noise_fits).
#include "plants.hpp"

constexpr auto kModel = [](const ColVec<2>& x, const ColVec<1>& u) { return ColVec{x(1), u(0)}; };
#ifdef FIXED
static constinit ExtendedKalmanFilter ekf{kModel, kTs, {.Q = diag(1e-4, 1e-2)}};
#else
static constinit ExtendedKalmanFilter ekf{kModel, kTs, {.Q = diag(1e-4, 1e-2, 1e-2)}};
#endif
