// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include "damp/estimation/kalman.hpp"
#include "damp/estimation/sqrt_covariance.hpp" // UpdateStatus
#include "damp/matrix/colvec.hpp"

using KF = damp::KalmanFilter<damp::ObserverShape{.nx = 2, .nu = 1, .ny = 1}, float>;

bool kf_update(KF& kf, const damp::ColVec<1, float>& y) {
    kf.update(y);
    return kf.last_status() == damp::UpdateStatus::ok;
}
