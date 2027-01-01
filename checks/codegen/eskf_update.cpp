// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// Reference tick (#307): the Joseph-form update of a 15-state INS error-state filter with a
// position reading and its lever arm (#302, #306), H's pattern known at compile time, as
// ins_update_position runs it.

#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/eskf.hpp"
#include "damp/estimation/ins_eskf.hpp"
#include "damp/estimation/update_status.hpp"

extern "C" bool tick__eskf_update(const float* innovation, const float* lever_block) {
    static constinit damp::ErrorStateKalmanFilter                 eskf{damp::design::KalmanNoise{.Q = damp::Matrix<damp::kInsErrorDim, damp::kInsErrorDim, float>::identity()}};
    const auto                                                    R = damp::Matrix<3, 3, float>::identity() * 0.25f;
    damp::PatternMatrix<damp::detail::kInsPositionPattern, float> H{};
    damp::mat::set_block<0, damp::ins_err::dtheta>(H, damp::Matrix<3, 3, float>{
                                                          {lever_block[0], lever_block[1], lever_block[2]},
                                                          {lever_block[3], lever_block[4], lever_block[5]},
                                                          {lever_block[6], lever_block[7], lever_block[8]},
                                                      });
    eskf.update_innovation(damp::ColVec{innovation[0], innovation[1], innovation[2]}, H, R);
    return eskf.last_status() == damp::UpdateStatus::ok;
}
