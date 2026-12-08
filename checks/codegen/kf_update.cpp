// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// Reference tick (#307): the measurement update of the balancer's recursive Kalman filter, 9
// states on 4 readings (#302), as Law<kRes, float>::Recursive.

#include "balancer.hpp"
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/estimation/sqrt_covariance.hpp" // UpdateStatus

namespace {

constexpr auto kKalman = damp::design::kalman(codegen::kBalancer, codegen::kTs, codegen::kNoise, damp::design::CustomDisturbance{.Bd = codegen::kLoads, .walk = codegen::kLoadWalk}, damp::design::InputDelay<3>{codegen::kDelay});

} // namespace

extern "C" bool tick__kf_update(const float* y) {
    static constinit damp::Law<kKalman, float>::Recursive filter;
    filter.update(codegen::read4(y));
    return filter.last_status() == damp::UpdateStatus::ok;
}
