// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// Reference tick (#506): the balancer's LQI as most calls tick it, on its reference alone: no
// x_ref or u_ref, and no StateLimits. The tick builds no zero for what the call left out.

#include "balancer.hpp"
#include "damp/controllers/lqi.hpp"
#include "damp/controllers/state_feedback.hpp"

namespace {

using namespace damp::design;

constexpr auto kLqi = state_feedback(codegen::kBalancerPosition, codegen::kTs, codegen::kCost, InputDelay<3>{codegen::kDelay}, IntegralAction{.Q = 20.0}, codegen::kTorque);

} // namespace

extern "C" float tick__lqi_default(const float* y_ref, const float* x) {
    static constinit damp::Law<kLqi, float> law;
    return law.step(*y_ref, codegen::read4(x));
}
