// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// Reference tick (#506): lqi.cpp's design, its StateLimits with it, as Law<kRes, float>::Tunable,
// whose gains and limits are members, on its reference alone: no x_ref or u_ref.

#include "balancer.hpp"
#include "damp/controllers/lqi.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/toolbox/bounds.hpp"

namespace {

using namespace damp::design;

constexpr auto kLqi = state_feedback(
    codegen::kBalancerPosition, codegen::kTs, codegen::kCost, InputDelay<3>{codegen::kDelay}, IntegralAction{.Q = 20.0},
    StateLimits{.states = {2}, .outer = {0, 1, 4}, .lower = -0.26, .upper = 0.26}, codegen::kTorque
);

} // namespace

extern "C" float tick__lqi_tunable(const float* y_ref, const float* x) {
    static constinit damp::Law<kLqi, float>::Tunable law;
    return law.step(*y_ref, codegen::read4(x));
}
