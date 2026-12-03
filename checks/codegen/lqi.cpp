// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// Reference tick (#307): the balancer's LQI on the measured state, with its three delay states and
// a DemandLimit on the lean that the position, its speed and the integrator ask for (#300), as
// Law<kRes, float>, stepped about a reference point.

#include "balancer.hpp"
#include "damp/controllers/lqi.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/toolbox/bounds.hpp"

namespace {

using namespace damp::design;

constexpr auto kLqi = state_feedback(
    codegen::kBalancerPosition, codegen::kTs, codegen::kWeights, damp::InputDelay<3>{codegen::kDelay}, IntegralAction{.Q = 20.0},
    damp::DemandLimit{.state = 2, .outer = {0, 1, 4}, .lower = -0.26, .upper = 0.26}, codegen::kTorque
);

} // namespace

extern "C" float tick__lqi(const float* r, const float* x_ref, const float* u_ref, const float* x) {
    static constinit damp::Law<kLqi, float> law;
    return law.step(damp::ColVec{*r}, codegen::read4(x_ref), damp::ColVec{*u_ref}, codegen::read4(x))(0);
}
