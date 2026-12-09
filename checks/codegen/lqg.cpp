// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// Reference tick (#307): the balancer's LQG with a disturbance model, its 9-state filter on 4
// readings (#301), with a DemandLimit on the lean (#300), as Law<kRes, float>, stepped about a
// reference point.

#include "balancer.hpp"
#include "damp/controllers/lqg.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/toolbox/bounds.hpp"

namespace {

using namespace damp::design;

constexpr auto kLqg = state_feedback(
    codegen::kBalancer, codegen::kTs, codegen::kCost, codegen::kNoise, CustomDisturbance{.Bd = codegen::kLoads, .outputs = {0}, .walk = codegen::kLoadWalk}, damp::InputDelay<3>{codegen::kDelay},
    damp::DemandLimit{.state = 2, .outer = {0, 1}, .lower = -0.26, .upper = 0.26}, codegen::kTorque
);

} // namespace

extern "C" float tick__lqg(const float* r, const float* x_ref, const float* u_ref, const float* y) {
    static constinit damp::Law<kLqg, float> law;
    return law.step(damp::ColVec{*r}, codegen::read4(x_ref), damp::ColVec{*u_ref}, codegen::read4(y))(0);
}
