// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// Reference tick (#307): the balancer's MPC with a disturbance model (#298, #299): 10 steps, 5
// moves and a slack, its speed and lean bounded over the horizon (51 rows), the 9-state filter on
// 4 readings, as Law<kRes, float>, stepped about a reference point with a held reference.

#include "balancer.hpp"
#include "damp/controllers/mpc.hpp"

namespace {

using namespace damp::design;

constexpr MPCCost kMpcCost{
    .Qy = damp::Matrix{{4.0, 0.0, 0.0, 0.0}, {0.0, 1.0, 0.0, 0.0}, {0.0, 0.0, 50.0, 0.0}, {0.0, 0.0, 0.0, 1.0}},
    .Rdu = damp::Matrix{{0.01}},
    .Ru = damp::Matrix{{1.0}},
};
constexpr auto kMpc = mpc<10, 5>(
    codegen::kBalancer, codegen::kTs, kMpcCost, codegen::kNoise, CustomDisturbance{.Bd = codegen::kLoads, .outputs = {0}, .walk = codegen::kLoadWalk}, damp::InputDelay<3>{codegen::kDelay}, codegen::kTorque,
    OutputLimits{.outputs = {1, 2}, .lower = {-1.5, -0.26}, .upper = {1.5, 0.26}}
);

} // namespace

extern "C" float tick__mpc(const float* r, const float* x_ref, const float* u_ref, const float* y) {
    static constinit damp::Law<kMpc, float> law;
    return law.step(damp::ColVec{*r}, codegen::read4(x_ref), damp::ColVec{*u_ref}, codegen::read4(y))(0);
}
