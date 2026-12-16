// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// Reference tick (#402): mpc.cpp's law about an operating point, 2 m from the origin, its readings,
// references and command absolute. Its rows less mpc's are what a point costs.

#include "balancer.hpp"
#include "damp/controllers/mpc.hpp"

namespace {

using namespace damp::design;

constexpr MPCCost kMpcCost{
    .Qy = damp::Matrix{{4.0, 0.0, 0.0, 0.0}, {0.0, 0.11, 0.0, 0.0}, {0.0, 0.0, 185.0, 0.0}, {0.0, 0.0, 0.0, 1.0}},
    .Rdu = damp::Matrix{{7e-5}},
    .Ru = damp::Matrix{{0.007}},
};
constexpr auto kMpc = mpc<10, 5>(
    codegen::kBalancer, codegen::kTs, kMpcCost, codegen::kNoise, CustomDisturbance{.Bd = codegen::kLoads, .outputs = {0}, .walk = codegen::kLoadWalk}, InputDelay<3>{codegen::kDelay}, codegen::kTorque,
    OutputLimits{.outputs = {1, 2}, .lower = {-1.5, -0.26}, .upper = {1.5, 0.26}}, codegen::kPoint
);

} // namespace

extern "C" float tick__mpc_point(const float* y_ref, const float* x_ref, const float* u_ref, const float* y) {
    static constinit damp::Law<kMpc, float> law;
    return law.step(*y_ref, codegen::read4(x_ref), *u_ref, codegen::read4(y));
}
