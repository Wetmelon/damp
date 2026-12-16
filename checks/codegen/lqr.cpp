// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// Reference tick (#391): a servo's LQR on the measured state, holding its speed at y_ref through
// TrackedOutputs, as Law<kRes, float>. The steady state moves every state and the input with y_ref: the
// tick forms no target, the design folds it into one gain on y_ref.

#include "damp/controllers/lqr.hpp"

#include "damp/controllers/state_feedback.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/tracked_outputs.hpp"
#include "damp/systems/state_space.hpp"

namespace {

using namespace damp::design;

constexpr double kTs = 0.001; // [s]

// A DC motor driving a load through a flexible shaft. States: the current [A], the motor's speed
// [rad/s], the shaft's torque [Nm] and the load's speed [rad/s], which y_ref is. Input: the voltage.
constexpr damp::StateSpace kServo{
    .A = damp::Matrix{{-200.0, -20.0, 0.0, 0.0}, {100.0, -1.0, -500.0, 0.0}, {0.0, 40.0, 0.0, -40.0}, {0.0, 0.0, 100.0, -2.0}},
    .B = damp::Matrix{{400.0}, {0.0}, {0.0}, {0.0}},
    .C = damp::Matrix{{0.0, 0.0, 0.0, 1.0}},
};

constexpr LQRCost kCost{.Q = damp::Matrix{{0.1, 0.0, 0.0, 0.0}, {0.0, 0.1, 0.0, 0.0}, {0.0, 0.0, 1.0, 0.0}, {0.0, 0.0, 0.0, 10.0}}, .R = 1.0};

constexpr auto kLqr = state_feedback(kServo, kTs, kCost, TrackedOutputs{}, ActuatorLimits{.lower = {-24.0}, .upper = {24.0}});

} // namespace

extern "C" float tick__lqr(const float* y_ref, const float* x) {
    static constinit damp::Law<kLqr, float> law;
    return law.step(*y_ref, damp::ColVec{x[0], x[1], x[2], x[3]});
}
