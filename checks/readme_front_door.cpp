// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Keep in sync with the "Plant → law → tick" snippet in README.md. The ISR lines sit in main.

#include "damp/control.hpp"
using namespace damp;

constexpr double g = 9.81, L = 1.0, m = 1.0, b_damp = 0.1, kTs = 0.01;

constexpr auto sys = StateSpace{
    .A = Matrix{{0.0, 1.0}, {g / L, -b_damp / (m * L * L)}},
    .B = Matrix{{0.0}, {1.0 / (m * L * L)}},
    .C = Matrix{{1.0, 0.0}},
};
static constexpr auto result = design::state_feedback(sys, kTs, design::LQRCost{.Q = diag(10.0, 10.0), .R = 1.0});

static constinit Law<result, float> pendulum; // the design's LQR, in float, in the file that ticks it

int main() {
    // ISR: measurement x at this sample, command u
    ColVec x{0.1f, 0.0f};
    float  u = pendulum.step(x); // one input: the command is a number
    (void)u;
}
