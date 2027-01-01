// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Keep in sync with the snippet under "State feedback" in docs/getting_started.md.

#include "damp/control.hpp"
using namespace damp;

// Fake function representing some PWM/DAC/comms
static void write_force(float /*u*/) {}

namespace {
constexpr double kTs = 0.01; // [s] Controller sample time

constexpr double m = 1.0; // kg
constexpr double k = 1.0; // N/m
constexpr double c = 0.5; // N·s/m

// x = [position, speed], u = force, y = position. G(s) = 1 / (m s² + c s + k)
constexpr auto plant = StateSpace{
    .A = {{0.0, 1.0}, {-k / m, -c / m}},
    .B = {{0.0}, {1.0 / m}},
    .C = {{1.0, 0.0}},
};
} // namespace

// The LQ cost: weights on position and speed, and on the force
constexpr auto cost = design::LQRCost{.Q = diag(10.0, 1.0), .R = 0.1};

// Discretize the plant and the cost, add an integrator on the position, and clamp the force to ±1.2 N.
// SetpointWeights{.b = 0} leaves out the y_ref feedforward: its step would ask for more than 1.2 N.
static constexpr auto kRes = design::state_feedback(
    plant,
    kTs,
    cost,
    design::IntegralAction{.Q = 80.0},
    design::SetpointWeights{.b = 0.0},
    design::ActuatorLimits{.lower = -1.2, .upper = 1.2}
);

// The LQI in single precision, its gains and limits constants of the type. A failed design does not compile.
// static keeps the design and its law in the file that ticks them (the guide, "Sharing a design between files").
static constinit Law<kRes, float> law;

int main() {
    const ColVec x{0.0f, 0.0f}; // position, speed from sensors
    const ColVec y_ref{1.0f};   // target position

    // One tick: the force, clamped into the ActuatorLimits. The integrator holds while the clamp is active.
    write_force(law.step(y_ref, x));
}
