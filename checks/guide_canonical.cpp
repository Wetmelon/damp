// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Keep in sync with the Canonical path snippet in docs/guide.md.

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

// The LQ cost of an LQI: its weights on position and speed, and on the force
constexpr auto cost = design::LQRCost{.Q = diag(10.0, 1.0), .R = 0.1};

// Discretize the plant and the cost, add an integrator on the position, clamp the force to ±1.2 N.
// No feedforward of y_ref (reference_weight 0): its step would ask for more force than there is
static constexpr auto kRes = design::state_feedback(
    plant,
    kTs,
    cost,
    design::IntegralAction{.Q = 80.0, .reference_weight = 0.0},
    design::ActuatorLimits{.lower = {-1.2}, .upper = {1.2}}
);

// The design's LQI in single precision, its gains and limits constants of the type; a failed design does not compile.
// static: the design and its law stay in the file that ticks them (see "Sharing a design between files")
static constinit Law<kRes, float> law;

int main() {
    const ColVec x{0.0f, 0.0f}; // position, speed from sensors
    const ColVec y_ref{1.0f};   // where the mass should be

    // One tick: the force, clamped into the ActuatorLimits, the integrator held while the clamp is against it
    write_force(law.step(y_ref, x));
}
