// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Keep in sync with the sample in docs/site/llms.md, which AI assistants copy: gen_site warns when the two differ.

#include "damp/control.hpp"
using namespace damp;

namespace {
constexpr double     kTs = 0.01;                                                                     // [s]
constexpr StateSpace plant{.A = {{0.0, 1.0}, {-1.0, -0.5}}, .B = {{0.0}, {1.0}}, .C = {{1.0, 0.0}}}; // continuous

// State feedback with integral action and limits
static constexpr auto             kLqi = design::state_feedback(plant, kTs, design::LQRCost{.Q = diag(10.0, 1.0), .R = 0.1}, design::IntegralAction{.Q = 80.0}, design::ActuatorLimits{.lower = {-1.2}, .upper = {1.2}});
static constinit Law<kLqi, float> lqi; // each tick: u = lqi.step(y_ref, x);

// PID from a first-order-plus-dead-time model and a tuning rule
static constexpr auto             kPid = design::pid(design::FOPDT{.K = 2.0, .L = 0.05, .tau = 0.8}, kTs, design::SIMC{.tau_c = 0.1}, design::ActuatorLimits{.lower = {0.0}, .upper = {12.0}});
static constinit Law<kPid, float> pid; // each tick: u = pid.step(r, y);

// State feedback on a Kalman filter's estimate, holding the output at y_ref
static constexpr auto             kLqg = design::state_feedback(plant, kTs, design::LQRCost{.Q = diag(10.0, 1.0), .R = 0.1}, design::KalmanNoise{.Q = diag(0.1, 0.1), .R = 1e-4}, design::TrackedOutputs{});
static constinit Law<kLqg, float> lqg; // each tick: u = lqg.step(y_ref, y);

// A 50 Hz notch on a reading sampled at 1 kHz
constexpr double                    kTsFilter = 1e-3; // [s]
static constexpr auto               kNotch = design::notch({.center = 50.0, .Q = 5.0}, kTsFilter);
static constinit Law<kNotch, float> notch; // each sample: y = notch.step(x);
} // namespace

int main() {
    const ColVec<2, float> x{};
    const float            u = lqi.step(1.0f, x) + pid.step(1.0f, 0.0f) + lqg.step(1.0f, 0.0f);
    return damp::isfinite(notch.step(u)) ? 0 : 1;
}
