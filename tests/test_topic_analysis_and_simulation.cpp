// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The example on the site's page of the topic "Analysis and simulation": tools/gen_site.py shows the
// lines between the markers, and the checks after them hold what its comments say.

#include "damp/workbench.hpp"
#include "doctest.h"

using namespace damp;

namespace {

// [example]
// A DC motor's speed: ω' = (K·v − ω)/τ, the voltage v in, the speed ω [rad/s] out
constexpr double     kTau = 0.05;  // [s]
constexpr double     kGain = 20.0; // [rad/s per V]
constexpr StateSpace kMotor{.A = {{-1.0 / kTau}}, .B = {{kGain / kTau}}, .C = {{1.0}}};
constexpr double     kTs = 0.001;  // [s] the 1 kHz tick
constexpr double     kDelay = kTs; // [s] from the reading to the PWM: one tick

// Design: a PI with 60° of phase margin at 100 rad/s, the delay in its fit, the voltage within ±12 V
constexpr auto kPi = design::pid(
    kMotor, kTs, design::LoopShape{.crossover = 100.0, .mode = PIDMode::PI}, design::InputDelay{kDelay},
    design::ActuatorLimits{.lower = {-12.0}, .upper = {12.0}}
);

// The law the firmware flashes: its sketch declares this same Law<kPi, float>
static constinit Law<kPi, float> law;

// 1. Analyze the model: the loop broken at the motor's input, L = −C·P with the delay in P. The
//    sampled loop keeps about 58° of the 60° (the hold takes the rest) and 20 dB of gain margin
analysis::LoopSummary<double> margins() {
    const auto motor = discretize(kMotor, kTs, design::InputDelay{kDelay});
    auto       pi = *select(kPi.to_state_space(), 0, 1); // the PI from the speed to the voltage
    pi.C = -pi.C;
    pi.D = -pi.D;
    const auto loop = *series(motor.sys, pi);
    return analysis::loop_metrics(loop, analysis::geomspace(1.0, 3000.0, 600));
}

// 2. Simulate the deployed tick: the motor integrated at 10 kHz under the float law at 1 kHz, its
//    voltage a tick late, a step to 100 rad/s at 0 and a load that takes 2 V at 0.2 s. The step asks
//    for more than 12 V: the law holds its integral on the limit, so it overshoots little
sim::SimulationResult<1, 1, 1> run() {
    const auto motor = [](double t, const ColVec<1>& x, const ColVec<1>& v) {
        const double load = t >= 0.2 ? 2.0 : 0.0; // [V] the load torque, as the voltage it takes
        return ColVec{(kGain * (v[0] - load) - x[0]) / kTau};
    };
    const auto                 read = [](const ColVec<1>& x) { return x; };
    const auto                 tick = [](double, const ColVec<1, float>& y) { return law.step(100.0F, y[0]); };
    const sim::FixedStepSolver solver(sim::RK4<1>{}, 1e-4);
    return sim::simulate_sampled(motor, read, tick, solver, kTs, ColVec{0.0}, {0.0, 0.4}, design::InputDelay{kDelay});
}

// 3. Measure the run, as a SIL does before it prints FAIL: the step, the load, and the voltage
struct Measured {
    analysis::StepInfo<>    step;  // the step to 100 rad/s over its first 0.2 s: settled within 0.1 s
    analysis::ErrorInfo<>   load;  // the speed the load takes, and when it is back within 1 rad/s
    analysis::CommandInfo<> volts; // what the PWM sees: its peak, and the time on the 12 V limit
};

Measured measure(const sim::SimulationResult<1, 1, 1>& r) {
    return {
        .step = analysis::step_info(r, 0, {0.0, 0.2}, 100.0),
        .load = analysis::error_info(r, 0, {0.2, 0.4}, 100.0, {.error = 1.0}),
        .volts = analysis::command_info(r, 0, {0.0, 0.4}, {.lower = {-12.0}, .upper = {12.0}}),
    };
}
// [end]

} // namespace

TEST_CASE("Topic example: analysis and simulation") {
    static_assert(kPi.success);

    const auto m = margins();
    REQUIRE(m.phase_margin.has_value());
    REQUIRE(m.gain_margin.has_value());
    CHECK(m.phase_margin->first > 56.0);
    CHECK(m.phase_margin->first < 60.0);
    CHECK(m.phase_margin->second == doctest::Approx(100.0).epsilon(0.05));
    CHECK(m.gain_margin->first > 20.0);
    CHECK(m.peak_sensitivity_db < 3.0);

    const auto r = run();
    REQUIRE(r.success);
    const auto c = measure(r);
    CHECK(c.step.risen);
    CHECK(c.step.overshoot < 10.0);
    CHECK(c.step.settling_time < 0.1);
    CHECK(c.load.worst > 1.0);
    CHECK(c.load.recovered);
    CHECK(c.load.recovery_time < 0.1);
    CHECK(c.volts.peak <= 12.0 + 1e-6);
    CHECK(c.volts.time_at_upper > 0.0);
}
