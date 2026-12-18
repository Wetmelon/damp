// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file relay_autotune_sil.cpp
 * @brief Relay autotune into a PID — host SIL: a process of three lags under the sketch's test, then its PID
 *
 * The process, K/(τs + 1)³ above the ambient, is integrated with RK4 at 1 kHz; every 50 ms the
 * sketch's tick reads it: the relay test until it is done, then the PID it tuned, installed with
 * set_gains. The SIL checks the ultimate point the test measured against the process's own, and the
 * PID's response to a step of the setpoint against what a 45° phase margin gives.
 *
 * Host only. Flashable path: relay_autotune_sketch.cpp + relay_autotune_controller.hpp.
 */

#include "damp/workbench.hpp"
#include "fmt/base.h"
#include "fmt/core.h"
#include "relay_autotune_controller.hpp"

using namespace damp;
using namespace damp::examples_relay_autotune;
using namespace damp::sim;

namespace {

// The process: three equal lags from the heater to the reading, above the ambient
constexpr double K = 2.0;        // [°C per %]
constexpr double tau = 2.0;      // each lag [s]
constexpr double ambient = 20.0; // [°C]

// Its ultimate point: the phase of 1/(τs + 1)³ is −180° at ω = √3/τ, where |G| = K/8
constexpr double Tu_true = 2.0 * damp::numbers::pi_v<double> * tau / 1.7320508075688772;
constexpr double Ku_true = 8.0 / K;

constexpr double t_step = 80.0; // [s] the setpoint steps, the PID long installed
constexpr double r_high = 45.0; // [°C] to here
constexpr double t_end = 140.0; // [s]

// The sketch's test and PID, in float
constinit RelayAutotuner tuner{kTest.as<float>()};
constinit TunedPid       pid{};

RelayAutotuneOutput<float> result{}; // the test's last output
double                     t_tuned = -1.0;

bool ok = true;

void check(bool cond, const char* what) {
    if (!cond) {
        fmt::print("FAIL: {}\n", what);
        ok = false;
    }
}

} // namespace

int main() {
    fmt::print("===== Relay autotune into a PID (host SIL, the sketch's test and loop) =====\n\n");
    fmt::print("Process {:.0f}/({:.0f}s + 1)^3 above {:.0f} °C: Ku = {:.3f} %/°C, Tu = {:.3f} s\n", K, tau, ambient, Ku_true, Tu_true);

    const auto process = [](const ColVec<3, double>& x, const ColVec<1, double>& u) -> ColVec<3, double> {
        return ColVec{((K * u(0)) - x(0)) / tau, (x(0) - x(1)) / tau, (x(1) - x(2)) / tau};
    };
    const auto read = [](const ColVec<3, double>& x) { return ColVec{ambient + x(2)}; };
    // The sketch's loop: the relay test until it is done, then the PID it tuned
    const auto tick = [](double t, const ColVec<1, float>& y) {
        if (!pid.valid()) {
            result = tuner.step(y(0));
            if (result.status == RelayAutotuneStatus::Done && pid.set_gains(tuned_pid(result))) {
                t_tuned = t;
            }
            return result.u;
        }
        return pid.step(static_cast<float>((t < t_step) ? kSetpoint : r_high), y(0));
    };
    const FixedStepSolver   solver(RK4<3>{}, 0.001);
    const ColVec<3, double> at_rest{K * kBias, K * kBias, K * kBias}; // the operating point: kSetpoint at kBias
    const auto              run = simulate_sampled(process, read, tick, solver, kTs, at_rest, {0.0, t_end});

    const auto   gains = pid.gains();
    const double Ku = static_cast<double>(result.Ku);
    const double Tu = static_cast<double>(result.Tu);
    fmt::print("Relay test done at {:.2f} s: Ku = {:.3f} %/°C ({:+.1f} %), Tu = {:.3f} s ({:+.1f} %)\n", t_tuned, Ku, 100.0 * ((Ku / Ku_true) - 1.0), Tu, 100.0 * ((Tu / Tu_true) - 1.0));
    fmt::print("PID at 45° phase margin: Kp = {:.3f}, Ki = {:.4f}, Kd = {:.3f}\n", gains.Kp, gains.Ki, gains.Kd);

    const auto held = analysis::error_info(run, 0, {t_step - 10.0, t_step}, kSetpoint);
    const auto step = analysis::step_info(run, 0, {t_step, t_end}, r_high);
    const auto heater = analysis::command_info(run, 0, {0.0, t_end});
    const auto last = analysis::error_info(run, 0, {t_end - 5.0, t_end}, r_high);
    fmt::print("Holding {:.0f} °C before the step: |e| at most {:.3f} °C\n", kSetpoint, held.worst);
    fmt::print("Step to {:.0f} °C: overshoot {:.1f} %, 2 % settling {:.1f} s; |e| at the end {:.4f} °C\n", r_high, step.overshoot, step.settling_time, last.worst);
    fmt::print("Heater from {:.2f} to {:.2f} %\n", heater.min, heater.max);

    check(run.success, "the simulation reaches the end");
    check(t_tuned > 0.0 && t_tuned < t_step - 20.0, "the relay test is done, and the PID installed, well before the step");
    // Tᵤ is timed from the switching, which the hysteresis and the sampling delay a little: within
    // 10 %. Kᵤ is read from the relay's first harmonic alone, the describing function, which the
    // relay_test header puts at 15 to 25 % on low-order plants: within 20 %, on the low side, so
    // the PID is the gentler for it.
    check(damp::abs((Tu / Tu_true) - 1.0) < 0.10, "Tu within 10 % of the process's");
    check(damp::abs((Ku / Ku_true) - 1.0) < 0.20, "Ku within 20 % of the process's");
    // The PID holds the operating point the test ran at, the limit cycle gone
    check(held.worst < 0.05, "the PID holds the setpoint within 0.05 °C before the step");
    // A 45° phase margin on three lags: an overshoot near 30 %, settled in a few ultimate periods
    check(step.overshoot < 40.0, "the step overshoots under 40 %");
    check(step.settling_time < 6.0 * Tu_true, "the step settles to 2 % within six ultimate periods");
    check(last.worst < 0.05, "no steady error at the end");
    // The derivative reads the process alone (c = 0), so the step gives it no kick: the heater moves
    // by Kp times the step and what the integral adds, far from its limits
    check(heater.min >= 0.0 && heater.max < 30.0, "the heater stays under 30 %, with no derivative kick");
    return ok ? 0 : 1;
}
