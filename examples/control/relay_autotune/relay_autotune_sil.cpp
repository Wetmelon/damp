// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file relay_autotune_sil.cpp
 * @brief Relay autotune into a PI — host SIL: a unit retuned and a unit refused, under the sketch's loop
 *
 * Each unit's process, K/(τs + 1)³ above the ambient, is integrated with RK4 at 1 kHz; every 50 ms
 * the sketch's loop reads it. It runs on the datasheet's PI, retunes itself with a relay test, and
 * then follows a step of the setpoint. One unit is faster than the datasheet and takes its own
 * gains. The other is so fast that its design misses the delay margin, and keeps the datasheet's.
 * The SIL checks the test's measurements against the process's own, that the PI takes the heater
 * back without a bump, and the step's response.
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

constexpr double K = 2.0;        // each unit's static gain [°C per %]
constexpr double ambient = 20.0; // [°C]

// The datasheet's design meets the margins the units' designs are held to, or this does not compile
constexpr auto kChecked = tuned_pi(kDatasheet, kMargins);
static_assert(kChecked);

constexpr double t_test = 5.0;   // [s] the relay test starts
constexpr double t_step = 150.0; // [s] the setpoint steps, the test long done
constexpr double r_high = 45.0;  // [°C] to here
constexpr double t_end = 270.0;  // [s]

bool ok = true;

void check(bool cond, const char* what) {
    if (!cond) {
        fmt::print("FAIL: {}\n", what);
        ok = false;
    }
}

/** @brief What a unit's run left */
struct UnitRun {
    design::DesignStatus    retune{};
    design::Ultimate<float> measured{};
    design::PIDGains<float> gains{};
    double                  t_tuned{-1.0}; // [s] the test is done
    double                  bump{};        // [%] the PI's first command after the test, less the relay's last
    double                  settling{};    // [s] of the step, to 2 %
};

/** @brief Runs the sketch's loop on a unit whose three lags are @p tau, retuned at t_test where @p retuned */
UnitRun run_unit(double tau, bool retuned) {
    HeaterLoop heater;
    UnitRun    out;
    double     u_last = 0.0;

    const auto process = [tau](const ColVec<3, double>& x, const ColVec<1, double>& u) -> ColVec<3, double> {
        return ColVec{((K * u(0)) - x(0)) / tau, (x(0) - x(1)) / tau, (x(1) - x(2)) / tau};
    };
    const auto read = [](const ColVec<3, double>& x) { return ColVec{ambient + x(2)}; };
    bool       started = !retuned;
    const auto tick = [&](double t, const ColVec<1, float>& y) {
        if (!started && t >= t_test) {
            started = true;
            heater.start_test();
        }
        const bool  relay = heater.testing();
        const float u = heater.step(static_cast<float>((t < t_step) ? kSetpoint : r_high), y(0));
        if (relay && !heater.testing()) {
            out.t_tuned = t;
        } else if (out.t_tuned >= 0.0 && t < out.t_tuned + (1.5 * kTs)) {
            out.bump = static_cast<double>(u) - u_last;
        }
        u_last = static_cast<double>(u);
        return u;
    };
    const FixedStepSolver   solver(RK4<3>{}, 0.001);
    const ColVec<3, double> at_rest{K * kBias, K * kBias, K * kBias}; // the operating point: kSetpoint at kBias
    const auto              run = simulate_sampled(process, read, tick, solver, kTs, at_rest, {0.0, t_end});

    const auto held = analysis::error_info(run, 0, {t_step - 5.0, t_step}, kSetpoint);
    const auto step = analysis::step_info(run, 0, {t_step, t_end}, r_high);
    const auto command = analysis::command_info(run, 0, {0.0, t_end});
    const auto last = analysis::error_info(run, 0, {t_end - 5.0, t_end}, r_high);
    out.retune = heater.retune();
    out.measured = heater.measured();
    out.gains = heater.gains();
    out.settling = step.settling_time;
    fmt::print("  Kp = {:.4f}, Ki = {:.4f}; step to {:.0f} °C: overshoot {:.1f} %, 2 % settling {:.1f} s; heater {:.2f} to {:.2f} %\n", out.gains.Kp, out.gains.Ki, r_high, step.overshoot, step.settling_time, command.min, command.max);

    check(run.success, "the simulation reaches the end");
    check(held.worst < 0.05, "the loop holds the setpoint within 0.05 °C before the step");
    check(step.overshoot < 15.0, "the step overshoots under 15 %");
    check(last.worst < 0.05, "no steady error at the end");
    check(command.min >= 0.0 && command.max < 30.0, "the heater stays under 30 %");
    return out;
}

void print_margins(const char* what, const auto& m) {
    fmt::print("  {}: phase margin {:.1f}°, delay margin {:.2f} s, Ms {:.2f}\n", what, m.phase_margin, m.delay_margin, m.Ms);
}

/** @brief Checks the test's ultimate point and static gain against the process's own, and prints the margins of the design on them */
void check_measured(const design::Ultimate<float>& measured, double tau) {
    // The phase of 1/(τs + 1)³ is −180° at ω = √3/τ, where |G| = K/8
    const double Ku_true = 8.0 / K;
    const double Tu_true = 2.0 * damp::numbers::pi_v<double> * tau / 1.7320508075688772;
    const double Ku = static_cast<double>(measured.Ku);
    const double Tu = static_cast<double>(measured.Tu);
    const double Ks = static_cast<double>(measured.K);
    fmt::print("  Relay test: Ku = {:.3f} ({:+.1f} %), Tu = {:.3f} s ({:+.1f} %), Ks = {:.3f} ({:+.1f} %)\n", Ku, 100.0 * ((Ku / Ku_true) - 1.0), Tu, 100.0 * ((Tu / Tu_true) - 1.0), Ks, 100.0 * ((Ks / K) - 1.0));
    print_margins("Its design", tuned_pi(measured, kMargins).margins);
    // Tᵤ is timed from the switching, which the hysteresis, the sampling delay, and the unequal
    // steps move a little. Kᵤ is read from the relay's first harmonic alone, the describing
    // function, which the relay_test header puts at 15 to 25 % on low-order plants.
    check(damp::abs((Tu / Tu_true) - 1.0) < 0.15, "Tu within 15 % of the process's");
    check(damp::abs((Ku / Ku_true) - 1.0) < 0.25, "Ku within 25 % of the process's");
    check(damp::abs((Ks / K) - 1.0) < 0.10, "Ks within 10 % of the process's");
}

bool same_gains(const design::PIDGains<float>& a, const design::PIDGains<float>& b) {
    return a.Kp == b.Kp && a.Ki == b.Ki;
}

} // namespace

int main() {
    fmt::print("===== Relay autotune into a PI (host SIL, the sketch's loop) =====\n\n");
    const auto shipped = HeaterLoop{}.gains();
    print_margins("The datasheet's PI", kChecked.margins);

    fmt::print("\nA unit of 2/(2s + 1)^3, on the datasheet's PI:\n");
    const auto before = run_unit(2.0, false);
    fmt::print("The same unit, retuned:\n");
    const auto after = run_unit(2.0, true);
    check_measured(after.measured, 2.0);
    check(after.retune == design::DesignStatus::ok, "the unit's design meets the margins");
    check(after.t_tuned > 0.0 && after.t_tuned < t_step - 20.0, "the relay test is done well before the step");
    check(!same_gains(after.gains, shipped) && after.gains.Ki > shipped.Ki, "the unit runs on its own gains, faster than the datasheet's");
    check(after.settling < before.settling, "retuned, the unit settles sooner than on the datasheet's PI");
    check(damp::abs(after.bump) < 0.05, "the PI takes the heater back within 0.05 % of the relay's last command");

    fmt::print("\nA unit of 2/(s + 1)^3, whose own PI would leave too little delay margin:\n");
    const auto kept = run_unit(1.0, true);
    check_measured(kept.measured, 1.0);
    check(kept.retune == design::DesignStatus::margins_not_met, "the fast unit's design is refused for its margins");
    check(kept.t_tuned > 0.0 && kept.t_tuned < t_step - 20.0, "the fast unit's relay test is done well before the step");
    check(same_gains(kept.gains, shipped), "refused, the loop keeps the datasheet's gains");
    check(damp::abs(kept.bump) < 0.05, "refused, the PI takes the heater back within 0.05 % of the relay's last command");
    fmt::print("\nBump at the handover: {:+.4f} % retuned, {:+.4f} % refused\n", after.bump, kept.bump);
    return ok ? 0 : 1;
}
