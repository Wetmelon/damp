// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file heater_lqg_sil.cpp
 * @brief Heater with dead time — host SIL for the LQG with a disturbance model, the dead time in one sample: the sketch's law on a
 *        hotend with the true transport delay, a colder room than assumed, and a fan at 240 s
 *
 * The block, the header's kPlant in degrees above the true room, is integrated with RK4 every
 * 0.1 s; every 5 s the sketch's law, Law<kLaw, float>, reads the thermistor through
 * heater_period, and its power reaches the block one period later, held over the next. Cold
 * start to 210 °C, once on clean readings and once with the noise the design's KalmanNoise states,
 * whose travel of the power is checked. Host only. Flashable path: heater_lqg_sketch.cpp + heater_lqg_controller.hpp.
 *
 * Plot: examples/plots/control/heater_lqg.html (the temperature over the setpoint, the power and
 * the law's disturbance estimate d̂, the two runs overlaid); the noisy run's trace is
 * examples/plots/control/heater_lqg.csv.
 */

#include "damp/simulation/plot_plotly.hpp"
#include "damp/workbench.hpp"
#include "fmt/base.h"
#include "fmt/core.h"
#include "heater_lqg_controller.hpp"

using namespace damp;
using namespace damp::examples_heater_lqg;
using namespace damp::sim;

namespace {

constexpr double kRoom = 22.0;      // [°C] colder than the controller assumes
constexpr double kSetpoint = 210.0; // [°C]
constexpr double kFanLoss = 5.0;    // [W] unmeasured, from kFanOn
constexpr double kFanOn = 240.0;    // [s]
constexpr double kEnd = 480.0;      // [s]

/// The hotend from a cold start under the sketch's tick, its thermistor's noise @p sensor_std (1σ) [°C].
auto run(double sensor_std) {
    // τ Ṫ = −(T − T_room) + K (P(t − θ) − fan loss): the header's block in x = T − T_room, the fan
    // a heat loss at the heater's input that nothing measures
    const auto hotend = [](double t, const ColVec<1, double>& x, const ColVec<1, double>& p) -> ColVec<1, double> {
        const double loss = (t >= kFanOn) ? kFanLoss : 0.0;
        return (kPlant.A * x) + (kPlant.B * ColVec{p(0) - loss});
    };
    const auto thermistor = [](const ColVec<1, double>& x) -> ColVec<1, double> {
        return ColVec{x(0) + kRoom};
    };
    Law<kLaw, float> law; // the same law as the sketch, fresh for each run
    const auto       tick = [&law](double /*t*/, const ColVec<1, float>& y, Recorder& record) {
        const float p = heater_period(law, static_cast<float>(kSetpoint), y(0));
        record("setpoint", kSetpoint);
        record("disturbance estimate d̂ [W]", law.disturbance_estimate()(0)); // at the heater's input
        return p;
    };
    const FixedStepSolver solver(RK4<1>{}, 0.1);
    return simulate_sampled(hotend, noisy(thermistor, sensor_std, 2026), tick, solver, kTs, ColVec{0.0}, {0.0, kEnd}, design::InputDelay{kDeadTime});
}

} // namespace

int main() {
    fmt::print("===== Hotend, 5 s dead time: LQG with a disturbance model, its power limit in the design (host SIL) =====\n\n");

    const auto   sim = run(0.0);
    const auto   heat_up = analysis::response_info(sim, 0, {0.0, kFanOn}, kSetpoint);
    const auto   fan = analysis::error_info(sim, 0, {kFanOn, kEnd}, kSetpoint);
    const auto   last_minute = analysis::error_info(sim, 0, {kEnd - 60.0, kEnd}, kSetpoint);
    const auto   power = analysis::command_info(sim, 0, {0.0, kEnd}, {.lower = 0.0, .upper = kPmax});
    const double overshoot = damp::max(heat_up.max - kSetpoint, 0.0);
    fmt::print("heat-up overshoot {:.2f} °C   worst |e| after the fan {:.2f} °C   last-minute |e| {:.3f} °C   power {:.1f} … {:.1f} W\n", overshoot, fan.worst, last_minute.worst, power.min, power.max);

    // The same run with the noise the filter was designed for on each reading
    const auto   noisy_run = run(kSensorStd);
    const auto   held = analysis::error_info(noisy_run, 0, {kFanOn - 120.0, kFanOn}, kSetpoint);
    const auto   noisy_power = analysis::command_info(noisy_run, 0, {kFanOn - 120.0, kFanOn}, {.lower = 0.0, .upper = kPmax});
    const double travel_per_tick = noisy_power.travel / (120.0 / kTs);
    fmt::print("with {:.1f} °C (1σ) on each reading, the 2 min before the fan: |e| {:.2f} °C rms, the power moves {:.2f} W a tick\n", kSensorStd, held.rms, travel_per_tick);

    const plot::SimulationPlotOpts opts{.names = {.y = {"T [°C]"}, .u = {"P [W]"}}, .states = false, .on_outputs = {"setpoint"}};
    plot::write_html(plot::plot_simulation({Case{"clean readings", sim}, Case{"0.1 °C (1σ) of noise", noisy_run}}, "Hotend, 5 s dead time: LQG with a disturbance model from a cold start, a 5 W fan from 240 s", opts), "plots/control/heater_lqg.html");
    const bool csv = write_csv("plots/control/heater_lqg.csv", noisy_run, opts.names);
    fmt::print("Plot written to plots/control/heater_lqg.html, the noisy run's trace to plots/control/heater_lqg.csv\n");

    bool       ok = true;
    const auto check = [&ok](bool cond, const char* what) {
        if (!cond) {
            fmt::print("FAIL: {}\n", what);
            ok = false;
        }
    };
    check(sim.success && noisy_run.success, "both simulations reach the end");
    check(csv, "the trace is written as a CSV");
    // The rise from 22 °C asks far more than 40 W: the law holds the heater at its limit, and the
    // limit is the design's, so the power never leaves 0 … Pmax.
    check(power.max >= kPmax - 1e-3, "the heat-up drives the heater to full power");
    check(power.min >= 0.0 && power.max <= kPmax + 1e-5, "the power stays within the design's 0 … Pmax");
    // The model carries the power already sent and the filter runs on the clamped power, so the law
    // stops heating before the thermistor has seen it and leaves the clamp with nothing to unwind;
    // its loop has no pole on the negative axis to ring with. The rise of 188 °C ends below the
    // thermistor's σ = 0.1 °C; the 3 °C colder room is the disturbance estimate's, taken up during
    // the 45 s at full power.
    check(overshoot < 0.1, "the heat-up overshoots by less than 0.1 °C");
    // The fan starts as a reading is taken: the law sees it a period later and its answer reaches
    // the block after the dead time. Until then the block falls toward 5 W·K = 30 °C lower on its
    // own time constant, 8.5 °C over those 10 s, which no law can prevent; answering at its first
    // reading, the LQG holds the dip within 0.5 °C of that.
    const double dip = kGain * kFanLoss * (1.0 - damp::exp(-(kTs + kDeadTime) / kTau));
    check(fan.worst < dip + 0.5, "the dip under the fan stays within 0.5 °C of what the block loses before any answer reaches it");
    // The disturbance estimate takes up the 5 W, and the target holds 210 °C under it: offset-free.
    check(last_minute.worst < 0.1, "no offset remains under the fan in the last minute (to the thermistor's 0.1 °C)");
    // Deadbeat on the raw reading, 0.1 °C would move the power 1/(K (1 − e^(−Ts/τ))) = 1.1 W/°C, 0.11 W.
    // The law corrects the temperature it predicts past the dead time, and the heat loss it reads out
    // of the same innovation, which multiplies that about four times: 0.5 W a tick, 1 % of the
    // heater's range. A filter that trusted its readings more would show here first.
    check(travel_per_tick > 0.1 && travel_per_tick < 0.7, "with the thermistor's noise, the power moves 0.1 to 0.7 W a tick on average");
    check(held.rms < 3.0 * kSensorStd, "and the block stays within 0.3 °C rms of the setpoint");
    return ok ? 0 : 1;
}
