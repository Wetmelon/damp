// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file heater_mpc_sil.cpp
 * @brief Heater with dead time — host SIL: the delay-aware MPC vs the same MPC without the delay
 *
 * The block, the header's kPlant in degrees above the true room, is integrated with RK4 every
 * 0.1 s; every 5 s a law reads the thermistor through heater_period, the tick the sketch
 * flashes, and its power reaches the block one period later, held over the next. The room is
 * 3 °C colder than the controller assumes, and a part-cooling fan switches on halfway (an
 * unmeasured 5 W heat loss). A second pair of runs steps the setpoint down from 210 to 190 °C at
 * 360 s with the sketch's MPC told about it 60 s ahead (preview) and not told (held setpoint).
 */

#include <cstddef>

#include "damp/simulation/plot_plotly.hpp"
#include "damp/workbench.hpp"
#include "fmt/base.h"
#include "fmt/core.h"
#include "heater_mpc_controller.hpp"

using namespace damp;
using namespace damp::examples_heater_mpc;
using namespace damp::sim;

namespace {

constexpr double kDt = 0.1;           // [s] plant integration step
constexpr double kRoom = 22.0;        // [°C] the room, colder than kAmbient
constexpr double kSetpoint = 210.0;   // [°C]
constexpr double kFanLoss = 5.0;      // [W] part-cooling fan, unmeasured
constexpr double kFanOn = 240.0;      // [s]
constexpr double kEnd = 480.0;        // [s]
constexpr double kStepDownAt = 360.0; // [s] the profile runs: setpoint 210 → 190 °C

/// The setpoint of the first pair of runs.
double held_setpoint(double /*t*/) {
    return kSetpoint;
}

/// The setpoint of the profile runs at time t.
double profile_setpoint(double t) {
    return (t < kStepDownAt) ? kSetpoint : (kSetpoint - 20.0);
}

/**
 * @brief Close the loop with one law through heater_period, on its own copy of the plant
 *
 * At each tick the law is handed the setpoint now (the sketch's call) or, with @p preview, the
 * setpoint over each of the next kHorizon periods.
 */
template<typename Mpc>
auto run(Mpc& mpc, double (*setpoint)(double), bool preview) {
    // τ Ṫ = −(T − T_room) + K (P(t − θ) − fan loss): the header's block in x = T − T_room
    const auto hotend = [](double t, const ColVec<1, double>& x, const ColVec<1, double>& p) -> ColVec<1, double> {
        const double loss = (t >= kFanOn) ? kFanLoss : 0.0;
        return (kPlant.A * x) + (kPlant.B * ColVec{p(0) - loss});
    };
    const auto thermistor = [](const ColVec<1, double>& x) -> ColVec<1, double> {
        return ColVec{x(0) + kRoom};
    };

    const auto tick = [&](double t, const ColVec<1, float>& y, Recorder& record) {
        record("setpoint", setpoint(t));
        if (!preview) {
            return heater_period(mpc, static_cast<float>(setpoint(t)), y(0));
        }
        SetpointAhead ahead{};
        for (std::size_t k = 0; k < kHorizon; ++k) {
            ahead[k] = static_cast<float>(setpoint(t + (static_cast<double>(k) * kTs)));
        }
        return heater_period(mpc, ahead, y(0));
    };

    const FixedStepSolver solver(RK4<1>{}, kDt);
    return simulate_sampled(hotend, thermistor, tick, solver, kTs, ColVec{0.0}, {0.0, kEnd}, design::InputDelay{kDeadTime}, design::LogStride{2});
}

/// A run's error over the setpoint at 210 °C: the heat-up's overshoot, after the fan, and in the last minute; and its power.
struct Held {
    double                  overshoot;   ///< [°C]
    double                  after_fan;   ///< [°C] the largest |e|
    double                  last_minute; ///< [°C] the largest |e|
    analysis::CommandInfo<> power;       ///< [W]
};

template<typename Sim>
Held held_measures(const Sim& sim) {
    return {
        .overshoot = damp::max(analysis::response_info(sim, 0, {0.0, kFanOn}, kSetpoint).max - kSetpoint, 0.0),
        .after_fan = analysis::error_info(sim, 0, {kFanOn, kEnd}, kSetpoint).worst,
        .last_minute = analysis::error_info(sim, 0, {kEnd - 60.0, kEnd}, kSetpoint).worst,
        .power = analysis::command_info(sim, 0, {0.0, kEnd}, {.lower = 0.0, .upper = kPmax}),
    };
}

/// ∫|e| dt from a minute before the step down to the end [°C·s].
template<typename Sim>
double step_down_error(const Sim& sim) {
    return analysis::error_info(sim, 0, {kStepDownAt - 60.0, kStepDownAt}, profile_setpoint(0.0)).integral
         + analysis::error_info(sim, 0, {kStepDownAt, kEnd}, profile_setpoint(kEnd)).integral;
}

/// Two runs, the temperature over the setpoint and the power below it.
const plot::SimulationPlotOpts kPlot{.names = {.y = {"T [°C]"}, .u = {"P [W]"}}, .states = false, .on_outputs = {"setpoint"}};

} // namespace

// The same design blind to the dead time: the same call without the InputDelay
static constexpr auto naive_law = design::mpc<kHorizon, 4>(kPlant, kTs, kCost, kLimits, kNoise, kHeatLoss, kAtAmbient);

int main() {
    fmt::print("===== Hotend, MPC with a disturbance model through a one-period dead time (host SIL) =====\n\n");
    Law<kLaw, float>      aware_mpc; // the sketch's law
    Law<naive_law, float> naive_mpc;
    const auto            aware = run(aware_mpc, held_setpoint, false);
    const auto            naive = run(naive_mpc, held_setpoint, false);

    const Held aware_held = held_measures(aware);
    const Held naive_held = held_measures(naive);

    fmt::print("                  heat-up overshoot   worst |e| after fan   last-minute |e|   power range\n");
    const auto row = [](const char* name, const Held& h) {
        fmt::print(
            "{:<16}  {:14.2f} °C  {:17.2f} °C  {:13.3f} °C   {:4.1f} … {:4.1f} W\n",
            name,
            h.overshoot,
            h.after_fan,
            h.last_minute,
            h.power.min,
            h.power.max
        );
    };
    row("delayed model", aware_held);
    row("ignoring delay", naive_held);
    plot::write_html(plot::plot_simulation({Case{"MPC on the delayed model", aware}, Case{"MPC ignoring the delay", naive}}, "Hotend, 5 s dead time: MPC with and without the delay in its model", kPlot), "plots/control/heater_mpc.html");
    fmt::print("Plot written to plots/control/heater_mpc.html\n");

    // The profile runs: the sketch's MPC, told about the step down or not
    Law<kLaw, float> preview_mpc;
    Law<kLaw, float> held_mpc;
    const auto       with = run(preview_mpc, profile_setpoint, true);
    const auto       without = run(held_mpc, profile_setpoint, false);
    const double     err_with = step_down_error(with);
    const double     err_without = step_down_error(without);
    fmt::print("\nSetpoint 210 → 190 °C at 360 s, ∫|e| dt over 300 … 480 s:  known 60 s ahead {:6.1f} °C·s   held {:6.1f} °C·s\n", err_with, err_without);
    plot::write_html(plot::plot_simulation({Case{"setpoint known 60 s ahead", with}, Case{"setpoint held", without}}, "Hotend, 210 → 190 °C at 360 s: MPC with and without the setpoint known over its horizon", kPlot), "plots/control/heater_mpc_preview.html");
    fmt::print("Plot written to plots/control/heater_mpc_preview.html\n");

    bool       ok = true;
    const auto check = [&ok](bool cond, const char* what) {
        if (!cond) {
            fmt::print("FAIL: {}\n", what);
            ok = false;
        }
    };
    check(aware.success && naive.success && with.success && without.success, "every simulation reaches the end");
    // The limits are rows of the QP, so neither law leaves them.
    check(aware_held.power.min >= 0.0 && aware_held.power.max <= kPmax, "heater power stays within 0 … Pmax");
    check(naive_held.power.min >= 0.0 && naive_held.power.max <= kPmax, "heater power stays within 0 … Pmax (no-delay law)");
    // With the dead time in the model the MPC stops heating before the thermistor has seen the
    // heat already sent, and its loop, the LQG's, has no pole on the negative axis to ring with:
    // the heat-up ends below the thermistor's σ = 0.1 °C. The 3 °C colder room is the disturbance
    // estimate's, taken up during the 45 s at full power.
    check(aware_held.overshoot < 0.1, "the delay-aware MPC's heat-up overshoots by less than 0.1 °C");
    // Blind to the delay, the MPC heats on through the period it cannot see: near 210 °C, full
    // power still raises the block by K·Pmax/τ − x/τ ≈ 1.7 °C/s, about 8 °C over the 5 s.
    check(naive_held.overshoot > 2.0, "ignoring the delay overshoots the heat-up by more than 2 °C");
    // The fan starts as a reading is taken: the law sees it a period later and its answer reaches
    // the block after the dead time. Until then the block falls toward 5 W·K = 30 °C lower on its
    // own time constant, 8.5 °C over those 10 s, which no law can prevent; answering at its first
    // reading, the MPC holds the dip within 0.5 °C of that.
    const double dip = kGain * kFanLoss * (1.0 - damp::exp(-(kTs + kDeadTime) / kTau));
    check(aware_held.after_fan < dip + 0.5, "the dip under the fan stays within 0.5 °C of what the block loses before any answer reaches it");
    check(aware_held.last_minute < 0.1, "the delay-aware MPC holds the setpoint without offset under the fan");
    // Held, the law learns of the step at 360 s and its answer reaches the block 5 s later: the
    // dead time alone costs 20 °C × 5 s = 100 °C·s, on top of the block's cooling ramp. Told ahead,
    // the MPC centres that ramp on the step, and only the ramp is left.
    check(err_with < 0.5 * err_without, "the setpoint known ahead cuts the error over the step down by more than half");
    check(analysis::error_info(with, 0, {kEnd - 60.0, kEnd}, profile_setpoint(kEnd)).worst < 0.1, "and lands on the new setpoint");
    return ok ? 0 : 1;
}
