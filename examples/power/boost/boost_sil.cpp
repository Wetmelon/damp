// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file boost_sil.cpp
 * @brief Boost converter — host SIL: the switched circuit under the sketch's tick, through load steps, an overload, and a drop of the input
 *
 * The circuit is integrated from one edge of the PWM to the next, with the resistance and the dead time that the design leaves
 * out. Each period samples the current and the voltages at its start, through a 12-bit ADC, and runs the duty that the tick
 * before gave. Host only. Flashable path: boost_sketch.cpp + boost_controller.hpp.
 *
 * Plots: examples/plots/power/boost.html, and boost_ripple.html, the first periods after a load step
 */

#include <cmath>
#include <cstddef>

#include "boost_controller.hpp"
#include "damp/simulation/plot_plotly.hpp"
#include "damp/workbench.hpp"
#include "fmt/base.h"
#include "fmt/core.h"

using namespace damp;
using namespace damp::examples_boost;

namespace {

// What the design does not know of the circuit
constexpr double kResistance = 0.01; // [Ω] of the inductor and the switch that conducts
constexpr double kDeadTime = 50e-9;  // [s] of the gate driver
constexpr double kAmpsLsb = 0.016;   // [A] of a 12-bit ADC over ±33 A
constexpr double kVoltsLsb = 0.008;  // [V] over 0 to 33 V
constexpr double kOverload = 1.8;    // [Ω] which at 24 V would take 13 A, and 27 A from the battery
constexpr double kDip = 3.0;         // [V] what is left of the input as it drops out

// The scenario, in seconds
constexpr double kLoadOff = 4e-3;
constexpr double kLoadOn = 7e-3;
constexpr double kOverloadOn = 10e-3;
constexpr double kOverloadOff = 13e-3;
constexpr double kDipOn = 16e-3;
constexpr double kDipOff = 24e-3;
constexpr double kEnd = 28e-3;

double load_at(double t) {
    if (t >= kLoadOff && t < kLoadOn) {
        return 10.0 * kConverter.R;
    }
    return (t >= kOverloadOn && t < kOverloadOff) ? kOverload : kConverter.R;
}
double input_at(double t) {
    return (t >= kDipOn && t < kDipOff) ? kDip : kConverter.v_in;
}

/// L from the input to the switching node, the switch from it to ground, and the rectifier from it to the output: x = [i_L, v_out].
auto circuit(double v_in, double load) {
    return [=](const ColVec<2>& x, const sim::PWMOutputs<1>& on) {
        // With both off, the rectifier's diode takes a current to the output, and the switch's diode one that flows back
        const bool   rectifies = on.complement[0] || (on.off(0) && x[0] > 0.0);
        const double v_node = rectifies ? x[1] : 0.0;
        const double i_out = rectifies ? x[0] : 0.0;
        return ColVec{(v_in - (kResistance * x[0]) - v_node) / kConverter.L, (i_out - (x[1] / load)) / kConverter.C};
    };
}

/// The output that the current's limit holds, where the load is too much for it: V²/R is the input's power, less the losses.
double limited_output(double v_in, double load) {
    return std::sqrt(((v_in * kAmps) - (kResistance * kAmps * kAmps)) * load);
}

/// A period's average: x the output voltage, y the inductor's current, and u the duty.
using Trace = sim::SimulationResult<1, 1, 1>;

void log(Trace& trace, double t, double v_out, double i, double duty) {
    trace.t.push_back(t);
    trace.x.push_back(ColVec{v_out});
    trace.y.push_back(ColVec{i});
    trace.u.push_back(ColVec{duty});
}

} // namespace

int main() {
    fmt::print("===== Boost converter: a voltage loop over a current loop, on the switched circuit =====\n");
    fmt::print("{:.0f} V from {:.0f} V, full load {:.0f} A, current limit {:.0f} A, {:.0f} kHz\n\n", kVout, kConverter.v_in, kVout / kConverter.R, kAmps, 1e-3 / kTs);

    // ----- The margins, over the inputs and the loads --------
    fmt::print(
        "current loop: phase margin {:.0f} deg, gain margin {:.1f} dB, crossover {:.0f} rad/s\n",
        kCurrent.margins.phase_margin, kCurrent.margins.gain_margin_db, kCurrent.margins.gain_crossover
    );
    fmt::print("voltage loop:\n   input | load | phase margin | gain margin | crossover\n");
    double least_phase = 180.0;
    double least_gain = 100.0;
    for (const double v_in : {kVinLeast, kConverter.v_in, kVinMost}) {
        for (const double share : {1.0, 0.1}) {
            const auto m = design::loop_margins(current_controlled({.L = kConverter.L, .C = kConverter.C, .R = kConverter.R / share, .v_in = v_in}), kVoltage);
            fmt::print("  {:4.0f} V | {:3.0f} % | {:8.0f} deg | {:8.1f} dB | {:5.0f} rad/s\n", v_in, 100.0 * share, m.phase_margin, m.gain_margin_db, m.gain_crossover);
            least_phase = min(least_phase, m.phase_margin);
            least_gain = min(least_gain, m.gain_margin_db);
        }
    }
    const auto separated = design::cascade(kVoltage, kCurrentControlled, design::Separation{.min_ratio = 5.0});
    fmt::print("the current loop is {:.0f} times as fast\n", separated.separation);

    // ----- The run --------
    Law<kLoops, float> loops;                                              // the sketch's, in float
    ColVec             x{kConverter.v_in / kConverter.R, kConverter.v_in}; // the input, through the rectifier's diode
    ColVec             duty{0.0};
    Trace              run;    // every period
    Trace              drawn;  // one in ten
    Trace              ripple; // inside the periods about the load step
    sim::Recorder      on_drawn;
    sim::Recorder      on_ripple;
    const auto         n = static_cast<int>(std::lround(kEnd / kTs));
    for (int k = 0; k < n; ++k) {
        const double t = k * kTs;
        const double v_in = input_at(t);
        const auto   amps = static_cast<float>(sim::quantize(x[0], kAmpsLsb, -2048.0 * kAmpsLsb, 2047.0 * kAmpsLsb));
        const auto   volts = [](double v) { return static_cast<float>(sim::quantize(v, kVoltsLsb, 0.0, 4095.0 * kVoltsLsb)); };
        const auto   next = boost_tick(loops, static_cast<float>(kVout), {.i = amps, .v_in = volts(v_in), .v_out = volts(x[1])});

        const bool zoomed = std::abs(t - kLoadOn) < 40e-6;
        on_ripple.at(t);
        if (zoomed) {
            on_ripple("the sample [A]", amps);
        }
        const auto period = sim::simulate_pwm_period(circuit(v_in, load_at(t)), x, duty, kTs, {.dead_time = kDeadTime}, [&](double inside, const ColVec<2>& at, const auto& /*on*/) {
            if (zoomed) {
                log(ripple, t + inside, at[1], at[0], duty[0]);
            }
        });
        log(run, t, period.average[1], period.average[0], duty[0]);
        if (k % 10 == 0) {
            log(drawn, t, period.average[1], period.average[0], duty[0]);
            on_drawn.at(t);
            on_drawn("its limit [A]", kAmps);
            on_drawn("v_in [V]", v_in);
        }
        x = period.x;
        duty = next.duties.as<double>(); // the timer loads it for the next period
    }

    // ----- What it did, each window up to the period before the next event --------
    constexpr analysis::StateIndex kOut{0};
    constexpr size_t               kCoil = 0;
    const auto                     error = [&](auto channel, double from, double to, double r) { return analysis::error_info(run, channel, {from, to - kTs}, r, {.error = 0.02 * r}); };
    const auto                     highest = [&](double from, double to) { return analysis::response_info(run, kOut, {from, to - kTs}, kVout).max; };
    const auto                     start = error(kOut, 0.0, kLoadOff, kVout);
    const auto                     off = error(kOut, kLoadOff, kLoadOn, kVout);
    const auto                     on = error(kOut, kLoadOn, kOverloadOn, kVout);
    const auto                     back = error(kOut, kDipOff, kEnd, kVout);
    const double                   after_start = highest(0.0, kLoadOff);
    const double                   after_overload = highest(kOverloadOff, kDipOn);
    const double                   after_dip = highest(kDipOff, kEnd);
    const double                   most = analysis::response_info(run, kCoil, {0.0, kEnd}, kAmps).max;

    // At the limit, once the output has come down: the current, and the output that the power balance gives
    const double overload_v = limited_output(kConverter.v_in, kOverload);
    const double dip_v = limited_output(kDip, kConverter.R);
    const auto   overload = error(kOut, kOverloadOff - 1e-4, kOverloadOff, overload_v);
    const auto   dip = error(kOut, kDipOff - 1e-4, kDipOff, dip_v);
    const double full_duty = analysis::command_info(run, 0, {kDipOn, kDipOff - kTs}, {.lower = 0.0, .upper = static_cast<double>(kMap.duty_limits.upper[0])}).time_at_upper;
    const double off_limit = max(error(kCoil, kOverloadOn + 1e-3, kOverloadOff, kAmps).worst, error(kCoil, kDipOn + 2e-3, kDipOff, kAmps).worst);

    fmt::print("\nfrom {:.0f} V into full load: within 2 % after {:.2f} ms, {:.2f} V at most\n", kConverter.v_in, 1e3 * start.recovery_time, after_start);
    fmt::print("full load to 10 %: {:.2f} V off at most, back within 2 % after {:.0f} us\n", off.worst, 1e6 * off.recovery_time);
    fmt::print("10 % to full load: {:.2f} V off at most, back within 2 % after {:.0f} us\n", on.worst, 1e6 * on.recovery_time);
    fmt::print(
        "overload, {:.1f} ohm: {:.2f} V at the current limit (power balance: {:.2f} V), {:.2f} V at most after it\n",
        kOverload, overload_v + overload.last, overload_v, after_overload
    );
    fmt::print(
        "input down to {:.0f} V: the duty at its limit for {:.2f} ms, then {:.2f} V at the current limit (power balance: {:.2f} V), {:.2f} V at most after it, and within 2 % after {:.2f} ms\n",
        kDip, 1e3 * full_duty, dip_v + dip.last, dip_v, after_dip, 1e3 * back.recovery_time
    );
    fmt::print("average current: within {:.2f} A of its limit in both, and {:.1f} A at most, as the input comes back\n", off_limit, most);

    // ----- The plots --------
    drawn.signals = on_drawn.take();
    plot::write_html(
        plot::plot_simulation(
            drawn, "Boost converter on the switched circuit: the average of each period",
            {.names = {.x = {"v_out [V]"}, .y = {"i_L [A]"}, .u = {"duty"}},
             .on_outputs = {"its limit [A]"},
             .events = {{.t = kLoadOff, .label = "load off"}, {.t = kLoadOn, .label = "load on"}, {.t = kOverloadOn, .label = "overload"}, {.t = kOverloadOff, .label = "over"}, {.t = kDipOn, .label = "input drops"}, {.t = kDipOff, .label = "input back"}},
             .time_unit = plot::TimeUnit::Milliseconds}
        ),
        "plots/power/boost.html"
    );
    ripple.signals = on_ripple.take();
    plot::write_html(
        plot::plot_simulation(
            ripple, "Boost converter, a load step of 4.5 A: each tick samples at a period's start, where the ripple crosses its average",
            {.names = {.x = {"v_out [V]"}, .y = {"i_L [A]"}, .u = {"duty"}},
             .on_outputs = {"the sample [A]"},
             .events = {{.t = kLoadOn, .label = "load on"}},
             .time_unit = plot::TimeUnit::Milliseconds}
        ),
        "plots/power/boost_ripple.html"
    );
    fmt::print("\nPlots written to plots/power/boost.html and boost_ripple.html\n");

    bool       ok = true;
    const auto check = [&ok](bool cond, const char* what) {
        if (!cond) {
            fmt::print("FAIL: {}\n", what);
            ok = false;
        }
    };
    check(least_phase > 55.0 && least_gain > 12.0, "the voltage loop has 55 deg and 12 dB at every input and load");
    check(separated.success, "the current loop is at least 5 times as fast as the voltage loop");
    check(start.recovered && start.recovery_time < 1.5e-3, "the output starts within 1.5 ms");
    check(off.worst < 0.05 * kVout && on.worst < 0.05 * kVout, "a load step of 4.5 A moves the output less than 5 %");
    check(std::abs(off.last) < 0.02 && std::abs(on.last) < 0.02, "and it is back at 24 V, to 20 mV");
    check(off_limit < 0.01 * kAmps, "in an overload, and with the input down, the current is at its limit, to 1 %");
    check(overload.worst < 0.01 * overload_v && dip.worst < 0.01 * dip_v, "where the output is the one of the power balance, to 1 %");
    check(max(max(after_start, after_overload), after_dip) < 1.03 * kVout, "no integral winds up at the limit: 3 % of overshoot at most after each");
    check(full_duty > 0.2e-3, "the input's dip takes the duty to its limit as well");
    check(back.recovered && back.recovery_time < 1e-3, "the output is back within 1 ms of the input");
    // The duty is late to a step of the input, whose volts are across the inductor for a period until then
    check(
        most < kAmps + (1.1 * (kConverter.v_in - kDip) * kTs / kConverter.L),
        "the current passes its limit only by what the input's return puts in before the duty follows"
    );
    return ok ? 0 : 1;
}
