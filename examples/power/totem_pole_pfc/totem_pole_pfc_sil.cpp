// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file totem_pole_pfc_sil.cpp
 * @brief Totem-pole power-factor corrector — host SIL: the switched circuit on a distorted line, under the sketch's tick
 *
 * The circuit is integrated from one edge of the PWM to the next: both legs with their dead time and their diodes, the charging
 * resistor and its relay, and a load that takes a constant power from the bus, as the converter after a corrector does. The
 * line is at 49.8 Hz and has 3 % of fifth harmonic. Each period samples at its start, through a 12-bit ADC, and runs the duties
 * that the tick before gave. Host only. Flashable path: totem_pole_pfc_sketch.cpp + totem_pole_pfc_controller.hpp.
 *
 * Plots: examples/plots/power/totem_pole_pfc.html, and totem_pole_pfc_line.html, a line cycle at full load
 */

#include <cmath>
#include <cstddef>
#include <vector>

#include "../fundamental.hpp"
#include "damp/simulation/plot_plotly.hpp"
#include "damp/workbench.hpp"
#include "fmt/base.h"
#include "fmt/core.h"
#include "totem_pole_pfc_controller.hpp"

using namespace damp;
using namespace damp::examples_totem_pole_pfc;

namespace {

constexpr double kPi = numbers::pi_v<double>;

// The line and the circuit
constexpr double kHz = 49.8;             // [Hz] the line's frequency
constexpr double kRms = 230.0;           // [V] of its fundamental
constexpr double kFifth = 0.03;          // of fifth harmonic
constexpr double kDeadTime = 80e-9;      // [s] of the fast leg's driver
constexpr double kResistance = 0.06;     // [Ω] of the inductor and the two switches that conduct
constexpr double kChargeResistor = 22.0; // [Ω]

/// The phase of the line's fundamental: it peaks where this is 0.
double line_angle(double t) {
    return (2.0 * kPi * kHz * t) + 1.0;
}

/// A leg's middle, as a share of the bus: where the switch that is on, or the diode of the current into it, ties it. Without either it floats between the two.
struct Leg {
    double low{};
    double high{};

    static Leg of(bool high_side, bool low_side, double i_in) {
        if (high_side || (!low_side && i_in > 0.0)) {
            return {1.0, 1.0};
        }
        return {0.0, (low_side || i_in < 0.0) ? 0.0 : 1.0};
    }
};

/// x = [the current from the line into the fast leg, the bus voltage].
auto circuit(double v_ac, double watts, const Corrector::Drive& drive) {
    return [=](const ColVec<2>& x, const sim::PWMOutputs<2>& on) {
        const bool   run = drive.switching;
        const Leg    fast = Leg::of(run && on.main[0], run && on.complement[0], x[0]);
        const Leg    slow = Leg::of(run && on.main[1], run && on.complement[1], -x[0]);
        const double v = clamp(v_ac, (fast.low - slow.high) * x[1], (fast.high - slow.low) * x[1]); // from leg to leg: a leg that floats holds the current at 0
        const double R = kResistance + (drive.relay ? 0.0 : kChargeResistor);
        const double i_bus = x[0] * (fast.low - slow.high); // with a current, neither leg floats
        return ColVec{(v_ac - v - (R * x[0])) / kL, (i_bus - (watts > 0.0 ? watts / x[1] : 0.0)) / kC};
    };
}

/// A run's scenario: the bus before it, and the load's power and the line's rms over time.
struct Scenario {
    double bus{};
    double end{};
    double (*load)(double t){};
    double (*line)(double t){};
};

/// The current against the line over whole cycles.
struct LineMeasure {
    double                      watts{};
    double                      power_factor{};
    double                      error{}; // [A] the largest, against the reference
    examples_power::Fundamental current{};
};

struct Run {
    // Each period: x the bus voltage, y the line's current over the period, and u the line's voltage in its middle
    sim::SimulationResult<1, 1, 1> trace{};
    std::vector<double>            reference{};    // [A] what the tick asked for
    std::vector<double>            duty{};         // of the fast leg's high side
    double                         relay_at{-1.0}; // [s] when the relay closed
    double                         ready_at{-1.0}; // [s] when the bus was at its voltage
};

Run run(const Scenario& scenario) {
    Run              out;
    Corrector        corrector; // the sketch's, in float
    Corrector::Drive now{};
    ColVec           x{0.0, scenario.bus};
    for (int k = 0; k < static_cast<int>(std::lround(scenario.end / kTs)); ++k) {
        const double t = k * kTs;
        const auto   line = [&](double at) {
            return numbers::sqrt2_v<double> * scenario.line(at) * (std::cos(line_angle(at)) + (kFifth * std::cos(5.0 * line_angle(at))));
        };
        const auto reading = [](double value, double span) { return static_cast<float>(sim::quantize(value, 2.0 * span / 4096.0, -span, span)); };
        const auto next = corrector.step({.i = reading(x[0], 50.0), .v_ac = reading(line(t), 500.0), .v_dc = reading(x[1], 500.0)});
        out.relay_at = (next.relay && out.relay_at < 0.0) ? t : out.relay_at;
        out.ready_at = (corrector.ready() && out.ready_at < 0.0) ? t : out.ready_at;

        // A diode that carries the current alone stops it at 0
        double     i_before = x[0];
        const auto diodes = [&](double /*t*/, ColVec<2>& at, const sim::PWMOutputs<2>& on) {
            if ((!now.switching || on.off(0)) && at[0] * i_before < 0.0) {
                at[0] = 0.0;
            }
            i_before = at[0];
        };
        const double middle = t + (0.5 * kTs);
        const double watts = corrector.ready() ? scenario.load(t) : 0.0;
        const auto   period = sim::simulate_pwm_period(circuit(line(middle), watts, now), x, now.duties.as<double>(), kTs, {.dead_time = kDeadTime}, diodes);
        out.trace.t.push_back(t);
        out.trace.x.push_back(ColVec{period.average[1]});
        out.trace.y.push_back(ColVec{period.average[0]});
        out.trace.u.push_back(ColVec{line(middle)});
        out.reference.push_back(static_cast<double>(corrector.current_reference()));
        out.duty.push_back(now.switching ? static_cast<double>(now.duties[0]) : 0.0);
        x = period.x;
        now = next; // the timer loads it for the next period
    }
    return out;
}

/// Over @p cycles of the line that end at @p to.
LineMeasure measure(const Run& run, double to, int cycles) {
    const auto  last = static_cast<size_t>(std::lround(to / kTs));
    const auto  first = last - static_cast<size_t>(std::lround(cycles / (kHz * kTs)));
    double      vi = 0.0;
    double      vv = 0.0;
    double      ii = 0.0;
    LineMeasure out;
    for (size_t k = first; k < last; ++k) {
        const double v = run.trace.u[k][0];
        const double i = run.trace.y[k][0];
        vi += v * i;
        vv += v * v;
        ii += i * i;
        out.error = max(out.error, std::abs(i - run.reference[k]));
    }
    out.watts = vi / static_cast<double>(last - first);
    out.power_factor = vi / std::sqrt(vv * ii);
    out.current = examples_power::fundamental(first, last, [&](size_t k) { return run.trace.y[k][0]; }, [&](size_t k) { return line_angle(run.trace.t[k] + (0.5 * kTs)); });
    return out;
}

// The scenario of the whole run, in seconds from the start into an empty bus
constexpr double kHalfLoad = 0.45;
constexpr double kFullLoad = 0.6;
constexpr double kSagOn = 0.8;
constexpr double kSagOff = 0.9;
constexpr double kLoadOff = 1.05;
constexpr double kEnd = 1.3;

} // namespace

int main() {
    fmt::print("===== Totem-pole power-factor corrector, on the switched circuit =====\n");
    fmt::print("{:.0f} V at {:.1f} Hz with {:.0f} % of fifth harmonic, bus {:.0f} V and {:.1f} mF, {:.0f} kHz\n\n", kRms, kHz, 100.0 * kFifth, kVbus, 1e3 * kC, 1e-3 / kTs);

    const auto bus_margins = design::loop_margins(kBusPlant, kBus, design::MeasurementFilter{kNotch});
    fmt::print(
        "current loop: phase margin {:.0f} deg, gain margin {:.1f} dB, crossover {:.0f} rad/s\n",
        kCurrent.margins.phase_margin, kCurrent.margins.gain_margin_db, kCurrent.margins.gain_crossover
    );
    fmt::print(
        "bus loop:     phase margin {:.0f} deg, gain margin {:.1f} dB, crossover {:.0f} rad/s\n\n",
        bus_margins.phase_margin, bus_margins.gain_margin_db, bus_margins.gain_crossover
    );

    const Run whole = run({
        .bus = 0.0,
        .end = kEnd,
        .load = [](double t) { return t < kHalfLoad ? 0.0 : (t < kFullLoad ? 1500.0 : (t < kLoadOff ? 3000.0 : 300.0)); },
        .line = [](double t) { return (t >= kSagOn && t < kSagOff) ? 0.7 * kRms : kRms; },
    });
    const Run charged = run({.bus = 380.0, .end = 0.2, .load = [](double /*t*/) { return 0.0; }, .line = [](double /*t*/) { return kRms; }});

    constexpr analysis::StateIndex kOut{0};
    constexpr size_t               kLine = 0;
    const auto                     bus = [&](const Run& r, double from, double to) { return analysis::error_info(r.trace, kOut, {from, to - kTs}, kVbus, {.error = 20.0}); };
    const auto                     most_amps = [](const Run& r, double from, double to) { return analysis::error_info(r.trace, kLine, {from, to - kTs}, 0.0).worst; };

    const double inrush = most_amps(whole, 0.0, whole.relay_at);
    const double surge = most_amps(whole, whole.relay_at, whole.relay_at + 0.02);
    const double first = bus(whole, whole.ready_at, kHalfLoad).worst;
    const double again = bus(charged, charged.ready_at, 0.2).worst;
    fmt::print(
        "from an empty bus: {:.0f} A at most through the charging resistor, {:.0f} A as the relay closes after {:.2f} s, at 400 V after {:.2f} s, {:.0f} V past it\n",
        inrush, surge, whole.relay_at, whole.ready_at, first
    );
    fmt::print("from a bus at 380 V: at 400 V after {:.2f} s, {:.0f} V past it, {:.0f} A at most\n\n", charged.ready_at, again, most_amps(charged, 0.0, 0.2));

    fmt::print("   line   | power factor | current's distortion | its phase | largest error of the current\n");
    const auto steady = [&](double to) {
        const auto m = measure(whole, to, 3);
        fmt::print(
            "  {:5.0f} W | {:12.4f} | {:18.1f} % | {:5.2f} deg | {:.2f} A, of {:.1f} A peak\n",
            m.watts, m.power_factor, 100.0 * m.current.distortion, m.current.lag, m.error, m.current.amplitude
        );
        return m;
    };
    const auto full = steady(kSagOn);
    const auto half = steady(kFullLoad);
    const auto light = steady(kEnd);

    const auto   load_on = bus(whole, kFullLoad, kSagOn);
    const auto   load_off = bus(whole, kLoadOff, kEnd);
    const auto   sag = bus(whole, kSagOn, kSagOff);
    const auto   after_sag = bus(whole, kSagOff, kLoadOff);
    const double sag_amps = most_amps(whole, kSagOn, kSagOff);
    fmt::print("\nload 1.5 to 3 kW: the bus {:.0f} V off at most, within 20 V after {:.0f} ms\n", load_on.worst, 1e3 * load_on.recovery_time);
    fmt::print(
        "line down to 70 %, at 3 kW: the bus {:.0f} V off at most, the current {:.1f} A at most, and the bus {:.0f} V off as the line is back\n",
        sag.worst, sag_amps, after_sag.worst
    );
    fmt::print("load 3 to 0.3 kW: the bus {:.0f} V off at most, within 20 V after {:.0f} ms\n", load_off.worst, 1e3 * load_off.recovery_time);

    // ----- The plots: the whole run, one period in 40, and a cycle and a half at full load --------
    sim::SimulationResult<1, 1, 1> overview;
    sim::SimulationResult<1, 1, 1> cycle;
    sim::Recorder                  record;
    for (size_t k = 0; k < whole.trace.t.size(); ++k) {
        const double t = whole.trace.t[k];
        const bool   in_cycle = t >= kSagOn - 0.032 && t < kSagOn - 0.002 && k % 2 == 0;
        if (k % 40 == 0) {
            overview.t.push_back(t);
            overview.x.push_back(whole.trace.u[k]);
            overview.y.push_back(whole.trace.y[k]);
            overview.u.push_back(whole.trace.x[k]);
        }
        if (in_cycle) {
            cycle.t.push_back(t);
            cycle.x.push_back(whole.trace.u[k]);
            cycle.y.push_back(whole.trace.y[k]);
            cycle.u.push_back(ColVec{whole.duty[k]});
            record.at(t);
            record("its error [A]", whole.trace.y[k][0] - whole.reference[k]);
        }
    }
    cycle.signals = record.take();
    plot::write_html(
        plot::plot_simulation(
            overview, "Totem-pole corrector on the switched circuit: start-up into an empty bus, load steps, and a sag of the line",
            {.names = {.x = {"line [V]"}, .y = {"line's current [A]"}, .u = {"bus [V]"}},
             .events = {{.t = whole.relay_at, .label = "relay"}, {.t = kHalfLoad, .label = "1.5 kW"}, {.t = kFullLoad, .label = "3 kW"}, {.t = kSagOn, .label = "line at 70 %"}, {.t = kSagOff, .label = "back"}, {.t = kLoadOff, .label = "0.3 kW"}},
             .time_unit = plot::TimeUnit::Milliseconds}
        ),
        "plots/power/totem_pole_pfc.html"
    );
    plot::write_html(
        plot::plot_simulation(
            cycle, "Totem-pole corrector at 3 kW: the average of each period. Every switch is off for 0.2 ms at a crossing",
            {.names = {.x = {"line [V]"}, .y = {"line's current [A]"}, .u = {"fast leg's duty"}}, .time_unit = plot::TimeUnit::Milliseconds}
        ),
        "plots/power/totem_pole_pfc_line.html"
    );
    fmt::print("\nPlots written to plots/power/totem_pole_pfc.html and totem_pole_pfc_line.html\n");

    bool       ok = true;
    const auto check = [&ok](bool cond, const char* what) {
        if (!cond) {
            fmt::print("FAIL: {}\n", what);
            ok = false;
        }
    };
    check(bus_margins.phase_margin > 50.0 && bus_margins.gain_margin_db > 10.0, "the bus loop has 50 deg and 10 dB, its notch included");
    check(whole.ready_at > 0.0 && whole.ready_at < 0.5 && first < 10.0, "an empty bus is at 400 V within 0.5 s, and passes it by less than 10 V");
    check(inrush < 16.0 && surge < 30.0, "the charging resistor holds the inrush to 16 A, and the surge as the relay closes is below 30 A");
    check(charged.ready_at > 0.0 && charged.ready_at < 0.15 && again < 10.0, "a bus at 380 V is at 400 V within 0.15 s, in step with the line first");
    check(full.power_factor > 0.999 && half.power_factor > 0.999 && light.power_factor > 0.99, "the power factor is above 0.999 from half to full load, and 0.99 at a tenth");
    check(
        full.current.distortion < 0.01 && half.current.distortion < 0.015 && light.current.distortion < 0.07,
        "the current's distortion is less than 1 % at full load, 1.5 % at half, and 7 % at a tenth, on a line with 3 %"
    );
    check(full.error < 0.05 * full.current.amplitude, "the current is within 5 % of its peak of the reference, at the crossings too");
    check(std::abs(full.watts - 3000.0) < 30.0, "the line gives the load's 3 kW, and 1 % for the losses");
    check(kVbus - load_on.worst > numbers::sqrt2_v<double> * kRms, "a load step leaves the bus above the line's peak, or the diodes would take over");
    check(load_off.worst < 50.0 && load_on.recovered && load_off.recovered, "and below 450 V, and it comes back after each");
    check(sag.worst < 30.0 && after_sag.worst < 30.0 && sag_amps < 1.03 * kAmps, "a sag to 70 % at full load moves the bus less than 30 V, with the current inside its limit");
    return ok ? 0 : 1;
}
