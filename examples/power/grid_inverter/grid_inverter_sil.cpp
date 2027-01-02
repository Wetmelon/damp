// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file grid_inverter_sil.cpp
 * @brief Three-level grid inverter — host SIL: the T-type legs switched, with their dead time and their diodes, under the sketch's tick
 *
 * The circuit is integrated from one edge of the PWM to the next: a leg whose switches are both off in the dead time follows the
 * sign of its current. An auxiliary supply draws from the lower half of the bus, and the module's losses are 10 % more than the
 * tick's model of them. Each period samples at its start, through a 12-bit ADC, and runs the duties that the tick before gave.
 * The run is repeated without the dead time's correction, and without the midpoint's balancing, to show what each does.
 * Host only. Flashable path: grid_inverter_sketch.cpp + grid_inverter_controller.hpp.
 *
 * Plots: examples/plots/power/grid_inverter.html, and grid_inverter_dead_time.html, a phase's current with and without the correction
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

#include "../fundamental.hpp"
#include "damp/simulation/plot_plotly.hpp"
#include "damp/workbench.hpp"
#include "fmt/base.h"
#include "fmt/core.h"
#include "grid_inverter_controller.hpp"

using namespace damp;
using namespace damp::examples_grid_inverter;

namespace {

constexpr double kPi = numbers::pi_v<double>;

// What the design does not know
constexpr double kHz = 50.1;       // [Hz] of the grid
constexpr double kPeak = 325.0;    // [V] of its phases
constexpr double kHalfC = 1e-3;    // [F] of each half of the bus
constexpr double kAuxiliary = 0.5; // [A] drawn from the midpoint to the negative rail
constexpr double kDeadTime = 1e-6; // [s]
constexpr double kMoreLoss = 1.1;  // the module's losses over the tick's model of them
constexpr double kCool = 80.0;     // [°C] the case ...
constexpr double kHot = 115.0;     // ... and once its fan has stopped: in 0.1 s here, where a heatsink takes minutes

// The scenario, in seconds
constexpr double kLight = 0.1;
constexpr double kFull = 0.2;
constexpr double kReactive = 0.3;
constexpr double kFanStops = 0.4;
constexpr double kEnd = 0.8;

DirectQuadrature<float> asked_at(double t) {
    if (t < kLight) {
        return {};
    }
    return {.d = t < kFull ? 10.0f : 30.0f, .q = (t >= kReactive && t < kFanStops) ? 20.0f : 0.0f};
}
double case_at(double t) {
    return kCool + ((kHot - kCool) * clamp((t - kFanStops) / 0.1, 0.0, 1.0));
}

/// The grid's phase: where phase a's voltage peaks, it is 0.
double grid_angle(double t) {
    return (2.0 * kPi * kHz * t) + 0.5;
}
ColVec<3> grid_at(double t) {
    return inverse_clarke_transform(AlphaBeta<double>{.alpha = kPeak * std::cos(grid_angle(t)), .beta = kPeak * std::sin(grid_angle(t))});
}

enum class Level {
    negative, ///< the negative rail
    middle,
    positive, ///< the positive rail
};

/**
 * Where leg @p k of the three ties its output. S1 and S4 go to the rails. Of the pair at the midpoint S2 takes a current out of the
 * leg and S3 one into it, so with one of the two alone the other direction goes through the diode of S1 or of S4.
 */
Level leg_level(const sim::PWMOutputs<6>& on, size_t k, double i) {
    const bool s1 = on.main[k];
    const bool s2 = on.main[3 + k];
    const bool s3 = on.complement[k];
    const bool s4 = on.complement[3 + k];
    if (s1 || s4) {
        return s1 ? Level::positive : Level::negative;
    }
    if (i > 0.0) {
        return s2 ? Level::middle : Level::negative;
    }
    return s3 ? Level::middle : Level::positive;
}

/// x = [the three currents out of the legs, the midpoint's voltage from the negative rail], on a stiff bus.
auto circuit(const ColVec<3>& grid) {
    return [grid](const ColVec<4>& x, const sim::PWMOutputs<6>& on) {
        ColVec<3> v{};
        double    i_mid = kAuxiliary;
        for (size_t k = 0; k < 3; ++k) {
            const Level level = leg_level(on, k, x[k]);
            v[k] = level == Level::positive ? kVdc : (level == Level::middle ? x[3] : 0.0);
            i_mid += level == Level::middle ? x[k] : 0.0;
        }
        const double neutral = (v[0] + v[1] + v[2] - grid[0] - grid[1] - grid[2]) / 3.0; // where the three currents add up to 0
        ColVec<4>    rate{};
        for (size_t k = 0; k < 3; ++k) {
            rate[k] = (v[k] - neutral - grid[k] - (kR * x[k])) / kL;
        }
        rate[3] = -i_mid / (2.0 * kHalfC); // the bus is stiff, so the two halves share it
        return rate;
    };
}

struct Run {
    // Each period's average: y the current in the grid's frame, and u the midpoint from half the bus
    sim::SimulationResult<1, 1, 2> trace{};
    std::vector<ColVec<3>>         phases{};   // [A]
    std::vector<double>            limit{};    // [A] of the tick
    std::vector<double>            estimate{}; // [°C] the tick's, of the junction
    std::vector<double>            junction{}; // [°C] the module's
};

Run run(const power::ThreeLevelLegs<3>& legs = kLegs) {
    GridInverter inverter(legs); // the sketch's, in float
    const auto   tick = [&](double t, const ColVec<4>& x) {
        const auto                   amps = [](double i) { return sim::quantize(i, 120.0 / 4096.0, -60.0, 60.0); };
        const auto                   volts = [](double v, double least) { return sim::quantize(v, 1000.0 / 4096.0, least, least + 1000.0); };
        const auto                   grid = grid_at(t);
        const GridInverter::Readings y{
            .v_grid = ColVec{volts(grid[0], -500.0), volts(grid[1], -500.0), volts(grid[2], -500.0)}.as<float>(),
            .i = ColVec{amps(x[0]), amps(x[1]), amps(x[2])}.as<float>(),
            .v_dc = static_cast<float>(volts(kVdc, 0.0)),
            .v_mid = static_cast<float>(volts(x[3], 0.0)),
            .t_case = static_cast<float>(case_at(t)),
        };
        return inverter.step(asked_at(t), y).duties.as<double>();
    };

    Run        out;
    ColVec     x{0.0, 0.0, 0.0, (0.5 * kVdc) - 20.0}; // the midpoint starts 20 V low
    auto       duties = tick(0.0, x);                 // the gates turn on with the first duties
    const auto network = *discretize(*kNetwork, kTs, DiscretizationMethod::ZOH);
    ColVec     rise{0.0, 0.0};
    double     junction = kCool;
    for (int k = 1; k < static_cast<int>(std::lround(kEnd / kTs)); ++k) {
        const double t = k * kTs;
        const double middle = t + (0.5 * kTs);
        const auto   next = tick(t, x);
        const auto   period = sim::simulate_pwm_period(circuit(grid_at(middle)), x, duties, kTs, {.dead_time = kDeadTime});
        x = period.x;
        duties = next; // the timers load them for the next period

        // The module's own temperature, from the current that it carried
        const ColVec<3> i{period.average[0], period.average[1], period.average[2]};
        const auto      i_dq = clarke_park_transform(i, grid_angle(middle));
        const auto      amps_rms = static_cast<float>(i_dq.abs() / numbers::sqrt2_v<double>);
        const double    watts = kMoreLoss * static_cast<double>(kLoss.loss(amps_rms, static_cast<float>(0.5 * kVdc), static_cast<float>(junction)));
        rise = (network.A * rise) + (network.B * watts);
        junction = case_at(t) + (network.C * rise)[0];

        out.trace.t.push_back(t);
        out.trace.y.push_back(ColVec{i_dq.d, i_dq.q});
        out.trace.u.push_back(ColVec{period.average[3] - (0.5 * kVdc)});
        out.phases.push_back(i);
        out.limit.push_back(static_cast<double>(inverter.current_limit()));
        out.estimate.push_back(static_cast<double>(inverter.junction_temperature()));
        out.junction.push_back(junction);
    }
    return out;
}

constexpr auto kCycles = static_cast<size_t>(3.0 / (kHz * kTs)); // periods in three cycles of the grid

/// Phase a's current over the last three cycles before @p to.
examples_power::Fundamental phase_current(const Run& run, double to) {
    const auto last = static_cast<size_t>(std::lround(to / kTs)) - 1;
    return examples_power::fundamental(last - kCycles, last, [&](size_t k) { return run.phases[k][0]; }, [&](size_t k) { return grid_angle(run.trace.t[k] + (0.5 * kTs)); });
}

/// The midpoint from half the bus at the end of the grid's cycle before @p t, averaged over that cycle: its ripple is at three times the grid's frequency.
double midpoint_before(const Run& run, double t) {
    const auto last = static_cast<size_t>(std::lround(t / kTs)) - 1;
    const auto n = kCycles / 3;
    double     sum = 0.0;
    for (size_t k = last - n; k < last; ++k) {
        sum += run.trace.u[k][0];
    }
    return sum / static_cast<double>(n);
}

} // namespace

int main() {
    fmt::print("===== Three-level grid inverter, on the switched circuit =====\n");
    fmt::print(
        "current loops: phase margin {:.0f} deg, gain margin {:.1f} dB, crossover {:.0f} rad/s\n",
        kCurrent.margins.phase_margin, kCurrent.margins.gain_margin_db, kCurrent.margins.gain_crossover
    );

    const Run deployed = run();
    auto      legs = kLegs;
    legs.dead_time = {};
    const Run uncorrected = run(legs);
    legs = kLegs;
    legs.balance = {};
    const Run unbalanced = run(legs);

    // ----- What it did --------
    const auto   step = analysis::step_info(deployed.trace, 0, {kFull, kReactive - kTs}, 30.0);
    const double q_moved = analysis::error_info(deployed.trace, 1, {kFull, kReactive - kTs}, 0.0).worst;
    const double d_moved = analysis::error_info(deployed.trace, 0, {kReactive, kFanStops - kTs}, 30.0).worst;
    fmt::print(
        "active current 10 to 30 A: within 2 % after {:.2f} ms, overshoot {:.0f} %, and the reactive current {:.1f} A off at most\n",
        1e3 * step.settling_time, step.overshoot, q_moved
    );
    fmt::print("reactive current 0 to 20 A: the active current {:.1f} A off at most\n", d_moved);

    const auto light = phase_current(deployed, kFull);
    const auto full = phase_current(deployed, kReactive);
    const auto light_without = phase_current(uncorrected, kFull);
    const auto full_without = phase_current(uncorrected, kReactive);
    fmt::print("\n  distortion of a phase's current | at 10 A | at 30 A\n");
    fmt::print("  with the dead time corrected     | {:5.2f} % | {:5.2f} %\n", 100.0 * light.distortion, 100.0 * full.distortion);
    fmt::print("  without                          | {:5.2f} % | {:5.2f} %\n", 100.0 * light_without.distortion, 100.0 * full_without.distortion);
    fmt::print("  at 30 A it is {:.2f} deg off the grid's voltage\n", std::abs(full.lag));

    fmt::print("\n  midpoint from half the bus | at the start | after 0.1 s, no current | at 10 A | at 30 A | at the end\n");
    for (const auto& [name, r] : {std::pair{"balanced", &deployed}, {"not balanced", &unbalanced}}) {
        fmt::print(
            "  {:26} | {:10.0f} V | {:21.0f} V | {:5.0f} V | {:5.0f} V | {:8.0f} V\n",
            name, r->trace.u.front()[0], midpoint_before(*r, kLight), midpoint_before(*r, kFull), midpoint_before(*r, kReactive), midpoint_before(*r, kEnd)
        );
    }

    const double hottest = *std::max_element(deployed.junction.begin(), deployed.junction.end());
    double       misread = 0.0; // the estimate against the module's own junction
    for (size_t k = 0; k < deployed.junction.size(); ++k) {
        misread = max(misread, std::abs(deployed.junction[k] - deployed.estimate[k]));
    }
    const double left = deployed.trace.y.back()[0];
    const double allowed = deployed.limit.back();
    fmt::print(
        "\nthe case from {:.0f} to {:.0f} degC: the current comes down to {:.1f} A, and the junction holds at {:.0f} degC, {:.0f} at most\n",
        kCool, kHot, left, deployed.junction.back(), hottest
    );
    fmt::print("the estimate is {:.1f} K off at most, as the losses are 10 % more than its model\n", misread);

    // ----- The plots: the whole run, one period in ten, and a phase's current at 10 A --------
    sim::SimulationResult<1, 1, 2> overview;
    sim::Recorder                  record;
    for (size_t k = 0; k < deployed.trace.t.size(); k += 10) {
        const double t = deployed.trace.t[k];
        overview.t.push_back(t);
        overview.y.push_back(deployed.trace.y[k]);
        overview.u.push_back(deployed.trace.u[k]);
        record.at(t);
        record("limit [A]", deployed.limit[k]);
        record("without balancing [V]", unbalanced.trace.u[k][0]);
        record("junction [°C]", deployed.junction[k]);
        record("as estimated [°C]", deployed.estimate[k]);
        record("case [°C]", case_at(t));
    }
    overview.signals = record.take();
    plot::write_html(
        plot::plot_simulation(
            overview, "Three-level grid inverter on the switched circuit",
            {.names = {.y = {"active [A]", "reactive [A]"}, .u = {"midpoint [V]"}},
             .on_outputs = {"limit [A]"},
             .on_inputs = {"without balancing [V]"},
             .events = {{.t = kLight, .label = "10 A"}, {.t = kFull, .label = "30 A"}, {.t = kReactive, .label = "and 20 A reactive"}, {.t = kFanStops, .label = "the fan stops"}},
             .time_unit = plot::TimeUnit::Milliseconds}
        ),
        "plots/power/grid_inverter.html"
    );
    const auto phase = [](const Run& r) { // x what is not the fundamental, and y the current
        const auto                     f = phase_current(r, kFull);
        const auto                     last = static_cast<size_t>(std::lround(kFull / kTs)) - 1;
        sim::SimulationResult<1, 1, 1> out;
        for (size_t k = last - (kCycles / 2); k < last; ++k) {
            const double angle = grid_angle(r.trace.t[k] + (0.5 * kTs)) - (f.lag * kPi / 180.0);
            out.t.push_back(r.trace.t[k]);
            out.x.push_back(ColVec{r.phases[k][0]});
            out.y.push_back(ColVec{r.phases[k][0] - (f.amplitude * std::cos(angle))});
        }
        return out;
    };
    plot::write_html(
        plot::plot_simulation(
            {sim::Case{"corrected", phase(deployed)}, sim::Case{"not corrected", phase(uncorrected)}}, "Three-level grid inverter at 10 A: what the dead time leaves in a phase's current",
            {.names = {.x = {"phase a [A]"}, .y = {"less its fundamental [A]"}}, .time_unit = plot::TimeUnit::Milliseconds}
        ),
        "plots/power/grid_inverter_dead_time.html"
    );
    fmt::print("\nPlots written to plots/power/grid_inverter.html and grid_inverter_dead_time.html\n");

    bool       ok = true;
    const auto check = [&ok](bool cond, const char* what) {
        if (!cond) {
            fmt::print("FAIL: {}\n", what);
            ok = false;
        }
    };
    check(step.settling_time < 3e-3 && step.overshoot < 10.0, "a step of 20 A settles within 3 ms, and overshoots less than 10 %");
    check(q_moved < 1.5 && d_moved < 0.7, "a step of 20 A moves the other axis little, 1.5 A at most and 0.7 A, as the coupling is ahead of the loops and the command turned to where it acts");
    check(full.distortion < 0.005 && light.distortion < 0.015, "the distortion is less than 0.5 % at 30 A, and 1.5 % at 10 A");
    check(
        full.distortion < 0.5 * full_without.distortion && light.distortion < 0.7 * light_without.distortion,
        "the correction of the dead time takes half of it at 30 A, and a third at 10 A"
    );
    check(std::abs(full.lag) < 0.2, "the current is in phase with the grid's voltage, to 0.2 deg");
    check(
        std::abs(midpoint_before(deployed, kFull)) < 8.0 && std::abs(midpoint_before(deployed, kReactive)) < 5.0 && std::abs(midpoint_before(deployed, kEnd)) < 5.0,
        "the midpoint is within 8 V of half the bus at 10 A, and 5 V from 20 A on, with a load on one half"
    );
    check(std::abs(midpoint_before(unbalanced, kEnd)) > 50.0, "and more than 50 V off without the balancing");
    check(hottest < 150.0 && misread < 6.0, "the junction stays below 150 degC, and the estimate within 6 K of it");
    check(allowed < 25.0 && std::abs(left - allowed) < 0.5, "because the current comes down with the limit, to 0.5 A");
    return ok ? 0 : 1;
}
