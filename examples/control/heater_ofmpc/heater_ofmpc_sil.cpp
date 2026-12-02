// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file heater_ofmpc_sil.cpp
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
#include <vector>

#include "damp/simulation/plot_plotly.hpp"
#include "damp/workbench.hpp"
#include "fmt/base.h"
#include "fmt/core.h"
#include "heater_ofmpc_controller.hpp"
#include "plotlypp/figure.hpp"
#include "plotlypp/layout/layout.hpp"
#include "plotlypp/traces/scatter.hpp"

using namespace damp;
using namespace damp::examples_heater_ofmpc;
using namespace damp::sim;
using plotlypp::Figure;
using plotlypp::Layout;
using plotlypp::Scatter;

namespace {

constexpr double      kDt = 0.1;           // [s] plant integration step
constexpr std::size_t kPlotEvery = 2;      // plant steps per logged sample: 0.2 s
constexpr double      kRoom = 22.0;        // [°C] the room, colder than kAmbient
constexpr double      kSetpoint = 210.0;   // [°C]
constexpr double      kFanLoss = 5.0;      // [W] part-cooling fan, unmeasured
constexpr double      kFanOn = 240.0;      // [s]
constexpr double      kEnd = 480.0;        // [s]
constexpr double      kStepDownAt = 360.0; // [s] the profile runs: setpoint 210 → 190 °C

// The dead time is one control period, so the power a law decides at one tick reaches the block
// at the next
static_assert(damp::abs(kDeadTime - kTs) < 1e-9 * kTs, "the dead time is one period");

/// The setpoint of the first pair of runs.
double held_setpoint(double /*t*/) {
    return kSetpoint;
}

/// The setpoint of the profile runs at time t.
double profile_setpoint(double t) {
    return (t < kStepDownAt) ? kSetpoint : (kSetpoint - 20.0);
}

struct Trace {
    std::vector<double> t;           ///< every kPlotEvery plant steps
    std::vector<double> temperature; ///< what the thermistor reads then
    std::vector<double> error;       ///< temperature − the setpoint then
    std::vector<double> t_tick;      ///< each control period
    std::vector<double> power;       ///< the power the law decides then, held over the period
    bool                success{false};
};

/**
 * @brief Close the loop with one law through heater_period, on its own copy of the plant
 *
 * At each tick the law is handed the setpoint now (the sketch's call) or, with @p preview, the
 * setpoint over each of the next kHorizon periods.
 */
template<typename Mpc>
Trace run(Mpc& mpc, double (*setpoint)(double), bool preview) {
    // τ Ṫ = −(T − T_room) + K (P(t − θ) − fan loss): the header's block in x = T − T_room
    const auto hotend = [](double t, const ColVec<1, double>& x, const ColVec<1, double>& p) -> ColVec<1, double> {
        const double loss = (t >= kFanOn) ? kFanLoss : 0.0;
        return (kPlant.A * x) + (kPlant.B * ColVec{p(0) - loss});
    };
    const auto thermistor = [](const ColVec<1, double>& x) -> ColVec<1, double> {
        return ColVec{x(0) + kRoom};
    };

    Trace      tr;
    double     sent = 0.0; // the power on its way to the block
    const auto tick = [&](double t, const ColVec<1, double>& y) -> ColVec<1, double> {
        const auto temperature = static_cast<float>(y(0));
        float      p = 0.0f;
        if (preview) {
            SetpointAhead ahead{};
            for (std::size_t k = 0; k < kHorizon; ++k) {
                ahead[k] = static_cast<float>(setpoint(t + (static_cast<double>(k) * kTs)));
            }
            p = heater_period(mpc, ahead, temperature);
        } else {
            p = heater_period(mpc, static_cast<float>(setpoint(t)), temperature);
        }
        tr.t_tick.push_back(t);
        tr.power.push_back(static_cast<double>(p));
        const double arrived = sent;
        sent = static_cast<double>(p);
        return ColVec{arrived};
    };

    RK4<1>          rk4;
    FixedStepSolver solver(rk4, kDt);
    const auto      sim = simulate_sampled(hotend, thermistor, tick, solver, kTs, ColVec{0.0}, {0.0, kEnd}, kPlotEvery);
    for (std::size_t i = 0; i < sim.t.size(); ++i) {
        tr.t.push_back(sim.t[i]);
        tr.temperature.push_back(sim.y[i](0));
        tr.error.push_back(sim.y[i](0) - setpoint(sim.t[i]));
    }
    tr.success = sim.success;
    return tr;
}

/// Largest excursion above the setpoint over [t0, t1).
double overshoot(const Trace& tr, double t0, double t1) {
    double worst = 0.0;
    for (std::size_t i = 0; i < tr.t.size(); ++i) {
        if (tr.t[i] >= t0 && tr.t[i] < t1) {
            worst = damp::max(worst, tr.error[i]);
        }
    }
    return worst;
}

/// Largest |error| over [t0, t1).
double worst_error(const Trace& tr, double t0, double t1) {
    double worst = 0.0;
    for (std::size_t i = 0; i < tr.t.size(); ++i) {
        if (tr.t[i] >= t0 && tr.t[i] < t1) {
            worst = damp::max(worst, damp::abs(tr.error[i]));
        }
    }
    return worst;
}

/// ∫|T − setpoint| dt over [t0, t1) [°C·s].
double integral_error(const Trace& tr, double t0, double t1) {
    double sum = 0.0;
    for (std::size_t i = 0; i + 1 < tr.t.size(); ++i) {
        if (tr.t[i] >= t0 && tr.t[i] < t1) {
            sum += damp::abs(tr.error[i]) * (tr.t[i + 1] - tr.t[i]);
        }
    }
    return sum;
}

double min_power(const Trace& tr) {
    double p = kPmax;
    for (const double pi : tr.power) {
        p = damp::min(p, pi);
    }
    return p;
}

double max_power(const Trace& tr) {
    double p = 0.0;
    for (const double pi : tr.power) {
        p = damp::max(p, pi);
    }
    return p;
}

void add_line(Figure& fig, const std::vector<double>& t, const std::vector<double>& y, const char* name, std::size_t color, int panel) {
    auto tr = Scatter().x(t).y(y).mode({Scatter::Mode::Lines}).name(name).legend(plot::panel_legend_id(panel));
    tr.line([color, panel](auto& ln) {
        ln.color(plot::panel_color(color));
        if (panel == 2) {
            ln.shape(Scatter::Line::Shape::Hv); // the power is held over each period
        }
    });
    if (panel == 2) {
        tr.xaxis("x2").yaxis("y2");
    }
    fig.addTrace(damp::move(tr));
}

/// Two runs, the temperature over the setpoint and the power below it.
void write_plot(const Trace& a, const char* a_name, const Trace& b, const char* b_name, double (*setpoint)(double), const char* title, const char* path) {
    std::vector<double> sp;
    for (const double ti : a.t) {
        sp.push_back(setpoint(ti));
    }
    Figure fig;
    add_line(fig, a.t, sp, "setpoint", 2, 1);
    add_line(fig, a.t, a.temperature, a_name, 0, 1);
    add_line(fig, b.t, b.temperature, b_name, 1, 1);
    add_line(fig, a.t_tick, a.power, a_name, 0, 2);
    add_line(fig, b.t_tick, b.power, b_name, 1, 2);
    const auto xd = plot::panel_x_domain();
    auto       layout = Layout()
                            .title([title](auto& tt) { tt.text(title); })
                            .xaxis(Layout::Xaxis().domain(xd).showticklabels(false).anchor("y"))
                            .yaxis(Layout::Yaxis().title([](auto& tt) { tt.text("T [°C]"); }).domain({0.45, 1.0}))
                            .xaxis(2, Layout::Xaxis().domain(xd).matches("x").title([](auto& tt) { tt.text("Time (s)"); }).anchor("y2"))
                            .yaxis(2, Layout::Yaxis().title([](auto& tt) { tt.text("P [W]"); }).domain({0.0, 0.40}))
                            .legend(plot::panel_legend(1.0))
                            .legend(2, plot::panel_legend(0.40))
                            .height(800);
    fig.setLayout(damp::move(layout));
    plot::write_html(fig, path);
    fmt::print("Plot written to {}\n", path);
}

} // namespace

// The same design blind to the dead time: the same call without the InputDelay
static constexpr auto naive_law = design::mpc<kHorizon, 4>(kPlant, kTs, kWeights, kLimits, kNoise, design::InputDisturbance{});

int main() {
    fmt::print("===== Hotend, offset-free MPC through a one-period dead time (host SIL) =====\n\n");
    Law<kLaw, float>      aware_mpc; // the sketch's law
    Law<naive_law, float> naive_mpc;
    const Trace           aware = run(aware_mpc, held_setpoint, false);
    const Trace           naive = run(naive_mpc, held_setpoint, false);

    fmt::print("                  heat-up overshoot   worst |e| after fan   last-minute |e|   power range\n");
    const auto row = [](const char* name, const Trace& tr) {
        fmt::print(
            "{:<16}  {:14.2f} °C  {:17.2f} °C  {:13.3f} °C   {:4.1f} … {:4.1f} W\n",
            name,
            overshoot(tr, 0.0, kFanOn),
            worst_error(tr, kFanOn, kEnd),
            worst_error(tr, kEnd - 60.0, kEnd),
            min_power(tr),
            max_power(tr)
        );
    };
    row("delayed model", aware);
    row("ignoring delay", naive);
    write_plot(aware, "MPC on the delayed model", naive, "MPC ignoring the delay", held_setpoint, "Hotend, 5 s dead time: offset-free MPC with and without the delay in its model", "plots/control/heater_ofmpc.html");

    // The profile runs: the sketch's MPC, told about the step down or not
    Law<kLaw, float> preview_mpc;
    Law<kLaw, float> held_mpc;
    const Trace      with = run(preview_mpc, profile_setpoint, true);
    const Trace      without = run(held_mpc, profile_setpoint, false);
    const double     err_with = integral_error(with, kStepDownAt - 60.0, kEnd);
    const double     err_without = integral_error(without, kStepDownAt - 60.0, kEnd);
    fmt::print("\nSetpoint 210 → 190 °C at 360 s, ∫|e| dt over 300 … 480 s:  known 60 s ahead {:6.1f} °C·s   held {:6.1f} °C·s\n", err_with, err_without);
    write_plot(with, "setpoint known 60 s ahead", without, "setpoint held", profile_setpoint, "Hotend, 210 → 190 °C at 360 s: offset-free MPC with and without the setpoint known over its horizon", "plots/control/heater_ofmpc_preview.html");

    bool       ok = true;
    const auto check = [&ok](bool cond, const char* what) {
        if (!cond) {
            fmt::print("FAIL: {}\n", what);
            ok = false;
        }
    };
    check(aware.success && naive.success && with.success && without.success, "every simulation reaches the end");
    // The limits are rows of the QP, so neither law leaves them.
    check(min_power(aware) >= 0.0 && max_power(aware) <= kPmax, "heater power stays within 0 … Pmax");
    check(min_power(naive) >= 0.0 && max_power(naive) <= kPmax, "heater power stays within 0 … Pmax (no-delay law)");
    // With the dead time in the model the MPC stops heating before the thermistor has seen the
    // heat already sent, and its loop, the LQG's, has no pole on the negative axis to ring with:
    // the heat-up ends below the thermistor's σ = 0.1 °C. The 3 °C colder room is the disturbance
    // estimate's, taken up during the 45 s at full power.
    check(overshoot(aware, 0.0, kFanOn) < 0.1, "the delay-aware MPC's heat-up overshoots by less than 0.1 °C");
    // Blind to the delay, the MPC heats on through the period it cannot see: near 210 °C, full
    // power still raises the block by K·Pmax/τ − x/τ ≈ 1.7 °C/s, about 8 °C over the 5 s.
    check(overshoot(naive, 0.0, kFanOn) > 2.0, "ignoring the delay overshoots the heat-up by more than 2 °C");
    // The fan starts as a reading is taken: the law sees it a period later and its answer reaches
    // the block after the dead time. Until then the block falls toward 5 W·K = 30 °C lower on its
    // own time constant, 8.5 °C over those 10 s, which no law can prevent; answering at its first
    // reading, the MPC holds the dip within 0.5 °C of that.
    const double dip = kGain * kFanLoss * (1.0 - damp::exp(-(kTs + kDeadTime) / kTau));
    check(worst_error(aware, kFanOn, kEnd) < dip + 0.5, "the dip under the fan stays within 0.5 °C of what the block loses before any answer reaches it");
    check(worst_error(aware, kEnd - 60.0, kEnd) < 0.1, "the delay-aware MPC holds the setpoint without offset under the fan");
    // Held, the law learns of the step at 360 s and its answer reaches the block 5 s later: the
    // dead time alone costs 20 °C × 5 s = 100 °C·s, on top of the block's cooling ramp. Told ahead,
    // the MPC centres that ramp on the step, and only the ramp is left.
    check(err_with < 0.5 * err_without, "the setpoint known ahead cuts the error over the step down by more than half");
    check(worst_error(with, kEnd - 60.0, kEnd) < 0.1, "and lands on the new setpoint");
    return ok ? 0 : 1;
}
