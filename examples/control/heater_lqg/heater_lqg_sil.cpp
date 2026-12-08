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
 * start to 210 °C. Host only. Flashable path: heater_lqg_sketch.cpp + heater_lqg_controller.hpp.
 *
 * Plot: examples/plots/control/heater_lqg.html (the temperature over the setpoint; the power
 * and the law's disturbance estimate d̂ below it).
 */

#include <cstddef>
#include <vector>

#include "damp/simulation/plot_plotly.hpp"
#include "damp/workbench.hpp"
#include "fmt/base.h"
#include "fmt/core.h"
#include "heater_lqg_controller.hpp"
#include "plotlypp/figure.hpp"
#include "plotlypp/layout/layout.hpp"
#include "plotlypp/traces/scatter.hpp"

using namespace damp;
using namespace damp::examples_heater_lqg;
using namespace damp::sim;
using plotlypp::Figure;
using plotlypp::Layout;
using plotlypp::Scatter;

// The same law as the sketch: the design's LQG with a disturbance model in float
static constinit Law<kLaw, float> law;

namespace {

constexpr double kRoom = 22.0;      // [°C] colder than the controller assumes
constexpr double kSetpoint = 210.0; // [°C]
constexpr double kFanLoss = 5.0;    // [W] unmeasured, from kFanOn
constexpr double kFanOn = 240.0;    // [s]
constexpr double kEnd = 480.0;      // [s]

// The dead time is one control period, so the power the law decides at one tick reaches the block
// at the next
static_assert(damp::abs(kDeadTime - kTs) < 1e-9 * kTs, "the dead time is one period");

/// One line in panel 1 (temperature) or 2 (power); a power is held over each period.
void add_line(Figure& fig, const std::vector<double>& t, const std::vector<double>& y, const char* name, size_t color, int panel, bool held) {
    auto tr = Scatter().x(t).y(y).mode({Scatter::Mode::Lines}).name(name).legend(plot::panel_legend_id(panel));
    tr.line([color, held](auto& ln) {
        ln.color(plot::panel_color(color));
        if (held) {
            ln.shape(Scatter::Line::Shape::Hv);
        }
    });
    if (panel == 2) {
        tr.xaxis("x2").yaxis("y2");
    }
    fig.addTrace(damp::move(tr));
}

} // namespace

int main() {
    fmt::print("===== Hotend, 5 s dead time: LQG with a disturbance model, its power limit in the design (host SIL) =====\n\n");

    // τ Ṫ = −(T − T_room) + K (P(t − θ) − fan loss): the header's block in x = T − T_room, the fan
    // a heat loss at the heater's input that nothing measures
    const auto hotend = [](double t, const ColVec<1, double>& x, const ColVec<1, double>& p) -> ColVec<1, double> {
        const double loss = (t >= kFanOn) ? kFanLoss : 0.0;
        return (kPlant.A * x) + (kPlant.B * ColVec{p(0) - loss});
    };
    const auto thermistor = [](const ColVec<1, double>& x) -> ColVec<1, double> {
        return ColVec{x(0) + kRoom};
    };

    double              sent = 0.0; // the power on its way to the block
    double              p_min = kPmax;
    double              p_max = 0.0;
    std::vector<double> t_tick;
    std::vector<double> power;
    std::vector<double> d_hat; // the law's disturbance estimate [W], at the heater's input
    const auto          tick = [&](double t, const ColVec<1, double>& y) -> ColVec<1, double> {
        const auto p = static_cast<double>(heater_period(law, static_cast<float>(kSetpoint), static_cast<float>(y(0))));
        p_min = damp::min(p_min, p);
        p_max = damp::max(p_max, p);
        t_tick.push_back(t);
        power.push_back(p);
        d_hat.push_back(static_cast<double>(law.disturbance_estimate()(0)));
        const double arrived = sent;
        sent = p;
        return ColVec{arrived};
    };

    RK4<1>          rk4;
    FixedStepSolver solver(rk4, 0.1);
    const auto      sim = simulate_sampled(hotend, thermistor, tick, solver, kTs, ColVec{0.0}, {0.0, kEnd});

    double overshoot = 0.0;
    double worst_after_fan = 0.0;
    double worst_last_minute = 0.0;
    for (size_t i = 0; i < sim.y.size(); ++i) {
        const double e = sim.y[i](0) - kSetpoint;
        if (sim.t[i] < kFanOn) {
            overshoot = damp::max(overshoot, e);
        } else {
            worst_after_fan = damp::max(worst_after_fan, damp::abs(e));
        }
        if (sim.t[i] >= kEnd - 60.0) {
            worst_last_minute = damp::max(worst_last_minute, damp::abs(e));
        }
    }
    fmt::print("heat-up overshoot {:.2f} °C   worst |e| after the fan {:.2f} °C   last-minute |e| {:.3f} °C   power {:.1f} … {:.1f} W\n", overshoot, worst_after_fan, worst_last_minute, p_min, p_max);

    std::vector<double> t;
    std::vector<double> temperature;
    std::vector<double> setpoint;
    for (size_t i = 0; i < sim.y.size(); ++i) {
        t.push_back(sim.t[i]);
        temperature.push_back(sim.y[i](0));
        setpoint.push_back(kSetpoint);
    }
    Figure fig;
    add_line(fig, t, setpoint, "setpoint", 2, 1, false);
    add_line(fig, t, temperature, "thermistor", 0, 1, false);
    add_line(fig, t_tick, power, "heater power P", 0, 2, true);
    add_line(fig, t_tick, d_hat, "disturbance estimate d̂", 1, 2, true);
    const auto xd = plot::panel_x_domain();
    auto       layout = Layout()
                            .title([](auto& tt) { tt.text("Hotend, 5 s dead time: LQG with a disturbance model from a cold start, a 5 W fan from 240 s"); })
                            .xaxis(Layout::Xaxis().domain(xd).showticklabels(false).anchor("y"))
                            .yaxis(Layout::Yaxis().title([](auto& tt) { tt.text("T [°C]"); }).domain({0.45, 1.0}))
                            .xaxis(2, Layout::Xaxis().domain(xd).matches("x").title([](auto& tt) { tt.text("Time (s)"); }).anchor("y2"))
                            .yaxis(2, Layout::Yaxis().title([](auto& tt) { tt.text("P, d̂ [W]"); }).domain({0.0, 0.40}))
                            .legend(plot::panel_legend(1.0))
                            .legend(2, plot::panel_legend(0.40))
                            .height(800);
    fig.setLayout(damp::move(layout));
    plot::write_html(fig, "plots/control/heater_lqg.html");
    fmt::print("Plot written to plots/control/heater_lqg.html\n");

    bool       ok = true;
    const auto check = [&ok](bool cond, const char* what) {
        if (!cond) {
            fmt::print("FAIL: {}\n", what);
            ok = false;
        }
    };
    check(sim.success, "the simulation reaches the end");
    // The rise from 22 °C asks far more than 40 W: the law holds the heater at its limit, and the
    // limit is the design's, so the power never leaves 0 … Pmax.
    check(p_max >= kPmax - 1e-3, "the heat-up drives the heater to full power");
    check(p_min >= 0.0 && p_max <= kPmax + 1e-5, "the power stays within the design's 0 … Pmax");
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
    check(worst_after_fan < dip + 0.5, "the dip under the fan stays within 0.5 °C of what the block loses before any answer reaches it");
    // The disturbance estimate takes up the 5 W, and the target holds 210 °C under it: offset-free.
    check(worst_last_minute < 0.1, "no offset remains under the fan in the last minute (to the thermistor's 0.1 °C)");
    return ok ? 0 : 1;
}
