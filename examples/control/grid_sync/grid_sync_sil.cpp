// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file grid_sync_sil.cpp
 * @brief Grid-tied converter — host SIL: the filter inductors on a grid that drifts and jumps in phase, under the sketch's tick
 *
 * The grid runs at 50.3 Hz, 40° from where the PLL starts. Each period the sketch's tick, the
 * header's GridCurrentLoop in float, reads the phase voltages and currents, and its phase voltages act
 * over the next period. The inductors are integrated exactly over 20 steps a period, against the
 * grid's voltage at each. The current steps to 10 A at 0.2 s, and the grid's phase jumps 20° at 0.4 s.
 * The SIL measures the current in the grid's own frame, from the true phase, and checks the PLL's
 * phase, the current's step, and its power factor against their bands.
 * Host only. Flashable path: grid_sync_sketch.cpp + grid_sync_controller.hpp.
 *
 * Plot: examples/plots/control/grid_sync.html
 */

#include <algorithm>
#include <cmath>
#include <vector>

#include "damp/control.hpp"
#include "damp/simulation/plot_plotly.hpp"
#include "fmt/base.h"
#include "fmt/core.h"
#include "grid_sync_controller.hpp"
#include "plotlypp/figure.hpp"
#include "plotlypp/layout/layout.hpp"
#include "plotlypp/traces/scatter.hpp"

using namespace damp;
using namespace damp::examples_grid_sync;

namespace {

// The scenario
constexpr double kPi = numbers::pi_v<double>;
constexpr double kGridActualHz = 50.3;             // [Hz] the grid's frequency, off nominal
constexpr double kStartAngle = 40.0 * kPi / 180.0; // [rad] where the grid is when the PLL starts at 0
constexpr double kJump = 20.0 * kPi / 180.0;       // [rad] the grid's phase jump
constexpr double kStepTime = 0.2;                  // [s] the current steps from 0 to 10 A
constexpr double kJumpTime = 0.4;                  // [s]
constexpr double kEnd = 0.7;                       // [s]
constexpr double kId = 10.0;                       // [A] the active current after the step
constexpr int    kSubsteps = 20;                   // the inductors' steps a period

/// The grid's phase at @p t [s]: the angle of phase a's voltage, A·cos(angle)
[[nodiscard]] double grid_angle(double t) {
    return kStartAngle + (2.0 * kPi * kGridActualHz * t) + ((t >= kJumpTime) ? kJump : 0.0);
}

[[nodiscard]] double wrapped(double angle) {
    return std::remainder(angle, 2.0 * kPi);
}

struct Log {
    std::vector<double> t_ms, id, iq, id_ref, phase_error_deg; // at each sample: the current in the grid's frame, its reference, the PLL's error
};

} // namespace

int main() {
    fmt::print("===== Grid-tied converter: PLL, currents in the grid's frame, PI each axis =====\n");
    fmt::print("grid {:.0f} V peak at {:.1f} Hz (nominal {:.0f}), L = {:.1f} mH, R = {:.2f} ohm, fs = {:.0f} kHz\n\n", kGridPeak, kGridActualHz, kGridHz, kL * 1e3, kR, 1e-3 / kTs);

    GridCurrentLoop converter; // the sketch's tick, in float

    // The inductors in αβ, L di/dt = v_bridge − v_grid − R i, exact over a substep h
    const double h = kTs / kSubsteps;
    const double a = std::exp(-kR * h / kL);
    const double b = (1.0 - a) / kR;

    AlphaBeta<double> i{};     // [A] the filter's current, out of the bridge into the grid
    AlphaBeta<double> v_now{}; // [V] the bridge's voltage over this period: the last tick's command
    Log               log;
    double            worst_locked_error = 0.0; // [rad] the PLL's phase against the grid's, at the samples it is locked at
    double            peak_after_jump = 0.0;    // [A] the current's magnitude after the jump
    double            rise_ms = -1.0;           // [ms] to 98 % of the step
    double            peak_id = 0.0;            // [A] in the step's window
    double            id_before_jump = 0.0, iq_before_jump = 0.0, error_before_step = 0.0;

    const auto n = static_cast<int>(std::lround(kEnd / kTs));
    for (int k = 0; k <= n; ++k) {
        const double t = k * kTs;
        const double angle = grid_angle(t);

        // The sample: the grid's phase voltages and the filter's phase currents, at t
        const ColVec<3, double> v_abc{kGridPeak * std::cos(angle), kGridPeak * std::cos(angle - (2.0 * kPi / 3.0)), kGridPeak * std::cos(angle + (2.0 * kPi / 3.0))};
        const ColVec<3, double> i_abc = inverse_clarke_transform(i);
        const double            id_ref = (t >= kStepTime) ? kId : 0.0;

        // The sketch's tick: what it computes now, the bridge makes over the next period
        const ColVec<3, float> command = converter.step(v_abc.as<float>(), i_abc.as<float>(), DirectQuadrature<float>{.d = static_cast<float>(id_ref), .q = 0.0f});

        // What the SIL measures, from the true phase: the current in the grid's own frame, and the PLL's error
        const auto   i_true = park_transform(i, angle);
        const double error = wrapped(static_cast<double>(converter.pll().phase().to_radians()) - angle);
        log.t_ms.push_back(t * 1e3);
        log.id.push_back(i_true.d);
        log.iq.push_back(i_true.q);
        log.id_ref.push_back(id_ref);
        log.phase_error_deg.push_back(error * 180.0 / kPi);
        if ((t > kStepTime && t < kJumpTime) || t > kJumpTime + 0.2) { // 0.2 s after the PLL starts, or the jump
            worst_locked_error = std::max(worst_locked_error, std::abs(error));
        }
        if (k == static_cast<int>(std::lround(kStepTime / kTs)) - 1) {
            error_before_step = error;
        }
        if (t >= kStepTime && t < kStepTime + 0.05) {
            peak_id = std::max(peak_id, i_true.d);
            if (rise_ms < 0.0 && i_true.d >= 0.98 * kId) {
                rise_ms = (t - kStepTime) * 1e3;
            }
        }
        if (k == static_cast<int>(std::lround(kJumpTime / kTs)) - 1) {
            id_before_jump = i_true.d;
            iq_before_jump = i_true.q;
        }
        if (t >= kJumpTime) {
            peak_after_jump = std::max(peak_after_jump, i_true.abs());
        }

        // Over the period: the bridge holds the last tick's command, and the grid's voltage turns
        for (int s = 0; s < kSubsteps; ++s) {
            const double ts = t + ((s + 0.5) * h);
            const double grid = grid_angle(ts);
            i.alpha = (a * i.alpha) + (b * (v_now.alpha - (kGridPeak * std::cos(grid))));
            i.beta = (a * i.beta) + (b * (v_now.beta - (kGridPeak * std::sin(grid))));
        }
        v_now = clarke_transform(command.as<double>());
    }

    const auto   end_current = park_transform(i, grid_angle((n + 1) * kTs)); // the state the last period left, a period after the last sample
    const double end_frequency = static_cast<double>(converter.pll().frequency());

    fmt::print("  PLL: phase error {:.2e} rad when the current steps, worst {:.2e} rad while locked; f = {:.4f} Hz at the end\n", error_before_step, worst_locked_error, end_frequency);
    fmt::print("  Current step to {:.0f} A: 98 % in {:.2f} ms, peak {:.2f} A\n", kId, rise_ms, peak_id);
    fmt::print("  Before the jump: id = {:.3f} A, iq = {:.3f} A (power factor {:.5f})\n", id_before_jump, iq_before_jump, id_before_jump / std::hypot(id_before_jump, iq_before_jump));
    fmt::print("  After a {:.0f} deg jump: peak |i| = {:.2f} A; at the end id = {:.3f} A, iq = {:.3f} A\n", kJump * 180.0 / kPi, peak_after_jump, end_current.d, end_current.q);
    // A PLL whose phase were the next sample's, one period's turn ahead, would turn the current that far off the voltage
    fmt::print("  (one period's turn at {:.1f} Hz is {:.2f} deg: {:.2f} A of reactive current at {:.0f} A)\n", kGridActualHz, 360.0 * kGridActualHz * kTs, kId * std::sin(2.0 * kPi * kGridActualHz * kTs), kId);

    // ----- Plot: the current in the grid's frame, and the PLL's phase error --------
    using namespace plotlypp;
    Figure fig;
    fig.addTrace(Scatter().x(log.t_ms).y(log.id_ref).mode({Scatter::Mode::Lines}).name("id_ref").legend("legend").line([](auto& ln) { ln.color("gray").dash("dash").shape(Scatter::Line::Shape::Hv); }));
    fig.addTrace(Scatter().x(log.t_ms).y(log.id).mode({Scatter::Mode::Lines}).name("id (active)").legend("legend").line([](auto& ln) { ln.color(plot::panel_color(0)); }));
    fig.addTrace(Scatter().x(log.t_ms).y(log.iq).mode({Scatter::Mode::Lines}).name("iq (reactive)").legend("legend").line([](auto& ln) { ln.color(plot::panel_color(1)); }));
    fig.addTrace(Scatter().x(log.t_ms).y(log.phase_error_deg).mode({Scatter::Mode::Lines}).name("PLL phase error").xaxis("x2").yaxis("y2").legend("legend2").line([](auto& ln) { ln.color(plot::panel_color(0)); }));
    const auto xd = plot::panel_x_domain();
    auto       layout = Layout()
                            .title([](auto& t) { t.text("Grid-tied converter — the current in the grid's frame, and the PLL"); })
                            .xaxis(Layout::Xaxis().domain(xd).showticklabels(false).anchor("y"))
                            .yaxis(Layout::Yaxis().title([](auto& t) { t.text("current (A)"); }).domain({0.55, 1.0}))
                            .xaxis(2, Layout::Xaxis().domain(xd).matches("x").title([](auto& t) { t.text("Time (ms)"); }).anchor("y2"))
                            .yaxis(2, Layout::Yaxis().title([](auto& t) { t.text("phase error (deg)"); }).domain({0.0, 0.45}))
                            .legend(plot::panel_legend(1.0))
                            .legend(2, plot::panel_legend(0.45))
                            .height(800);
    fig.setLayout(damp::move(layout));
    plot::write_html(fig, "plots/control/grid_sync.html");
    fmt::print("\n  Plot written to plots/control/grid_sync.html\n");

    bool       ok = true;
    const auto check = [&ok](bool cond, const char* what) {
        if (!cond) {
            fmt::print("FAIL: {}\n", what);
            ok = false;
        }
    };
    check(std::abs(end_frequency - kGridActualHz) < 1e-3, "the PLL follows the grid's frequency, to 1 mHz");
    check(worst_locked_error < 1e-3, "locked, the PLL's phase is the sample's own, to 1e-3 rad (a period's turn is 0.032 rad)");
    check(rise_ms > 0.0 && rise_ms < 3.0, "the current reaches 98 % of its step within 3 ms (the loop at 300 Hz: 2.1 ms, and the delay)");
    check(peak_id < 1.05 * kId, "the step overshoots less than 5 %");
    check(std::abs(id_before_jump - kId) < 0.02 && std::abs(iq_before_jump) < 0.02, "the current is in phase with the grid's voltage, to 0.02 A of 10 A");
    check(peak_after_jump < 2.0 * kId, "a 20 deg jump of the grid's phase moves the current less than twice its size");
    check(std::abs(end_current.d - kId) < 0.02 && std::abs(end_current.q) < 0.02, "after the jump, the current is back in phase with the grid's voltage");
    return ok ? 0 : 1;
}
