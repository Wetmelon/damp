// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file workflow_end_to_end_sil.cpp
 * @brief Linearize → LQGI → deploy — host SIL: the loop's margins, then the model under the sketch's law
 *
 * First the loop the design closes, from its own blocks: the ZOH plant it designed on and the
 * law as a state-space block (to_ss()), broken at the plant's input, its gain, phase and disk
 * margins checked. Then the nonlinear plant (plant_nonlinear, the function the design linearized)
 * is integrated with RK4 at the tick, under the sketch's law, Law<kLqgi, float>, at its period,
 * from rest at the origin to r = 0.5. Host only. Flashable path: workflow_end_to_end_sketch.cpp
 * + workflow_end_to_end_controller.hpp.
 */

#include <cstddef>

#include "damp/simulation/plot_plotly.hpp"
#include "damp/workbench.hpp"
#include "fmt/base.h"
#include "fmt/core.h"
#include "workflow_end_to_end_controller.hpp"

using namespace damp;
using namespace damp::sim;
using namespace damp::examples_workflow_e2e;

// The same law as the sketch: the design's LQGI in float
static constinit Law<kLqgi, float> law;

int main() {
    constexpr double reference = 0.5;
    bool             ok = true;
    const auto       check = [&ok](bool cond, const char* claim) {
        if (!cond) {
            fmt::print("FAIL: {}\n", claim);
            ok = false;
        }
    };

    fmt::print("===== Linearize -> LQGI -> deploy (host SIL) =====\n\n");
    fmt::print("Linearized at the origin: A(1,0) = {:.4f} (-2 cos 0), B(1,0) = {:.4f}\n\n", origin.A(1, 0), origin.B(1, 0));

    // 1. The loop's margins. to_ss() is the law from [r; y] to u; its y → u channel, negated, after
    // the plant the design discretized is the loop L = −K_y P under unity negative feedback, broken
    // at the plant's input. An LQG loop, a filter in it, has no guaranteed margins (the LQR's
    // [1/2, ∞) and 60° do not carry over), so the SIL checks the usual targets: 6 dB of gain and
    // 45° of phase, and a disk that holds gains from 1/2 to 2 with phase varying at the same time.
    auto feedback_path = *select(kLqgi.to_ss(), 0, 1); // y → u
    feedback_path.C = -feedback_path.C;
    feedback_path.D = -feedback_path.D;
    const auto loop = series(kLqgi.observer.sys, feedback_path);
    if (!loop) {
        fmt::print("FAIL: the plant and the law do not close a loop\n");
        return 1;
    }
    const auto omega = analysis::geomspace(0.1, 3000.0, 2000); // up to the Nyquist frequency, π/kTs
    const auto response = analysis::loop_response(*loop, omega);
    const auto metrics = analysis::summarize_loop_response(response);
    const auto disk = analysis::disk_margin(*loop);
    check(metrics.gain_margin.has_value() && metrics.phase_margin.has_value(), "the loop has no gain or phase crossover");
    if (metrics.gain_margin && metrics.phase_margin) {
        fmt::print("Loop at the plant's input:\n");
        fmt::print("  gain margin {:.1f} dB at {:.1f} rad/s, phase margin {:.1f} deg at {:.2f} rad/s\n", metrics.gain_margin->first, metrics.gain_margin->second, metrics.phase_margin->first, metrics.phase_margin->second);
        check(metrics.gain_margin->first >= 6.0, "the loop's gain margin is under 6 dB");
        check(metrics.phase_margin->first >= 45.0, "the loop's phase margin is under 45 deg");
    }
    fmt::print("  disk margin: gain from {:.2f} to {:.2f} with phase +/-{:.1f} deg\n\n", disk.gain_low, disk.gain_high, disk.phase_margin_deg);
    check(disk.success, "the loop is not stable, or its disk margin did not converge");
    check(disk.gain_low <= 0.5 && disk.gain_high >= 2.0, "the loop's disk margin does not hold gains from 1/2 to 2");

    // 2. The nonlinear plant from rest at the origin, sent to r = 0.5, the sketch's tick each 1 ms
    const auto read = [](const ColVec<2, double>& x) { return plant_output(x, ColVec{0.0}); };
    const auto tick = [](double /*t*/, const ColVec<1, double>& y) -> ColVec<1, double> {
        return law.step(ColVec{static_cast<float>(reference)}, y.as<float>()).as<double>();
    };
    RK4<2>          rk4;
    FixedStepSolver solver(rk4, kTs);
    const auto      sim = simulate_sampled(plant_nonlinear, read, tick, solver, kTs, ColVec{0.0, 0.0}, {0.0, 10.0});

    // At r the nonlinear plant needs u = (2/1.5)·sin r, where the linearization at the origin says
    // (2/1.5)·r, 0.027 more: the integrator finds the plant's. Over the last 2 s the angle is
    // within 0.1 mrad of r (in float the integrator's step Ts·e falls under half an ulp of its
    // state once e is a few µrad, where it stops) and the command within 0.001 of the plant's.
    const double u_eq = (2.0 / 1.5) * damp::sin(reference);
    double       command_seen = 0.0;
    double       error_end = 0.0;
    double       command_error_end = 0.0;
    for (size_t k = 0; k < sim.x.size(); ++k) {
        command_seen = damp::max(command_seen, damp::abs(sim.u[k](0)));
        if (sim.t[k] >= 8.0) {
            error_end = damp::max(error_end, damp::abs(sim.y[k](0) - reference));
            command_error_end = damp::max(command_error_end, damp::abs(sim.u[k](0) - u_eq));
        }
    }
    fmt::print("From rest to r = {:.1f}: max |u| = {:.3f}\n", reference, command_seen);
    fmt::print("  from 8 s to 10 s: max |y - r| = {:.1e}, max |u - {:.4f}| = {:.1e} (the linearization's u at r: {:.4f})\n", error_end, u_eq, command_error_end, (2.0 / 1.5) * reference);
    check(sim.success, "the simulation stopped before 10 s");
    check(command_seen <= u_max, "the command left its limit");
    check(error_end <= 1e-4, "the angle strays more than 0.1 mrad from r between 8 s and 10 s");
    check(command_error_end <= 1e-3, "the command strays more than 0.001 from what the plant needs at r between 8 s and 10 s");

    plot::write_html(plot::plot_simulation(sim, "Linearize -> LQGI: the nonlinear plant from rest to r = 0.5"), "plots/control/workflow_end_to_end_step.html");
    plot::write_html(plot::plot_bode(response.open_loop, "Linearize -> LQGI: the loop at the plant's input"), "plots/control/workflow_end_to_end_loop.html");
    fmt::print("\nPlots written to plots/control/workflow_end_to_end_step.html and workflow_end_to_end_loop.html\n");

    return ok ? 0 : 1;
}
