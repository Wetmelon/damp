// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file adrc_sil.cpp
 * @brief ADRC vs well-tuned PI-D on a rigid inertia (host SIL + plot)
 *
 * The sketch's law, Law<position_adrc, float>, and the header's PI-D, Law<position_pid, float>, each
 * on its own copy of the plant: load step then a 3× inertia jump — the PI-D is honest for the
 * nameplate, not a strawman. Both designs carry the torque limit, so each law clamps its own
 * torque and the SIL applies what it returns.
 */

#include "adrc_controller.hpp"
#include "damp/simulation/plot_plotly.hpp"
#include "damp/workbench.hpp"
#include "fmt/base.h"
#include "fmt/core.h"

using namespace damp;
using namespace damp::examples_adrc;
using namespace damp::sim;

// The same law as the sketch: the design's ADRC in float; and the PI-D it is compared with
static constinit Law<position_adrc, float> adrc;
static constinit Law<position_pid, float>  pid;

namespace {

constexpr double t_load = 1.2; // [s] the load comes on
constexpr double t_back = 3.6; // [s] the reference returns to 0
constexpr double t_end = 5.2;  // [s]

[[nodiscard]] double reference_at(double t) {
    return (t < t_back) ? 1.0 : 0.0;
}

[[nodiscard]] double load_at(double t) {
    return (t >= t_load) ? 0.45 : 0.0;
}

[[nodiscard]] double inertia_at(double t) {
    return (t >= 2.4) ? (3.0 * J_nom) : J_nom;
}

/** @brief The axis, x = [θ, ω], from rest under @p law, which reads θ; @p record writes the law's own signals */
template<typename Axis, typename Record>
[[nodiscard]] auto run(Axis& law, Record&& record) {
    const auto axis = [](double t, const ColVec<2, double>& x, const ColVec<1, double>& u) -> ColVec<2, double> {
        const double friction = (B_visc * x(1)) + (tau_c * soft_sign(x(1), omega_c));
        return ColVec{x(1), (u(0) - friction - load_at(t)) / inertia_at(t)};
    };
    const auto encoder = [](const ColVec<2, double>& x) { return ColVec{x(0)}; };
    const auto tick = [&](double t, const ColVec<1, float>& y, Recorder& recorder) {
        const auto  r = static_cast<float>(reference_at(t));
        const float u = law.step(r, y(0)); // the flashable tick: its torque is already inside ±u_max
        recorder("r", r);
        record(recorder);
        return u;
    };
    const FixedStepSolver solver(RK4<2>{}, Ts / 4.0);
    return simulate_sampled(axis, encoder, tick, solver, Ts, ColVec{0.0, 0.0}, {0.0, t_end});
}

/// The RMS error from the load to the end, over the reference's two values
template<typename Sim>
[[nodiscard]] double rms_error(const Sim& sim) {
    const double loaded = analysis::error_info(sim, 0, {t_load, t_back}, 1.0).rms;
    const double back = analysis::error_info(sim, 0, {t_back, t_end}, 0.0).rms;
    return damp::sqrt(((loaded * loaded * (t_back - t_load)) + (back * back * (t_end - t_back))) / (t_end - t_load));
}

} // namespace

int main() {
    fmt::print("===== ADRC vs PI-D (rigid inertia SIL) =====\n\n");
    fmt::print("J_nom={:.3f} kg·m²  wc={:.0f} rad/s  wo={:.0f} rad/s  b0={:.1f}\n", J_nom, wc, wo, b0);
    fmt::print("PI-D: Kp={:.3f}  Ki={:.3f}  Kd={:.3f}  (c=0, Tf=1/(10 wc))\n", position_pid.gains.Kp, position_pid.gains.Ki, position_pid.gains.Kd);
    fmt::print("Scenario: step r=1 → load 0.45 N·m @ 1.2 s → J×3 @ 2.4 s → r=0 @ 3.6 s\n\n");

    const auto   with_adrc = run(adrc, [](Recorder& record) { record("f̂ [rad/s²]", static_cast<float>(b0) * adrc.disturbance_estimate()(0)); }); // d̂ in u's units: f̂ = b0·d̂
    const auto   with_pid = run(pid, [](Recorder&) {});
    const double rms_a = rms_error(with_adrc);
    const double rms_p = rms_error(with_pid);
    const double final_a = with_adrc.y.back()(0);
    const double final_p = with_pid.y.back()(0);
    const double u_peak = damp::max(analysis::command_info(with_adrc, 0, {0.0, t_end}).peak, analysis::command_info(with_pid, 0, {0.0, t_end}).peak);
    fmt::print("RMS |e| after first load (t≥1.2 s):  ADRC={:.4f}   PI-D={:.4f}\n", rms_a, rms_p);
    fmt::print("Final: ADRC θ={:.4f}   PI-D θ={:.4f}   (r=0)\n", final_a, final_p);

    const plot::SimulationPlotOpts opts{.names = {.y = {"θ [rad]"}, .u = {"u [N·m]"}}, .states = false, .on_outputs = {"r"}};
    plot::write_html(plot::plot_simulation({Case{"ADRC", with_adrc}, Case{"PI-D", with_pid}}, "ADRC vs PI-D — load step, then J×3", opts), "plots/control/adrc_vs_pid.html");
    fmt::print("\nPlot written to plots/control/adrc_vs_pid.html\n");

    bool       ok = true;
    const auto check = [&ok](bool cond, const char* what) {
        if (!cond) {
            fmt::print("FAIL: {}\n", what);
            ok = false;
        }
    };
    check(with_adrc.success && with_pid.success, "both simulations reach the end");
    check(u_peak <= u_max + 1e-6, "both laws' torque stays inside their ActuatorLimits");
    check(rms_a < rms_p, "ADRC rejects the load and the inertia change with less RMS error than the PI-D");
    check(damp::abs(final_a) < 0.05, "ADRC returns to r = 0");
    check(damp::abs(final_p) < 0.15, "the PI-D heads back to r = 0");
    return ok ? 0 : 1;
}
