// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file foc_sil.cpp
 * @brief PMSM FOC current loop — host SIL: the windings at a fixed speed under the sketch's tick, PI against I-P
 *
 * At a fixed electrical speed the dq windings are LTI: the SIL discretizes them exactly at Ts, the
 * voltage held over each period (no PWM edges). Every period the sketch's tick, the header's
 * regulator in float with the sketch's Ts and Vmax, reads the currents, and its voltage is held
 * until the next. The q current steps to 8 A, then a −1 V disturbance lands on the q axis; the
 * same run with the header's I-P designs shows what the setpoint weight changes. The SIL checks
 * each step against the continuous loop's and the rejection against the reference.
 * Host only. Flashable path: foc_sketch.cpp + foc_controller.hpp.
 *
 * Plot: examples/plots/motor/foc_current_loop.html, foc_id_iq.html
 */

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "damp/control.hpp"
#include "damp/motor/foc.hpp"
#include "damp/motor/spm.hpp"
#include "damp/simulation/plot_plotly.hpp"
#include "fmt/base.h"
#include "fmt/core.h"
#include "foc_controller.hpp"
#include "plotlypp/figure.hpp"
#include "plotlypp/layout/layout.hpp"
#include "plotlypp/traces/scatter.hpp"

using namespace damp;
using namespace damp::motor;
using namespace damp::examples_foc;

namespace {

// The scenario
constexpr double omega_e = 600.0; // [erad/s] the electrical speed, held
constexpr double t_end = 6.0e-3;  // [s]
constexpr double Iq_ref = 8.0;    // [A]   torque-current step target
constexpr double t_step = 0.5e-3; // [s]   reference step time
constexpr double t_dist = 3.0e-3; // [s]   disturbance onset
constexpr double vq_dist = -1.0;  // [V]   unmodeled q-axis voltage disturbance

struct RunLog {
    std::vector<double> ts, iq_ref, iq, id, vmag; // at each tick: what it read, its reference and its command
    double              rise_ms = 0.0;            // 98% rise after the step
    double              overshoot_pct = 0.0;      // peak iq overshoot in the step window
    double              peak_vmag = 0.0;          // peak |Vdq| in the step window
    double              final_iq = 0.0;           // iq at end (post-disturbance recovery)
};

/**
 * @brief The windings at omega_e, x = [id, iq] and u = [vd, vq] the voltage across them, discretized
 *        exactly at Ts with the voltage held over each period, as the PWM holds it
 *
 * L_d i̇_d = v_d − R i_d + ω L_q i_q and L_q i̇_q = v_q − R i_q − ω L_d i_d − ω λ: at a fixed ω the
 * model is LTI, and the back-EMF ω λ a constant voltage on q.
 */
[[nodiscard]] StateSpace<2, 2, 2, double> windings() {
    return *discretize(
        StateSpace{
            .A = {{-Rs / Ldq.d, omega_e * Ldq.q / Ldq.d}, {-omega_e * Ldq.d / Ldq.q, -Rs / Ldq.q}},
            .B = {{1.0 / Ldq.d, 0.0}, {0.0, 1.0 / Ldq.q}},
            .C = {{1.0, 0.0}, {0.0, 1.0}},
        },
        Ts
    );
}

// Run the scenario under current_regulator(d, q): the PI's designs, or the I-P's (the same gains, the zero moved).
RunLog run(const StateSpace<2, 2, 2, double>& plant, const design::PIDResult<double>& d, const design::PIDResult<double>& q) {
    FOController<float> foc = current_regulator(d, q);

    ColVec i{0.0, 0.0}; // [A] id, iq
    RunLog log;

    double     peak_iq = 0.0;
    bool       rise_found = false;
    const auto n_ticks = static_cast<int>(std::lround(t_end / Ts));

    for (int k = 0; k <= n_ticks; ++k) {
        const double t = k * Ts;
        const double iq_ref = (t >= t_step) ? Iq_ref : 0.0;

        // The sketch's tick, in float: the currents in, the voltage inside the circle out
        const DirectQuadrature<float> Idq_ref{0.0f, static_cast<float>(iq_ref)};
        const DirectQuadrature<float> Idq{static_cast<float>(i(0)), static_cast<float>(i(1))};
        const DirectQuadrature<float> Vdq = foc.current_controller(Idq_ref, Idq, static_cast<float>(omega_e), static_cast<float>(Ts), static_cast<float>(Vmax)).Vdq;
        const double                  vmag = static_cast<double>(Vdq.abs());

        log.ts.push_back(t * 1e3); // [ms]
        log.iq_ref.push_back(iq_ref);
        log.id.push_back(i(0));
        log.iq.push_back(i(1));
        log.vmag.push_back(vmag);

        // Across the windings for the period: the command, the disturbance from t_dist, the back-EMF
        const double vq = static_cast<double>(Vdq.q) + ((t >= t_dist) ? vq_dist : 0.0) - (omega_e * lambda_pm);
        i = (plant.A * i) + (plant.B * ColVec{static_cast<double>(Vdq.d), vq});

        // Step-response metrics, measured in the window before the disturbance.
        if (t >= t_step && t < t_dist) {
            if (!rise_found && i(1) >= 0.98 * Iq_ref) {
                log.rise_ms = ((t + Ts) - t_step) * 1e3; // the end of the tick that reached it
                rise_found = true;
            }
            peak_iq = std::max(peak_iq, i(1));
            log.peak_vmag = std::max(log.peak_vmag, vmag);
        }
    }

    log.overshoot_pct = 100.0 * (peak_iq - Iq_ref) / Iq_ref;
    log.final_iq = i(1);
    return log;
}

} // namespace

int main() {
    const double Kt = damp::motor::spm::torque_constant_from_flux(pole_pairs, lambda_pm);
    const double Km = damp::motor::spm::motor_constant(Kt, Rs);

    fmt::print("===== PMSM FOC current loop: PI vs I-P =====\n");
    fmt::print("Kt = {:.4f} Nm/A   Km = {:.3f} Nm/sqrt(W)   Vmax = {:.2f} V   f_bw = {:.0f} Hz   fsw = {:.0f} Hz\n\n", Kt, Km, Vmax, bw / (2.0 * numbers::pi_v<double>), fsw);

    const auto   plant = windings();
    const RunLog pi = run(plant, kLoopD, kLoopQ);       // standard PI (P on error)
    const RunLog ip = run(plant, kLoopD_IP, kLoopQ_IP); // I-P        (P on measurement)

    fmt::print("  structure |  98% rise [ms] | overshoot [%] | peak |Vdq| [V] | final iq [A]\n");
    fmt::print("  ----------+----------------+---------------+----------------+-------------\n");
    fmt::print("  PI  (b=1) | {:14.3f} | {:13.1f} | {:14.3f} | {:11.3f}\n", pi.rise_ms, pi.overshoot_pct, pi.peak_vmag, pi.final_iq);
    fmt::print("  I-P (b=0) | {:14.3f} | {:13.1f} | {:14.3f} | {:11.3f}\n", ip.rise_ms, ip.overshoot_pct, ip.peak_vmag, ip.final_iq);
    fmt::print("\n  Vmax = {:.2f} V — PI peaks higher into the voltage circle; both reject the\n", Vmax);
    fmt::print("  {:.0f} V disturbance to the same steady iq (identical poles / rejection).\n", vq_dist);
    // current_loop_pi's PI zero cancels the R/L pole: the PI's step is ω/(s + ω), the I-P's ω·a/((s + a)(s + ω)), a = R/L.
    const double a = Rs / Ls;
    const double rise_pi = std::log(50.0) / bw;                 // 98% of a first-order step at ω
    const double rise_ip = -std::log(0.02 * (bw - a) / bw) / a; // 98% of the two-pole step, its slow pole a dominant
    fmt::print("  Continuous loop: PI 98% rise {:.3f} ms (first order at w_bw), I-P {:.3f} ms (the R/L pole)\n", rise_pi * 1e3, rise_ip * 1e3);

    // ----- Plot: PI vs I-P overlay, currents + |Vdq| ------------------------
    using namespace plotlypp;
    const std::vector<double> vmax_line(pi.ts.size(), Vmax);

    auto event_lines = [&](const char* yref) {
        return std::vector<Layout::Shape>{
            Layout::Shape().type(Layout::Shape::Type::Line).x0(t_step * 1e3).x1(t_step * 1e3).xref("x").y0(0).y1(1).yref(yref).line(Layout::Shape::Line().dash("dot").color("green")),
            Layout::Shape().type(Layout::Shape::Type::Line).x0(t_dist * 1e3).x1(t_dist * 1e3).xref("x").y0(0).y1(1).yref(yref).line(Layout::Shape::Line().dash("dot").color("red"))
        };
    };

    Figure fig;
    // Panel 1: q-axis current — reference vs PI vs I-P (color sequence restarts per panel).
    // The reference and the voltage are held over each period.
    fig.addTrace(Scatter().x(pi.ts).y(pi.iq_ref).mode({Scatter::Mode::Lines}).name("iq_ref").legend("legend").line([](auto& ln) { ln.color("gray").dash("dash").shape(Scatter::Line::Shape::Hv); }));
    fig.addTrace(Scatter().x(pi.ts).y(pi.iq).mode({Scatter::Mode::Lines}).name("iq — PI (b=1)").legend("legend").line([](auto& ln) { ln.color(plot::panel_color(0)); }));
    fig.addTrace(Scatter().x(ip.ts).y(ip.iq).mode({Scatter::Mode::Lines}).name("iq — I-P (b=0)").legend("legend").line([](auto& ln) { ln.color(plot::panel_color(1)); }));

    // Panel 2: voltage command magnitude vs the circle limit.
    fig.addTrace(Scatter().x(pi.ts).y(pi.vmag).mode({Scatter::Mode::Lines}).name("|Vdq| — PI").xaxis("x2").yaxis("y2").legend("legend2").line([](auto& ln) { ln.color(plot::panel_color(0)).shape(Scatter::Line::Shape::Hv); }));
    fig.addTrace(Scatter().x(ip.ts).y(ip.vmag).mode({Scatter::Mode::Lines}).name("|Vdq| — I-P").xaxis("x2").yaxis("y2").legend("legend2").line([](auto& ln) { ln.color(plot::panel_color(1)).shape(Scatter::Line::Shape::Hv); }));
    fig.addTrace(Scatter().x(pi.ts).y(vmax_line).mode({Scatter::Mode::Lines}).name("Vmax").xaxis("x2").yaxis("y2").legend("legend2").line([](auto& ln) { ln.color("black").dash("dot"); }));

    auto shapes = event_lines("y");
    for (auto& sh : event_lines("y2")) {
        shapes.push_back(sh);
    }

    const auto xd = plot::panel_x_domain();
    auto       layout = Layout()
                            .title([](auto& t) { t.text("PMSM FOC Current Loop — PI vs I-P (step + voltage disturbance)"); })
                            .xaxis(Layout::Xaxis().domain(xd).showticklabels(false).anchor("y"))
                            .yaxis(Layout::Yaxis().title([](auto& t) { t.text("q-axis current (A)"); }).domain({0.55, 1.0}))
                            .xaxis(2, Layout::Xaxis().domain(xd).matches("x").title([](auto& t) { t.text("Time (ms)"); }).anchor("y2"))
                            .yaxis(2, Layout::Yaxis().title([](auto& t) { t.text("|Vdq| (V)"); }).domain({0.0, 0.45}))
                            .legend(plot::panel_legend(1.0))
                            .legend(2, plot::panel_legend(0.45))
                            .shapes(shapes)
                            .height(800);
    fig.setLayout(damp::move(layout));
    plot::write_html(fig, "plots/motor/foc_current_loop.html");
    fmt::print("\n  Plot written to plots/motor/foc_current_loop.html\n");

    // id–iq loci: SPMSM holds id≈0, so the path is nearly a vertical line in iq.
    {
        double id_peak = 0.0;
        double iq_lo = 0.0;
        double iq_hi = 0.0;
        for (const auto* log : {&pi, &ip}) {
            for (double v : log->id) {
                id_peak = std::max(id_peak, std::abs(v));
            }
            for (double v : log->iq) {
                iq_lo = std::min(iq_lo, v);
                iq_hi = std::max(iq_hi, v);
            }
        }
        const double id_span = std::max(id_peak * 1.2, 0.5);
        const double iq_pad = std::max(0.08 * (iq_hi - iq_lo), 0.5);

        auto fig_xy = plot::plot_xy(
            {
                {.name = "PI (b=1)", .x = pi.id, .y = pi.iq, .lines = true, .markers = false, .color = std::string(plot::panel_color(0))},
                {.name = "I-P (b=0)", .x = ip.id, .y = ip.iq, .lines = true, .markers = false, .color = std::string(plot::panel_color(1))},
            },
            "PMSM FOC — id–iq loci (PI vs I-P; id≈0 for SPMSM Id*=0)",
            "id [A]",
            "iq [A]",
            plot::XyPlotOpts{
                .equal_aspect = false,
                .x_lo = -id_span,
                .x_hi = id_span,
                .y_lo = iq_lo - iq_pad,
                .y_hi = iq_hi + iq_pad,
            }
        );
        plot::write_html(fig_xy, "plots/motor/foc_id_iq.html");
        fmt::print("  Plot written to plots/motor/foc_id_iq.html\n");
    }

    bool       ok = true;
    const auto check = [&ok](bool cond, const char* what) {
        if (!cond) {
            fmt::print("FAIL: {}\n", what);
            ok = false;
        }
    };
    const auto at_ref = [](const RunLog& r) { return std::abs(r.final_iq - Iq_ref) < 0.01 * Iq_ref; };
    check(at_ref(pi) && at_ref(ip), "both structures reject the disturbance to the same iq");
    check(ip.overshoot_pct < 1.0 && pi.overshoot_pct < 1.0, "neither step overshoots: the PI's loop is first order, the I-P's the plant pole after it");
    check(pi.rise_ms < ip.rise_ms, "the PI rises first");
    check(std::abs((pi.rise_ms * 1e-3) - rise_pi) < 0.25 * rise_pi, "the PI's 98% rise is the first-order loop's at w_bw, within 25%");
    check(std::abs((ip.rise_ms * 1e-3) - rise_ip) < 0.25 * rise_ip, "the I-P's 98% rise is set by the R/L pole, within 25%");
    check(pi.peak_vmag > ip.peak_vmag && pi.peak_vmag <= 1.0001 * Vmax, "the PI peaks higher into the voltage circle, and stays inside it");
    return ok ? 0 : 1;
}
