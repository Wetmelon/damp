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
 * law in float with the sketch's Vmax, reads the currents, and its voltage is held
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

#include "damp/control.hpp"
#include "damp/motor/foc.hpp"
#include "damp/motor/pmsm.hpp"
#include "damp/simulation/plot_plotly.hpp"
#include "damp/simulation/recorder.hpp"
#include "damp/simulation/simulate.hpp"
#include "damp/simulation/sweep.hpp"
#include "fmt/base.h"
#include "fmt/core.h"
#include "foc_controller.hpp"

using namespace damp;
using namespace damp::motor;
using namespace damp::examples_foc;

namespace {

// The scenario
constexpr double speed = 600.0 / (2.0 * numbers::pi_v<double> * pole_pairs); // [turns/s] of the shaft, held: 600 rad/s electrical
constexpr double omega_e = kMotor.omega_e(speed);                            // [rad/s]
constexpr double t_end = 6.0e-3;                                             // [s]
constexpr double Iq_ref = 8.0;                                               // [A]   torque-current step target
constexpr double t_step = 0.5e-3;                                            // [s]   reference step time
constexpr double t_dist = 3.0e-3;                                            // [s]   disturbance onset
constexpr double vq_dist = -1.0;                                             // [V]   unmodeled q-axis voltage disturbance

struct RunLog {
    sim::SimulationResult<2, 1, 1> trace;               // at each tick: x = [id, iq], y = iq, and its signals: the reference, |Vdq|, and Vmax
    double                         rise_ms = 0.0;       // 98% rise after the step
    double                         overshoot_pct = 0.0; // peak iq overshoot in the step window
    double                         peak_vmag = 0.0;     // peak |Vdq| in the step window
    double                         final_iq = 0.0;      // iq at end (post-disturbance recovery)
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
            .A = {{-Rs / Ls, omega_e}, {-omega_e, -Rs / Ls}},
            .B = {{1.0 / Ls, 0.0}, {0.0, 1.0 / Ls}},
            .C = {{1.0, 0.0}, {0.0, 1.0}},
        },
        Ts
    );
}

// Run the scenario under a law of the header: the PI's, or the I-P's (the same gains, the zero moved).
template<typename Loops>
RunLog run(const StateSpace<2, 2, 2, double>& plant) {
    Loops         foc{};
    ColVec        i{0.0, 0.0}; // [A] id, iq
    RunLog        log;
    sim::Recorder record;

    double     peak_iq = 0.0;
    bool       rise_found = false;
    const auto n_ticks = static_cast<int>(std::lround(t_end / Ts));

    for (int k = 0; k <= n_ticks; ++k) {
        const double t = k * Ts;
        const double iq_ref = (t >= t_step) ? Iq_ref : 0.0;

        // The sketch's tick, in float: the currents in, the voltage inside the circle out
        const DirectQuadrature<float> Idq_ref{0.0f, static_cast<float>(iq_ref)};
        const DirectQuadrature<float> Idq{static_cast<float>(i(0)), static_cast<float>(i(1))};
        const DirectQuadrature<float> Vdq = foc.step(Idq_ref, Idq, static_cast<float>(speed), static_cast<float>(Vmax));
        const double                  vmag = static_cast<double>(Vdq.abs());

        log.trace.t.push_back(t);
        log.trace.x.push_back(i);
        log.trace.y.push_back(ColVec{i(1)});
        record.at(t);
        record("iq_ref [A]", iq_ref);
        record("|Vdq| [V]", vmag);
        record("Vmax [V]", Vmax);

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
    log.trace.signals = record.take();
    return log;
}

} // namespace

int main() {
    const double Kt = kMotor.torque_constant();
    const double Km = Kt / std::sqrt(kMotor.copper_loss({.d = 0.0, .q = 1.0})); // torque over the root of the copper loss

    fmt::print("===== PMSM FOC current loop: PI vs I-P =====\n");
    fmt::print("Kt = {:.4f} Nm/A   Km = {:.3f} Nm/sqrt(W)   Vmax = {:.2f} V   f_bw = {:.0f} Hz   fsw = {:.0f} Hz\n\n", Kt, Km, Vmax, bw / (2.0 * numbers::pi_v<double>), fsw);

    const auto   plant = windings();
    const RunLog pi = run<Law<kLoops, float>>(plant);     // standard PI (P on error), the sketch's
    const RunLog ip = run<Law<kSoftLoops, float>>(plant); // I-P        (P on measurement)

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
    const plot::SimulationPlotOpts opts{
        .names = {.y = {"iq [A]"}, .u = {"|Vdq| [V]"}},
        .states = false,
        .on_outputs = {"iq_ref [A]"},
        .on_inputs = {"|Vdq| [V]", "Vmax [V]"},
        .events = {{.t = t_step, .label = "iq_ref step"}, {.t = t_dist, .label = "−1 V on the q axis"}},
        .time_unit = plot::TimeUnit::Milliseconds,
    };
    const auto fig = plot::plot_simulation({sim::Case{"PI (b=1)", pi.trace}, sim::Case{"I-P (b=0)", ip.trace}}, "PMSM FOC Current Loop — PI vs I-P (step + voltage disturbance)", opts);
    plot::write_html(fig, "plots/motor/foc_current_loop.html");
    fmt::print("\n  Plot written to plots/motor/foc_current_loop.html\n");

    // id–iq loci: SPMSM holds id≈0, so the path is nearly a vertical line in iq.
    {
        double id_peak = 0.0;
        double iq_lo = 0.0;
        double iq_hi = 0.0;
        for (const auto* log : {&pi, &ip}) {
            for (const auto& i : log->trace.x) {
                id_peak = std::max(id_peak, std::abs(i(0)));
                iq_lo = std::min(iq_lo, i(1));
                iq_hi = std::max(iq_hi, i(1));
            }
        }
        const double id_span = std::max(id_peak * 1.2, 0.5);
        const double iq_pad = std::max(0.08 * (iq_hi - iq_lo), 0.5);

        auto fig_xy = plot::plot_xy(
            {
                {.name = "PI (b=1)", .x = plot::extract_channel(pi.trace.x, 0), .y = plot::extract_channel(pi.trace.x, 1), .lines = true, .markers = false, .color = std::string(plot::panel_color(0))},
                {.name = "I-P (b=0)", .x = plot::extract_channel(ip.trace.x, 0), .y = plot::extract_channel(ip.trace.x, 1), .lines = true, .markers = false, .color = std::string(plot::panel_color(1))},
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
