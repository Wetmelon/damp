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

#include <cstddef>
#include <vector>

#include "adrc_controller.hpp"
#include "damp/control.hpp"
#include "damp/simulation/plot_plotly.hpp"
#include "fmt/base.h"
#include "fmt/core.h"
#include "plotlypp/figure.hpp"
#include "plotlypp/layout/layout.hpp"
#include "plotlypp/traces/scatter.hpp"

using namespace damp;
using namespace damp::examples_adrc;
using plotlypp::Figure;
using plotlypp::Layout;
using plotlypp::Scatter;

// The same law as the sketch: the design's ADRC in float; and the PI-D it is compared with
static constinit Law<position_adrc, float> adrc;
static constinit Law<position_pid, float>  pid;

namespace {

struct Axis {
    double theta{0.0};
    double omega{0.0};
    double J{J_nom};

    void step(double u, double tau_L, double dt) {
        const double fric = (B_visc * omega) + (tau_c * soft_sign(omega, omega_c));
        const double alpha = (u - fric - tau_L) / J;
        omega += alpha * dt;
        theta += omega * dt;
    }
};

[[nodiscard]] double reference_at(double t) {
    return (t < 3.6) ? 1.0 : 0.0;
}

[[nodiscard]] double load_at(double t) {
    return (t >= 1.2) ? 0.45 : 0.0;
}

[[nodiscard]] double inertia_at(double t) {
    return (t >= 2.4) ? (3.0 * J_nom) : J_nom;
}

} // namespace

int main() {
    fmt::print("===== ADRC vs PI-D (rigid inertia SIL) =====\n\n");
    fmt::print("J_nom={:.3f} kg·m²  wc={:.0f} rad/s  wo={:.0f} rad/s  b0={:.1f}\n", J_nom, wc, wo, b0);
    fmt::print("PI-D: Kp={:.3f}  Ki={:.3f}  Kd={:.3f}  (c=0, Tf=1/(10 wc))\n", position_pid.gains.Kp, position_pid.gains.Ki, position_pid.gains.Kd);
    fmt::print("Scenario: step r=1 → load 0.45 N·m @ 1.2 s → J×3 @ 2.4 s → r=0 @ 3.6 s\n\n");

    Axis plant_adrc{};
    Axis plant_pid{};

    const double T_end = 5.2;
    const int    N = static_cast<int>(T_end / Ts);

    std::vector<double> t, r, y_a, y_p, u_a, u_p, fhat;
    t.reserve(static_cast<std::size_t>(N));
    r.reserve(static_cast<std::size_t>(N));
    y_a.reserve(static_cast<std::size_t>(N));
    y_p.reserve(static_cast<std::size_t>(N));
    u_a.reserve(static_cast<std::size_t>(N));
    u_p.reserve(static_cast<std::size_t>(N));
    fhat.reserve(static_cast<std::size_t>(N));

    double e2_adrc = 0.0;
    double e2_pid = 0.0;
    int    n_post = 0;
    double u_peak = 0.0;

    for (int k = 0; k < N; ++k) {
        const double tk = static_cast<double>(k) * Ts;
        const double rk = reference_at(tk);
        const double tau_L = load_at(tk);
        plant_adrc.J = inertia_at(tk);
        plant_pid.J = inertia_at(tk);

        // The flashable ticks, in float: each law's torque is already inside ±u_max
        const double ua = static_cast<double>(adrc.step(static_cast<float>(rk), static_cast<float>(plant_adrc.theta)));
        const double up = static_cast<double>(pid.step(static_cast<float>(rk), static_cast<float>(plant_pid.theta)));
        u_peak = damp::max(u_peak, damp::max(damp::abs(ua), damp::abs(up)));

        plant_adrc.step(ua, tau_L, Ts);
        plant_pid.step(up, tau_L, Ts);

        t.push_back(tk);
        r.push_back(rk);
        y_a.push_back(plant_adrc.theta);
        y_p.push_back(plant_pid.theta);
        u_a.push_back(ua);
        u_p.push_back(up);
        fhat.push_back(static_cast<double>(adrc.observer()[2]));

        if (tk >= 1.2) {
            e2_adrc += (plant_adrc.theta - rk) * (plant_adrc.theta - rk);
            e2_pid += (plant_pid.theta - rk) * (plant_pid.theta - rk);
            ++n_post;
        }
    }

    const double rms_a = damp::sqrt(e2_adrc / static_cast<double>(n_post));
    const double rms_p = damp::sqrt(e2_pid / static_cast<double>(n_post));
    fmt::print("RMS |e| after first load (t≥1.2 s):  ADRC={:.4f}   PI-D={:.4f}\n", rms_a, rms_p);
    fmt::print(
        "Final: ADRC θ={:.4f}   PI-D θ={:.4f}   (r=0)\n",
        plant_adrc.theta,
        plant_pid.theta
    );

    Figure fig;
    fig.addTrace(
        Scatter()
            .x(t)
            .y(r)
            .mode({Scatter::Mode::Lines})
            .name("r")
            .legend(plot::panel_legend_id(1))
            .line([](auto& ln) { ln.color(plot::panel_color(2)).dash("dash"); })
    );
    fig.addTrace(
        Scatter()
            .x(t)
            .y(y_a)
            .mode({Scatter::Mode::Lines})
            .name("θ ADRC")
            .legend(plot::panel_legend_id(1))
            .line([](auto& ln) { ln.color(plot::panel_color(0)); })
    );
    fig.addTrace(
        Scatter()
            .x(t)
            .y(y_p)
            .mode({Scatter::Mode::Lines})
            .name("θ PI-D")
            .legend(plot::panel_legend_id(1))
            .line([](auto& ln) { ln.color(plot::panel_color(1)); })
    );
    fig.addTrace(
        Scatter()
            .x(t)
            .y(u_a)
            .mode({Scatter::Mode::Lines})
            .name("u ADRC")
            .xaxis("x2")
            .yaxis("y2")
            .legend(plot::panel_legend_id(2))
            .line([](auto& ln) { ln.color(plot::panel_color(0)); })
    );
    fig.addTrace(
        Scatter()
            .x(t)
            .y(u_p)
            .mode({Scatter::Mode::Lines})
            .name("u PI-D")
            .xaxis("x2")
            .yaxis("y2")
            .legend(plot::panel_legend_id(2))
            .line([](auto& ln) { ln.color(plot::panel_color(1)); })
    );
    fig.addTrace(
        Scatter()
            .x(t)
            .y(fhat)
            .mode({Scatter::Mode::Lines})
            .name("f̂")
            .xaxis("x3")
            .yaxis("y3")
            .legend(plot::panel_legend_id(3))
            .line([](auto& ln) { ln.color(plot::panel_color(0)); })
    );

    const auto xd = plot::panel_x_domain();
    auto       layout = Layout()
                            .title([](auto& tt) { tt.text("ADRC vs PI-D — load step, then J×3"); })
                            .xaxis(Layout::Xaxis().domain(xd).showticklabels(false).anchor("y"))
                            .yaxis(Layout::Yaxis().title([](auto& tt) { tt.text("θ [rad]"); }).domain({0.70, 1.0}))
                            .xaxis(2, Layout::Xaxis().domain(xd).matches("x").showticklabels(false).anchor("y2"))
                            .yaxis(2, Layout::Yaxis().title([](auto& tt) { tt.text("u [N·m]"); }).domain({0.37, 0.63}))
                            .xaxis(3, Layout::Xaxis().domain(xd).matches("x").title([](auto& tt) { tt.text("Time (s)"); }).anchor("y3"))
                            .yaxis(3, Layout::Yaxis().title([](auto& tt) { tt.text("f̂ [rad/s²]"); }).domain({0.0, 0.30}))
                            .legend(plot::panel_legend(1.0))
                            .legend(2, plot::panel_legend(0.63))
                            .legend(3, plot::panel_legend(0.30))
                            .height(900);
    fig.setLayout(damp::move(layout));
    plot::write_html(fig, "plots/control/adrc_vs_pid.html");
    fmt::print("\nPlot written to plots/control/adrc_vs_pid.html\n");

    bool       ok = true;
    const auto check = [&ok](bool cond, const char* what) {
        if (!cond) {
            fmt::print("FAIL: {}\n", what);
            ok = false;
        }
    };
    check(u_peak <= u_max + 1e-6, "both laws' torque stays inside their ActuatorLimits");
    check(rms_a < rms_p, "ADRC rejects the load and the inertia change with less RMS error than the PI-D");
    check(damp::abs(plant_adrc.theta) < 0.05, "ADRC returns to r = 0");
    check(damp::abs(plant_pid.theta) < 0.15, "the PI-D heads back to r = 0");
    return ok ? 0 : 1;
}
