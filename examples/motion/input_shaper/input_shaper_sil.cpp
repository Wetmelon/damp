// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file input_shaper_sil.cpp
 * @brief Overhead crane with an input shaper — host SIL: the load's sway after a move, with and without the shaper, over the cable's lengths
 *
 * The nonlinear load hangs from a trolley whose drive follows its speed command with a lag. The
 * sketch's tick gives that command every 20 ms. The shaper is designed at one cable length, and the
 * hoist takes the load to others. Host only. Flashable path: input_shaper_sketch.cpp + input_shaper_controller.hpp.
 */

#include <cmath>
#include <vector>

#include "damp/simulation/plot_plotly.hpp"
#include "damp/workbench.hpp"
#include "fmt/core.h"
#include "input_shaper_controller.hpp"

using namespace damp;
using namespace damp::examples_input_shaper;

namespace {

constexpr double kDriveLag = 0.1; // [s], the drive's speed loop
constexpr double kEnd = 30.0;     // [s]
constexpr float  kTarget = 8.0F;  // [m]

struct Run {
    std::vector<double> t{};
    std::vector<double> sway{};   ///< [m], the load to the side of the trolley
    double              left{0};  ///< [m], the most it sways once the trolley has stopped
    double              rest{0};  ///< [m], where the trolley ends
    double              ended{0}; ///< [s], when the command ends
};

/** The sketch's command on a cable this long [m]. Without the shaper, the same move's own speed. Halfway, with `turn_back`, the target becomes 2 m. */
Run run(double cable, bool shaped, bool turn_back = false) {
    // x: the trolley's position and speed, and the cable's angle and rate
    const auto crane = [cable](const ColVec<4>& x, const ColVec<1>& u) {
        const double a = (u(0) - x(1)) / kDriveLag;
        const double w = swing_omega(cable);
        return ColVec{x(1), a, x(3), -(((kGravity * damp::sin(x(2))) + (a * damp::cos(x(2)))) / cable) - (2.0 * kDamping * w * x(3))};
    };
    TrolleyCommand trolley{};
    Run            out{};
    bool           taken = trolley.go_to(kTarget);
    const auto     tick = [&](double t, const ColVec<1, float>& /*y*/) {
        if (turn_back && t >= 4.0) {
            taken = taken && trolley.go_to(2.0F);
            turn_back = false;
        }
        const float speed = shaped ? trolley.step() : trolley.move.step(static_cast<float>(kTs)).velocity;
        out.ended = (speed != 0.0F) ? t : out.ended;
        return speed;
    };
    const auto read = [](const ColVec<4>& x) { return ColVec{x(0)}; };
    const auto sim = sim::simulate_sampled(crane, read, tick, sim::FixedStepSolver(sim::RK4<4>{}, 1e-3), kTs, ColVec<4>{}, {0.0, kEnd});

    // The most over two swings, from 1 s after the last command, when the drive has settled
    const double settled = out.ended + 1.0;
    const double angle = analysis::error_info(sim, analysis::StateIndex{2}, {settled, settled + (4.0 * numbers::pi_v<double> / swing_omega(cable))}, 0.0).worst;
    out.left = (sim.success && taken) ? cable * damp::sin(angle) : 1e3;
    out.rest = sim.x.back()(0);
    out.t = sim.t;
    for (const auto& x : sim.x) {
        out.sway.push_back(cable * damp::sin(x(2)));
    }
    return out;
}

/** The load's own swing, logged as the firmware would: pulled 3 degrees aside and let go, 30 s of it through an encoder of 2000 counts a turn. */
design::RingDownFitResult<float> measure_swing(double cable) {
    constexpr double         kCount = 2.0 * numbers::pi_v<double> / 2000.0; // [rad]
    const auto               load = [cable](double, const ColVec<2>& x) { return ColVec{x(1), -(kGravity / cable * damp::sin(x(0))) - (2.0 * kDamping * swing_omega(cable) * x(1))}; };
    ColVec<2>                x{3.0 * numbers::pi_v<double> / 180.0, 0.0};
    damp::array<float, 1500> angle{};
    for (size_t i = 0; i < angle.size(); ++i) {
        angle[i] = static_cast<float>(kCount * std::round(x(0) / kCount));
        x = sim::RK4<2>{}.evolve(load, x, static_cast<double>(i) * kTs, kTs).x;
    }
    return design::fit_ring_down(angle, static_cast<float>(kTs));
}

} // namespace

int main() {
    bool       ok = true;
    const auto check = [&ok](bool cond, const char* claim) {
        if (!cond) {
            fmt::print("FAIL: {}\n", claim);
            ok = false;
        }
    };

    const Run  bare = run(kCable, false);
    const Run  shaped = run(kCable, true);
    const Run  back = run(kCable, true, true);
    const Run  back_bare = run(kCable, false, true);
    const auto delay = static_cast<double>(kShaper.max_delay()) * kTs;
    fmt::print("A load on {:.0f} m of cable swings at {:.3f} Hz. The trolley goes {:.0f} m.\n", kCable, swing_omega(kCable) / (2.0 * numbers::pi_v<double>), static_cast<double>(kTarget));
    fmt::print("  without the shaper: the command ends at {:.2f} s, and the load sways {:.1f} cm\n", bare.ended, 100.0 * bare.left);
    fmt::print("  with it:            at {:.2f} s, and {:.1f} cm\n", shaped.ended, 100.0 * shaped.left);
    fmt::print("  turned back to 2 m at 4 s: {:.1f} cm, against {:.1f} cm without it, and the trolley rests at {:.4f} m\n", 100.0 * back.left, 100.0 * back_bare.left, back.rest);

    const auto   swing = measure_swing(kCable);
    const double measured = static_cast<double>(swing.mode.omega_n) / (2.0 * numbers::pi_v<double>);
    const auto   commissioned = design::input_shaper(swing.mode, static_cast<float>(kTs), design::EI{.tolerance = 0.05F});
    fmt::print("  30 s of the load's own swing give {:.4f} Hz and a damping ratio of {:.4f}, and a shaper with {} ticks of delay, against {}\n", measured, static_cast<double>(swing.mode.damping_ratio), commissioned.max_delay(), kShaper.max_delay());

    fmt::print("\n  cable    swing     without   with      left\n");
    std::vector<double> lengths{};
    std::vector<double> without{};
    std::vector<double> with{};
    double              worst_in_band = 0.0;
    for (double cable = 2.0; cable <= 10.01; cable += 0.5) {
        const double b = run(cable, false).left;
        const double s = run(cable, true).left;
        fmt::print("  {:4.1f} m   {:.3f} Hz  {:5.1f} cm  {:5.2f} cm  {:5.1f} %\n", cable, swing_omega(cable) / (2.0 * numbers::pi_v<double>), 100.0 * b, 100.0 * s, 100.0 * s / b);
        lengths.push_back(cable);
        without.push_back(100.0 * b);
        with.push_back(100.0 * s);
        if (cable >= 3.5 && cable <= 7.5) {
            worst_in_band = damp::max(worst_in_band, s / b);
        }
    }

    check(swing.success && damp::abs((static_cast<double>(swing.mode.omega_n) / swing_omega(kCable)) - 1.0) < 2e-3, "the swing's own record gives its frequency within 0.2 %");
    check(damp::abs(static_cast<double>(swing.mode.damping_ratio) - kDamping) < 1e-3, "and its damping ratio within 0.001");
    check(commissioned.success && commissioned.max_delay() + 1 >= kShaper.max_delay() && commissioned.max_delay() <= kShaper.max_delay() + 1, "the shaper designed on that record is the nameplate's, within a tick");
    check(bare.left > 0.2, "without the shaper the load sways more than 20 cm after the move");
    check(shaped.left < 0.055 * bare.left, "at the cable's design length the shaper leaves its 5 % of that");
    check(worst_in_band < 0.055, "from 3.5 m to 7.5 m of cable it leaves no more than that");
    check(with.front() > 0.3 * without.front(), "at 2 m, far outside the band, it leaves more than 30 %");
    check(damp::abs(shaped.ended - bare.ended - delay) < 1.5 * kTs, "the shaper ends the move later by its longest delay");
    check(back.left < 0.055 * back_bare.left, "a new target mid-move leaves the load as still");
    check(damp::abs(shaped.rest - static_cast<double>(kTarget)) < 1e-3 && damp::abs(back.rest - 2.0) < 1e-3, "the trolley stops within 1 mm of its target");

    using namespace plotlypp;
    Figure     fig;
    const auto line = [&fig](const std::vector<double>& x, const std::vector<double>& y, const char* name, size_t color, bool below) {
        fig.addTrace(Scatter().x(x).y(y).mode({Scatter::Mode::Lines}).name(name).legendgroup(name).showlegend(!below).xaxis(below ? "x2" : "x").yaxis(below ? "y2" : "y").line([&](auto& ln) { ln.color(plot::panel_color(color)); }));
    };
    line(bare.t, bare.sway, "without the shaper", 1, false);
    line(shaped.t, shaped.sway, "with it", 0, false);
    line(lengths, without, "without the shaper", 1, true);
    line(lengths, with, "with it", 0, true);
    fig.setLayout(Layout().title([](auto& t) { t.text("Overhead crane: the load's sway, with and without an EI shaper"); }).xaxis(Layout::Xaxis().title([](auto& t) { t.text("Time (s)"); }).anchor("y")).yaxis(Layout::Yaxis().title([](auto& t) { t.text("sway (m)"); }).domain({0.58, 1.0})).xaxis(2, Layout::Xaxis().title([](auto& t) { t.text("Cable (m), the shaper designed at 5 m"); }).anchor("y2")).yaxis(2, Layout::Yaxis().title([](auto& t) { t.text("sway left (cm)"); }).domain({0.0, 0.42})));
    plot::write_html(fig, "plots/motion/input_shaper.html");
    return ok ? 0 : 1;
}
