// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file gantry_crane_sil.cpp
 * @brief Gantry crane with a hanging load — host SIL: one job under four controllers, in still air and in a gust
 *
 * The nonlinear load hangs from a trolley whose drive follows its speed command with a lag, while the
 * hoist shortens the cable from 7 m to 4 m. The job is 8 m across. An S-curve and the same curve through an
 * input shaper run open loop. The LQR tracks the planned path of the load, and the MPC gets the target
 * alone. Host only. Flashable path: gantry_crane_sketch.cpp + gantry_crane_controller.hpp.
 */

#include <array>
#include <cstddef>
#include <vector>

#include "animate_3d.hpp"
#include "damp/simulation/plot_plotly.hpp"
#include "damp/trajectory/input_shaper.hpp"
#include "damp/trajectory/trajectory_design.hpp"
#include "damp/workbench.hpp"
#include "fmt/format.h"
#include "gantry_crane_controller.hpp"

using namespace damp;
using namespace damp::examples_gantry_crane;

namespace {

constexpr double kEnd = 40.0;       // [s]
constexpr double kStep = 0.01;      // [s], the simulation's step, which it records
constexpr double kGustStart = 9.0;  // [s], as the trolley slows down
constexpr double kGustLength = 2.0; // [s]
constexpr double kGust = 0.5;       // [m/s²], the wind's force over the load's mass: 5 % of its weight
constexpr double kClose = 0.05;     // [m], the load is there when it stays this near

// The open-loop command: the trolley's fastest S-curve, and a shaper for the swing in the middle of the hoist's travel
constexpr auto kCurve = design::trajectory(
    design::StartBoundary{0.0}, design::EndBoundary{kDistance}, design::VelocityLimit{kSpeedMax}, design::AccelerationLimit{kAccelMax}, design::JerkLimit{2.0}
);
constexpr double kSwing = damp::sqrt(kGravity / kCables[1]) / (2.0 * numbers::pi_v<double>); // [Hz]
constexpr auto   kShaper = design::input_shaper({.frequency = kSwing, .damping_ratio = kDamping}, kTs, design::EI{.tolerance = 0.05});

/** The hoist's length and its derivatives. It does the same in every run. */
trajectory::Jet<2, double> cable_at(double t) { return trajectory::eval_jet<2>(kMove.hoist, t); }

struct Run {
    std::vector<double> t{};
    std::vector<double> trolley{}; ///< [m]
    std::vector<double> load{};    ///< [m]
    std::vector<double> cable{};   ///< [m]
    double              there{0};  ///< [s], when the load is within kClose of the target for good; kEnd if it never is
    double              left{0};   ///< [m], the most the load is off over the last 10 s
    double              far{0};    ///< [m], as far as the trolley goes
    double              lean{0};   ///< [rad], the most the cable leans
    double              speed{0};  ///< [m/s], the largest command
    double              ramp{0};   ///< [m/s²], and its fastest change
    bool                success{false};
};

/** The crane under @p tick, (t, reading, cable) → the drive's speed, to @p target. */
template<typename Tick>
Run run(Tick&& tick, double gust, double target = kDistance) {
    const auto crane = [gust](double t, const ColVec<4>& x, const ColVec<1>& u) {
        const auto   L = cable_at(t);
        const double wind = (t >= kGustStart && t < kGustStart + kGustLength) ? gust : 0.0;
        const double a = (u(0) - x(1)) / kDriveLag;
        const double pull = (kGravity * damp::sin(x(2))) + ((a - wind) * damp::cos(x(2))) + (2.0 * L[1] * x(3)); // the hoist pulls along the cable: L̈ is in its tension alone
        return ColVec{x(1), a, x(3), -(pull / L[0]) - (2.0 * kDamping * damp::sqrt(kGravity / L[0]) * x(3))};
    };
    // The trolley's encoder to 0.5 mm, and the angle sensor to 1 mrad
    auto       read = sim::noisy([](const ColVec<4>& x) { return ColVec{x(0), x(2)}; }, ColVec{5e-4, 1e-3}, 2026);
    const auto law = [&](double t, const ColVec<2, float>& y) {
        const float cable = static_cast<float>(cable_at(t)[0]);
        return tick(t, crane_reading(y(0), y(1), cable), cable);
    };
    const auto sim = sim::simulate_sampled(crane, read, law, sim::FixedStepSolver(sim::RK4<4>{}, kStep), kTs, ColVec<4>{}, {0.0, kEnd});

    Run out{};
    out.success = sim.success;
    for (size_t i = 0; i < sim.t.size(); ++i) {
        const double t = sim.t[i];
        const double L = cable_at(t)[0];
        const double load = sim.x[i](0) + (L * damp::sin(sim.x[i](2)));
        const double off = damp::abs(load - target);
        out.t.push_back(t);
        out.trolley.push_back(sim.x[i](0));
        out.load.push_back(load);
        out.cable.push_back(L);
        out.there = (off > kClose) ? t : out.there;
        out.left = (t > kEnd - 10.0) ? damp::max(out.left, off) : 0.0;
        out.far = damp::max(out.far, sim.x[i](0));
        out.lean = damp::max(out.lean, damp::abs(sim.x[i](2)));
    }
    double last = 0.0;
    for (const auto& u : sim.command) {
        out.speed = damp::max(out.speed, damp::abs(u(0)));
        out.ramp = damp::max(out.ramp, damp::abs(u(0) - last) / kTs);
        last = u(0);
    }
    return out;
}

constexpr float kHalf = static_cast<float>(0.5 * kTs); // a tick's command holds for a period: its middle's

Run s_curve(double gust) {
    const auto move = kCurve.as<float>();
    return run([&](double t, const ColVec<2, float>& /*y*/, float /*cable*/) { return move.eval(static_cast<float>(t) + kHalf).velocity; }, gust);
}

Run shaped(double gust) {
    const auto          move = kCurve.as<float>();
    Law<kShaper, float> shaper{};
    return run([&](double t, const ColVec<2, float>& /*y*/, float /*cable*/) { return shaper.step(move.eval(static_cast<float>(t) + kHalf).velocity); }, gust);
}

/** The drive's speed of the planned path alone, with nothing to correct it. */
Run path_alone(double gust) {
    const auto move = kMove.as<float>();
    return run([&](double t, const ColVec<2, float>& /*y*/, float /*cable*/) { return move.at(static_cast<float>(t)).u; }, gust);
}

Run path_and_lqr(double gust) {
    const auto             move = kMove.as<float>();
    Law<kPathTable, float> law{};
    return run([&](double t, const ColVec<2, float>& y, float cable) {
        const auto plan = move.at(static_cast<float>(t));
        static_cast<void>(law.set_schedule(cable));
        return law.step(plan.x, plan.u, y);
    }, gust);
}

/** The MPC to 8 m, or, with `turn_back`, to 3 m from 5 s on. */
Run target_and_mpc(double gust, bool turn_back = false) {
    Law<kTargetTable, float> law{};
    const double             target = turn_back ? 3.0 : kDistance;
    return run([&](double t, const ColVec<2, float>& y, float cable) {
        static_cast<void>(law.set_schedule(cable));
        return law.step(static_cast<float>((t < 5.0) ? kDistance : target), y);
    }, gust, target);
}

using Runs = std::array<Run, 4>;
constexpr std::array<const char*, 4> kNames{"S-curve", "S-curve and shaper", "planned path and LQR", "target and MPC"};

Runs all(double gust) { return {s_curve(gust), shaped(gust), path_and_lqr(gust), target_and_mpc(gust)}; }

void print(const char* title, const Runs& runs) {
    fmt::print("\n{}\n  {:<22} {:>9} {:>12} {:>13} {:>10}\n", title, "", "there at", "off at 30 s+", "trolley to", "leans");
    for (size_t i = 0; i < runs.size(); ++i) {
        const Run& r = runs[i];
        fmt::print("  {:<22} {:>9} {:9.1f} cm {:11.3f} m {:5.0f} mrad\n", kNames[i], (r.there < kEnd - 1.0) ? fmt::format("{:.1f} s", r.there) : "never", 100.0 * r.left, r.far, 1e3 * r.lean);
    }
}

/** The four cranes side by side in the gust, to scale: each one's trolley, cable, and load, on its own lane. */
void animate(const Runs& runs) {
    using namespace damp::examples_plot3d;
    constexpr size_t every = 2;  // recorded steps a frame: 50 frames a second
    constexpr double lane = 3.0; // [m] between the cranes
    constexpr double top = 8.5;  // [m], the rail over the ground
    constexpr double box = 0.4;  // [m], half the load's width

    // One line through every edge of the load, a cube that hangs by the middle of its top
    constexpr std::array<std::array<double, 3>, 17> kCube{{
        {1, 1, 0},
        {1, -1, 0},
        {-1, -1, 0},
        {-1, 1, 0},
        {1, 1, 0},
        {1, 1, -2},
        {1, -1, -2},
        {1, -1, 0},
        {1, -1, -2},
        {-1, -1, -2},
        {-1, -1, 0},
        {-1, -1, -2},
        {-1, 1, -2},
        {-1, 1, 0},
        {-1, 1, -2},
        {1, 1, -2},
        {1, 1, 0},
    }};

    Polyline3  rails{};
    Polyline3  target{};
    const auto add = [](Polyline3& line, double x, double y, double z) {
        const auto to_mm = [](double v) { return damp::nearbyint(1e3 * v) / 1e3; }; // a smaller file
        line.x.push_back(to_mm(x));
        line.y.push_back(to_mm(y));
        line.z.push_back(to_mm(z));
    };
    std::vector<TraceStyle> styles{
        {.name = "the track", .color = "#888888", .static_geometry = true},
        {.name = "the target", .color = "#888888", .dash = "dash", .static_geometry = true},
    };
    for (size_t k = 0; k < runs.size(); ++k) {
        const double y = lane * static_cast<double>(k);
        for (const double x : {-0.5, kTrackEnd, -0.5}) {
            add(rails, x, y, top);
        }
        for (const double z : {0.0, top, 0.0}) {
            add(target, kDistance, y, z);
        }
        styles.push_back({.name = kNames[k], .color = plot::panel_color(k)});
    }

    std::vector<std::vector<Polyline3>> frames{};
    std::vector<double>                 times{};
    for (size_t i = 0; i < runs[0].t.size() && runs[0].t[i] <= 25.0; i += every) {
        std::vector<Polyline3> frame{rails, target};
        for (size_t k = 0; k < runs.size(); ++k) {
            const Run&   r = runs[k];
            const double y = lane * static_cast<double>(k);
            const double x = r.trolley[i];
            const double z = r.load[i];
            const double hook = top - damp::sqrt((r.cable[i] * r.cable[i]) - ((z - x) * (z - x)));
            Polyline3    crane{};
            for (const double end : {x - box, x + box, x}) {
                add(crane, end, y, top);
            }
            add(crane, z, y, hook);
            for (const std::array<double, 3>& corner : kCube) {
                add(crane, z + (box * corner[0]), y + (box * corner[1]), hook + (box * corner[2]));
            }
            frame.push_back(crane);
        }
        frames.push_back(frame);
        times.push_back(runs[0].t[i]);
    }
    SceneBox view = fit_scene_box(-0.5, kTrackEnd, 0.0, 3.0 * lane, 0.0, top);
    view.eye_x = 0.0;
    view.eye_y = -11.0;
    view.eye_z = 7.0;
    write_animated_scatter3d("plots/motion/gantry_crane_3d.html", styles, frames, times, kStep * static_cast<double>(every), "Gantry crane: one move four ways, in a gust from 9 s to 11 s", view);
}

void draw(const Runs& still, const Runs& gust) {
    using namespace plotlypp;
    Figure     fig;
    const auto lines = [&fig](const Runs& runs, bool below) {
        for (size_t k = 0; k < runs.size(); ++k) {
            std::vector<double> t{};
            std::vector<double> z{};
            for (size_t i = 0; i < runs[k].t.size() && runs[k].t[i] <= 30.0; i += 5) {
                t.push_back(runs[k].t[i]);
                z.push_back(runs[k].load[i]);
            }
            fig.addTrace(Scatter().x(t).y(z).mode({Scatter::Mode::Lines}).name(kNames[k]).legendgroup(kNames[k]).showlegend(!below).xaxis(below ? "x2" : "x").yaxis(below ? "y2" : "y").line([k](auto& ln) { ln.color(plot::panel_color(k)); }));
        }
    };
    lines(still, false);
    lines(gust, true);
    fig.setLayout(Layout().title([](auto& t) { t.text("Gantry crane: the load's position, in still air and in a gust from 9 s to 11 s"); }).xaxis(Layout::Xaxis().anchor("y")).yaxis(Layout::Yaxis().title([](auto& t) { t.text("still air (m)"); }).domain({0.54, 1.0})).xaxis(2, Layout::Xaxis().title([](auto& t) { t.text("Time (s)"); }).anchor("y2")).yaxis(2, Layout::Yaxis().title([](auto& t) { t.text("gust (m)"); }).domain({0.0, 0.46})));
    plot::write_html(fig, "plots/motion/gantry_crane.html");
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

    const Runs still = all(0.0);
    const Runs gust = all(kGust);
    const Run  back = target_and_mpc(0.0, true);
    const Run  plan = path_alone(0.0);

    fmt::print("A load goes {:.0f} m across while its cable shortens from {:.0f} m to {:.0f} m.\n", kDistance, kMove.hoist.coeffs[0], kMove.hoist.end_position);
    fmt::print("It is there once it stays within {:.0f} cm. The trolley should stop by {:.2f} m, and the cable lean by {:.0f} mrad at most.\n", 100.0 * kClose, kTrackEnd, 1e3 * kAngleMax);
    print("Still air", still);
    print("A gust of 5 % of the load's weight for 2 s, as the trolley slows down", gust);
    fmt::print("\nThe MPC's target moved back to 3 m at 5 s: there at {:.1f} s, {:.1f} cm off after 30 s\n", back.there, 100.0 * back.left);
    fmt::print("The planned path alone in still air, with no LQR: there at {:.1f} s, {:.1f} cm off after 30 s\n", plan.there, 100.0 * plan.left);

    for (const Runs& runs : {still, gust}) {
        for (const Run& r : runs) {
            check(r.success, "every simulation reaches the end");
            check(r.speed <= kSpeedMax + 1e-6 && r.ramp <= kAccelMax + 1e-5, "every command keeps the drive's speed and its ramp");
        }
        check(runs[2].left < 0.02 && runs[3].left < 0.02, "the LQR and the MPC leave the load within 2 cm");
        check(runs[2].there < 17.0 && runs[3].there < 15.0, "the LQR has it there by 17 s, and the MPC by 15 s");
        check(runs[3].far < kTrackEnd + 0.005, "the MPC stops the trolley at the end of the track");
    }
    const double done = kMove.rise.duration + kMove.cruise + kMove.fall.duration;
    check(plan.success && plan.left < 0.01, "the planned path alone leaves less than 1 cm of swing in still air");
    check(still[2].there < done, "and with the LQR the load is there before the path ends");
    check(still[2].lean < 0.055 && still[2].lean < 0.75 * still[3].lean, "the planned path leans the cable less than the MPC does");
    check(still[3].lean < kAngleMax, "the MPC keeps the cable's angle in still air");
    check(gust[3].lean < 0.8 * gust[2].lean, "and lets it lean less than the LQR does in the gust");
    check(still[0].left > 0.3, "the S-curve alone leaves more than 30 cm of swing");
    check(still[1].there < 16.0, "the shaper brings the load there in still air");
    check(gust[1].left > 0.2, "and leaves the swing that the gust starts");
    check(gust[2].far > kTrackEnd + 0.02, "the LQR runs past the end of the track to catch the load in the gust");
    check(back.success && back.there < 15.0 && back.left < 0.02, "the MPC takes a new target mid-move");

    draw(still, gust);
    animate(gust);
    return ok ? 0 : 1;
}
