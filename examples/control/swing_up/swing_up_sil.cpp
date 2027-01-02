// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file swing_up_sil.cpp
 * @brief A cart swings its pendulum up and balances it — host SIL: the sketch's tick on a heavier pendulum with friction
 *
 * The pendulum hangs at the start. Once it is up, the cart is sent along the track, and then the bob gets a blow that the force
 * cannot hold: it falls, and the same law swings it up again. The simulated bob is 15 % heavier than the model's, the
 * friction on the cart a third higher, and both encoders read in whole counts.
 * Host only. Flashable path: swing_up_sketch.cpp + swing_up_controller.hpp.
 *
 * Plots: examples/plots/control/swing_up.html, and swing_up_3d.html, an animation with the plan of each tick
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "../../animate_3d.hpp"
#include "damp/simulation/plot_plotly.hpp"
#include "damp/workbench.hpp"
#include "fmt/base.h"
#include "fmt/core.h"
#include "swing_up_controller.hpp"

using namespace damp;
using namespace damp::examples_swing_up;

namespace {

constexpr double kTurn = 2.0 * numbers::pi_v<double>;
constexpr double kLength = 0.3; // [m], the pendulum's

// The scenario, in seconds
constexpr double kAside = 2.5; // the cart is sent along the track
constexpr double kBlow = 4.0;  // and the bob gets a blow
constexpr double kEnd = 8.0;
constexpr double kPlace = 0.15; // [m]
constexpr double kPush = 12.0;  // [rad/s], the blow: 3.6 m/s at the bob

/// The machine: the model's equations, with a bob of 0.23 kg for 0.2, and more friction on the cart and at the pivot
struct Machine {
    constexpr ColVec<4, double> operator()(const ColVec<4, double>& x, const ColVec<1, double>& u) const {
        constexpr double cart = 0.5;
        constexpr double bob = 0.23;
        constexpr double g = 9.81;
        const auto [s, c] = damp::sincos(x[2]);
        const double force = u[0] - (0.4 * x[1]);
        const double a = (force + (bob * s * ((kLength * x[3] * x[3]) - (g * c)))) / (cart + (bob * s * s));
        return {x[1], a, x[3], (((g * s) - (a * c)) / kLength) - (0.05 * x[3])};
    }
};

ColVec<2, float> encoders(const ColVec<4, double>& x) {
    return ColVec{damp::nearbyint(x[0] / kCartCount) * kCartCount, damp::nearbyint(x[2] / kPoleCount) * kPoleCount}.as<float>();
}

double from_upright(double angle) {
    return std::remainder(angle, kTurn);
}

struct Run {
    sim::SimulationResult<1, 1, 1>         trace{}; // x = the cart's position, y = the pendulum from upright, and u = the force
    std::vector<std::vector<Vec2<double>>> plans{}; // the bob's way in each tick's plan
    std::vector<double>                    angle{}; // [rad], the turns counted
};

/** The cart, the pendulum, and the plan of each tick, to scale. */
void animate(const Run& run) {
    using namespace damp::examples_plot3d;
    constexpr double rail = 0.45; // [m] over the ground
    constexpr int    kBetween = 1;
    const auto       bob_at = [](double p, double angle) { return Vec3<double>{p + (kLength * std::sin(angle)), 0.0, rail + (kLength * std::cos(angle))}; };

    Scene scene{.title = "One nonlinear MPC swings a pendulum up, balances it, and catches it after a blow", .dt = kTs / kBetween};
    scene.box = {.x = {-0.8, 0.8}, .y = {-0.3, 0.3}, .z = {0.0, 0.9}, .eye_x = 0.0, .eye_y = -1.6, .eye_z = 0.75, .center_z = rail};
    scene.styles = {{.name = "the track", .color = "#888888", .static_geometry = true}, {.name = "the plan, 1 s ahead", .color = "#ff7f0e"}};
    const double    end = kTrack + 0.1;
    const Polyline3 track{.x = {-end, -end, end, end}, .y = {0.0, 0.0, 0.0, 0.0}, .z = {rail + 0.05, rail, rail, rail + 0.05}};

    Body cart{.solids = {{.size = {0.12, 0.08, 0.05}, .color = "#4a6fa5"}}, .name = "the cart"};
    Body pendulum{
        .solids = {{.shape = Solid::Shape::cylinder, .size = {0.006, 0.006, kLength}, .at = {.translation = {0.0, -0.05, 0.5 * kLength}}, .color = "#cccccc"}, {.shape = Solid::Shape::cylinder, .size = {0.03, 0.03, 0.04}, .at = {.translation = {0.0, -0.05, kLength}}, .color = "#d62728"}},
        .name = "the pendulum",
    };
    for (size_t k = 0; k < run.angle.size(); ++k) {
        const double p = run.trace.x[k][0];
        const double half = 0.5 * run.angle[k];
        cart.track.push_back({.translation = {p, 0.0, rail}});
        pendulum.track.push_back({.orientation = {std::cos(half), 0.0, std::sin(half), 0.0}, .translation = {p, 0.0, rail}});
        Polyline3 ahead{};
        for (const auto& plan : run.plans[k]) {
            const auto at = bob_at(plan[0], plan[1]);
            ahead.x.push_back(round5(at[0]));
            ahead.y.push_back(-0.05);
            ahead.z.push_back(round5(at[2]));
        }
        scene.lines.push_back({track, ahead});
    }
    scene.bodies = {cart, pendulum};
    scene.count = scene.lines.size();
    write_animated_scene("plots/control/swing_up_3d.html", scene);
}

} // namespace

int main() {
    fmt::print("===== A pendulum swung up and balanced by one nonlinear MPC =====\n");
    SwingUp machine; // the sketch's, in float
    ColVec  x{0.0, 0.0, numbers::pi_v<double>, 0.0};
    machine.begin(encoders(x));

    Run           run;
    sim::Recorder record;
    double        up_first = 0.0;  // [s] the last time that it was not upright, before the blow ...
    double        up_again = 0.0;  // ... and after it
    double        furthest = 0.0;  // [m]
    double        strongest = 0.0; // [N]
    double        fell_to = 0.0;   // [rad], after the blow
    size_t        iterations = 0;
    const auto    ticks = static_cast<int>(std::lround(kEnd / kTs));
    for (int k = 0; k < ticks; ++k) {
        const double t = k * kTs;
        if (k == static_cast<int>(std::lround(kBlow / kTs))) {
            x[3] += kPush;
        }
        const double place = t < kAside ? 0.0 : kPlace;
        const double force = static_cast<double>(machine.step(static_cast<float>(place), encoders(x)));
        const auto&  law = machine.law();

        run.trace.t.push_back(t);
        run.trace.x.push_back(ColVec{x[0]});
        run.trace.y.push_back(ColVec{x[2] / kTurn});
        run.trace.u.push_back(ColVec{force});
        run.angle.push_back(x[2]);
        auto& plan = run.plans.emplace_back();
        for (const auto& state : law.planned_states()) {
            plan.push_back({static_cast<double>(state[0]), static_cast<double>(state[2])});
        }
        record.at(t);
        record("QP iterations", static_cast<double>(law.last_iterations()));

        iterations = std::max(iterations, law.last_iterations());
        strongest = std::max(strongest, std::abs(force));
        for (int i = 0; i < 20; ++i) {
            x = detail::rk4_step<4, 1, double>(Machine{}, x, ColVec{force}, kTs / 20.0);
            furthest = std::max(furthest, std::abs(x[0]));
        }
        const double off = std::abs(from_upright(x[2]));
        if (off > 0.1) {
            (t < kBlow ? up_first : up_again) = t;
        }
        fell_to = t < kBlow ? fell_to : std::max(fell_to, off);
    }
    run.trace.signals = record.take();

    fmt::print("  hanging to upright: {:.2f} s, with {:.1f} N at most and {:.3f} m from the middle\n", up_first, strongest, furthest);
    fmt::print("  after the blow: it falls to {:.0f} deg from upright, and is up again {:.2f} s later\n", fell_to * 360.0 / kTurn, up_again - kBlow);
    fmt::print("  at the end: {:.4f} m from its place, and {:.3f} deg from upright\n", std::abs(x[0] - kPlace), std::abs(from_upright(x[2])) * 360.0 / kTurn);
    fmt::print("  at most {} iterations of the QP in a tick, and {} bytes of memory\n", iterations, sizeof(SwingUp));

    plot::write_html(
        plot::plot_simulation(
            run.trace, "A pendulum swung up and balanced by one nonlinear MPC",
            {.names = {.x = {"cart [m]"}, .y = {"pendulum [turns from upright]"}, .u = {"force [N]"}}, .events = {{.t = kAside, .label = "to 0.15 m"}, {.t = kBlow, .label = "a blow on the bob"}}}
        ),
        "plots/control/swing_up.html"
    );
    animate(run);
    fmt::print("\nPlots written to plots/control/swing_up.html and swing_up_3d.html\n");

    bool       ok = true;
    const auto check = [&ok](bool cond, const char* what) {
        if (!cond) {
            fmt::print("FAIL: {}\n", what);
            ok = false;
        }
    };
    check(up_first < 1.5, "the pendulum is up within 1.5 s");
    check(strongest <= kForce && furthest < kTrack + 0.03, "the force stays inside its limit, and the cart on the track");
    check(fell_to > 0.9 * numbers::pi_v<double> && up_again - kBlow < 3.0, "the blow throws it over, and the same law has it up again within 3 s");
    check(std::abs(x[0] - kPlace) < 0.01 && std::abs(from_upright(x[2])) < 0.01, "at the end it balances at the place that the cart was sent to");
    return ok ? 0 : 1;
}
