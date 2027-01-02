// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file arm_on_rail_sil.cpp
 * @brief Six-axis arm on a rail — host SIL: the sketch's tick on drives that lag, beside the same machine with its rail left to follow the tool, and a 3D animation
 *
 * Both machines lay the same bead, under the same limits on every joint. Each drive is a position loop of its own, the rail's much
 * softer than the arm's.
 * Host only. Flashable path: arm_on_rail_sketch.cpp + arm_on_rail_controller.hpp.
 */

#include <array>
#include <cstddef>
#include <vector>

#include "animate_3d.hpp"
#include "arm_on_rail_controller.hpp"
#include "damp/workbench.hpp"
#include "fmt/format.h"

using namespace damp;
using namespace damp::examples_arm_on_rail;

namespace {

/// Each drive's position loop [rad/s]: 5 Hz on the rail's rack, which carries the arm, and 20 Hz on the arm's gears
constexpr Joints<> kDrive{31.0, 126.0, 126.0, 126.0, 126.0, 126.0, 126.0};
constexpr double   kDriveDamping = 0.8;
constexpr double   kHold = 0.3; // [s], at home before the job

/** The drives' motion: x = [the joints, their speeds], and u = [the positions and the speeds asked for, and when]. */
ColVec<14> drives(double t, const ColVec<14>& x, const ColVec<15>& u) {
    ColVec<14> out{};
    for (size_t j = 0; j < 7; ++j) {
        const double to = u(j) + (u(7 + j) * (t - u(14))); // a drive goes on at the speed between two of the controller's ticks
        out[j] = x(7 + j);
        out[7 + j] = (kDrive[j] * kDrive[j] * (to - x(j))) + (2.0 * kDriveDamping * kDrive[j] * (u(7 + j) - x(7 + j)));
    }
    return out;
}

/** What a machine did at each tick. */
struct Run {
    std::vector<Joints<>> q{};
    std::vector<double>   off{};     ///< [m], how far the nozzle is from where it should be on the bead: 0 before and after it
    std::array<double, 3> from{};    ///< [s], when each stage starts
    double                worst{0};  ///< [m], the most it is off along the bead
    double                glue{0};   ///< [s], the bead's
    double                done{0};   ///< [s], home again
    double                travel{0}; ///< [m], the rail's along the bead
    double                shake{0};  ///< [m/s²], the most the rail speeds up or slows down along the bead
    bool                  success{false};
};

constexpr size_t at_stage(Stage s) { return static_cast<size_t>(s); }

Vec3<double> nozzle_at(const Joints<>& q) { return kArm<>.forward(q).translation; }

Run run(Gluer machine, const BeadPlan& plan) {
    Run                       out{.glue = plan.duration};
    const auto                path = nozzle_path();
    std::vector<Vec3<double>> aim{nozzle_at(kHome)};
    std::vector<Stage>        stage{Stage::approach};
    ColVec<14>                x0{};
    for (size_t j = 0; j < 7; ++j) {
        x0[j] = kHome[j];
    }
    const auto tick = [&](double t, const ColVec<14>& /*y*/) {
        ColVec<15> u{};
        u[14] = t + kTs; // when the joints should be there
        const Stage now = machine.stage();
        if (t < kHold) {
            for (size_t j = 0; j < 7; ++j) {
                u[j] = kHome[j];
            }
        } else {
            const Plan to = machine.step();
            for (size_t j = 0; j < 7; ++j) {
                u[j] = static_cast<double>(to[j].position);
                u[7 + j] = static_cast<double>(to[j].velocity);
            }
        }
        stage.push_back(now);
        aim.push_back((now == Stage::glue) ? path(static_cast<double>(machine.glue.profile().path(machine.glue.time()).position)).point : Vec3<double>{});
        return u;
    };
    const double duration = static_cast<double>(machine.approach.duration() + machine.glue.duration() + machine.retreat.duration());
    const auto   sim = sim::simulate_sampled(
        drives, [](const ColVec<14>& x) { return x; }, tick, sim::FixedStepSolver(sim::RK4<14>{}, kTs), kTs, x0, {0.0, kHold + duration + 0.3}
    );

    out.success = sim.success && machine.done();
    for (size_t i = 0; i < stage.size() && i < sim.x.size(); ++i) {
        Joints<> q{};
        for (size_t j = 0; j < 7; ++j) {
            q[j] = sim.x[i](j);
        }
        const double off = (stage[i] == Stage::glue) ? (nozzle_at(q) - aim[i]).norm() : 0.0;
        out.worst = damp::max(out.worst, off);
        out.off.push_back(off);
        if (i > 0) {
            out.travel += (stage[i] == Stage::glue) ? damp::abs(q[0] - out.q.back()[0]) : 0.0;
            if (stage[i] != stage[i - 1]) {
                out.from[at_stage(stage[i])] = kTs * static_cast<double>(i);
            }
        }
        out.q.push_back(q);
    }
    out.done = kHold + duration;
    for (size_t i = 0; i < 4000; ++i) {
        out.shake = damp::max(out.shake, damp::abs(plan.eval(plan.duration * static_cast<double>(i) / 4000.0)[0].acceleration));
    }
    return out;
}

// ---- The animation -------------------------------------------------------------------------

using namespace damp::examples_plot3d;

constexpr size_t kEvery = 16;         // ticks a frame: 62.5 frames a second
constexpr double kFloorToFoot = 0.14; // [m], the arm's base frame over the floor

Pose<double> at(double x, double y, double z) { return {.translation = {x, y, z}}; }

/** A cylinder along x or y of its body's frame. */
Pose<double> lying(char along, double x, double y, double z) {
    const double half = damp::sqrt(0.5);
    return {.orientation = (along == 'x') ? Quaternion<double>{half, 0.0, half, 0.0} : Quaternion<double>{half, -half, 0.0, 0.0}, .translation = {x, y, z}};
}

/** One machine and its table, its rail @p behind the front one's, added to @p scene. */
void add_machine(Scene& scene, const Run& r, double behind, const std::string& name) {
    using enum Solid::Shape;
    const char* const paint = "#e8792b";
    const char* const dark = "#3b4048";
    const char* const steel = "#aab2bb";
    // The workshop's x is along the rail, y across it, and z up: the arm's base frame has them as its z, x, and y
    const Pose<double> workshop_from_base{.orientation = {0.5, 0.5, 0.5, 0.5}, .translation = {0.0, -behind, kFloorToFoot}};

    Body still{
        .solids = {
            {.shape = box, .size = {4.3, 0.06, 0.06}, .at = at(0.0, -0.15, 0.03), .color = steel},
            {.shape = box, .size = {4.3, 0.06, 0.06}, .at = at(0.0, 0.15, 0.03), .color = steel},
            {.shape = box, .size = {kLength + 0.3, 0.42, 0.03}, .at = at(0.0, kAcross, kFloorToFoot + kTable - 0.02), .color = "#c9ced4"},
            {.shape = box, .size = {kLength, 0.3, kFloorToFoot + kTable - 0.035}, .at = at(0.0, kAcross, 0.5 * (kFloorToFoot + kTable - 0.035)), .color = "#6b7480"},
        },
        .track = {at(0.0, -behind, 0.0)},
    };
    std::array<Body, 7> parts{}; // each moves with the frame after its joint, the carriage first
    parts[0].solids = {
        {.shape = box, .size = {0.42, 0.46, 0.07}, .at = at(0.0, 0.0, 0.035 - 0.07), .color = dark},
        {.shape = cylinder, .size = {0.13, 0.1, 0.36}, .at = at(0.0, 0.0, 0.18), .color = dark},
    };
    parts[1].solids = {
        {.shape = cylinder, .size = {0.09, 0.08, 0.16}, .at = lying('y', 0.0, -0.07, 0.0), .color = paint},
        {.shape = cylinder, .size = {0.075, 0.075, 0.2}, .at = at(0.0, 0.0, 0.0), .color = dark},
    };
    parts[2].solids = {
        {.shape = cylinder, .size = {0.062, 0.05, 0.6}, .at = lying('x', -0.3, 0.0, 0.0), .color = paint},
        {.shape = cylinder, .size = {0.062, 0.062, 0.16}, .at = at(0.0, 0.0, 0.0), .color = dark},
    };
    parts[3].solids = {{.shape = cylinder, .size = {0.055, 0.05, 0.17}, .at = at(0.0, 0.0, 0.085), .color = paint}};
    parts[4].solids = {
        {.shape = cylinder, .size = {0.034, 0.042, 0.38}, .at = lying('y', 0.0, 0.19, 0.0), .color = paint},
        {.shape = cylinder, .size = {0.04, 0.04, 0.09}, .at = at(0.0, 0.0, 0.0), .color = dark},
    };
    parts[5].solids = {{.shape = cylinder, .size = {0.03, 0.026, 0.08}, .at = at(0.0, 0.0, 0.03), .color = paint}};
    parts[6].solids = {
        {.shape = cylinder, .size = {0.024, 0.024, 0.1}, .at = at(0.0, 0.0, -0.085), .color = dark},
        {.shape = cylinder, .size = {0.02, 0.004, 0.035}, .at = at(0.0, 0.0, -0.0175), .color = "#c98a3c"},
    };

    Bead glue{.width = 0.014, .height = 0.01, .start = r.from[at_stage(Stage::glue)], .dt = 8.0 * kTs};
    for (size_t i = 0; i < r.q.size(); ++i) {
        const double t = kTs * static_cast<double>(i);
        if (i % kEvery == 0) {
            const auto frames = kArm<>.frames(r.q[i]);
            for (size_t k = 0; k < 7; ++k) {
                parts[k].track.push_back(workshop_from_base * frames[k + 1]);
            }
        }
        if (t >= glue.start && t <= r.from[at_stage(Stage::retreat)] && static_cast<size_t>(damp::nearbyint((t - glue.start) / kTs)) % 8 == 0) {
            glue.points.push_back(workshop_from_base.transform_point(nozzle_at(r.q[i])));
            glue.values.push_back(1e3 * r.off[i]);
        }
    }
    scene.count = damp::max(scene.count, parts[0].track.size());
    scene.bodies.push_back(still);
    scene.bodies.insert(scene.bodies.end(), parts.begin(), parts.end());
    scene.beads.push_back(glue);
    scene.labels.push_back({.text = name, .at = {0.0, kAcross + 0.25 - behind, 0.2}});
}

void animate(const Run& even, const Run& near) {
    Scene scene{.title = "Six-axis arm on a rail: one bead, with the rail on its own even way and with the rail after the tool", .dt = static_cast<double>(kEvery) * kTs, .scale = "The nozzle off the bead (mm)", .scale_max = 2.0};
    add_machine(scene, even, 0.0, fmt::format("The rail goes evenly, the arm does the waves: {:.1f} s", even.glue));
    add_machine(scene, near, 1.9, fmt::format("The rail follows the tool: {:.1f} s", near.glue));
    for (Body& b : scene.bodies) { // the first machine home waits for the other
        while (b.track.size() > 1 && b.track.size() < scene.count) {
            b.track.push_back(b.track.back());
        }
    }
    scene.captions = {
        {.from = 0.0, .text = "Two machines with the same limits, at home"},
        {.from = kHold, .text = "To the start: the seven joints start and arrive together"},
        {.from = even.from[at_stage(Stage::glue)], .text = fmt::format("The bead, {:.0f} mm/s asked for. In front the rail has a place of its own for each point, and the arm does the rest", 1e3 * kSpeed)},
        {.from = even.from[at_stage(Stage::retreat)], .text = "The front machine is done. Behind, the rail speeds up and brakes on every wave, which slows the whole bead"},
        {.from = near.from[at_stage(Stage::retreat)], .text = "Home"},
    };
    scene.box = {.x = {-2.2, 2.2}, .y = {-2.3, 1.1}, .z = {0.0, 1.5}, .eye_x = 0.8, .eye_y = 3.2, .eye_z = 2.9, .center_x = 0.0, .center_y = -0.35, .center_z = 0.4};
    write_animated_scene("plots/motion/arm_on_rail_3d.html", scene);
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

    // The firmware's plan, the same bead with the arm and the rail both near one posture, and with no posture at all
    const BeadPlan even = plan_bead(Stations{}, JointsAt{});
    const BeadPlan near = plan_bead(nozzle_path(), kArm<>.follow(kWork, {.joints = kWork}));
    const BeadPlan loose = plan_bead(nozzle_path(), kArm<>.follow(kWork));

    Gluer machine{};
    Gluer other{};
    check(machine.begin() && even, "the job is planned");
    check(other.begin(near) && near, "and so is the same job with the rail after the tool");
    check(!loose, "with no posture the spare joints drift, and the planner refuses the bead");
    if (!ok) {
        return 1;
    }
    const Run a = run(machine, even);
    const Run b = run(other, near);

    fmt::print("A bead of {:.2f} m, {:.0f} mm/s asked for:            {:>12} {:>14}\n", nozzle_path().length(), 1e3 * kSpeed, "rail evenly", "rail after it");
    fmt::print("  the speed that the joints allow              {:7.0f} mm/s {:9.0f} mm/s\n", 1e3 * kSpeed / even.scale, 1e3 * kSpeed / near.scale);
    fmt::print("  the time for the bead                        {:10.1f} s {:12.1f} s\n", a.glue, b.glue);
    fmt::print("  the rail speeds up and brakes at most at     {:6.2f} m/s2 {:8.2f} m/s2\n", a.shake, b.shake);
    fmt::print("  the nozzle off the bead at most              {:9.2f} mm {:11.2f} mm\n", 1e3 * a.worst, 1e3 * b.worst);

    check(a.success && b.success, "both machines finish and come home");
    check(even.scale < 1.001, "with the rail on its own way, the bead goes at the speed asked for");
    check(near.scale > 1.4, "with the rail after the tool, it is more than 1.4 times slower");
    check(a.shake < 0.5 * b.shake, "as the rail has to speed up and brake at least twice as hard");
    check(a.worst < 2e-3, "the nozzle stays within 2 mm of the bead, on drives that lag");

    animate(a, b);
    return ok ? 0 : 1;
}
