// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file six_axis_arm_sil.cpp
 * @brief Six-axis welding arm — host SIL: the sketch's tick on the arm's whole dynamics, with a payload the model does not know, and its 3D animation
 *
 * The torch weighs 1 kg more than the model has it, the forearm 10 % and the upper arm 5 %, and every joint has friction.
 * Host only. Flashable path: six_axis_arm_sketch.cpp + six_axis_arm_controller.hpp.
 */

#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

#include "animate_3d.hpp"
#include "damp/workbench.hpp"
#include "fmt/format.h"
#include "six_axis_arm_controller.hpp"

using namespace damp;
using namespace damp::examples_six_axis_arm;

namespace {

constexpr Joints<> kFriction{6.0, 6.0, 4.0, 1.0, 1.0, 0.5}; // [N·m]
constexpr double   kHold = 0.3;                             // [s], at home before the job

/** The arm as built. */
constexpr Links built() {
    Links out = kModel;
    out[1].mass *= 1.05;
    out[3].mass *= 1.1;
    out[5].mass += 1.0;
    return out;
}

/** The arm's motion: x = [the joints' angles, their rates], and u = the motors' torques. */
ColVec<12> arm(const ColVec<12>& x, const ColVec<6>& u) {
    constexpr Links kBuilt = built();
    Joints<>        q{};
    Joints<>        dq{};
    for (size_t j = 0; j < 6; ++j) {
        q[j] = x(j);
        dq[j] = x(6 + j);
    }
    const Joints<> bias = torques(kBuilt, q, dq, {}, 9.81); // gravity, and what the speeds ask for
    ColVec<6>      net{};
    for (size_t j = 0; j < 6; ++j) {
        net[j] = u(j) - bias[j] - (kFriction[j] * std::tanh(dq[j] / 5e-3));
    }
    return ColVec<12>{vcat(ColVec<6>{dq}, *mat::solve(inertia(kBuilt, q), net))};
}

/** What the arm did at each tick. */
struct Run {
    std::vector<Joints<>> q{};   ///< [rad]
    std::vector<double>   off{}; ///< [m], how far the torch's end is from where it should be: on the seam itself, in the weld and the scan
    std::vector<Stage>    stage{};
    std::array<double, 4> from{};   ///< [s], when each stage starts
    std::array<double, 4> worst{};  ///< [m], the most it is off in each
    Joints<>              torque{}; ///< The most of each motor's, as a share of what it has
    bool                  success{false};
};

/** A stage's entry in a Run's arrays. */
constexpr size_t at_stage(Stage s) { return static_cast<size_t>(s); }

Vec3<double> end_of_torch(const Joints<>& q) { return kArm<>.forward(q).translation; }

Run run(Welder machine) {
    Run                       out{};
    const auto                path = torch_path();
    std::vector<Vec3<double>> aim{end_of_torch(kHome)}; // where the torch's end should be at each tick
    Plan                      to{};
    ColVec<12>                x0{};
    for (size_t j = 0; j < 6; ++j) {
        to[j].position = static_cast<float>(kHome[j]);
        x0[j] = kHome[j];
    }
    const auto encoders = [](const ColVec<12>& x) {
        ColVec<6> y{};
        for (size_t j = 0; j < 6; ++j) {
            y[j] = sim::quantize(x(j), kCount, -4.0, 4.0);
        }
        return y;
    };
    const auto tick = [&](double t, const ColVec<6, float>& y) {
        const auto  torque = machine.step(to, y);
        const Stage now = machine.stage();
        out.stage.push_back(now);
        if (t < kHold) {
            aim.push_back(aim.back());
            return torque;
        }
        to = machine.next();
        const auto on_seam = [&path](const auto& lap) { return path(static_cast<double>(lap.profile().path(lap.time()).position)).point; };
        Joints<>   plan{};
        for (size_t j = 0; j < 6; ++j) {
            plan[j] = static_cast<double>(to[j].position);
        }
        if (now == Stage::weld) {
            aim.push_back(on_seam(machine.weld));
        } else {
            aim.push_back((now == Stage::scan) ? on_seam(machine.scan) : end_of_torch(plan));
        }
        return torque;
    };
    const double duration = static_cast<double>(machine.approach.duration() + machine.weld.duration() + machine.scan.duration() + machine.retreat.duration());
    const auto   sim = sim::simulate_sampled(arm, encoders, tick, sim::FixedStepSolver(sim::RK4<12>{}, kTs / 2.0), kTs, x0, {0.0, kHold + duration + 0.3}, design::LogStride{2});

    out.success = sim.success && machine.done();
    for (size_t i = 0; i < out.stage.size() && i < sim.x.size(); ++i) {
        Joints<> q{};
        for (size_t j = 0; j < 6; ++j) {
            q[j] = sim.x[i](j);
            out.torque[j] = damp::max(out.torque[j], damp::abs(sim.command[i](j)) / kTorqueMax[j]);
        }
        const size_t stage = at_stage(out.stage[i]);
        const double off = (end_of_torch(q) - aim[i]).norm();
        out.q.push_back(q);
        out.off.push_back(off);
        out.worst[stage] = damp::max(out.worst[stage], off);
        if (i > 0 && out.stage[i - 1] != out.stage[i]) {
            out.from[stage] = kTs * static_cast<double>(i);
        }
    }
    return out;
}

/** What a planned move asks of the joints, as shares of their limits. */
struct Use {
    double most{0}; ///< The largest share at any time
    double busy{0}; ///< The part of the time with a joint within a tenth of a limit
};

Use use_of(const auto& move) {
    constexpr size_t samples = 2000;
    Use              out{};
    for (size_t i = 0; i < samples; ++i) {
        const auto joints = move.eval(move.duration * (static_cast<double>(i) + 0.5) / static_cast<double>(samples));
        double     share = 0.0;
        for (size_t j = 0; j < 6; ++j) {
            share = damp::max(share, damp::max(damp::abs(joints[j].velocity) / kJoints.velocity[j], damp::abs(joints[j].acceleration) / kJoints.acceleration[j]));
        }
        out.most = damp::max(out.most, share);
        out.busy += (share > 0.9) ? 1.0 / static_cast<double>(samples) : 0.0;
    }
    return out;
}

// ---- The animation -------------------------------------------------------------------------

using namespace damp::examples_plot3d;

Pose<double> at(double x, double y, double z) { return {.translation = {x, y, z}}; }

/** A cylinder along x or y of its body's frame. */
Pose<double> lying(char along, double x, double y, double z) {
    const double half = damp::sqrt(0.5);
    return {.orientation = (along == 'x') ? Quaternion<double>{half, 0.0, half, 0.0} : Quaternion<double>{half, -half, 0.0, 0.0}, .translation = {x, y, z}};
}

void animate(const Run& r) {
    using enum Solid::Shape;
    constexpr size_t  every = 16; // ticks a frame: 62.5 frames a second
    const char* const paint = "#e8792b";
    const char* const dark = "#3b4048";
    const char* const steel = "#aab2bb";
    const char* const pipe = "#8793a0";

    // The base and the pipes stand still, and each link moves with the frame after its joint
    Body still{
        .solids = {
            {.shape = cylinder, .size = {0.13, 0.1, 0.25}, .at = at(0.0, 0.0, 0.125), .color = dark},
            {.shape = cylinder, .size = {kPipe, kPipe, 0.75}, .at = at(kAxes[0], 0.0, 0.375), .color = pipe},
            {.shape = cylinder, .size = {kBranch, kBranch, kPipe + 0.1}, .at = lying('x', kAxes[0] - (0.5 * (kPipe + 0.1)), 0.0, kAxes[2]), .color = pipe},
        },
        .track = {at(0.0, 0.0, 0.0)},
    };
    std::array<Body, 6> links{};
    links[0].solids = {
        {.shape = cylinder, .size = {0.09, 0.08, 0.16}, .at = lying('y', 0.0, -0.07, 0.0), .color = paint},
        {.shape = cylinder, .size = {0.075, 0.075, 0.2}, .at = at(0.0, 0.0, 0.0), .color = dark},
    };
    links[1].solids = {
        {.shape = cylinder, .size = {0.062, 0.05, 0.6}, .at = lying('x', -0.3, 0.0, 0.0), .color = paint},
        {.shape = cylinder, .size = {0.062, 0.062, 0.16}, .at = at(0.0, 0.0, 0.0), .color = dark},
    };
    links[2].solids = {{.shape = cylinder, .size = {0.055, 0.05, 0.17}, .at = at(0.0, 0.0, 0.085), .color = paint}};
    links[3].solids = {
        {.shape = cylinder, .size = {0.034, 0.042, 0.38}, .at = lying('y', 0.0, 0.19, 0.0), .color = paint},
        {.shape = cylinder, .size = {0.04, 0.04, 0.09}, .at = at(0.0, 0.0, 0.0), .color = dark},
    };
    links[4].solids = {{.shape = cylinder, .size = {0.03, 0.026, 0.08}, .at = at(0.0, 0.0, 0.03), .color = paint}};
    links[5].solids = {
        {.shape = cylinder, .size = {0.016, 0.016, 0.08}, .at = at(0.0, 0.0, -0.1), .color = dark},
        {.shape = cylinder, .size = {0.011, 0.007, 0.05}, .at = at(0.0, 0.0, -0.037), .color = "#c98a3c"},
        {.shape = cylinder, .size = {0.0012, 0.0012, 0.014}, .at = at(0.0, 0.0, -0.007), .color = steel},
    };
    Body arc{.solids = {{.shape = cylinder, .size = {0.004, 0.004, 0.006}, .color = "#fff4c2", .glows = true}}};

    Bead weld{.width = 0.009, .height = 0.009, .start = r.from[at_stage(Stage::weld)], .dt = 8.0 * kTs};
    for (size_t i = 0; i < r.q.size(); ++i) {
        const double t = kTs * static_cast<double>(i);
        if (i % every == 0) {
            const auto frames = kArm<>.frames(r.q[i]);
            for (size_t k = 0; k < 6; ++k) {
                links[k].track.push_back(frames[k + 1]);
            }
            arc.track.push_back((r.stage[i] == Stage::weld) ? frames[6] : at(0.0, 0.0, 0.1)); // out of sight, in the base
        }
        if (r.stage[i] == Stage::weld && static_cast<size_t>(damp::nearbyint((t - weld.start) / kTs)) % 8 == 0) {
            weld.points.push_back(end_of_torch(r.q[i]));
            weld.values.push_back(1e3 * r.off[i]);
        }
    }

    Scene scene{.title = "Six-axis arm: a weld round two pipes, and a scan of it in the least time", .dt = static_cast<double>(every) * kTs, .count = links[0].track.size()};
    scene.bodies = {still, arc};
    scene.bodies.insert(scene.bodies.end(), links.begin(), links.end());
    scene.beads = {weld};
    scene.scale = "The torch off the seam (mm)";
    scene.scale_max = 0.1;
    scene.captions = {
        {.from = 0.0, .text = "At home"},
        {.from = kHold, .text = "To the seam: the six joints start and arrive together"},
        {.from = r.from[at_stage(Stage::weld)], .text = fmt::format("The weld: {:.0f} mm/s round the seam, with the torch leaning out of the corner", 1e3 * kWeldSpeed)},
        {.from = r.from[at_stage(Stage::scan)], .text = "The scan: the same lap in the least time that the joints allow"},
        {.from = r.from[at_stage(Stage::retreat)], .text = "Home"},
    };
    scene.box = {.x = {-0.3, 1.1}, .y = {-0.7, 0.7}, .z = {0.0, 1.1}, .eye_x = 0.1, .eye_y = 1.3, .eye_z = 1.05, .center_x = 0.42, .center_y = 0.0, .center_z = 0.45};
    write_animated_scene("plots/motion/six_axis_arm_3d.html", scene);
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

    Welder machine{};
    check(machine.begin(), "the moves are planned and the law is designed");
    const auto weld = plan_weld();
    const auto scan = plan_scan();
    const Use  weld_use = use_of(weld);
    const Use  scan_use = use_of(scan);
    const Run  r = run(machine);

    fmt::print("Once round the seam, {:.0f} mm:\n", 1e3 * torch_path().length());
    fmt::print("  the weld takes {:5.2f} s, the torch at most {:.3f} mm off, and the joints use {:.0f} % of their limits\n", weld.duration, 1e3 * r.worst[at_stage(Stage::weld)], 100.0 * weld_use.most);
    fmt::print("  the scan takes {:5.2f} s, the torch at most {:.3f} mm off, a joint within a tenth of a limit {:.0f} % of the time\n", scan.duration, 1e3 * r.worst[at_stage(Stage::scan)], 100.0 * scan_use.busy);
    fmt::print("To the seam and home again: at most {:.3f} mm and {:.3f} mm off\n", 1e3 * r.worst[at_stage(Stage::approach)], 1e3 * r.worst[at_stage(Stage::retreat)]);
    fmt::print("The most of its torque each motor gives: {:.0f} {:.0f} {:.0f} {:.0f} {:.0f} {:.0f} %\n", 100.0 * r.torque[0], 100.0 * r.torque[1], 100.0 * r.torque[2], 100.0 * r.torque[3], 100.0 * r.torque[4], 100.0 * r.torque[5]);

    check(r.success, "the arm finishes the job");
    check(weld_use.most <= 1.0 + 1e-9 && scan_use.most <= 1.0 + 1e-9, "both laps keep each joint's speed and acceleration");
    check(scan_use.busy > 0.9, "a joint is near a limit nearly all along the scan, as the least time needs");
    check(r.worst[at_stage(Stage::weld)] < 0.1e-3, "the torch stays within 0.1 mm of the seam as it welds");
    check(r.worst[at_stage(Stage::scan)] < 0.2e-3, "and within 0.2 mm as it scans");
    for (const double share : r.torque) {
        check(share < 1.0, "no motor is asked for more torque than it has");
    }

    animate(r);
    return ok ? 0 : 1;
}
