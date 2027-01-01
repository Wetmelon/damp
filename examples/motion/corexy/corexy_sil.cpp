// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file corexy_sil.cpp
 * @brief CoreXY printer on springy belts — host SIL: the same vase with the firmware's laws and on plain steppers, and the 3D animation of both
 *
 * The belts are 10 % softer and the head 10 % heavier than the laws' model has them, and everything that moves has friction. Steppers
 * turn exactly as planned, and the head swings on the belts behind them.
 * Host only. Flashable path: corexy_sketch.cpp + corexy_controller.hpp.
 */

#include <array>
#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

#include "animate_3d.hpp"
#include "corexy_controller.hpp"
#include "damp/workbench.hpp"
#include "fmt/core.h"

using namespace damp;
using namespace damp::examples_corexy;

namespace {

// The machine as built
constexpr double kSoft = 0.9 * kBelt;  // [N/m]
constexpr double kHeavy = 1.1 * kHead; // [kg]
constexpr double kMotorDrag = 2.5;     // [N], each motor's friction
constexpr double kRailDrag = 1.0;      // [N], each rail's

constexpr double kDone = kLaps * kTs * damp::ceil(kLap.duration / kTs); // [s], for laps of whole ticks

double drag(double force, double speed) { return force * std::tanh(speed / 2e-3); }

/** What the belts and the rails do to the head, from the motors' travel and the head's position, and their speeds: {the belts' pull on A and B, the head's acceleration}. */
std::array<Vec2<double>, 2> head_on_belts(const Vec2<double>& motor, const Vec2<double>& motor_speed, const Vec2<double>& head, const Vec2<double>& speed) {
    const auto         at = [](const Vec2<double>& p) { return Vec2<double>{p(0) + p(1), p(0) - p(1)}; };
    const Vec2<double> pull = ((motor - at(head)) * kSoft) + ((motor_speed - at(speed)) * kBeltDamping);
    return {pull, Vec2<double>{(pull(0) + pull(1) - drag(kRailDrag, speed(0))) / kHeavy, (pull(0) - pull(1) - drag(2.0 * kRailDrag, speed(1))) / (kHeavy + kBeam)}};
}

struct Run {
    std::vector<Vec3<double>> nozzle{}; ///< [m], at each tick
    std::vector<Vec2<double>> motors{}; ///< [m], their travel
    std::vector<double>       off{};    ///< [m], how far the nozzle is off its path
    double                    rms{0};   ///< [m]
    double                    worst{0}; ///< [m]
    double                    force{0}; ///< [N], the most a motor gave
    bool                      success{false};
};

/** A run's record at each tick, from where the nozzle was asked to be there. */
template<typename Sim, typename Read>
Run measure(const Sim& sim, const std::vector<Nozzle>& asked, Read&& read) {
    Run    out{.success = sim.success && sim.x.size() >= asked.size()};
    double sum = 0.0;
    for (size_t i = 0; i < asked.size() && i < sim.x.size(); ++i) {
        const auto [motors, head] = read(i);
        const double off = (head - damp::as<double>(asked[i].position)).norm();
        out.nozzle.push_back({head(0), head(1), static_cast<double>(asked[i].height)});
        out.motors.push_back(motors);
        out.off.push_back(off);
        out.worst = damp::max(out.worst, off);
        sum += off * off;
    }
    out.rms = damp::sqrt(sum / static_cast<double>(out.off.size()));
    return out;
}

/** The sketch's machine: its laws drive the motors' forces, from their encoders. */
Run with_laws() {
    Printer             printer{};
    std::vector<Nozzle> asked{};
    const auto          start = damp::as<double>(printer.now().position);
    const Vec2<double>  travel{start(0) + start(1), start(0) - start(1)};
    const bool          begun = printer.begin({static_cast<float>(travel(0)), static_cast<float>(travel(1))});

    // x = [the motors' travel, the head, and their speeds]
    const auto plant = [](const ColVec<8>& x, const ColVec<2>& u) {
        const Vec2<double> speed{x(4), x(5)};
        const auto [pull, head] = head_on_belts({x(0), x(1)}, speed, {x(2), x(3)}, {x(6), x(7)});
        return ColVec{
            x(4), x(5), x(6), x(7), (u(0) - pull(0) - drag(kMotorDrag, speed(0))) / kRotor, (u(1) - pull(1) - drag(kMotorDrag, speed(1))) / kRotor, head(0), head(1)
        };
    };
    const auto encoders = [](const ColVec<8>& x) { return ColVec{sim::quantize(x(0), kCount, -1.0, 1.0), sim::quantize(x(1), kCount, -1.0, 1.0)}; };
    const auto tick = [&](double /*t*/, const ColVec<2, float>& y) {
        asked.push_back(printer.now());
        const auto force = printer.step(asked.back(), {y(0), y(1)});
        printer.advance();
        return force;
    };
    const auto sim = sim::simulate_sampled(
        plant, encoders, tick, sim::FixedStepSolver(sim::RK4<8>{}, kTs / 4.0), kTs, ColVec{travel(0), travel(1), start(0), start(1), 0.0, 0.0, 0.0, 0.0}, {0.0, kDone},
        design::LogStride{4}
    );
    Run out = measure(sim, asked, [&sim](size_t i) { return std::array<Vec2<double>, 2>{{{sim.x[i](0), sim.x[i](1)}, {sim.x[i](2), sim.x[i](3)}}}; });
    out.success = out.success && begun && printer.done();
    for (const auto& u : sim.command) {
        out.force = damp::max(out.force, damp::max(damp::abs(u(0)), damp::abs(u(1))));
    }
    return out;
}

/** The usual machine: steppers that turn as planned, with no feedback. */
Run on_steppers() {
    Printer             printer{};
    std::vector<Nozzle> asked{};
    const auto          start = damp::as<double>(printer.now().position);

    // x = [the head and its speed], and u = [the motors' travel and speed at the last tick, and its time]
    const auto plant = [](double t, const ColVec<4>& x, const ColVec<5>& u) {
        const Vec2<double> speed{u(2), u(3)};
        const auto         head = head_on_belts(Vec2<double>{u(0), u(1)} + (speed * (t - u(4))), speed, {x(0), x(1)}, {x(2), x(3)})[1];
        return ColVec{x(2), x(3), head(0), head(1)};
    };
    const auto tick = [&](double t, const ColVec<4>& /*y*/) {
        asked.push_back(printer.now());
        const auto p = damp::as<double>(asked.back().position);
        const auto v = damp::as<double>(asked.back().velocity);
        printer.advance();
        return ColVec{p(0) + p(1), p(0) - p(1), v(0) + v(1), v(0) - v(1), t};
    };
    const auto sim = sim::simulate_sampled(
        plant, [](const ColVec<4>& x) { return x; }, tick, sim::FixedStepSolver(sim::RK4<4>{}, kTs / 4.0), kTs, ColVec{start(0), start(1), 0.0, 0.0}, {0.0, kDone}, design::LogStride{4}
    );
    return measure(sim, asked, [&](size_t i) {
        const auto p = damp::as<double>(asked[i].position);
        return std::array<Vec2<double>, 2>{{{p(0) + p(1), p(0) - p(1)}, {sim.x[i](0), sim.x[i](1)}}};
    });
}

// ---- The animation -------------------------------------------------------------------------

using namespace damp::examples_plot3d;

constexpr size_t kEvery = 16;  // ticks a frame: 62.5 frames a second
constexpr double kHalf = 0.19; // [m], from the machine's axis to a belt's run along y
constexpr double kDrop = 0.06; // [m], the belts over the nozzle

Pose<double> at(double x, double y, double z) { return {.translation = {x, y, z}}; }

/** One machine, its axis at @p x0, added to @p scene. Its motors are at the front corners (−y), and its gantry climbs. */
void add_machine(Scene& scene, const Run& run, double x0, const char* name) {
    using enum Solid::Shape;
    const char* const metal = "#9aa3ad";
    const char* const dark = "#3b4048";

    Body frame{};
    frame.solids.push_back({.shape = box, .size = {0.36, 0.36, 0.012}, .at = at(0.0, 0.0, -0.006), .color = dark});
    frame.track = {at(x0, 0.0, 0.0)};
    Body gantry{};
    Body beam{.solids = {{.shape = box, .size = {2.0 * kHalf, 0.016, 0.016}, .at = at(0.0, 0.0, -0.015), .color = metal}}};
    Body head{
        .solids = {
            {.shape = box, .size = {0.05, 0.05, 0.05}, .at = at(0.0, -0.018, -0.01), .color = "#2f6fb5"},
            {.shape = cylinder, .size = {0.003, 0.012, 0.025}, .at = at(0.0, 0.0, 0.0125 - kDrop), .color = "#c98a3c"},
        },
    };
    std::array<Body, 2> pulleys{};
    for (size_t k = 0; k < 2; ++k) {
        const double side = (k == 0) ? -kHalf : kHalf;
        const double level = (k == 0) ? 0.004 : -0.004;
        frame.solids.push_back({.shape = box, .size = {0.02, 0.02, 0.24}, .at = at(1.2 * side, -1.2 * kHalf, 0.108), .color = metal});
        frame.solids.push_back({.shape = box, .size = {0.02, 0.02, 0.24}, .at = at(1.2 * side, 1.2 * kHalf, 0.108), .color = metal});
        gantry.solids.push_back({.shape = box, .size = {0.016, 2.3 * kHalf, 0.016}, .at = at(1.13 * side, 0.0, -0.03), .color = metal});
        gantry.solids.push_back({.shape = box, .size = {2.3 * kHalf, 0.016, 0.016}, .at = at(0.0, 1.15 * side, -0.03), .color = metal});
        gantry.solids.push_back({.shape = box, .size = {0.042, 0.042, 0.04}, .at = at(side, -kHalf, -0.04), .color = dark});
        gantry.solids.push_back({.shape = cylinder, .size = {kPulley, kPulley, 0.016}, .at = at(side, kHalf, 0.0), .color = metal});
        beam.solids.push_back({.shape = cylinder, .size = {0.6 * kPulley, 0.6 * kPulley, 0.016}, .at = at(side, 0.0, 0.0), .color = metal});
        pulleys[k].solids = {
            {.shape = cylinder, .size = {kPulley, kPulley, 0.016}, .at = at(0.0, 0.0, 0.0), .color = "#e0e3e7"},
            {.shape = box, .size = {1.7 * kPulley, 0.005, 0.02}, .at = at(0.0, 0.0, level), .color = (k == 0) ? "#1f9e6e" : "#8a4fbf"}, // shows it turn
        };
    }

    const size_t belts = scene.styles.size();
    scene.styles.push_back({.name = "belt A", .color = "#1f9e6e"});
    scene.styles.push_back({.name = "belt B", .color = "#8a4fbf"});
    for (size_t i = 0, f = 0; i < run.nozzle.size(); i += kEvery, ++f) {
        const auto&  p = run.nozzle[i];
        const double z = p[2] + kLayer + kDrop;
        gantry.track.push_back(at(x0, 0.0, z));
        beam.track.push_back(at(x0, p[1], z));
        head.track.push_back(at(x0 + p[0], p[1], z));
        if (scene.lines.size() == f) {
            scene.lines.emplace_back(belts);
        }
        for (size_t k = 0; k < 2; ++k) {
            const double side = (k == 0) ? -1.0 : 1.0; // belt A's motor is on the left
            const double turn = -side * run.motors[i](k) / kPulley;
            pulleys[k].track.push_back({.orientation = {damp::cos(0.5 * turn), 0.0, 0.0, damp::sin(0.5 * turn)}, .translation = {x0 + (side * kHalf), -kHalf, z}});
            // From the head over the beam's end to the motor, round the back, and over the beam's other end to the head again
            const double in = side * (kHalf - kPulley);
            const double out = side * (kHalf + kPulley);
            const double level = z + (0.004 * -side);
            Polyline3    belt{.x = {p[0], in, in, out, out, -in, -in, p[0]}, .y = {p[1] - 0.008, p[1] - 0.008, -kHalf, -kHalf, kHalf + kPulley, kHalf + kPulley, p[1] + 0.008, p[1] + 0.008}, .z = std::vector<double>(8, level)};
            for (double& x : belt.x) {
                x += x0;
            }
            for (auto* axis : {&belt.x, &belt.y, &belt.z}) {
                for (double& v : *axis) {
                    v = damp::nearbyint(1e4 * v) / 1e4; // a smaller file
                }
            }
            scene.lines[f].push_back(belt);
        }
    }
    scene.bodies.insert(scene.bodies.end(), {frame, gantry, beam, head, pulleys[0], pulleys[1]});

    Bead wall{.width = 1.5 * kLayer, .height = 1.1 * kLayer, .dt = 4.0 * kTs};
    for (size_t i = 0; i < run.nozzle.size(); i += 4) {
        const auto& p = run.nozzle[i];
        wall.points.push_back({x0 + p[0], p[1], p[2] + (0.5 * kLayer)});
        wall.values.push_back(1e3 * run.off[i]);
    }
    scene.beads.push_back(wall);
    scene.labels.push_back({.text = name, .at = {x0, -0.29, -0.012}});
}

void animate(const Run& laws, const Run& steppers) {
    Scene scene{.title = "CoreXY: one vase on springy belts, with an LQG on each axis and on plain steppers", .dt = static_cast<double>(kEvery) * kTs, .scale = "The nozzle off its path (mm)", .scale_max = 1.0};
    scene.box = {.x = {-0.6, 0.6}, .y = {-0.35, 0.35}, .z = {-0.012, 0.3}, .eye_x = 0.0, .eye_y = -0.9, .eye_z = 0.62, .center_z = 0.06};
    add_machine(scene, laws, -0.27, "An LQG on each axis");
    add_machine(scene, steppers, 0.27, "Steppers, no feedback");
    scene.count = scene.lines.size();
    write_animated_scene("plots/motion/corexy_3d.html", scene);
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

    // What the plan asks of the motors
    double       speed = 0.0;
    double       accel = 0.0;
    size_t       busy = 0;
    const size_t samples = 2000;
    for (size_t i = 0; i < samples; ++i) {
        const auto   motors = kLap.eval(kLap.duration * (static_cast<double>(i) + 0.5) / static_cast<double>(samples));
        const double v = damp::max(damp::abs(motors[0].velocity), damp::abs(motors[1].velocity)) / kBeltSpeed;
        const double a = damp::max(damp::abs(motors[0].acceleration), damp::abs(motors[1].acceleration)) / kBeltAccel;
        speed = damp::max(speed, v);
        accel = damp::max(accel, a);
        busy += (damp::max(v, a) > 0.9) ? 1U : 0U;
    }
    const double share = static_cast<double>(busy) / static_cast<double>(samples);

    const Run laws = with_laws();
    const Run steppers = on_steppers();
    fmt::print("A lap of the vase in {:.2f} s, a motor within a tenth of a limit {:.0f} % of the time. {} laps, {:.0f} mm high, in {:.0f} s\n", kLap.duration, 100.0 * share, kLaps, 1e3 * kLaps * kLayer, kDone);
    fmt::print("The nozzle off its path:  {:>6} {:>8}\n", "rms", "worst");
    fmt::print("  an LQG on each axis     {:3.0f} um {:5.0f} um, at most {:.0f} N from a motor\n", 1e6 * laws.rms, 1e6 * laws.worst, laws.force);
    fmt::print("  steppers, no feedback   {:3.0f} um {:5.0f} um\n", 1e6 * steppers.rms, 1e6 * steppers.worst);

    check(laws.success && steppers.success, "both vases are printed");
    check(speed <= 1.0 + 1e-9 && accel <= 1.0 + 1e-9, "the lap keeps each motor's speed and acceleration");
    check(share > 0.9, "a motor is near a limit nearly all along the lap, as the least time needs");
    check(laws.force <= kForceMax, "no motor is asked for more force than it has");
    check(laws.rms < 120e-6 && laws.worst < 400e-6, "the laws keep the nozzle within 0.4 mm of its path, and 0.12 mm rms");
    check(steppers.rms > 3.0 * laws.rms, "which is at least three times closer than the steppers do");

    animate(laws, steppers);
    return ok ? 0 : 1;
}
