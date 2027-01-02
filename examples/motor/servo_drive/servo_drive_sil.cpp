// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file servo_drive_sil.cpp
 * @brief Servo drive — host SIL: the motor on its switched legs, with their dead time and their diodes, under the sketch's tick
 *
 * The motor is integrated from one edge of the PWM to the next. It turns more inertia than the design knows, and friction that the
 * design leaves out. Each period samples at its start, the currents through a 12-bit ADC and the angle through a 14-bit encoder, and runs the
 * duties that the tick before gave. A move of 40 turns starts from rest, a new target 30 turns back comes at full speed, and a
 * load comes on once the shaft is there.
 * Host only. Flashable path: servo_drive_sketch.cpp + servo_drive_controller.hpp.
 *
 * Plot: examples/plots/motor/servo_drive.html
 */

#include <algorithm>
#include <cmath>
#include <cstddef>

#include "damp/simulation/plot_plotly.hpp"
#include "damp/workbench.hpp"
#include "fmt/base.h"
#include "servo_drive_controller.hpp"

using namespace damp;
using namespace damp::examples_servo_drive;

namespace {

constexpr double kPi = numbers::pi_v<double>;

// What the design does not know
constexpr double kHeavier = 1.15;    // the inertia, over the design's
constexpr double kViscous = 2e-4;    // [N·m·s/rad] friction that grows with the speed ...
constexpr double kDry = 0.03;        // [N·m] ... and friction that does not
constexpr double kDeadTime = 300e-9; // [s]
constexpr double kAmpsStep = 80.0 / 4096.0;

// The scenario, in seconds
constexpr double kStart = 0.01;
constexpr double kTurnBack = 0.25;
constexpr double kLoaded = 0.75;
constexpr double kEnd = 0.9;

constexpr double kFirst = 40.0;   // [turns] the first target ...
constexpr double kSecond = 10.25; // ... and the one that comes on the way there
constexpr double kLoad = 0.6;     // [N·m]

/// The rotor's electrical angle [rad] at the shaft's position [turns].
double electrical(double turns) {
    return 2.0 * kPi * ((kMotor.pole_pairs * turns) + kEncoder.offset.as<double>().turns());
}

ColVec<3> phase_currents(const ColVec<4>& x) {
    return inverse_clarke_transform(inverse_park_transform(DirectQuadrature<double>{.d = x[0], .q = x[1]}, electrical(x[3])));
}

/// x = [i_d, i_q, speed, position] under the three legs: a leg with both switches off follows the sign of its current.
auto circuit(double load) {
    auto motor = kMotor;
    motor.J *= kHeavier;
    motor.B = kViscous;
    return [motor, load](const ColVec<4>& x, const sim::PWMOutputs<3>& on) {
        const auto i = phase_currents(x);
        ColVec<3>  v{};
        for (size_t k = 0; k < 3; ++k) {
            v[k] = (on.main[k] || (on.off(k) && i[k] < 0.0)) ? kVdc : 0.0;
        }
        const auto v_dq = clarke_park_transform(v, electrical(x[3])); // what the legs have in common drops out
        auto       turned = motor;
        turned.load_torque = load + (kDry * std::tanh(x[2] / 0.05));
        const auto rate = turned(ColVec{x[0], x[1], x[2]}, ColVec{v_dq.d, v_dq.q});
        return ColVec{rate[0], rate[1], rate[2], x[2]};
    };
}

ServoDrive::Readings sampled(const ColVec<4>& x) {
    const auto   i = phase_currents(x);
    const auto   amps = [](double a) { return sim::quantize(a, kAmpsStep, -40.0, 40.0); };
    const double turn = x[3] - std::floor(x[3]);
    return {
        .encoder = TurnPhase<double>{kCount * std::floor(turn / kCount)}.as<float>(),
        .i = ColVec{amps(i[0]), amps(i[1]), amps(i[2])}.as<float>(),
        .v_dc = static_cast<float>(kVdc),
    };
}

} // namespace

int main() {
    fmt::print("===== Servo drive, on the motor's switched legs =====\n");
    const auto   margins = design::loop_margins(motor::RigidLoad{.J = kMotor.J}.to_state_space(), kPosition, design::InputDelay{kLag});
    const double back_emf = kMotor.voltage({.d = 0.0, .q = 0.0}, static_cast<double>(kSpeed.max)).q;
    const double v_max = static_cast<double>(kInverter.vmax(static_cast<float>(kVdc)));
    fmt::print("position loop: phase margin {:.0f} deg, gain margin {:.1f} dB, crossover {:.0f} rad/s\n", margins.phase_margin, margins.gain_margin_db, margins.bandwidth);
    fmt::print("at {:.0f} turns/s the back-EMF is {:.1f} V, and the bus gives {:.1f} V\n\n", static_cast<double>(kSpeed.max), back_emf, v_max);

    ServoDrive drive; // the sketch's, in float
    ColVec     x{0.0, 0.0, 0.0, 0.25};
    drive.begin(sampled(x).encoder);
    ColVec duties{0.5, 0.5, 0.5};

    sim::SimulationResult<2, 2, 1> trace; // at each position tick: x = the position and the plan, y = between the two, and u = the currents
    sim::Recorder                  record;
    bool                           planned = true;
    double                         plan_ends = 0.0; // [s]
    double                         arrived = 0.0;   // [s] the last time that the shaft was more than two counts off, before the load ...
    double                         caught = 0.0;    // ... and after it
    double                         off_moving = 0.0;
    double                         off_loaded = 0.0;
    double                         fastest = 0.0;
    double                         longest_current = 0.0;
    double                         weakest = 0.0;
    const auto                     at = [](double t) { return static_cast<int>(std::lround(t / kTs)); };
    for (int k = 0; k < at(kEnd); ++k) {
        const double t = k * kTs;
        if (k == at(kStart) || k == at(kTurnBack)) {
            planned = drive.move_to(MultiTurn<float>{static_cast<float>(k == at(kStart) ? kFirst : kSecond)}) && planned;
        }
        const bool position_tick = k % static_cast<int>(kPositionTicks) == 0;
        const auto next = drive.step(sampled(x));
        if (position_tick) {
            const double plan = drive.planned().as<double>().turns();
            const double off = x[3] - plan;
            plan_ends = drive.done() ? plan_ends : t;
            (t < kLoaded ? off_moving : off_loaded) = std::max(t < kLoaded ? off_moving : off_loaded, std::abs(off));
            if (std::abs(x[3] - kSecond) > 2.0 * kCount) {
                (t < kLoaded ? arrived : caught) = t;
            }
            trace.t.push_back(t);
            trace.x.push_back(ColVec{x[3], plan});
            trace.y.push_back(ColVec{1e3 * off});
            trace.u.push_back(ColVec{x[0], x[1]});
            record.at(t);
            record("speed [turns/s]", x[2]);
        }
        x = sim::simulate_pwm_period(circuit(t < kLoaded ? 0.0 : kLoad), x, duties, kTs, {.dead_time = kDeadTime}, [&](double /*t*/, const ColVec<4>& z, const auto& /*on*/) {
            longest_current = std::max(longest_current, std::hypot(z[0], z[1]));
            weakest = std::min(weakest, z[0]);
            fastest = std::max(fastest, std::abs(z[2]));
        }).x;
        duties = next.as<double>(); // the timer loads them for the next period
    }
    trace.signals = record.take();
    const double estimate = static_cast<double>(drive.load_torque());

    fmt::print("  moving: {:.1f} turns/s at most, and {:.5f} turns ({:.2f} deg) off the plan at most\n", fastest, off_moving, 360.0 * off_moving);
    fmt::print("  currents: i_d down to {:.1f} A, and {:.1f} A in all with the ripple\n", weakest, longest_current);
    fmt::print("  on the target, to two counts of the encoder, at {:.0f} ms, where the plan ends at {:.0f} ms\n", 1e3 * arrived, 1e3 * plan_ends);
    fmt::print("  a load of {:.1f} Nm: {:.5f} turns ({:.2f} deg) off at most, back after {:.1f} ms, and estimated as {:.2f} Nm\n", kLoad, off_loaded, 360.0 * off_loaded, 1e3 * (caught - kLoaded), estimate);

    plot::write_html(
        plot::plot_simulation(
            trace, "Servo drive: a move, a new target on the way, and a load",
            {.names = {.x = {"position [turns]", "plan [turns]"}, .y = {"off the plan [turns/1000]"}, .u = {"i_d [A]", "i_q [A]"}},
             .events = {{.t = kStart, .label = "to 40 turns"}, {.t = kTurnBack, .label = "to 10.25 turns"}, {.t = kLoaded, .label = "0.6 Nm"}},
             .time_unit = plot::TimeUnit::Milliseconds}
        ),
        "plots/motor/servo_drive.html"
    );
    fmt::print("\nPlot written to plots/motor/servo_drive.html\n");

    bool       ok = true;
    const auto check = [&ok](bool cond, const char* what) {
        if (!cond) {
            fmt::print("FAIL: {}\n", what);
            ok = false;
        }
    };
    check(margins.phase_margin > 40.0 && margins.gain_margin_db > 6.0, "the position loop has a phase margin of 40 deg, and a gain margin of 6 dB");
    check(planned, "both targets get a plan, the second one from full speed");
    check(off_moving < 1e-3, "the shaft stays within 0.001 turns of the plan, at any speed");
    check(fastest > 109.0 && back_emf > v_max && weakest < -8.0, "the drive reaches a speed whose back-EMF is past the bus, by weakening the magnets' flux");
    check(longest_current < 1.15 * kAmps, "the current stays inside the drive's limit, but for its ripple");
    check(arrived < plan_ends + 0.02, "the shaft is on the target within 20 ms of the plan's end, to two counts of the encoder");
    check(off_loaded < 2e-3 && caught - kLoaded < 0.03, "a load moves the shaft 0.002 turns at most, and it is back within 30 ms");
    check(std::abs(estimate - kLoad) < kDry + 0.02, "because the drive estimates the load's torque, to the dry friction");
    return ok ? 0 : 1;
}
