// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file lqi_sil.cpp
 * @brief Position LQI — host SIL: the sketch's law, its force limit in the design, against the same LQI clamped outside it
 *
 * The mass-spring-damper is integrated with RK4 at 1 kHz; every 10 ms a law reads the state and its
 * force is held until the next tick. A step y_ref = 1 m asks for more force than the actuator's 1.2 N.
 * The sketch's law, Law<lqi, float>, clamps its force and holds its integrator against the clamp.
 * The same LQI designed without ActuatorLimits, its force clamped after it, charges its integrator on
 * the force it asked for and overshoots (windup). Host only. Flashable path: lqi_sketch.cpp +
 * lqi_controller.hpp.
 */

#include <cstddef>

#include "damp/workbench.hpp"
#include "fmt/base.h"
#include "fmt/core.h"
#include "lqi_controller.hpp"

using namespace damp;
using namespace damp::examples_lqi;
using namespace damp::sim;

// The same law as the sketch: the design's LQI in float, its force clamped inside it
static constinit Law<lqi, float> law;

// The counterexample: the same plant, cost and integrator, no ActuatorLimits. Its force is clamped
// after the law, which never hears of it, so its integrator charges on the force it asked for.
static constexpr auto                  unlimited = design::state_feedback(plant, Ts, cost, design::IntegralAction{.Q = 80.0, .reference_weight = 0.0});
static constinit Law<unlimited, float> windup;

namespace {

constexpr double target = 1.0; // [m] the step
constexpr double t_end = 12.0; // [s]

struct Response {
    analysis::StepInfo<>    step{};         ///< the position's step to the target
    analysis::CommandInfo<> force{};        ///< the force sent
    analysis::CommandInfo<> on_limit{};     ///< the force until it has left its upper limit for good
    double                  final_error{0}; ///< [m] y − y_ref at the end
    bool                    success{false}; ///< the simulation reached t_end
};

/** @brief The mass-spring-damper from rest under @p tick, every Ts, its force held over each period */
template<typename Tick>
[[nodiscard]] Response run(Tick tick) {
    const auto mass = [](const ColVec<2, double>& x, const ColVec<1, double>& u) -> ColVec<2, double> {
        return (plant.A * x) + (plant.B * u);
    };
    const auto read = [](const ColVec<2, double>& x) -> ColVec<2, double> {
        return x; // position and speed, measured
    };
    const FixedStepSolver solver(RK4<2>{}, 0.001);
    const auto            sim = simulate_sampled(mass, read, tick, solver, Ts, ColVec{0.0, 0.0}, {0.0, t_end});
    const auto            force = analysis::command_info(sim, 0, {0.0, t_end}, {.lower = -u_max, .upper = u_max});
    return {
        .step = analysis::step_info(sim, 0, {0.0, t_end}, target),
        .force = force,
        .on_limit = analysis::command_info(sim, 0, {0.0, force.time_at_upper}),
        .final_error = damp::abs(analysis::error_info(sim, 0, {0.0, t_end}, target).last),
        .success = sim.success,
    };
}

} // namespace

int main() {
    fmt::print("===== Position LQI, force limited (host SIL, the sketch's law) =====\n\n");
    fmt::print("m={:.1f} kg, k={:.1f} N/m, c={:.1f} N·s/m, {:.0f} Hz, |u| <= {:.1f} N, y_ref = {:.1f} m\n\n", m, k, c, 1.0 / Ts, u_max, target);

    const auto y_ref = static_cast<float>(target);
    const auto aware = run([&y_ref](double /*t*/, const ColVec<2, float>& x) { return law.step(y_ref, x); });
    const auto naive = run([&y_ref](double /*t*/, const ColVec<2, float>& x) {
        return damp::clamp(windup.step(y_ref, x), static_cast<float>(-u_max), static_cast<float>(u_max));
    });

    fmt::print("ActuatorLimits in the design: overshoot {:.1f} %, 2 % settling {:.2f} s, |e| at {:.0f} s {:.1e} m, max |u| {:.3f} N, onto it {}x, {} reversals on it\n", aware.step.overshoot, aware.step.settling_time, t_end, aware.final_error, aware.force.peak, aware.force.landings, aware.on_limit.reversals);
    fmt::print("Clamped outside the law:   overshoot {:.1f} %, 2 % settling {:.2f} s, |e| at {:.0f} s {:.1e} m, max |u| {:.3f} N\n", naive.step.overshoot, naive.step.settling_time, t_end, naive.final_error, naive.force.peak);

    bool       ok = true;
    const auto check = [&ok](bool cond, const char* what) {
        if (!cond) {
            fmt::print("FAIL: {}\n", what);
            ok = false;
        }
    };
    // The bands. Unclamped, this LQI asks 2.8 N per metre of step, so y_ref = 1 m holds the force at
    // its 1.2 N for most of the rise; on a step it does not saturate it overshoots about 1 % and
    // settles within 2 % in 1.6 s, and the full 1.2 N alone needs 1.6 s to cover the metre.
    check(aware.success && naive.success, "both simulations reach the end");
    check(aware.force.peak <= u_max + 1e-6, "the law's force stays inside its ActuatorLimits (u_max in float)");
    // The integrator takes only the part of each step that keeps the force on its limit, so the
    // force lands on 1.2 N once and leaves it once, flat in between: one that held its whole step
    // and took the next whole dipped under the limit and came back every few ticks (#362).
    check(aware.force.landings == 1, "the law's force rests on its limit for the whole rise: it lands on it once");
    check(aware.on_limit.reversals == 0, "and it never reverses while it is there");
    // Its integrator held while the force is clamped, the law leaves the clamp with nothing to
    // unwind and finishes as the unsaturated design does: under 5 %, within about a second of it.
    check(aware.step.overshoot < 5.0, "with the limit in its design, the LQI overshoots under 5 %");
    check(aware.step.settling_time < 3.0, "and settles within 2 % in under 3 s");
    // Clamped outside, the integrator charges on the force the law asked for over the whole rise,
    // about ∫(y_ref − y)dt, and only an error of the other sign past y_ref discharges it.
    check(naive.step.overshoot > 15.0, "clamped outside, the LQI winds up: it overshoots more than 15 %");
    check(naive.step.settling_time > aware.step.settling_time + 2.0, "and settles more than 2 s later");
    check(aware.final_error < 1e-3 && naive.final_error < 1e-3, "both hold y_ref = 1 m to 1 mm at the end (the integrator)");
    return ok ? 0 : 1;
}
