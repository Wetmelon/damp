// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file lqi_sil.cpp
 * @brief Position LQI — host SIL: the sketch's law, its force limit in the design, against the same LQI clamped outside it
 *
 * The mass-spring-damper is integrated with RK4 at 1 kHz; every 10 ms a law reads the state and its
 * force is held until the next tick. A step r = 1 m asks for more force than the actuator's 1.2 N.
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
static constexpr auto                  unlimited = design::state_feedback(plant, Ts, cost, design::IntegralAction{.Q = 80.0});
static constinit Law<unlimited, float> windup;

namespace {

constexpr double target = 1.0; // [m] the step
constexpr double t_end = 12.0; // [s]

struct Response {
    double overshoot{0.0};   ///< [m] the peak past the target
    double settle_time{0.0}; ///< [s] the last time |y − r| was 2 % of r or more
    double final_error{0.0}; ///< [m] |y − r| at the end
    double force_peak{0.0};  ///< [N] max |u| sent
    int    landings{0};      ///< times the force came onto its limit from inside it
    bool   success{false};   ///< the simulation reached t_end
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
    RK4<2>          rk4;
    FixedStepSolver solver(rk4, 0.001);
    const auto      sim = simulate_sampled(mass, read, tick, solver, Ts, ColVec{0.0, 0.0}, {0.0, t_end});

    Response     res{.success = sim.success};
    const double on_limit = static_cast<double>(static_cast<float>(u_max)); // the float law's limit
    bool         was_on = false;
    for (size_t i = 0; i < sim.x.size(); ++i) {
        const double e = sim.x[i](0) - target;
        const bool   on = damp::abs(sim.u[i](0)) >= on_limit;
        res.landings += (on && !was_on) ? 1 : 0;
        was_on = on;
        res.overshoot = damp::max(res.overshoot, e);
        res.force_peak = damp::max(res.force_peak, damp::abs(sim.u[i](0)));
        if (damp::abs(e) >= 0.02 * target) {
            res.settle_time = sim.t[i];
        }
    }
    res.final_error = damp::abs(sim.x.back()(0) - target);
    return res;
}

} // namespace

int main() {
    fmt::print("===== Position LQI, force limited (host SIL, the sketch's law) =====\n\n");
    fmt::print("m={:.1f} kg, k={:.1f} N/m, c={:.1f} N·s/m, {:.0f} Hz, |u| <= {:.1f} N, r = {:.1f} m\n\n", m, k, c, 1.0 / Ts, u_max, target);

    const auto r = static_cast<float>(target);
    const auto aware = run([&r](double /*t*/, const ColVec<2, double>& x) -> ColVec<1, double> {
        return static_cast<double>(law.step(r, x.as<float>()));
    });
    const auto naive = run([&r](double /*t*/, const ColVec<2, double>& x) -> ColVec<1, double> {
        const float u = windup.step(r, x.as<float>());
        return ColVec{static_cast<double>(damp::clamp(u, static_cast<float>(-u_max), static_cast<float>(u_max)))};
    });

    fmt::print("ActuatorLimits in the design: overshoot {:.3f} m, 2 % settling {:.2f} s, |e| at {:.0f} s {:.1e} m, max |u| {:.3f} N, onto it {}x\n", aware.overshoot, aware.settle_time, t_end, aware.final_error, aware.force_peak, aware.landings);
    fmt::print("Clamped outside the law:   overshoot {:.3f} m, 2 % settling {:.2f} s, |e| at {:.0f} s {:.1e} m, max |u| {:.3f} N\n", naive.overshoot, naive.settle_time, t_end, naive.final_error, naive.force_peak);

    bool       ok = true;
    const auto check = [&ok](bool cond, const char* what) {
        if (!cond) {
            fmt::print("FAIL: {}\n", what);
            ok = false;
        }
    };
    // The bands. Unclamped, this LQI asks 2.8 N per metre of step, so r = 1 m holds the force at
    // its 1.2 N for most of the rise; on a step it does not saturate it overshoots about 1 % and
    // settles within 2 % in 1.6 s, and the full 1.2 N alone needs 1.6 s to cover the metre.
    check(aware.success && naive.success, "both simulations reach the end");
    check(aware.force_peak <= u_max + 1e-6, "the law's force stays inside its ActuatorLimits (u_max in float)");
    // The integrator takes only the part of each step that keeps the force on its limit, so the
    // force lands on 1.2 N once and leaves it once, flat in between: one that held its whole step
    // and took the next whole dipped under the limit and came back every few ticks (#362).
    check(aware.landings == 1, "the law's force rests on its limit for the whole rise: it lands on it once");
    // Its integrator held while the force is clamped, the law leaves the clamp with nothing to
    // unwind and finishes as the unsaturated design does: under 5 %, within about a second of it.
    check(aware.overshoot < 0.05 * target, "with the limit in its design, the LQI overshoots under 5 %");
    check(aware.settle_time < 3.0, "and settles within 2 % in under 3 s");
    // Clamped outside, the integrator charges on the force the law asked for over the whole rise,
    // about ∫(r − y)dt, and only an error of the other sign past r discharges it.
    check(naive.overshoot > 0.15 * target, "clamped outside, the LQI winds up: it overshoots more than 15 %");
    check(naive.settle_time > aware.settle_time + 2.0, "and settles more than 2 s later");
    check(aware.final_error < 1e-3 && naive.final_error < 1e-3, "both hold r = 1 m to 1 mm at the end (the integrator)");
    return ok ? 0 : 1;
}
