// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file scheduled_speed_sil.cpp
 * @brief Spindle speed PI scheduled on the measured speed — host SIL: the sketch's tick across the speed
 *        range, against one fixed design at base speed and one at top speed
 *
 * The motor, J ω̇ = Kt(ω)·i − b·ω with the torque per amp falling as w_base/ω above base speed, is
 * integrated with RK4 at 10 kHz; every 1 ms the sketch's tick, speed_tick on Law<speed_table, float>,
 * reads the speed, and its current reaches the motor L later, held until the next one. Two runs:
 * - a small step at each of six speeds, on and between the grid points: the scheduled law's rise time
 *   and overshoot stay in the band of the design at base speed on its own speed, where the fixed design
 *   at base speed is slow above it and the fixed design at top speed overshoots below it;
 * - a ramp from standstill to top speed, across every grid point: the speed follows it, and the command
 *   moves by no more in a tick where the schedule crosses a grid point than elsewhere.
 *
 * Host only. Flashable path: scheduled_speed_sketch.cpp + scheduled_speed_controller.hpp.
 */

#include <cstddef>

#include "damp/workbench.hpp"
#include "fmt/base.h"
#include "fmt/core.h"
#include "scheduled_speed_controller.hpp"

using namespace damp;
using namespace damp::examples_scheduled_speed;
using namespace damp::sim;

namespace {

// The fixed designs, a grid point's each: the PI tuned on the bench at base speed, and the one at top speed
constexpr auto at_base = speed_pi_at(w_base);
constexpr auto at_top = speed_pi_at(w_max);

constexpr double dw = 1.0;      // [rad/s] the small step: Kp·dw at most 5.7 A, the PI's linear response inside the current limit
constexpr double t_hold = 0.3;  // [s] the loop settles at its speed, then the step
constexpr double t_end = 0.6;   // [s]
constexpr double t_ramp = 4.0;  // [s] standstill to top speed: 225 rad/s², 16 A at top speed with the friction
constexpr double t_sweep = 4.5; // [s]

/** @brief The motor with the current @p u held at its input: J ω̇ = Kt(ω)·i − b·ω. */
ColVec<1, double> motor(const ColVec<1, double>& x, const ColVec<1, double>& u) {
    return ColVec{((torque_constant(x(0)) * u(0)) - (b * x(0))) / J};
}

/** @brief The motor from the speed @p w0 under @p tick, whose reference is @p reference(t), to @p end. */
template<typename Tick, typename Reference>
[[nodiscard]] auto run(Tick&& tick, Reference&& reference, double w0, double end) {
    const auto            read = [](const ColVec<1, double>& x) { return x; };
    const auto            step = [&](double t, const ColVec<1, float>& y) { return tick(static_cast<float>(reference(t)), y(0)); };
    const FixedStepSolver solver(RK4<1>{}, 1e-4);
    return simulate_sampled(motor, read, step, solver, Ts, ColVec{w0}, {0.0, end}, design::InputDelay<4>{L});
}

/// A small step's response at a speed
struct Response {
    double rise;      ///< [s] 10 % to 90 %
    double overshoot; ///< [%]
    bool   success;   ///< the simulation reached the end
};

/** @brief The response to a step of dw at @p w0 under @p tick, after the loop has settled there. */
template<typename Tick>
[[nodiscard]] Response step_at(Tick&& tick, double w0) {
    const auto sim = run(tick, [w0](double t) { return (t < t_hold) ? w0 : w0 + dw; }, w0, t_end);
    const auto info = analysis::step_info(sim, 0, {t_hold, t_end}, w0 + dw);
    return {.rise = info.rise_time, .overshoot = info.overshoot, .success = sim.success};
}

bool ok = true;

void check(bool cond, const char* what) {
    if (!cond) {
        fmt::print("FAIL: {}\n", what);
        ok = false;
    }
}

} // namespace

int main() {
    fmt::print("===== Spindle speed PI scheduled on the measured speed (host SIL, the sketch's tick) =====\n\n");
    fmt::print("J={:.3f} kg m^2, Kt={:.2f} N m/A to {:.0f} rad/s, ", J, Kt0, w_base);
    fmt::print("then falling to {:.3f} at {:.0f} rad/s; {:.0f} Hz, |i| <= {:.0f} A\n", torque_constant(w_max), w_max, 1.0 / Ts, i_max);
    fmt::print("The table, SIMC tau_c={:.3f} s at each speed:\n", tau_c);
    for (size_t i = 0; i < 4; ++i) {
        fmt::print("  {:5.0f} rad/s: Kp={:.3f} A/(rad/s), Ki={:.2f} A/rad\n", speed_table.points(i), speed_table.designs[i].gains.Kp, speed_table.designs[i].gains.Ki);
    }

    // 1. A small step at each speed, on and between the grid points
    Law<at_base, float> own;
    const Response      spec = step_at([&own](float r, float y) { return own.step(r, y); }, w_base);
    fmt::print("\nThe base-speed design at base speed, the spec: 10-90 % rise {:.1f} ms, overshoot {:.1f} %\n", 1e3 * spec.rise, spec.overshoot);
    const double rise_band = 0.2 * spec.rise;           // the spec: the rise within 20 % of the design's own
    const double overshoot_band = spec.overshoot + 5.0; // and 5 points more overshoot at most
    fmt::print("A step of {:.0f} rad/s at each speed: 10-90 % rise [ms] and overshoot [%]\n", dw);
    fmt::print("  {:>7}  {:>17}  {:>17}  {:>17}\n", "speed", "scheduled", "fixed at base", "fixed at top");
    for (const double w0 : {150.0, 300.0, 450.0, 600.0, 750.0, 900.0}) {
        Law<speed_table, float> law;
        Law<at_base, float>     base;
        Law<at_top, float>      top;
        const Response          scheduled = step_at([&law](float r, float y) { return speed_tick(law, r, y); }, w0);
        const Response          fixed_base = step_at([&base](float r, float y) { return base.step(r, y); }, w0);
        const Response          fixed_top = step_at([&top](float r, float y) { return top.step(r, y); }, w0);
        fmt::print("  {:7.0f}", w0);
        for (const Response& res : {scheduled, fixed_base, fixed_top}) {
            fmt::print("  {:7.1f} {:7.1f} %", 1e3 * res.rise, res.overshoot);
        }
        fmt::print("\n");
        check(scheduled.success && fixed_base.success && fixed_top.success, "every simulation reaches the end");
        check(damp::abs(scheduled.rise - spec.rise) <= rise_band, "the scheduled law's rise stays within 20 % of the spec at every speed");
        check(scheduled.overshoot <= overshoot_band, "the scheduled law's overshoot stays within 5 points of the spec at every speed");
        if (w0 > w_base) {
            // the torque per amp is two thirds to a third of base speed's: the fixed gains cross over that much lower
            check(fixed_base.rise > spec.rise + rise_band, "the fixed design at base speed is too slow above base speed");
        }
        if (w0 <= w_base) {
            // three times the gain the plant needs: the crossover rises threefold, into the delay's phase loss
            check(fixed_top.overshoot > overshoot_band, "the fixed design at top speed overshoots past the spec at base speed and below");
        }
    }

    // 2. A ramp from standstill to top speed, the schedule following the measured speed across every grid point
    Law<speed_table, float> law;
    const auto              ramp = [](double t) { return w_max * damp::min(t, t_ramp) / t_ramp; };
    const auto              sweep = run([&law](float r, float y) { return speed_tick(law, r, y); }, ramp, 0.0, t_sweep);
    double                  worst_error = 0.0; // after the first 0.1 s, the ramp's start
    double                  worst_spike = 0.0; // the command's move in a tick where the schedule crosses a grid point, over the largest of the 10 ticks either side
    size_t                  crossings = 0;
    const auto              move = [&sweep](size_t k) { return damp::abs(sweep.command[k](0) - sweep.command[k - 1](0)); };
    for (size_t k = 11; k + 10 < sweep.t_tick.size(); ++k) {
        const double t = sweep.t_tick[k];
        const double w = sweep.reading[k](0);
        if (t > 0.1 && t < t_ramp) {
            worst_error = damp::max(worst_error, damp::abs((w_max * t / t_ramp) - w));
        }
        for (size_t i = 1; i + 1 < 4; ++i) {
            const double p = speed_table.points(i);
            if ((sweep.reading[k - 1](0) < p) != (w < p)) {
                double around = 0.0;
                for (size_t j = k - 10; j <= k + 10; ++j) {
                    around = (j == k) ? around : damp::max(around, move(j));
                }
                worst_spike = damp::max(worst_spike, move(k) / damp::max(around, 1e-6));
                ++crossings;
            }
        }
    }
    const double peak = analysis::command_info(sweep, 0, {0.0, t_sweep}).peak;
    const double final_error = damp::abs(analysis::error_info(sweep, 0, {t_ramp, t_sweep}, w_max).last);
    fmt::print("\nRamp to {:.0f} rad/s in {:.1f} s: worst |e| {:.3f} rad/s, peak |i| {:.2f} A, ", w_max, t_ramp, worst_error, peak);
    fmt::print("|e| at {:.1f} s {:.2e} rad/s\n", t_sweep, final_error);
    fmt::print("The schedule crosses a grid point {} times; the command's move there is at most {:.2f} times its largest in the 10 ticks either side\n", crossings, worst_spike);
    check(sweep.success, "the ramp's simulation reaches the end");
    check(peak < i_max, "the ramp stays inside the current limit");
    check(worst_error < 1.0, "the speed follows the ramp within 1 rad/s across every grid point");
    check(crossings >= 2, "the ramp crosses the grid points between standstill and top speed");
    check(worst_spike < 1.5, "no bump: the command moves no more where the schedule crosses a grid point than in the ticks about it");
    check(final_error < 1e-2, "the speed holds top speed to 0.01 rad/s at the end");
    return ok ? 0 : 1;
}
