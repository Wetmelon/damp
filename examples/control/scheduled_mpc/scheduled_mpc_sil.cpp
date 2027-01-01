// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file scheduled_mpc_sil.cpp
 * @brief Level of a conical tank by an MPC scheduled on the level — host SIL: the sketch's tick over the
 *        tank's range, against the lowest and the highest grid point's design alone
 *
 * The tank, ḣ = (q − drain·√h)/(π·slope²·h²), is integrated with RK4 every 0.1 s; every second the sketch's
 * tick, level_tick on Law<level_table, float>, reads the level and sets the inflow. Two runs:
 * - a step of 20 mm at each of seven levels, on and between the grid points: the scheduled law settles with
 *   little overshoot at each, where the lowest point's design swings above it and the highest point's drives
 *   the valve back and forth below it, and does not hold the level;
 * - the level taken from 0.5 to 2 m and back past every boundary, with a ripple on the reading and a stop at
 *   a boundary: the inflow stays inside its limits and its rate on every tick, the switches included, each
 *   boundary switches the design once each way, and the level is held at the end.
 *
 * Host only. Flashable path: scheduled_mpc_sketch.cpp + scheduled_mpc_controller.hpp.
 */

#include <cstddef>

#include "damp/workbench.hpp"
#include "fmt/base.h"
#include "fmt/core.h"
#include "scheduled_mpc_controller.hpp"

using namespace damp;
using namespace damp::examples_scheduled_mpc;
using namespace damp::sim;

namespace {

// One grid point's design each, alone
constexpr auto at_bottom = level_mpc_at(level_table.points(0));
constexpr auto at_top = level_mpc_at(level_table.points(level_table.kPoints - 1));

constexpr double step = 0.02;    // [m]
constexpr double t_step = 20.0;  // [s] at rest, then the step
constexpr double t_end = 200.0;  // [s]
constexpr double ripple = 0.004; // [m] the surface's waves under the level read, of the sweep
constexpr double t_sweep = 1500.0;

/** @brief The tank from the level @p h0 under @p tick, whose reference is @p reference(t), to @p end, with @p waves on the level read. */
template<typename Tick, typename Reference>
[[nodiscard]] auto run(Tick&& tick, Reference&& reference, double h0, double end, double waves = 0.0) {
    const auto            read = [](const ColVec<1, double>& x) { return x; };
    const auto            law_tick = [&](double t, const ColVec<1, float>& y) { return tick(static_cast<float>(reference(t)), y(0) + static_cast<float>(waves * damp::sin(2.0 * t))); };
    const FixedStepSolver solver(RK4<1>{}, 0.1);
    return simulate_sampled(Tank{}, read, law_tick, solver, Ts, ColVec{h0}, {0.0, end}, rest_at(h0));
}

/// A small step's response at a level
struct Response {
    double overshoot; ///< [%]
    double settling;  ///< [s] into 2 % of the step
    double left;      ///< [m] off the reference at the end
    bool   success;   ///< the simulation reached the end
};

/** @brief The response of @p law under @p tick to the step at @p h0, from rest there. */
template<typename Mpc, typename Tick>
[[nodiscard]] Response step_at(Mpc& law, Tick&& tick, double h0) {
    law.back_calculate(static_cast<float>(rest_at(h0).u(0))); // the valve where the tank rests
    (void)law.estimator.reset(ColVec{static_cast<float>(h0)});
    const auto sim = run([&](float r, float y) { return tick(law, r, y); }, [h0](double t) { return (t < t_step) ? h0 : h0 + step; }, h0, t_end);
    const auto info = analysis::step_info(sim, 0, {t_step, t_end}, h0 + step);
    return {.overshoot = info.overshoot, .settling = info.settling_time, .left = damp::abs(sim.reading.back()(0) - (h0 + step)), .success = sim.success};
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
    fmt::print("===== Level of a conical tank by an MPC scheduled on the level (host SIL, the sketch's tick) =====\n\n");
    fmt::print("Inflow 0 to {:.0f} l/s, {:.0f} l/s per s at most; {:.0f} s ticks; designs at", 1e3 * inflow_max, 1e3 * inflow_slew, Ts);
    for (size_t i = 0; i < level_table.kPoints; ++i) {
        fmt::print(" {:.1f}", level_table.points(i));
    }
    fmt::print(" m\n");

    // 1. A small step at each level, on and between the grid points
    fmt::print("\nA step of {:.0f} mm at each level: overshoot [%], settling time [s], and what is left at the end [mm]\n", 1e3 * step);
    fmt::print("  {:>5}  {:>22}  {:>22}  {:>22}\n", "level", "scheduled", "the design at 0.5 m", "the design at 2.0 m");
    const auto scheduled_tick = [](auto& law, float r, float y) { return level_tick(law, r, y); };
    const auto plain_tick = [](auto& law, float r, float y) { return law.step(r, y); };
    for (const double h0 : {0.5, 0.65, 0.8, 1.0, 1.3, 1.6, 2.0}) {
        Law<level_table, float> law;
        Law<at_bottom, float>   bottom;
        Law<at_top, float>      top;
        const Response          scheduled = step_at(law, scheduled_tick, h0);
        const Response          low = step_at(bottom, plain_tick, h0);
        const Response          high = step_at(top, plain_tick, h0);
        fmt::print("  {:5.2f}", h0);
        for (const Response& res : {scheduled, low, high}) {
            fmt::print("  {:6.1f} {:7.1f} {:7.2f}", res.overshoot, res.settling, 1e3 * res.left);
        }
        fmt::print("\n");
        check(scheduled.success && low.success && high.success, "every simulation reaches the end");
        check(scheduled.overshoot < 20.0, "the scheduled law overshoots by less than 20 % at every level");
        check(scheduled.settling < 60.0, "the scheduled law settles within a minute at every level");
        check(scheduled.left < 1e-4, "the scheduled law holds every level to 0.1 mm");
        if (h0 >= 1.0) {
            check(low.overshoot > 30.0, "the design at 0.5 m swings past the reference from 1 m up");
        }
        if (h0 <= 0.8) {
            check(high.left > 5e-4, "the design at 2 m does not hold a level at 0.8 m or below");
        }
    }

    // 2. Up past every boundary with a stop at the first, and back, with waves on the reading
    Law<level_table, float> law;
    law.back_calculate(static_cast<float>(rest_at(0.5).u(0)));
    (void)law.estimator.reset(ColVec{0.5F});
    const double at_boundary = 0.5 * (level_table.points(0) + level_table.points(1));
    const auto   reference = [at_boundary](double t) { return (t < 100.0) ? 0.5 : (t < 300.0) ? at_boundary
                                                                            : (t < 900.0)     ? 2.0
                                                                                              : 0.5; };
    size_t       switches = 0;
    double       last = rest_at(0.5).u(0);
    double       largest_move = 0.0;
    double       largest_at_switch = 0.0;
    bool         inside = true;
    const auto   sweep = run(
        [&](float r, float y) {
        const size_t before = law.active_point();
        const float  q = level_tick(law, r, y);
        const double move = damp::abs(static_cast<double>(q) - last);
        largest_move = damp::max(largest_move, move);
        if (law.active_point() != before) {
            ++switches;
            largest_at_switch = damp::max(largest_at_switch, move);
        }
        inside = inside && q >= 0.0F && q <= static_cast<float>(inflow_max);
        last = static_cast<double>(q);
        return q;
    },
        reference, 0.5, t_sweep, ripple
    );
    const double left = damp::abs(sweep.reading.back()(0) - 0.5);
    fmt::print("\n0.5 m to {:.2f}, to 2, and back to 0.5, with waves of {:.0f} mm on the reading: {} switches of the design\n", at_boundary, 1e3 * ripple, switches);
    fmt::print("largest move of the inflow {:.2f} l/s in a tick, {:.2f} at a switch; {:.2f} mm left at the end\n", 1e3 * largest_move, 1e3 * largest_at_switch, 1e3 * left);
    check(sweep.success, "the sweep's simulation reaches the end");
    check(switches == 6, "each of the three boundaries switches the design once each way, the stop at one included");
    check(inside, "the inflow stays inside the valve's travel");
    check(largest_move <= (inflow_slew * Ts) * (1.0 + 1e-5), "the inflow keeps its rate limit on every tick, the switches included");
    check(left < 5e-3, "the level is held at the end, to the size of the waves");
    return ok ? 0 : 1;
}
