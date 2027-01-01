// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file servo_cascade_sil.cpp
 * @brief Motor position cascade — host SIL: the sketch's law on the continuous motor, against the closed-loop model the outer law was designed on
 *
 * The motor is integrated with RK4 at 100 kHz. Every 0.1 ms the cascade reads the angle and the
 * current and sets the voltage, its position LQGI on one tick in 10. A small step that clamps nothing runs on the
 * motor and on design::close_loop's model with the same position law, which must agree; then a load
 * torque must be held off, and a long move must stay on its current limit and not overshoot.
 * The current loop must be 10 times faster than the position loop, which the compiler checks here
 * and not in the sketch: a design::Separation is past clang's default budget for constant evaluation.
 * Host only. Flashable path: servo_cascade_sketch.cpp + servo_cascade_controller.hpp.
 */

#include <cstddef>
#include <vector>

#include "damp/workbench.hpp"
#include "fmt/base.h"
#include "fmt/core.h"
#include "servo_cascade_controller.hpp"

using namespace damp;
using namespace damp::examples_servo_cascade;
using namespace damp::sim;

namespace {

constexpr double t_load = 0.5;    // [s] when the load torque comes on
constexpr double t_end = 1.0;     // [s]
constexpr double kSubStep = 1e-5; // [s] the motor's RK4 step

constexpr auto separated = design::cascade(position, current_loop, design::Separation{.min_ratio = 10});
static_assert(separated, "the current loop is at least 10 times faster than the position loop");

struct Run {
    std::vector<double> t{};          ///< [s] each RK4 step
    std::vector<double> angle{};      ///< [rad]
    double              overshoot{0}; ///< [%] past the target before the load
    double              settling{0};  ///< [s] last time outside 2 % of the target before the load
    double              peak_ref{0};  ///< [A] the largest current reference the position loop sent
    double              peak_v{0};    ///< [V] the largest voltage the current loop sent
    double              load_err{0};  ///< [rad] the largest error once the load is on
    double              final_err{0}; ///< [rad] the error at t_end
    bool                success{false};
};

/** @brief The sketch's law, fresh, on the continuous motor from rest: a step to @p target, then @p load [N·m] from t_load */
Run run(double target, double load) {
    Law<drive, float> law;
    Run               out{};
    const auto        dynamics = [load](double t, const ColVec<3>& x, const ColVec<1>& u) -> ColVec<3> {
        ColVec<3> dx = (motor.A * x) + (motor.B * u);
        dx(1) -= (t >= t_load) ? load / J : 0.0; // the load torque on the shaft
        return dx;
    };
    const auto read = [](const ColVec<3>& x) -> ColVec<3> { return x; }; // [i, ω, θ]: each loop reads its own
    auto       tick = [&](double /*t*/, const ColVec<3>& y) {
        const float v = law.step(static_cast<float>(target), static_cast<float>(y(2)), static_cast<float>(y(0)));
        out.peak_ref = damp::max(out.peak_ref, static_cast<double>(damp::abs(law.outer().last_command())));
        return ColVec<1>{static_cast<double>(v)};
    };
    const FixedStepSolver solver(RK4<3>{}, kSubStep);
    const auto            sim = simulate_sampled(dynamics, read, tick, solver, kTsCurrent, ColVec<3>{}, {0.0, t_end});

    out.success = sim.success;
    double peak = 0.0;
    for (size_t k = 0; k < sim.t.size(); ++k) {
        const double err = sim.x[k](2) - target;
        out.t.push_back(sim.t[k]);
        out.angle.push_back(sim.x[k](2));
        if (sim.t[k] < t_load) {
            peak = damp::max(peak, sim.x[k](2));
            out.settling = (damp::abs(err) > 0.02 * target) ? sim.t[k] : out.settling;
        } else {
            out.load_err = damp::max(out.load_err, damp::abs(err));
        }
        out.peak_v = damp::max(out.peak_v, damp::abs(sim.u[k](0)));
    }
    out.overshoot = damp::max(0.0, 100.0 * (peak - target) / target); // 0 for a response that never passes the target
    out.final_err = damp::abs(sim.x.back()(2) - target);
    return out;
}

/** @brief The largest angle gap before the load between @p plant and the closed-loop model under a fresh position law, every 1 ms */
double model_gap(const Run& plant, double target) {
    Law<position, float> position_law;
    const auto           model = current_loop.to_state_space();
    auto                 xm = model.B * ColVec<1>{};
    const size_t         per_tick = static_cast<size_t>(kTsPosition / kSubStep + 0.5);
    double               gap = 0.0;
    for (size_t k = 0; k * per_tick < plant.angle.size() && plant.t[k * per_tick] < t_load; ++k) {
        const double angle = (model.C * xm)(0);
        gap = damp::max(gap, damp::abs(angle - plant.angle[k * per_tick]));
        const double i_ref = position_law.step(static_cast<float>(target), static_cast<float>(angle));
        xm = (model.A * xm) + (model.B * ColVec<1>{i_ref});
    }
    return gap;
}

} // namespace

int main() {
    fmt::print("===== Motor position cascade (host SIL, the sketch's laws) =====\n\n");
    fmt::print("current PI at {:.0f} kHz, |v| <= {:.0f} V; position LQGI at {:.0f} kHz on the closed current loop, |i_ref| <= {:.0f} A\n\n", 1e-3 / kTsCurrent, v_max, 1e-3 / kTsPosition, i_max);

    fmt::print(
        "the current loop's bandwidth is {:.0f} rad/s, the position loop's {:.0f} rad/s: {:.1f} times\n\n", separated.inner_bandwidth, separated.outer_bandwidth, separated.separation
    );

    const auto small = run(0.1, 0.05);
    const auto gap = model_gap(small, 0.1);
    const auto long_move = run(3.0, 0.0);

    fmt::print("0.1 rad step: overshoot {:.2f} %, 2 % settling {:.3f} s, max |i_ref| {:.2f} A, max |v| {:.2f} V\n", small.overshoot, small.settling, small.peak_ref, small.peak_v);
    fmt::print("  against the closed-loop model the outer law was designed on: largest angle gap {:.1e} rad\n", gap);
    fmt::print("  0.05 N·m load at {:.1f} s: largest error {:.4f} rad, error at {:.1f} s {:.1e} rad\n", t_load, small.load_err, t_end, small.final_err);
    fmt::print("3 rad move: overshoot {:.2f} %, 2 % settling {:.3f} s, max |i_ref| {:.2f} A, max |v| {:.2f} V\n", long_move.overshoot, long_move.settling, long_move.peak_ref, long_move.peak_v);

    bool       ok = true;
    const auto check = [&ok](bool cond, const char* what) {
        if (!cond) {
            fmt::print("FAIL: {}\n", what);
            ok = false;
        }
    };
    check(small.success && long_move.success, "both simulations reach the end");
    // Nothing clamps on the small step, so the cascade is the linear loop close_loop modelled: the
    // motor sampled under the held voltage, the PI's ticks, and the reference held over 10 of them.
    // The two differ by the RK4 step's error alone, about 1e-8 rad.
    check(small.peak_ref < i_max && small.peak_v < v_max, "the small step clamps neither loop");
    check(gap < 1e-6, "the cascade on the motor follows the closed-loop model to 1e-6 rad");
    // The integrator alone takes the angle to y_ref (setpoint weight 0): no overshoot, 2 % in
    // about 90 ms.
    check(small.overshoot < 1.0, "the small step overshoots under 1 %");
    check(small.settling < 0.15, "and settles within 2 % in under 0.15 s");
    // 0.05 N·m is 1 A of torque: the angle sags about 0.02 rad, and the integrator brings it back.
    check(small.load_err < 0.04, "the load moves the angle less than 0.04 rad");
    check(small.final_err < 1e-4, "and the integrator holds y_ref to 1e-4 rad by the end");
    // The long move asks for more current than i_max: the outer law clamps its command and its
    // integrator holds against the clamp, so the move ends without overshoot.
    check(long_move.peak_ref <= i_max + 1e-5, "the position law's current reference stays inside ±i_max (in float)");
    check(long_move.peak_v <= v_max + 1e-5, "the current law's voltage stays inside the supply");
    check(long_move.overshoot < 1.0, "the long move overshoots under 1 %");
    check(long_move.settling < 0.2, "and settles within 2 % in under 0.2 s");
    return ok ? 0 : 1;
}
