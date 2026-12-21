// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file trajectory_feedforward_sil.cpp
 * @brief Linear axis following a planned move — host SIL: the sketch's laws with and without the feedforward, on the model and on a heavier axis
 *
 * The axis is integrated with RK4 at 10 kHz; every 1 ms the laws read the state and the force is
 * held until the next tick. The sketch's tick, law.step(x_ref, ff.control(x_ref, x_ref_next), x),
 * runs against the same LQR given no u_ref, which has to chase the move. Each runs on the axis the
 * design took and on one 20 % heavier with 50 % more friction. Host only. Flashable path:
 * trajectory_feedforward_sketch.cpp + trajectory_feedforward_controller.hpp.
 */

#include <cstddef>

#include "damp/workbench.hpp"
#include "fmt/base.h"
#include "fmt/core.h"
#include "trajectory_feedforward_controller.hpp"

using namespace damp;
using namespace damp::examples_trajectory_feedforward;
using namespace damp::sim;

namespace {

constexpr double t_end = 0.6; // [s] the move, then a dwell

struct Run {
    double worst{0};      ///< [m] the largest |position − planned position|
    double peak_force{0}; ///< [N] the largest |force| sent
    double final_err{0};  ///< [m] |position − kStroke| at t_end
    bool   success{false};
};

/** @brief The sketch's laws, fresh, on an axis of mass @p mass and friction @p friction from rest; the feedforward's u* as u_ref when @p feed */
Run run(double mass, double friction, bool feed) {
    Law<feedforward, float> ff;
    Law<lqr, float>         law;
    const auto              dynamics = [mass, friction](const ColVec<2>& x, const ColVec<1>& u) -> ColVec<2> {
        return ColVec{x(1), (u(0) - (friction * x(1))) / mass};
    };
    const auto read = [](const ColVec<2>& x) -> ColVec<2> { return x; }; // position and speed, measured
    const auto tick = [&](double t, const ColVec<2, float>& x) {
        const auto  x_ref = planned(static_cast<float>(t));
        const auto  x_ref_next = planned(static_cast<float>(t + Ts));
        const float u_ref = feed ? ff.control(x_ref, x_ref_next) : 0.0f;
        return law.step(x_ref, u_ref, x);
    };
    const FixedStepSolver solver(RK4<2>{}, 1e-4);
    const auto            sim = simulate_sampled(dynamics, read, tick, solver, Ts, ColVec{0.0, 0.0}, {0.0, t_end});

    Run out{.success = sim.success};
    for (size_t k = 0; k < sim.t.size(); ++k) {
        out.worst = damp::max(out.worst, damp::abs(sim.x[k](0) - planned(sim.t[k])(0)));
        out.peak_force = damp::max(out.peak_force, damp::abs(sim.u[k](0)));
    }
    out.final_err = damp::abs(sim.x.back()(0) - kStroke);
    return out;
}

} // namespace

int main() {
    fmt::print("===== Linear axis on a planned move (host SIL, the sketch's laws) =====\n\n");
    fmt::print("m={:.1f} kg, c={:.1f} N·s/m, |F| <= {:.0f} N, {:.0f} Hz; a {:.0f} mm move in {:.0f} ms\n\n", m, c, F_max, 1.0 / Ts, 1e3 * kStroke, 1e3 * kMoveTime);

    const auto fed = run(m, c, true);
    const auto chased = run(m, c, false);
    const auto fed_heavy = run(1.2 * m, 1.5 * c, true);
    const auto chased_heavy = run(1.2 * m, 1.5 * c, false);

    const auto line = [](const char* what, const Run& r) {
        fmt::print("{:<38} largest error {:8.2e} m, max |F| {:5.1f} N, error at {:.1f} s {:.1e} m\n", what, r.worst, r.peak_force, t_end, r.final_err);
    };
    line("The model's axis, with the feedforward:", fed);
    line("The model's axis, LQR alone:", chased);
    line("A heavier axis, with the feedforward:", fed_heavy);
    line("A heavier axis, LQR alone:", chased_heavy);

    bool       ok = true;
    const auto check = [&ok](bool cond, const char* what) {
        if (!cond) {
            fmt::print("FAIL: {}\n", what);
            ok = false;
        }
    };
    check(fed.success && chased.success && fed_heavy.success && chased_heavy.success, "every simulation reaches the end");
    // On the axis it was designed on, the feedforward's force moves it along the plan: the LQR is
    // left only the gap between the cycloid and a trajectory of held forces, about 2 µm.
    check(fed.worst < 1e-5, "on the model's axis, the feedforward keeps the axis within 10 µm of the plan");
    // Without u_ref, the LQR acts only once the axis is behind, about 13 mm at the move's peak.
    check(chased.worst > 5e-3, "the LQR alone falls more than 5 mm behind");
    check(chased.worst > 1000.0 * fed.worst, "the feedforward cuts the error more than 1000 times on the model's axis");
    // On an axis the model gets wrong, the feedforward is off by the mass and friction it missed,
    // and the LQR corrects the rest: about 3 mm, against 16 mm without it.
    check(fed_heavy.worst < 5e-3, "on the heavier axis, the error with the feedforward stays under 5 mm");
    check(chased_heavy.worst > 3.0 * fed_heavy.worst, "and the feedforward still cuts it more than 3 times");
    check(fed.peak_force <= F_max + 1e-4 && fed_heavy.peak_force <= F_max + 1e-4, "the force stays inside ±F_max (in float)");
    check(fed.final_err < 1e-5 && fed_heavy.final_err < 1e-5, "the axis rests at the end of the move to 10 µm");
    return ok ? 0 : 1;
}
