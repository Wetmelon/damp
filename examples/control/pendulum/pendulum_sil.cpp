// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file pendulum_sil.cpp
 * @brief Pendulum LQR — host SIL: the model the designs linearized, under the sketch's law, upright and held at 0.5 rad
 *
 * The nonlinear pendulum (pendulum_f, the function the designs linearized) is integrated with RK4
 * at 1 kHz; every 10 ms the sketch's law, Law<lqr, float>::Dense, reads the state through the
 * sketch's tick (torque_command), and its torque is held until the next tick. First the law the
 * compiler designed for upright rights the pendulum from a 30° tip; then the redesign the sketch
 * makes at start-up for 0.5 rad, assigned to the same law, takes it from upright to 0.5 rad and
 * holds it there. Host only. Flashable path: pendulum_sketch.cpp + pendulum_controller.hpp.
 */

#include <cstddef>

#include "damp/simulation/plot_plotly.hpp"
#include "damp/workbench.hpp"
#include "fmt/base.h"
#include "fmt/core.h"
#include "pendulum_controller.hpp"

using namespace damp;
using namespace damp::examples_pendulum;
using namespace damp::sim;

// The same law as the sketch, and where it holds the pendulum
static constinit Law<lqr, float>::Dense law{lqr.as<float>()};
static constinit Hold                   held = upright.operating_point.as<float>();

// The pendulum from x0 for 5 s under the sketch's tick, on the exact state
static auto run(const ColVec<2, double>& x0) {
    const auto read = [](const ColVec<2, double>& x) { return x; };
    const auto tick = [](double /*t*/, const ColVec<2, double>& x) -> ColVec<1, double> {
        return ColVec{static_cast<double>(torque_command(law, held, x.as<float>()))};
    };
    RK4<2>          rk4;
    FixedStepSolver solver(rk4, 0.001);
    return simulate_sampled(pendulum_f, read, tick, solver, kTs, x0, {0.0, 5.0});
}

int main() {
    constexpr double tip = 0.5236;  // [rad] the start of the first run, 30°
    constexpr double to_hold = 0.5; // [rad] the angle the start-up redesign holds
    constexpr double settled = 4.0; // [s] the bands below hold from here to the end
    bool             ok = true;
    const auto       check = [&ok](bool cond, const char* claim) {
        if (!cond) {
            fmt::print("FAIL: {}\n", claim);
            ok = false;
        }
    };

    fmt::print("===== Pendulum LQR (host SIL) =====\n\n");
    fmt::print("m={:.1f} kg, L={:.1f} m, b={:.1f} N·m·s/rad, {:.0f} Hz, |torque| <= {:.0f} N·m\n\n", m, L, b_damp, 1.0 / kTs, torque_max);

    // 1. Upright: the law the compiler designed, from a 30° tip. The motor's 8 N·m beat gravity's
    // 4.9 N·m there, so the law turns the pendulum back from its first tick, the torque at its
    // limit for the first ticks. The closed loop's slower pole, 0.980 a tick (2.0 /s), brings the
    // 0.52 rad tip to about 0.3 mrad by 4 s: 1 mrad from then on.
    const auto upright_run = run(ColVec{tip, 0.0});
    double     tilt_max = 0.0;
    double     torque_seen = 0.0;
    double     tilt_end = 0.0;
    for (size_t k = 0; k < upright_run.x.size(); ++k) {
        tilt_max = damp::max(tilt_max, damp::abs(upright_run.x[k](0)));
        torque_seen = damp::max(torque_seen, damp::abs(upright_run.u[k](0)));
        if (upright_run.t[k] >= settled) {
            tilt_end = damp::max(tilt_end, damp::abs(upright_run.x[k](0)));
        }
    }
    fmt::print("Upright, K = [{:.3f}, {:.3f}], from a 30° tip:\n", lqr.K(0, 0), lqr.K(0, 1));
    fmt::print("  max |theta| = {:.4f} rad, max |torque| = {:.2f} N·m\n", tilt_max, torque_seen);
    fmt::print("  from 4 s to 5 s: max |theta| = {:.2e} rad\n\n", tilt_end);
    check(upright_run.success, "the upright run stopped before 5 s");
    check(tilt_max <= tip + 1e-3, "the pendulum tipped further than its 30° start");
    check(torque_seen <= torque_max, "the torque left its limit upright");
    check(tilt_end <= 1e-3, "the pendulum strays more than 1 mrad from upright between 4 s and 5 s");

    // 2. Held at 0.5 rad: the sketch's setup(), the torque that holds it trimmed, the model
    // linearized there and the LQR designed on it, at run time, assigned to the same law. From upright at
    // rest it takes the pendulum to 0.5 rad. There the model's equilibrium is exact, so the torque
    // comes to the holding torque; the redesign's slower pole, 0.981 a tick (1.9 /s), leaves about
    // 0.6 mrad of the 0.5 rad move by 4 s: 2 mrad, and the torque within 0.05 N·m (1 %) of holding.
    const auto at = held_at(to_hold);
    if (!at.success) {
        fmt::print("FAIL: the trim at 0.5 rad failed\n");
        return 1;
    }
    const double hold = at.operating_point.u(0); // [N·m] what trim found: −m g ℓ sin θ
    check(damp::abs(hold + (m * g * L * damp::sin(to_hold))) <= 1e-12, "the trimmed torque is not -m g l sin(theta)");
    const auto redesign = lqr_at(at.operating_point);
    if (!redesign.success) {
        fmt::print("FAIL: the start-up redesign at 0.5 rad failed\n");
        return 1;
    }
    law = redesign.as<float>();
    held = at.operating_point.as<float>();
    const auto tilted = run(ColVec{0.0, 0.0});
    double     torque_seen_held = 0.0;
    double     hold_error = 0.0;
    double     torque_error = 0.0;
    for (size_t k = 0; k < tilted.x.size(); ++k) {
        torque_seen_held = damp::max(torque_seen_held, damp::abs(tilted.u[k](0)));
        if (tilted.t[k] >= settled) {
            hold_error = damp::max(hold_error, damp::abs(tilted.x[k](0) - to_hold));
            torque_error = damp::max(torque_error, damp::abs(tilted.u[k](0) - hold));
        }
    }
    fmt::print("Held at {:.2f} rad, K = [{:.3f}, {:.3f}], the torque that holds it {:.3f} N·m:\n", to_hold, redesign.K(0, 0), redesign.K(0, 1), hold);
    fmt::print("  the model's stiffness there d(theta'')/d(theta) = {:.3f} /s² (upright {:.3f})\n", linearized_at(at.operating_point).A(1, 0), linearized_at(upright.operating_point).A(1, 0));
    fmt::print("  max |torque| = {:.2f} N·m\n", torque_seen_held);
    fmt::print("  from 4 s to 5 s: max |theta - {:.2f}| = {:.2e} rad, max |torque - hold| = {:.2e} N·m\n", to_hold, hold_error, torque_error);
    check(tilted.success, "the held run stopped before 5 s");
    // The law's limits are about the holding torque, so the sum carries a float's rounding of both
    check(torque_seen_held <= torque_max + 1e-5, "the torque left its limit while held");
    check(hold_error <= 2e-3, "the pendulum strays more than 2 mrad from 0.5 rad between 4 s and 5 s");
    check(torque_error <= 0.05, "the torque strays more than 0.05 N·m from the holding torque between 4 s and 5 s");

    plot::write_html(plot::plot_simulation(upright_run, "Pendulum LQR: upright, from a 30° tip"), "plots/control/pendulum_upright.html");
    plot::write_html(plot::plot_simulation(tilted, "Pendulum LQR: redesigned at start-up, held at 0.5 rad"), "plots/control/pendulum_held.html");
    fmt::print("\nPlots written to plots/control/pendulum_upright.html and pendulum_held.html\n");

    return ok ? 0 : 1;
}
