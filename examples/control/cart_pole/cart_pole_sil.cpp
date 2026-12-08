// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file cart_pole_sil.cpp
 * @brief Cart-pole LQG — host SIL: the model the design linearized, under the sketch's law
 *
 * The nonlinear cart-pole (cart_pole, the function the design linearized) is integrated with RK4
 * at 1 kHz; every 10 ms the sketch's law, Law<lqg, float>, reads the two encoders, quantized to
 * their counts, and its force is held until the next tick. From a 0.1 rad tilt the cart is sent 0.5 m
 * along the track. Host only. Flashable path: cart_pole_sketch.cpp + cart_pole_controller.hpp.
 */

#include <cstddef>

#include "cart_pole_controller.hpp"
#include "damp/simulation/plot_plotly.hpp"
#include "damp/workbench.hpp"
#include "fmt/base.h"
#include "fmt/core.h"

using namespace damp;
using namespace damp::examples_cart_pole;
using namespace damp::sim;

// The same law as the sketch: the design's LQG in float
static constinit Law<lqg, float> law;

int main() {
    constexpr double target = 0.5; // [m] where the cart is sent
    constexpr double pi = numbers::pi_v<double>;

    fmt::print("===== Cart-pole LQG (host SIL) =====\n\n");
    fmt::print("M={:.1f} kg, m={:.1f} kg, L={:.1f} m, {:.0f} Hz, |F| <= {:.0f} N\n", M, m_pole, L, 1.0 / Ts, force_max);

    // What the encoders read: the cart's position and the pole's angle, each to its count
    const auto read = [](const ColVec<4, double>& x) -> ColVec<2, double> {
        return ColVec{quantize(x(0), cart_lsb, -1.0, 1.0), quantize(x(2), pole_lsb, -pi, pi)};
    };
    // The flashable tick, at each control period
    const auto tick = [](double /*t*/, const ColVec<2, double>& y) -> ColVec<1, double> {
        return static_cast<double>(law.step(static_cast<float>(target), y.as<float>()));
    };

    RK4<4>          rk4;
    FixedStepSolver solver(rk4, 0.001);
    const ColVec    x0{0.0, 0.0, 0.1, 0.0}; // at rest, the pole tilted 0.1 rad (5.7°)

    const auto sim = simulate_sampled(cart_pole, read, tick, solver, Ts, x0, {0.0, 8.0});

    // Over the whole run, and over the last 2 s, where the encoders' counts leave a small limit
    // cycle around the target (a few counts of the cart's, about one of the pole's)
    double tilt_max = 0.0;
    double force_max_seen = 0.0;
    double cart_error_end = 0.0;
    double tilt_end = 0.0;
    for (size_t k = 0; k < sim.x.size(); ++k) {
        tilt_max = damp::max(tilt_max, damp::abs(sim.x[k](2)));
        force_max_seen = damp::max(force_max_seen, damp::abs(sim.u[k](0)));
        if (sim.t[k] >= 6.0) {
            cart_error_end = damp::max(cart_error_end, damp::abs(sim.x[k](0) - target));
            tilt_end = damp::max(tilt_end, damp::abs(sim.x[k](2)));
        }
    }
    fmt::print("Max |theta| = {:.3f} rad, max |F| = {:.2f} N\n", tilt_max, force_max_seen);
    fmt::print("From 6 s to 8 s: max |p - {:.2f}| = {:.4f} m, max |theta| = {:.5f} rad\n", target, cart_error_end, tilt_end);

    bool ok = sim.success;
    if (!sim.success) {
        fmt::print("FAIL: the simulation stopped before 8 s\n");
    }
    if (cart_error_end > 1e-2) {
        fmt::print("FAIL: the cart strays more than 1 cm from its target between 6 s and 8 s\n");
        ok = false;
    }
    if (tilt_end > 2e-3) {
        fmt::print("FAIL: the pole strays more than 2 mrad from upright between 6 s and 8 s\n");
        ok = false;
    }
    if (tilt_max > 0.2) {
        fmt::print("FAIL: the pole tilted past 0.2 rad on the way\n");
        ok = false;
    }
    if (force_max_seen > force_max) {
        fmt::print("FAIL: the force left its limit of {:.0f} N\n", force_max);
        ok = false;
    }

    auto fig = plot::plot_simulation(sim, "Cart-pole LQG (nonlinear SIL)");
    plot::write_html(fig, "plots/control/cart_pole_lqg.html");
    fmt::print("\nPlot written to plots/control/cart_pole_lqg.html\n");

    return ok ? 0 : 1;
}
