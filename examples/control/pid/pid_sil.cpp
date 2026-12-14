// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file pid_sil.cpp
 * @brief Motor speed PI — host SIL: the FOPDT the design tuned, under the sketch's law
 *
 * The motor, K·e^{−Ls}/(τs + 1), is integrated with RK4 at 1 kHz; every 10 ms the sketch's law,
 * Law<speed_pi, float>, reads the speed and its voltage reaches the motor L later, held until the
 * next one. A step to 50 rad/s stays inside the supply and shows the response SIMC's τ_c sets; a
 * second to 200 rad/s at 1 s asks for more than 12 V, and the law has to recover from the clamp.
 * Host only. Flashable path: pid_sketch.cpp + pid_controller.hpp.
 */

#include <cstddef>

#include "damp/workbench.hpp"
#include "fmt/base.h"
#include "fmt/core.h"
#include "pid_controller.hpp"

using namespace damp;
using namespace damp::examples_pid;
using namespace damp::sim;

// The same law as the sketch: the design's PI in float
static constinit Law<speed_pi, float> law;

namespace {

constexpr double r_low = 50.0;   // [rad/s] the first step: Kp·50 = 7 V, inside the supply
constexpr double r_high = 200.0; // [rad/s] the second: Kp·150 = 21 V asked of 12 V, 10 V to hold
constexpr double t_step = 1.0;   // [s] when the second step comes
constexpr double t_end = 3.0;    // [s]

// The dead time is a whole number of control periods here, so the SIL delays the law's voltage by
// that many ticks before the motor sees it
constexpr size_t delay_ticks = static_cast<size_t>((L / Ts) + 0.5);
static_assert(delay_ticks >= 1 && damp::abs((static_cast<double>(delay_ticks) * Ts) - L) < 1e-9 * L, "L is a whole number of periods");

[[nodiscard]] constexpr double reference_at(double t) {
    return (t < t_step) ? r_low : r_high;
}

} // namespace

int main() {
    fmt::print("===== Motor speed PI, SIMC on the FOPDT (host SIL, the sketch's law) =====\n\n");
    fmt::print("K={:.0f} rad/s/V, tau={:.2f} s, L={:.2f} s, {:.0f} Hz, |u| <= {:.0f} V\n", K, tau, L, 1.0 / Ts, v_max);
    fmt::print("SIMC tau_c={:.2f} s: Kp={:.4f} V/(rad/s), Ki={:.4f} V/rad\n\n", tau_c, speed_pi.gains.Kp, speed_pi.gains.Ki);

    // The motor: τ ẏ = K·u − y, its voltage L late
    const auto motor_ode = [](const ColVec<1, double>& x, const ColVec<1, double>& u) -> ColVec<1, double> {
        return ColVec{((K * u(0)) - x(0)) / tau};
    };
    const auto read = [](const ColVec<1, double>& x) -> ColVec<1, double> {
        return x;
    };

    damp::array<double, delay_ticks> pipe{}; // voltages on their way to the motor
    size_t                           head = 0;
    double                           u_peak = 0.0;
    const auto                       tick = [&pipe, &head, &u_peak](double t, const ColVec<1, double>& y) -> ColVec<1, double> {
        const float u = law.step(static_cast<float>(reference_at(t)), static_cast<float>(y(0)));
        u_peak = damp::max(u_peak, damp::abs(static_cast<double>(u)));
        const double arrived = pipe[head];
        pipe[head] = static_cast<double>(u);
        head = (head + 1) % delay_ticks;
        return ColVec{arrived};
    };

    RK4<1>          rk4;
    FixedStepSolver solver(rk4, 0.001);
    const auto      sim = simulate_sampled(motor_ode, read, tick, solver, Ts, ColVec{0.0}, {0.0, t_end});

    // The first step: when it reaches 63 % and how far past it goes. The second: how far past
    // r_high, and the last time it was 2 % of the step away from it.
    double t63 = t_end;
    double overshoot_low = 0.0;
    double overshoot_high = 0.0;
    double settle_high = 0.0;
    for (size_t i = 0; i < sim.x.size(); ++i) {
        const double t = sim.t[i];
        const double y = sim.x[i](0);
        if (t < t_step) {
            if (y >= 0.632 * r_low && t < t63) {
                t63 = t;
            }
            overshoot_low = damp::max(overshoot_low, (y - r_low) / r_low);
        } else {
            overshoot_high = damp::max(overshoot_high, (y - r_high) / (r_high - r_low));
            if (damp::abs(y - r_high) >= 0.02 * (r_high - r_low)) {
                settle_high = t - t_step;
            }
        }
    }
    const double final_error = damp::abs(sim.x.back()(0) - r_high) / r_high;

    fmt::print("Step to {:.0f} rad/s: 63 % at {:.3f} s, overshoot {:.1f} %\n", r_low, t63, 100.0 * overshoot_low);
    fmt::print("Step to {:.0f} rad/s: max |u| {:.2f} V, overshoot {:.1f} %, 2 % settling {:.3f} s\n", r_high, u_peak, 100.0 * overshoot_high, settle_high);
    fmt::print("At {:.0f} s: |e| = {:.2e} of r\n", t_end, final_error);

    bool       ok = true;
    const auto check = [&ok](bool cond, const char* what) {
        if (!cond) {
            fmt::print("FAIL: {}\n", what);
            ok = false;
        }
    };
    check(sim.success, "the simulation reaches the end");
    // SIMC's promise: with Tᵢ = τ the PI's zero cancels the motor's pole, and the setpoint response
    // is about e^{−Ls}/(τ_c s + 1), 63 % at L + τ_c. The sample and the hold add up to a period
    // each; the loop's phase margin, about 70°, leaves a few % of overshoot at most.
    check(damp::abs(t63 - (L + tau_c)) <= 2.0 * Ts, "the first step reaches 63 % within two periods of L + tau_c");
    check(overshoot_low < 0.05, "the first step overshoots under 5 %");
    // The second step asks for 21 V: the law's own clamp holds it at the supply, and the integral
    // holds against the clamp, so the law leaves it with nothing to unwind.
    check(u_peak >= v_max - 1e-3, "the second step drives the voltage to its limit");
    check(u_peak <= v_max + 1e-5, "and the law's voltage stays inside its ActuatorLimits");
    check(overshoot_high < 0.05, "the law recovers from the clamp with under 5 % overshoot");
    // At full voltage the motor slews toward K·v_max with τ. The integral, held at the first step's
    // 2.5 V while clamped, is still short of the 10 V r_high needs when the law leaves the clamp: an
    // offset at the motor's input, which this loop recovers at the motor's own τ (the PI's zero
    // cancels its pole), from at most the whole step to 2 % of it, τ·ln 50.
    const double slew = tau * damp::log(((K * v_max) - r_low) / ((K * v_max) - r_high));
    check(settle_high < slew + L + (tau * damp::log(50.0)), "and settles within 2 % before the full-voltage slew plus L + tau ln 50");
    check(final_error < 1e-3, "the integral holds 200 rad/s to 0.1 % at the end");
    return ok ? 0 : 1;
}
