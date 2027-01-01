// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file pid_sil.cpp
 * @brief Motor speed PI — host SIL: the FOPDT the design tuned, its tolerance corners and each hardware variant, under the flashed laws
 *
 * The motor, K·e^{−Ls}/(τs + 1), is integrated with RK4 at 1 kHz; every 10 ms the sketch's law,
 * Law<speed_pi, float>, reads the speed and its voltage reaches the motor L later, held until the
 * next one. Three runs:
 * - the nominal motor: a step to 50 rad/s stays inside the supply and shows the response SIMC's
 *   τ_c sets; a second to 200 rad/s at 1 s asks for more than 12 V, and the law has to recover from
 *   the clamp;
 * - the 8 corners of a tolerance table, K, τ and L off the nameplate, under that same law;
 * - each variant's own law on its own motor, from the one table kMotors, and the first variant's law on
 *   the second's motor, which is how copied gains fail.
 *
 * Host only. Flashable path: pid_sketch.cpp + pid_controller.hpp.
 */

#include <cstddef>

#include "damp/workbench.hpp"
#include "fmt/base.h"
#include "fmt/core.h"
#include "fmt/format.h"
#include "pid_controller.hpp"

using namespace damp;
using namespace damp::examples_pid;
using namespace damp::sim;

namespace {

constexpr Motor  motor = kMotors[kVariant];
constexpr double tau_c = closed_loop_time(motor);
constexpr double kHold = 0.5 * Ts; // [s] θ: how much a voltage held over the period lags one that is not

constexpr double r_low = 50.0;   // [rad/s] the first step: Kp·50 = 7 V, inside the supply
constexpr double r_high = 200.0; // [rad/s] the second: Kp·150 = 21 V asked of 12 V, 10 V to hold
constexpr double t_step = 1.0;   // [s] when the second step comes
constexpr double t_end = 3.0;    // [s]

/** @brief The design's law @p kDesign in float, as the sketch deploys it, on motor @p m: r(t) from rest to @p end */
template<const auto& kDesign, typename Reference>
[[nodiscard]] auto run(const Motor& m, Reference&& reference, double end) {
    Law<kDesign, float> law;
    // τ ẏ = K·u − y, its voltage L late
    const auto motor_ode = [&m](const ColVec<1, double>& x, const ColVec<1, double>& u) -> ColVec<1, double> {
        return ColVec{((m.K * u(0)) - x(0)) / m.tau};
    };
    const auto            read = [](const ColVec<1, double>& x) { return x; };
    const auto            tick = [&](double t, const ColVec<1, float>& y) { return law.step(static_cast<float>(reference(t)), y(0)); };
    const FixedStepSolver solver(RK4<1>{}, 0.001);
    return simulate_sampled(motor_ode, read, tick, solver, Ts, ColVec{0.0}, {0.0, end}, design::InputDelay<4>{m.L});
}

/// A step's response: what each case of a sweep is reduced to
struct Response {
    double t63;       ///< [s] when it reaches 63 % of the step
    double overshoot; ///< [%]
    double settling;  ///< [s] to 2 %
    bool   success;   ///< the simulation reached the end
};

/** @brief The response of @p kDesign 's law on motor @p m to a step @p r from rest, over @p end */
template<const auto& kDesign>
[[nodiscard]] Response step_to(const Motor& m, double r, double end) {
    const auto sim = run<kDesign>(m, [r](double) { return r; }, end);
    const auto info = analysis::step_info(sim, 0, {0.0, end}, r);
    return {
        .t63 = analysis::error_info(sim, 0, {0.0, end}, r, {.error = 0.368 * r}).recovery_time,
        .overshoot = info.overshoot,
        .settling = info.settling_time,
        .success = sim.success,
    };
}

bool ok = true;

void check(bool cond, const char* what) {
    if (!cond) {
        fmt::print("FAIL: {}\n", what);
        ok = false;
    }
}

void print_case(const Case<Response>& c) {
    fmt::print("  {:<32} 63 % at {:.3f} s, overshoot {:4.1f} %, 2 % settling {:.3f} s\n", c.name, c.value.t63, c.value.overshoot, c.value.settling);
}

/// Variant V's own law on its own motor, to half the speed its supply can hold
template<size_t V>
void check_variant() {
    constexpr Motor m = kMotors[V];
    const double    r = 0.25 * m.K * m.v_max;
    const Response  res = step_to<speed_pi_of<V>>(m, r, 1.0);
    print_case({.name = fmt::format("{:.0f} V motor, r = {:.0f} rad/s", m.v_max, r), .value = res});
    // SIMC sets the same shape on every row: 63 % at L + θ + τ_c, no overshoot to speak of
    check(res.success, "a variant's simulation reaches the end");
    check(damp::abs(res.t63 - (m.L + kHold + closed_loop_time(m))) <= 2.0 * Ts, "each variant reaches 63 % within two periods of its own L + theta + tau_c");
    check(res.overshoot < 5.0, "each variant overshoots under 5 %");
}

} // namespace

int main() {
    fmt::print("===== Motor speed PI, SIMC on the FOPDT (host SIL, the sketch's law) =====\n\n");
    fmt::print("K={:.0f} rad/s/V, tau={:.2f} s, L={:.2f} s, {:.0f} Hz, |u| <= {:.0f} V\n", motor.K, motor.tau, motor.L, 1.0 / Ts, motor.v_max);
    fmt::print("SIMC tau_c={:.2f} s: Kp={:.4f} V/(rad/s), Ki={:.4f} V/rad\n\n", tau_c, speed_pi.gains.Kp, speed_pi.gains.Ki);

    // 1. The nominal motor, two steps
    const auto   sim = run<speed_pi>(motor, [](double t) { return (t < t_step) ? r_low : r_high; }, t_end);
    const double t63 = analysis::error_info(sim, 0, {0.0, t_step}, r_low, {.error = 0.368 * r_low}).recovery_time;
    const auto   low = analysis::step_info(sim, 0, {0.0, t_step}, r_low);
    const auto   high = analysis::step_info(sim, 0, {t_step, t_end}, r_high);
    const double u_peak = analysis::command_info(sim, 0, {0.0, t_end}).peak;
    const double final_error = damp::abs(analysis::error_info(sim, 0, {t_step, t_end}, r_high).last) / r_high;

    fmt::print("Step to {:.0f} rad/s: 63 % at {:.3f} s, overshoot {:.1f} %\n", r_low, t63, low.overshoot);
    fmt::print("Step to {:.0f} rad/s: max |u| {:.2f} V, overshoot {:.1f} %, 2 % settling {:.3f} s\n", r_high, u_peak, high.overshoot, high.settling_time);
    fmt::print("At {:.0f} s: |e| = {:.2e} of r\n", t_end, final_error);

    check(sim.success, "the simulation reaches the end");
    // SIMC's promise: with Tᵢ = τ the PI's zero cancels the motor's pole, and the setpoint response
    // is about e^{−(L + θ)s}/(τ_c s + 1), θ the hold's half period, 63 % at L + θ + τ_c. The sample adds up
    // to a period; the loop's phase margin, about 70°, leaves a few % of overshoot at most.
    check(damp::abs(t63 - (motor.L + kHold + tau_c)) <= 2.0 * Ts, "the first step reaches 63 % within two periods of L + theta + tau_c");
    check(low.overshoot < 5.0, "the first step overshoots under 5 %");
    // The second step asks for 21 V: the law's own clamp holds it at the supply, and the integral
    // holds against the clamp, so the law leaves it with nothing to unwind.
    check(u_peak >= motor.v_max - 1e-3, "the second step drives the voltage to its limit");
    check(u_peak <= motor.v_max + 1e-5, "and the law's voltage stays inside its ActuatorLimits");
    check(high.overshoot < 5.0, "the law recovers from the clamp with under 5 % overshoot");
    // At full voltage the motor slews toward K·v_max with τ. The integral, held at the first step's
    // 2.5 V while clamped, is still short of the 10 V r_high needs when the law leaves the clamp: an
    // offset at the motor's input, which this loop recovers at the motor's own τ (the PI's zero
    // cancels its pole), from at most the whole step to 2 % of it, τ·ln 50.
    const double slew = motor.tau * damp::log(((motor.K * motor.v_max) - r_low) / ((motor.K * motor.v_max) - r_high));
    check(high.settling_time < slew + motor.L + (motor.tau * damp::log(50.0)), "and settles within 2 % before the full-voltage slew plus L + tau ln 50");
    check(final_error < 1e-3, "the integral holds 200 rad/s to 0.1 % at the end");

    // 2. The corners of the motor's tolerances, under the law designed for the nameplate
    const auto motors = corners(
        motor,
        {
            Tolerance{.name = "K", .field = &Motor::K, .lower = -0.2, .upper = 0.2},
            Tolerance{.name = "tau", .field = &Motor::tau, .lower = -0.3, .upper = 0.3},
            Tolerance{.name = "L", .field = &Motor::L, .lower = -0.5, .upper = 0.5},
        }
    );
    const auto swept = sweep(motors, [](const Motor& m) { return step_to<speed_pi>(m, r_low, 2.0); });
    fmt::print("\nThe sketch's law on the {} corners of its motor's tolerances, a step to {:.0f} rad/s:\n", swept.cases.size(), r_low);
    for (const auto& c : swept.cases) {
        print_case(c);
        check(c.value.success, "every corner's simulation reaches the end");
    }
    const auto overshoots = swept.worst(&Response::overshoot);
    const auto slowest = swept.worst(&Response::settling);
    if (!overshoots || !slowest) {
        fmt::print("FAIL: the sweep ran no corner\n");
        return 1;
    }
    fmt::print("  worst overshoot {:.1f} % at {}; slowest {:.3f} s at {}\n", overshoots->value.overshoot, overshoots->name, slowest->value.settling, slowest->name);
    // The worst corner for overshoot has the most gain per second, K/τ 1.7 times the nameplate's, and the
    // longest delay: the crossover rises to 1.7/(τ_c + L + θ) = 23 rad/s, where 1.5 L and the hold's
    // half period leave about 45° of phase margin, the overshoot of a second order with ζ = 0.4, 25 %.
    check(overshoots->value.overshoot < 35.0, "the worst corner overshoots under 35 %");
    // No corner may be slower than the motor on its own, τ ln 50 to 2 %: the loop would not be worth closing.
    check(slowest->value.settling < motor.tau * damp::log(50.0), "every corner settles faster than the motor without the loop");

    // 3. Each variant's law on its own motor, and the first's law on the second's
    fmt::print("\nEach variant's own law on its own motor:\n");
    [&]<size_t... V>(index_sequence<V...>) {
        (check_variant<V>(), ...);
    }(make_index_sequence<sizeof(kMotors) / sizeof(kMotors[0])>{});
    const Response copied = step_to<speed_pi_of<0>>(kMotors[1], 36.0, 1.0);
    print_case({.name = "the 12 V law on the 24 V motor", .value = copied});
    const Response own = step_to<speed_pi_of<1>>(kMotors[1], 36.0, 1.0);
    // A third of the gain and a Tᵢ over twice the motor's τ: stable, and far slower than its own law, which
    // only a run on that motor shows.
    check(copied.settling > 5.0 * own.settling, "the first variant's gains copied to the second settle over five times slower than its own");
    return ok ? 0 : 1;
}
