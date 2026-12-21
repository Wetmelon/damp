// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file scheduled_speed_controller.hpp
 * @brief Spindle speed PI scheduled on the measured speed: a SIMC design at each speed of a table, the
 *        drive's torque per amp falling above base speed, where it weakens the field
 *
 * Folder layout:
 *
 *   scheduled_speed_controller.hpp  — this file (the motor, its plant at each speed, the table, and the tick)
 *   scheduled_speed_sketch.cpp      — the firmware loop: the speed in, the current command out (float deploy)
 *   scheduled_speed_sil.cpp         — host SIL: the motor under the sketch's tick across its speed range, checked
 *   scheduled_speed_derivation.md   — the model, the table, and the bands the SIL checks
 *
 * Copy this header + sketch onto target; replace the speed read and the current write, and the motor's
 * numbers with your own.
 */

#pragma once

#include "damp/control.hpp"

namespace damp::examples_scheduled_speed {

// the motor: a spindle on a drive that weakens its field above base speed
inline constexpr double J = 0.01;       // [kg·m²] the rotor and the chuck
inline constexpr double b = 0.0005;     // [N·m·s/rad] viscous friction
inline constexpr double Kt0 = 0.5;      // [N·m/A] torque per amp up to base speed
inline constexpr double w_base = 300.0; // [rad/s] base speed: the drive weakens the field above it
inline constexpr double w_max = 900.0;  // [rad/s] top speed, three times base speed
inline constexpr double i_max = 20.0;   // [A] the drive's current limit

// the loop
inline constexpr double Ts = 0.001;            // 1 kHz speed loop
inline constexpr double L = 0.002;             // [s] the current loop and the speed estimate, as a dead time
inline constexpr double kLoopDelay = 0.5 * Ts; // [s] the hold's half period: the sketch writes its current in the tick that reads the speed
inline constexpr double tau_c = 0.008;         // [s] SIMC's closed-loop time constant, the same at every speed

/** @brief The torque per amp at the speed @p w: Kt0 up to base speed, then Kt0·w_base/|w| as the drive weakens the field. */
[[nodiscard]] constexpr double torque_constant(double w) {
    const double speed = damp::abs(w);
    return (speed <= w_base) ? Kt0 : Kt0 * w_base / speed;
}

/**
 * @brief The speed loop's plant about the speed @p w, from the current to the speed: K·e^{−Ls}/(τs + 1)
 *
 * J ω̇ = Kt(ω)·i − b·ω about a steady speed: the input gain is Kt(ω)/J. Above base speed the torque
 * falls with the speed, Kt(ω)·i₀ = b·ω₀ at rest, which adds b to the damping the loop sees.
 */
[[nodiscard]] constexpr design::FOPDT<double> plant_at(double w) {
    const double damping = (damp::abs(w) <= w_base) ? b : 2.0 * b;
    return {.K = torque_constant(w) / damping, .L = L, .tau = J / damping};
}

/** @brief Skogestad's SIMC PI on the plant at the speed @p w, its current clamped to the drive's limit. */
[[nodiscard]] constexpr auto speed_pi_at(double w) {
    return design::pid(
        plant_at(w), Ts, design::SIMC{.tau_c = tau_c}, design::InputDelay{kLoopDelay}, design::ActuatorLimits{.lower = {-i_max}, .upper = {i_max}}
    );
}

/// The table: a PI at standstill, at base speed, at twice base speed, and at top speed
inline constexpr auto speed_table = design::schedule({0.0, w_base, 2.0 * w_base, w_max}, speed_pi_at);

/**
 * @brief The flashable tick: the table's gains at the measured speed, then the PI's step
 *
 * The law is scheduled on |speed|, as the plant is the same either way. A NaN speed leaves the gains
 * where they are.
 *
 * @param law    A `Law<speed_table, float>`, or any law with set_schedule(p) and step(r, y)
 * @param target The speed to hold [rad/s]
 * @param speed  The measured speed [rad/s]
 * @return The current command [A], inside ±i_max
 */
template<typename Law>
[[nodiscard]] constexpr float speed_tick(Law& law, float target, float speed) {
    static_cast<void>(law.set_schedule(damp::abs(speed))); // false only for a NaN speed: the gains stay
    return law.step(target, speed);
}

} // namespace damp::examples_scheduled_speed
