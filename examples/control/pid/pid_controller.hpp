// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file pid_controller.hpp
 * @brief Motor speed PI — an FOPDT model from a bump test for each hardware variant, and the SIMC design the firmware deploys
 *
 * Folder layout:
 *
 *   pid_controller.hpp  — this file (the variants' nameplates, the FOPDT model, the SIMC design)
 *   pid_sketch.cpp      — the firmware loop: the speed in, the voltage out (float deploy)
 *   pid_sil.cpp         — host SIL: the FOPDT under the sketch's law, its tolerance corners and the other variant, checked
 *   pid_derivation.md   — the model, the rule, and the bands the SIL checks
 *
 * Copy this header + sketch onto target; replace the speed read and the voltage write, and the
 * rows of kMotors with your own bump tests' K, τ, and L.
 */

#pragma once

#include <cstddef>

#include "damp/control.hpp"

namespace damp::examples_pid {

/// A motor's nameplate: its speed from its drive voltage, as a bump test fits it
struct Motor {
    double K;     ///< [rad/s per V] static gain
    double tau;   ///< [s] time constant (the rotor's inertia against its back-EMF)
    double L;     ///< [s] apparent dead time (the driver and the speed estimate)
    double v_max; ///< [V] the supply: the driver's limit either way
};

/// The hardware variants, a row each: the same firmware, its gains from its own row
inline constexpr Motor kMotors[] = {
    {.K = 20.0, .tau = 0.2, .L = 0.02, .v_max = 12.0}, // the 12 V motor
    {.K = 6.0, .tau = 0.08, .L = 0.01, .v_max = 24.0}, // the 24 V motor: a third of the gain, over twice as fast
};

inline constexpr size_t kVariant = 0; // the motor this build drives: its row of kMotors
inline constexpr double Ts = 0.01;    // 100 Hz control

/// The loop's own delay, which the bump test does not see: the hold's half period, as the sketch writes
/// its voltage in the tick that reads the speed. A loop ticked in a PWM interrupt, whose command takes
/// effect at the next period, waits for its computation too: about 1.5 Ts, design::InputDelay<2>{1.5 * Ts}.
inline constexpr double kLoopDelay = 0.5 * Ts;

/// SIMC's one number for a motor, the closed loop's time constant: 2.5 L, robust to the motor's tolerances
[[nodiscard]] constexpr double closed_loop_time(const Motor& m) {
    return 2.5 * m.L;
}

/**
 * @brief Skogestad's SIMC PI on a motor, the voltage clamped to its supply
 *
 * The motor as the bump test sees it is K·e^{−Ls}/(τs + 1), and the loop adds its own delay, the
 * InputDelay, which SIMC adds to L. Kp = τ/(K(τ_c + L + θ)), Tᵢ = min(τ, 4(τ_c + L + θ)),
 * discretized at Ts. The law clamps its voltage
 * into the ActuatorLimits and holds its integral while the clamp is against it, so the tick is
 * law.step(r, y) with no clamp after it.
 */
[[nodiscard]] constexpr auto speed_pi_for(const Motor& m) {
    return design::pid(
        design::FOPDT{.K = m.K, .L = m.L, .tau = m.tau}, Ts, design::SIMC{.tau_c = closed_loop_time(m)}, design::InputDelay{kLoopDelay},
        design::ActuatorLimits{.lower = {-m.v_max}, .upper = {m.v_max}}
    );
}

/// The design of each variant: a constant, so each `Law<speed_pi_of<V>, float>` is a type of its own
template<size_t Variant>
inline constexpr auto speed_pi_of = speed_pi_for(kMotors[Variant]);

/// The design this build flashes
inline constexpr auto speed_pi = speed_pi_of<kVariant>;

} // namespace damp::examples_pid
