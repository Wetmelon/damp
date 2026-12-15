// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file pid_controller.hpp
 * @brief Motor speed PI — the model a bump test fits, and the design the firmware deploys (single source of truth)
 *
 * Folder layout:
 *
 *   pid_controller.hpp  — this file (nameplate, the FOPDT model, the SIMC design)
 *   pid_sketch.cpp      — the firmware loop: the speed in, the voltage out (float deploy)
 *   pid_sil.cpp         — host SIL: the FOPDT under the sketch's law, checked
 *   pid_derivation.md   — the model, the rule and the bands the SIL checks
 *
 * Copy this header + sketch onto target; replace the speed read and the voltage write, and the
 * nameplate with your own bump test's K, τ and L.
 */

#pragma once

#include "damp/control.hpp"

namespace damp::examples_pid {

// Nameplate: a DC motor's speed from its drive voltage, as a bump test fits it
inline constexpr double K = 20.0;     // [rad/s per V] static gain
inline constexpr double tau = 0.2;    // [s] time constant (the rotor's inertia against its back-EMF)
inline constexpr double L = 0.02;     // [s] apparent dead time (the driver and the speed estimate)
inline constexpr double v_max = 12.0; // [V] the supply: the driver's limit either way
inline constexpr double Ts = 0.01;    // 100 Hz control

// SIMC's one number, the closed loop's time constant: 2.5 L, robust to the half period the sample
// and hold add to the dead time, and four times faster than the motor on its own
inline constexpr double tau_c = 0.05; // [s]

/// The motor as the bump test sees it: K·e^{−Ls}/(τs + 1)
inline constexpr auto motor = design::FOPDT{.K = K, .L = L, .tau = tau};

/**
 * @brief Skogestad's SIMC PI on the motor, the voltage clamped to the supply
 *
 * Kp = τ/(K(τ_c + L)), Tᵢ = min(τ, 4(τ_c + L)), discretized at Ts. The law clamps its voltage
 * into the ActuatorLimits and holds its integral while the clamp is against it, so the tick is
 * law.step(r, y) with no clamp after it.
 */
inline constexpr auto speed_pi = design::pid(motor, Ts, design::SIMC{.tau_c = tau_c}, design::ActuatorLimits{.lower = {-v_max}, .upper = {v_max}});

} // namespace damp::examples_pid
