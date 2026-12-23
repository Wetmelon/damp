// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file lqi_controller.hpp
 * @brief Position LQI with a force limit — the plant, the cost, and the design that the firmware and the SIL share
 *
 * Canonical path: the continuous StateSpace in the coordinates you measure (x = position, speed),
 * then design::state_feedback(plant, Ts, cost, IntegralAction, ActuatorLimits): the design
 * discretizes the plant and the cost, and the law clamps its force and holds its integrator
 * against the clamp. The sketch and the SIL tick the same Law with law.step(y_ref, x).
 *
 *   lqi_controller.hpp  — this file (nameplate, plant, cost, the design)
 *   lqi_sketch.cpp      — thin setup/loop: the state in, the force out (float deploy)
 *   lqi_sil.cpp         — host SIL: this law against one clamped outside it (windup), checked
 *   lqi_derivation.md
 */

#pragma once

#include "damp/control.hpp"

namespace damp::examples_lqi {

// A design in a header is `inline constexpr`, and so is what it is designed from: one object for
// the whole program, so a Law defined in one file is the same type in every file that ticks it.
inline constexpr double m = 1.0;     // [kg]
inline constexpr double k = 1.0;     // [N/m]
inline constexpr double c = 0.5;     // [N·s/m]
inline constexpr double u_max = 1.2; // [N] the actuator's peak force, just above k·y_ref = 1 at y_ref = 1 m
inline constexpr double Ts = 0.01;   // 100 Hz control

// x = [position, speed], u = force, y = position. G(s) = 1 / (m s² + c s + k)
inline constexpr auto plant = StateSpace{
    .A = {{0.0, 1.0}, {-k / m, -c / m}},
    .B = {{0.0}, {1.0 / m}},
    .C = {{1.0, 0.0}},
};

// The LQ cost, its weights on position and speed and on the force: a law fast enough that a 1 m step asks
// for more force (2.8 N) than the actuator has
inline constexpr auto cost = design::LQRCost{.Q = diag(10.0, 1.0), .R = 0.1};

/**
 * @brief The LQI: K on the measured state and an integrator on the position error, the force clamped to ±u_max
 *
 * Continuous plant + Ts: ZOH dynamics and the Van Loan cost, then the DARE at compile time. The
 * law clamps its command into the ActuatorLimits and holds the integrator while the clamp is against
 * it, so the tick is law.step(y_ref, x) with no clamp or back_calculate around it.
 */
inline constexpr auto lqi = design::state_feedback(
    plant,
    Ts,
    cost,
    design::IntegralAction{.Q = 80.0}, // on the position
    design::SetpointWeights{.b = 0.0}, // no feedforward of y_ref, whose step would ask for more force than there is
    design::ActuatorLimits{.lower = {-u_max}, .upper = {u_max}}
);

} // namespace damp::examples_lqi
