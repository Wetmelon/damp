// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file workflow_end_to_end_controller.hpp
 * @brief Linearize → LQGI → deploy, end to end — the nonlinear model, its LQGI design at compile time, and the law the firmware deploys
 *
 * Folder layout (Arduino-style example):
 *
 *   workflow_end_to_end_controller.hpp  — this file (rates, the model, its linearization, the LQGI)
 *   workflow_end_to_end_sketch.cpp      — the firmware loop: the angle in, the command out (float deploy)
 *   workflow_end_to_end_sil.cpp         — host SIL: the loop's margins, then this model under the sketch's law
 *   workflow_end_to_end_derivation.md   — the model, its linearization, and the design's choices
 *
 * Copy this header + sketch onto target; replace the angle read and the command write.
 * The model is evaluated only at compile time here, by design::linearize, so it costs the
 * firmware nothing; the SIL integrates the same function.
 */

#pragma once

#include "damp/control.hpp"

namespace damp::examples_workflow_e2e {

inline constexpr double kTs = 0.001; // [s] 1 kHz control
inline constexpr double u_max = 1.0; // the actuator's limit, in u's units

/**
 * @brief The plant's dynamics ẋ = f(x, u) (a Dynamics), the one model of this example
 *
 * x = [x₁, x₂], an angle [rad] and its rate; u, the drive. A damped pendulum about where it
 * hangs, its restoring term nonlinear in the angle: ẋ₂ = −0.8 x₂ − 2 sin x₁ + 1.5 u.
 */
[[nodiscard]] constexpr ColVec<2, double> plant_nonlinear(const ColVec<2, double>& x, const ColVec<1, double>& u) {
    return ColVec{x(1), (-0.8 * x(1)) - (2.0 * damp::sin(x(0))) + (1.5 * u(0))};
}

/** @brief What the firmware reads, y = x₁ (a Measurement): the angle, no feedthrough */
[[nodiscard]] constexpr ColVec<1, double> plant_output(const ColVec<2, double>& x, const ColVec<1, double>& /*u*/) {
    return ColVec{x(0)};
}

// The model at rest at the origin, linearized at compile time (central differences): with no
// OperatingPoint, linearize takes the origin, its sizes from plant_nonlinear's parameter types, and
// the result is about no point, so the law holds none
inline constexpr auto origin = design::linearize(plant_nonlinear, plant_output);

/**
 * @brief The LQGI: a Kalman filter on the angle estimates both states, K on that estimate and
 *        an integrator on y_ref − y hold the angle at y_ref, the command clamped to ±u_max
 *
 * Continuous plant + kTs: ZOH dynamics, the Van Loan cost and process noise, then the two DAREs
 * at compile time. The weights on x₁, x₂, and the integrator are a continuous cost; the noise is
 * the model's error on ẋ₂, a density (the sine it linearizes away, an actuator not quite as
 * modeled), and the angle's variance as read, (1 mrad)². The integrator supplies the
 * command the nonlinear plant needs at y_ref, which the linearization at the origin does not know.
 */
inline constexpr auto kLqgi = design::state_feedback(
    origin,
    kTs,
    design::LQRCost{.Q = diag(20.0, 2.0), .R = 0.25},
    design::KalmanNoise{.Q = diag(0.0, 1e-2), .R = 1e-6},
    design::IntegralAction{.Q = 80.0},
    design::ActuatorLimits{.lower = {-u_max}, .upper = {u_max}}
);

} // namespace damp::examples_workflow_e2e
