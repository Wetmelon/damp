// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file pendulum_controller.hpp
 * @brief Pendulum LQR — the model, the design at any angle the pendulum can be held, and the law the firmware deploys
 *
 * Folder layout (Arduino-style example):
 *
 *   pendulum_controller.hpp  — this file (nameplate, the model, design::, the operating point)
 *   pendulum_sketch.cpp      — the firmware loop: redesigns at start-up for the angle it is to hold (float deploy)
 *   pendulum_sil.cpp         — host SIL: this model integrated under the sketch's law, upright and held at 0.5 rad
 *   pendulum_derivation.md   — the model's derivation and the design's choices
 *
 * Copy this header + sketch onto target; replace the state read and the torque write.
 *
 * cart_pole/ has one equilibrium, upright, and the compiler designs its law there. A pendulum has
 * one at every angle, held by the torque that cancels gravity there, so this example designs the
 * same way at any angle: the compiler for upright, the MCU at start-up for an angle it learns then.
 * The model is the one function both linearize, and the SIL integrates it.
 */

#pragma once

#include "damp/control.hpp"

namespace damp::examples_pendulum {

// Nameplate
inline constexpr double g = 9.81;         // gravity [m/s²]
inline constexpr double L = 1.0;          // pivot → bob length [m]
inline constexpr double m = 1.0;          // point mass [kg]
inline constexpr double b_damp = 0.1;     // pivot viscous damping [N·m·s/rad]
inline constexpr double torque_max = 8.0; // the motor's peak torque [N·m]
inline constexpr double kTs = 0.01;       // 100 Hz control

/**
 * @brief The pendulum's equation of motion ẋ = f(x, u), the one model of this example
 *
 * x = [θ, θ̇]: the angle from upright and its rate; u = [τ], the torque at the pivot. A point
 * mass m at ℓ on a massless rod, viscous damping b at the pivot (pendulum_derivation.md):
 * @f[
 *   m\ell^2\,\ddot\theta = m g \ell \sin\theta - b\,\dot\theta + \tau
 * @f]
 */
[[nodiscard]] constexpr ColVec<2, double> pendulum_f(const ColVec<2, double>& x, const ColVec<1, double>& u) {
    const double theta_ddot = ((m * g * L * damp::sin(x(0))) - (b_damp * x(1)) + u(0)) / (m * L * L);
    return ColVec{x(1), theta_ddot};
}

/** @brief Where a law holds the pendulum still: an angle, and the torque that holds it there, as the firmware reads them */
struct OperatingPoint {
    float theta = 0.0f;  ///< [rad] from upright
    float torque = 0.0f; ///< [N·m] −m g ℓ sin θ, the torque that cancels gravity at θ
};

/** @brief The pendulum held still at @p theta [rad]: θ̈ = 0 at θ̇ = 0 in pendulum_f asks τ = −m g ℓ sin θ */
[[nodiscard]] constexpr OperatingPoint held_at(double theta) {
    return {.theta = static_cast<float>(theta), .torque = static_cast<float>(-m * g * L * damp::sin(theta))};
}

/** @brief pendulum_f linearized about @p op, by central differences: A and B there, the state measured (y = x) */
[[nodiscard]] constexpr auto linearized_at(const OperatingPoint& op) {
    return design::linearize(pendulum_f, ColVec{static_cast<double>(op.theta), 0.0}, ColVec{static_cast<double>(op.torque)});
}

// The weights, on θ and θ̇ and on the torque
inline constexpr auto   Q = diag(10.0, 10.0);
inline constexpr double R = 1.0;

/**
 * @brief The LQR that holds the pendulum at @p op: the model linearized there, the same weights,
 *        and the torque limited to ±torque_max with op's holding torque
 *
 * The law runs on the deviation from op (torque_command): its state is x − [θ_op, 0], and its
 * command the torque beyond op.torque, so its limits are the motor's less what holding takes.
 * Continuous plant + kTs: ZOH dynamics and the Van Loan cost, then the DARE. The compiler runs it
 * for upright (lqr), and the MCU at start-up for an angle it learns then (pendulum_sketch.cpp).
 */
[[nodiscard]] constexpr auto lqr_at(const OperatingPoint& op) {
    const auto hold = static_cast<double>(op.torque);
    return design::state_feedback(
        linearized_at(op).to_state_space(),
        kTs,
        design::LQRCost{.Q = Q, .R = R},
        design::InputLimits{.lower = {-torque_max - hold}, .upper = {torque_max - hold}}
    );
}

/** @brief Upright, designed by the compiler: the law the firmware starts with */
inline constexpr auto lqr = lqr_at(OperatingPoint{});

/**
 * @brief One tick about @p op: the law on the state's deviation from op, its holding torque added back [N·m]
 *
 * The boundary between the firmware's angle and torque and the law's coordinates about op.
 * Upright (op = {}) it is the law's own tick, law.step(x).
 *
 * @param law The law of lqr_at(op), on dense members, which a start-up redesign assigns
 * @param op  Where it holds the pendulum
 * @param x   [θ, θ̇] [rad, rad/s]
 */
[[nodiscard]] inline float torque_command(Law<lqr, float>::Dense& law, const OperatingPoint& op, const ColVec<2, float>& x) {
    return op.torque + law.step(ColVec{x(0) - op.theta, x(1)})(0);
}

} // namespace damp::examples_pendulum
