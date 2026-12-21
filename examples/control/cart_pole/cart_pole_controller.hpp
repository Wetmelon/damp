// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file cart_pole_controller.hpp
 * @brief Cart-pole LQG — the nonlinear model, its linearization and design at compile time, and the law the firmware deploys
 *
 * Folder layout (Arduino-style example):
 *
 *   cart_pole_controller.hpp  — this file (nameplate, the model, design::, the law)
 *   cart_pole_sketch.cpp      — the firmware loop: two encoders in, the force out (float deploy)
 *   cart_pole_sil.cpp         — host SIL: this model integrated under the sketch's law, checked and plotted
 *   cart_pole_derivation.md   — the model's derivation and the design's choices
 *   cart_pole_report.cpp      — host: the law's design report, checked against cart_pole_report.txt
 *
 * Copy this header + sketch onto target; replace the encoder reads and the force write.
 * The model is evaluated only at compile time here, by design::linearize, so it costs the
 * firmware nothing; the SIL integrates the same function.
 */

#pragma once

#include "damp/control.hpp"

namespace damp::examples_cart_pole {

// Nameplate
inline constexpr double M = 1.0;      // cart mass [kg]
inline constexpr double m_pole = 0.1; // pole mass [kg]
inline constexpr double L = 0.5;      // pole half-length / CoM distance [m]
inline constexpr double g = 9.81;     // gravity [m/s²]
inline constexpr double b_fric = 0.1; // cart viscous friction [N·s/m]
inline constexpr double Ts = 0.01;    // 100 Hz control

// Actuator and sensors
inline constexpr double force_max = 10.0;                                // the cart motor's peak force [N]
inline constexpr double cart_lsb = 1e-4;                                 // the cart encoder's count [m]
inline constexpr double pole_lsb = 2.0 * numbers::pi_v<double> / 4096.0; // the pivot encoder's count [rad], 4096 a turn

/**
 * @brief The cart-pole's equations of motion ẋ = f(x, u), the one model of this example
 *
 * x = [p, ṗ, θ, θ̇]: the cart's position and velocity, the pole's angle from upright and its rate;
 * u = [F], the force on the cart. A point mass m at ℓ on a massless rod, viscous friction b on
 * the cart, no damping at the pivot (cart_pole_derivation.md). With s = sin θ, c = cos θ:
 * @f[
 *   \ddot p = \frac{F - b\dot p + m s\,(\ell\dot\theta^2 - g c)}{M + m s^2}, \qquad
 *   \ddot\theta = \frac{g s - \ddot p\,c}{\ell}
 * @f]
 */
constexpr ColVec<4, double> cart_pole(const ColVec<4, double>& x, const ColVec<1, double>& u) {
    const double p_dot = x(1);
    const double theta_dot = x(3);
    const auto   sc = damp::sincos(x(2));
    const double s = sc.sin;
    const double c = sc.cos;

    const double p_ddot = (u(0) - (b_fric * p_dot) + (m_pole * s * ((L * theta_dot * theta_dot) - (g * c)))) / (M + (m_pole * s * s));
    const double theta_ddot = ((g * s) - (p_ddot * c)) / L;
    return ColVec{p_dot, p_ddot, theta_dot, theta_ddot};
}

/** @brief What the firmware reads, y = [p, θ]: the cart's encoder and the pivot's; no velocity is measured */
constexpr ColVec<2, double> encoders(const ColVec<4, double>& x, const ColVec<1, double>& /*u*/) {
    return ColVec{x(0), x(2)};
}

// The model at upright and at rest, linearized at compile time: A and B from cart_pole, C from
// encoders (central differences; a coordinate a function does not read gives an exact 0). With no
// OperatingPoint, linearize takes the origin, its sizes from cart_pole's parameter types, and the
// result is about no point. The linearization is the design's plant: the law reads the encoders
// and commands the force as they are, and holds no point.
inline constexpr auto upright = design::linearize(cart_pole, encoders);

// The weights, on p, ṗ, θ, θ̇ and on F: the pole upright tightly, the cart moderately
inline constexpr auto   Q = diag(10.0, 0.1, 100.0, 10.0);
inline constexpr double R = 1.0;

// The model's error on the two accelerations, a density (the friction and the motor's force
// that the model does not know), and each encoder's variance, its count's quantization lsb²/12
inline constexpr auto process_noise = diag(0.0, 1e-3, 0.0, 1e-2);
inline constexpr auto encoder_noise = diag(cart_lsb * cart_lsb / 12.0, pole_lsb* pole_lsb / 12.0);

/**
 * @brief The LQG on the linearized plant: a Kalman filter on the two encoders estimates the four
 *        states, and K on that estimate holds the cart at the position y_ref with the pole upright
 *
 * Continuous plant + Ts: ZOH dynamics, the Van Loan cost and process noise, then the two DAREs
 * at compile time. The force is clamped to ±force_max, and the filter runs on the clamped force.
 */
inline constexpr auto lqg = design::state_feedback(
    upright,
    Ts,
    design::LQRCost{.Q = Q, .R = R},
    design::KalmanNoise{.Q = process_noise, .R = encoder_noise},
    design::TrackedOutputs{.outputs = {0}},
    design::ActuatorLimits{.lower = {-force_max}, .upper = {force_max}}
);

} // namespace damp::examples_cart_pole
