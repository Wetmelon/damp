// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file reaction_wheel_controller.hpp
 * @brief Single-axis reaction-wheel stabilization — one plant and many designs, from a PI cascade to an MPC, each within the motor's torque
 *
 * Folder layout:
 *
 *   reaction_wheel_controller.hpp  — this file (nameplate, plant, every design)
 *   reaction_wheel_sketch.cpp      — the cascade PI on the board, one Law of both PIs (float deploy)
 *   reaction_wheel_sil.cpp         — host: every law balances the body through a push and a payload, checked
 *   reaction_wheel_derivation.md   — plant + design map
 *
 * Teaching path (one plant, several designs, each deployed as Law<kRes, float>):
 *
 *   1. Cascade PI (θ → ω* → u)     — industry default for a rate-capable axis
 *   2. ADRC / SMC / STSMC          — light-model SISO alternatives on θ
 *   3. placed / LQR / LQI          — full-state linear design, the same call
 *   4. LQGI                        — the same call with a Kalman filter, from θ alone
 *   5. MPC, a disturbance model    — constrained predictive, from θ alone
 *
 * Every design takes the motor's torque limit, motor_limits: each law clamps its torque and holds
 * its memory against the clamp. The body's model, plant, lives here, where every design reads it;
 * its simulation lives in the SIL, which integrates it under each law through the push and the payload.
 */

#pragma once

#include "damp/control.hpp"

namespace damp::examples_reaction_wheel {

inline constexpr double Ts = 0.001;      // [s]  1 kHz control loop
inline constexpr double w0 = 1.0;        // [rad/s] open-loop unstable natural frequency
inline constexpr double b_u = 1.0;       // [rad/s² per N·m]  ω̇ = … + b_u·u
inline constexpr double u_max = 12.0;    // [N·m] the wheel motor's torque, either way
inline constexpr double w_cmd_max = 8.0; // [rad/s] the angle loop's rate command, either way

/// The motor's torque limit, given to every design
inline constexpr design::ActuatorLimits motor_limits{.lower = -u_max, .upper = u_max};

// The body: θ̇ = ω, ω̇ = ω₀²θ + b_u·u, the roll angle measured (a fused estimate on target)
inline constexpr StateSpace plant{
    .A = {{0.0, 1.0}, {w0 * w0, 0.0}},
    .B = {{0.0}, {b_u}},
    .C = {{1, 0}},
};

// Cascade PI, each loop's PI placed on its integrator: the rate loop on ω̇ = b_u·u, its torque the
// motor's; the angle loop on θ̇ = ω*, its rate command within ±w_cmd_max
inline constexpr double w_rate = 25.0; // [rad/s] inner rate-loop bandwidth
inline constexpr double w_angle = 5.0; // [rad/s] outer angle-loop bandwidth

inline constexpr auto rate_pi = design::pid(TransferFunction{.num = {b_u}, .den = {1.0, 0.0}}, Ts, design::PolePlacement{.omega_n = w_rate}, motor_limits);
inline constexpr auto angle_pi = design::pid(TransferFunction{.num = {1.0}, .den = {1.0, 0.0}}, Ts, design::PolePlacement{.omega_n = w_angle}, design::ActuatorLimits{.lower = -w_cmd_max, .upper = w_cmd_max});
inline constexpr auto cascade_pi = design::cascade(angle_pi, rate_pi); // the angle PI's command is the rate PI's reference, both at Ts

// Light-model SISO on θ
inline constexpr auto adrc = design::adrc<2>({.bandwidth = 8.0, .observer_bandwidth = 40.0, .b0 = b_u}, Ts, motor_limits); // ω_c, ω_o, b₀
inline constexpr auto smc = design::smc({.lambda = 10.0, .k = 8.0, .b0 = b_u, .phi = 0.05}, Ts, motor_limits);             // λ, k, b₀, boundary layer φ
inline constexpr auto stsmc = design::stsmc({.disturbance_bound = 4.0, .b0 = b_u, .lambda = 10.0}, Ts, motor_limits);      // |ḋ| ≤ 4, b₀, surface slope λ

// Full-state linear design: the same call, placed at s-plane poles or weighted (per second), and
// with an integrator and a Kalman filter as options
inline constexpr design::LQRCost        lqr_cost{.Q = diag(40.0, 4.0), .R = 1.0};
inline constexpr design::IntegralAction integral{.Q = 80.0};
/// The model's error, a density on θ̇ and ω̇, and the variance of each θ reading
inline constexpr design::KalmanNoise estimator_noise{.Q = diag(0.1, 1.0), .R = 1e-3};

inline constexpr auto placed = design::state_feedback(plant, Ts, design::Poles{-8.0, -12.0}, motor_limits); // s-plane poles, sampled at Ts
inline constexpr auto lqr = design::state_feedback(plant, Ts, lqr_cost, motor_limits);
inline constexpr auto lqi = design::state_feedback(plant, Ts, lqr_cost, integral, motor_limits);
inline constexpr auto lqgi = design::state_feedback(plant, Ts, lqr_cost, estimator_noise, integral, motor_limits);

/**
 * @brief MPC from θ with a disturbance model: a constant torque on the axis estimated as an input disturbance
 *
 * Per second: θ at Qy = 20 and a light weight on the torque's rate, Rdu = 1.7e-10 per
 * (N·m/s)², so the plan uses the motor's full torque. The estimator's noise is the LQGI's; the
 * torque walks at 10 (N·m)²/s, so it may drift √(10·1 s) ≈ 3.2 N·m in a second.
 */
inline constexpr auto of_mpc = design::mpc<10, 4>(plant, Ts, design::MPCCost{.Qy = 20.0, .Rdu = 1.7e-10}, motor_limits, estimator_noise, design::InputDisturbance{.walk = 10.0});

} // namespace damp::examples_reaction_wheel
