// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file trajectory_feedforward_controller.hpp
 * @brief Linear axis following a planned move: the model's inverse feeds the move's force forward into an LQR's x_ref and u_ref
 *
 * Canonical path for a planned trajectory: plan the state along the move (here a cycloidal
 * point-to-point profile), let design::state_feedforward give the input that moves the model
 * along it, and hand both to the regulator, law.step(x_ref, u_ref, x). The feedforward does the
 * work the move asks for; the LQR corrects only what the model gets wrong. The sketch and the SIL
 * tick the same two Laws.
 *
 *   trajectory_feedforward_controller.hpp  — this file (nameplate, plant, the planned move, the two designs)
 *   trajectory_feedforward_sketch.cpp      — thin setup/loop: the plan, the feedforward, the LQR (float deploy)
 *   trajectory_feedforward_sil.cpp         — host SIL: with and without the feedforward, on the model and on a heavier axis
 *   trajectory_feedforward_derivation.md
 */

#pragma once

#include "damp/control.hpp"

namespace damp::examples_trajectory_feedforward {

// A design in a header is `inline constexpr`, and so is what it is designed from: one object for
// the whole program, so a Law defined in one file is the same type in every file that ticks it.
inline constexpr double m = 2.0;      // [kg] carriage and load
inline constexpr double c = 4.0;      // [N·s/m] viscous friction of the guide
inline constexpr double F_max = 60.0; // [N] the drive's peak force
inline constexpr double Ts = 1e-3;    // [s] 1 kHz

inline constexpr double kStroke = 0.2;    // [m] the planned move
inline constexpr double kMoveTime = 0.25; // [s] its duration

// x = [position, speed], u = force, y = position
inline constexpr auto axis = StateSpace{
    .A = Matrix{{0.0, 1.0}, {0.0, -c / m}},
    .B = Matrix{{0.0}, {1.0 / m}},
    .C = Matrix{{1.0, 0.0}},
};

/**
 * @brief The planned state at @p t [s]: a cycloidal move from 0 to kStroke over kMoveTime, at rest before and after
 *
 * Position and speed are smooth, and the acceleration is a sine that starts and ends at 0, so the
 * force the move asks for has no step. Its peak is 2π·kStroke/kMoveTime², about 20 m/s².
 */
template<typename T>
[[nodiscard]] constexpr ColVec<2, T> planned(T t) {
    const T stroke = static_cast<T>(kStroke);
    const T duration = static_cast<T>(kMoveTime);
    const T two_pi = T{2} * damp::numbers::pi_v<T>;
    const T s = damp::clamp(t / duration, T{0}, T{1}); // the share of the move done
    return ColVec{stroke * (s - (damp::sin(two_pi * s) / two_pi)), (stroke / duration) * (T{1} - damp::cos(two_pi * s))};
}

/** @brief The feedforward: the input that moves the sampled model from x_ref to the next planned state, u* = B⁺(x*ₖ₊₁ − A·x*ₖ) */
inline constexpr auto feedforward = design::state_feedforward(axis, Ts);

/**
 * @brief The LQR about the planned trajectory, the force clamped to the drive's
 *
 * Continuous plant + Ts: ZOH dynamics and the Van Loan cost, then the DARE at compile time. Its
 * tick is law.step(x_ref, u_ref, x): u = u_ref − K·(x − x_ref), clamped to ±F_max.
 */
inline constexpr auto lqr = design::state_feedback(axis, Ts, design::LQRCost{.Q = diag(1e5, 10.0), .R = 0.01}, design::ActuatorLimits{.lower = {-F_max}, .upper = {F_max}});

} // namespace damp::examples_trajectory_feedforward
