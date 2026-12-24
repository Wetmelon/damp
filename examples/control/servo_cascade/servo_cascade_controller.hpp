// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file servo_cascade_controller.hpp
 * @brief Motor position cascade: a current PI at 10 kHz, and an LQGI on the angle designed on the closed current loop at 1 kHz
 *
 * Canonical path for a cascade: design the inner law on its own model, close it on the whole plant
 * with design::close_loop, and design the outer law on that closed loop, a discrete plant at the
 * outer period. The outer law then sees what it really drives: the current reference, through the
 * current loop and the motor, to the angle. design::cascade joins the two, and the sketch and the SIL
 * tick the same Law.
 *
 *   servo_cascade_controller.hpp  — this file (nameplate, plant, the two designs, and their cascade)
 *   servo_cascade_sketch.cpp      — thin setup/ISR: one step per PWM interrupt (float deploy)
 *   servo_cascade_sil.cpp         — host SIL: the cascade on the continuous motor, checked against the closed-loop model
 *   servo_cascade_derivation.md
 */

#pragma once

#include <cstddef>

#include "damp/control.hpp"

namespace damp::examples_servo_cascade {

// A design in a header is `inline constexpr`, and so is what it is designed from: one object for
// the whole program, so a Law defined in one file is the same type in every file that ticks it.
inline constexpr double R = 0.5;      // [Ω] winding resistance
inline constexpr double L = 5e-4;     // [H] winding inductance: an electrical pole at R/L = 1000 rad/s
inline constexpr double Kt = 0.05;    // [N·m/A] torque constant, and back-EMF constant [V·s/rad]
inline constexpr double J = 1e-4;     // [kg·m²] rotor and load
inline constexpr double b = 1e-5;     // [N·m·s/rad] viscous friction
inline constexpr double v_max = 24.0; // [V] the bridge's supply
inline constexpr double i_max = 5.0;  // [A] the current the position loop may ask for

inline constexpr double kTsCurrent = 1e-4;                      // [s] current loop, 10 kHz: the PWM interrupt
inline constexpr size_t kInnerTicks = 10;                       // current-loop ticks per position-loop tick
inline constexpr double kTsPosition = kTsCurrent * kInnerTicks; // [s] position loop, 1 kHz

inline constexpr double kEncoderStep = 2.0 * damp::numbers::pi_v<double> / 4096.0; // [rad] a 12-bit encoder's count

// x = [current, speed, angle], u = voltage, y = [current, angle]: the current sensor and the encoder
inline constexpr auto motor = StateSpace{
    .A = Matrix{{-R / L, -Kt / L, 0.0}, {Kt / J, -b / J, 0.0}, {0.0, 1.0, 0.0}},
    .B = Matrix{{1.0 / L}, {0.0}, {0.0}},
    .C = Matrix{{1.0, 0.0, 0.0}, {0.0, 0.0, 1.0}},
};

// The current loop's own model: the winding alone, the back-EMF left out (close_loop puts it back)
inline constexpr auto winding = StateSpace{.A = Matrix{{-R / L}}, .B = Matrix{{1.0 / L}}, .C = Matrix{{1.0}}};

/** @brief The current PI: its poles placed at 3000 rad/s on the winding, the voltage clamped to the supply */
inline constexpr auto current = design::pid(winding, kTsCurrent, design::PolePlacement{.omega_n = 3000.0}, design::ActuatorLimits{.lower = -v_max, .upper = v_max});

/**
 * @brief The current loop closed on the whole motor: from the current reference to the angle, at the position loop's period
 *
 * The current PI reads the plant's output 0 (InnerOutputs), the outer law reads output 1, the
 * angle (OuterOutputs), and the PI ticks 10 times per outer tick (InnerTicks). The model's
 * states are the motor's current, speed, and angle, then the current PI's two.
 */
inline constexpr auto current_loop = design::close_loop(motor, current, design::InnerOutputs{0}, design::OuterOutputs{1}, design::InnerTicks{kInnerTicks});

/**
 * @brief The position LQGI, designed on the closed current loop: it reads the angle and commands the current
 *
 * The cost is Bryson's rule: 0.1 rad of angle error weighs as much as the whole current. The
 * Kalman filter estimates the model's five states from the encoder, with the load torque's noise
 * on the speed and the encoder's quantization as the reading's. The integrator holds the angle
 * under a constant load. With a setpoint weight of 0 the integrator alone takes the angle to y_ref, as
 * MATLAB®'s lqi, so a step does not overshoot. The current reference is clamped to ±i_max, and the
 * integrator holds against the clamp.
 */
inline constexpr auto position = design::state_feedback(
    current_loop,
    design::BrysonWeights{.y_max = {0.1}, .u_max = {i_max}},
    design::KalmanNoise{.Q = diag(0.0, 1e-2, 0.0, 0.0, 0.0), .R = kEncoderStep * kEncoderStep / 12.0},
    design::IntegralAction{.integral_max = 0.002},
    design::SetpointWeights{.b = 0.0},
    design::ActuatorLimits{.lower = -i_max, .upper = i_max}
);

/** @brief Both laws as one: a step per current-loop tick, `step(angle_ref, angle, current)`, the position law on every 10th */
inline constexpr auto drive = design::cascade(position, current_loop);

} // namespace damp::examples_servo_cascade
