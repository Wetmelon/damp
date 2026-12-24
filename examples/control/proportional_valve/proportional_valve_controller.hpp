// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file proportional_valve_controller.hpp
 * @brief Hydraulic cylinder on a proportional valve — an LQGI that asks for a flow, then the inverse of the valve's dead zone and curve, within the coil's current limit
 *
 * Canonical path for an actuator that is not a plain gain: design the law on the plant, in the unit the
 * plant takes (a flow), then put design::actuator_map after it, with the valve's table, its overlap, and
 * the coil's own limit in amperes. The sketch and the SIL tick the same Law with law.step(y_ref, y), which
 * takes the position and returns the coil's current.
 *
 *   proportional_valve_controller.hpp  — this file (nameplate, plant, the law, the valve)
 *   proportional_valve_sketch.cpp      — thin setup/loop: the position in, the current out (float deploy)
 *   proportional_valve_sil.cpp         — host SIL: this law against the same LQGI without the map, checked
 *   proportional_valve_derivation.md
 */

#pragma once

#include "damp/control.hpp"

namespace damp::examples_proportional_valve {

// The nameplate: plausible numbers for a small horizontal axis and a size 6 valve, not one maker's
inline constexpr double kMass = 200.0;     // [kg]
inline constexpr double kArea = 1350.0;    // [mm²] the piston's, the same on both sides (50 mm bore, 28 mm rods)
inline constexpr double kOil = 0.8e6;      // [mm³] between the valve and the piston, both sides
inline constexpr double kBulk = 1e4;       // [bar] the oil's bulk modulus
inline constexpr double kFriction = 2.0;   // [N per mm/s] the seals'
inline constexpr double kLeak = 0.01;      // [L/min per bar] past the piston
inline constexpr double kSensorStd = 5e-3; // [mm] the position transducer's noise per reading, 1σ
inline constexpr double kCoilMax = 1.0;    // [A] the driver's limit, short of the valve's full opening at 1.25 A
inline constexpr double kTs = 1e-3;        // [s] 1 kHz control

inline constexpr double kLpm = 1e6 / 60.0;               // [mm³/s] 1 L/min
inline constexpr double kPush = 100.0 * kArea / kMass;   // [mm/s² per bar] the load pressure on the piston
inline constexpr double kStiffness = 4.0 * kBulk / kOil; // [bar/mm³] the oil's

// x = [position mm, speed mm/s, load pressure bar], u = the valve's flow [L/min], y = position
inline constexpr StateSpace kCylinder{
    .A = {{0.0, 1.0, 0.0}, {0.0, -1e3 * kFriction / kMass, kPush}, {0.0, -kStiffness * kArea, -kStiffness * kLpm * kLeak}},
    .B = {{0.0}, {0.0}, {kStiffness * kLpm}},
    .C = {{1.0, 0.0, 0.0}},
};

/**
 * @brief The LQGI on the cylinder: it reads the position and asks for a flow [L/min]
 *
 * The cost is Bryson's rule: 1 mm of position error weighs as much as 3 L/min. The Kalman filter estimates
 * the speed and the load pressure from the position. The integrator takes up what the valve's table and edges
 * are off by. The law has no limit of its own: the hardware's is on the current.
 */
inline constexpr auto kFlow = design::state_feedback(
    kCylinder,
    kTs,
    design::BrysonWeights{.y_max = {1.0}, .u_max = {3.0}},
    design::KalmanNoise{.Q = diag(0.0, 1e4, 1e3), .R = kSensorStd * kSensorStd},
    design::IntegralAction{.integral_max = 0.1}
);

/**
 * @brief The same law on the valve: it returns the coil's current [A], within ±kCoilMax
 *
 * The curve is the flow at each current past the overlap, as a data sheet or a bench test gives it. The
 * spool's overlap is the dead zone, ±0.25 A, and the step across it is 0.02 A wide, so that the transducer's
 * noise does not throw the spool from edge to edge at rest. The limit is the coil's: while the current is at
 * it, the law is told the flow that the table gives there, and its integrator holds.
 */
inline constexpr auto kValve = design::actuator_map(
    kFlow,
    design::ActuatorCurve{.command = {-1.0, -0.6, -0.3, 0.0, 0.3, 0.6, 1.0}, .output = {-30.0, -13.9, -5.4, 0.0, 5.4, 13.9, 30.0}}, // [A], [L/min]
    design::DeadZone{.lower = -0.25, .upper = 0.25, .step_width = 0.02},
    design::ActuatorLimits{.lower = -kCoilMax, .upper = kCoilMax}
);

} // namespace damp::examples_proportional_valve
