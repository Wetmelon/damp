// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The plant the LQ, MPC and Kalman reference ticks share: a two-wheeled balancer of the shape
// #298, #300 and #301 measured, not its numbers. x = [p, ṗ, θ, θ̇] (wheel position, its speed,
// pitch, pitch rate), u the wheel torque, every state read (4 readings), two disturbances on G (a
// force on the base, a torque on the body), and three samples of input delay: 4 states, 7 with the
// delay states, 9 with the disturbances.

#pragma once

// Each tick includes only the headers it uses, so a change to one law's header rebuilds that tick's
// builds alone.
#include "damp/controllers/state_feedback_types.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"

namespace codegen {

inline constexpr double kTs = 0.005;    // [s] 200 Hz
inline constexpr double kDelay = 0.012; // [s] three delay states: θ ≤ 3·Ts

/// Where the two disturbances enter: a force on the base, a torque on the body. The process noise enters there too.
inline constexpr damp::Matrix kLoads{{0.0, 0.0}, {1.0, 0.0}, {0.0, 0.0}, {0.0, 1.0}};

inline constexpr damp::StateSpace kBalancer{
    .A = {{0.0, 1.0, 0.0, 0.0}, {0.0, -0.4, -2.0, 0.0}, {0.0, 0.0, 0.0, 1.0}, {0.0, 0.8, 40.0, 0.0}},
    .B = {{0.0}, {1.2}, {0.0}, {-4.0}},
    .C = {{1.0, 0.0, 0.0, 0.0}, {0.0, 1.0, 0.0, 0.0}, {0.0, 0.0, 1.0, 0.0}, {0.0, 0.0, 0.0, 1.0}},
    .G = kLoads,
    .H = damp::Matrix{{1.0, 0.0, 0.0, 0.0}, {0.0, 1.0, 0.0, 0.0}, {0.0, 0.0, 1.0, 0.0}, {0.0, 0.0, 0.0, 1.0}},
};

/// The position alone, for the measured-state LQI: its integrator is on the position error.
inline constexpr damp::StateSpace kBalancerPosition{.A = kBalancer.A, .B = kBalancer.B, .C = damp::Matrix{{1.0, 0.0, 0.0, 0.0}}};

inline constexpr damp::design::LQRCost kCost{.Q = damp::Matrix{{4.0, 0.0, 0.0, 0.0}, {0.0, 1.0, 0.0, 0.0}, {0.0, 0.0, 50.0, 0.0}, {0.0, 0.0, 0.0, 1.0}}, .R = 1.0};

/// The wheel torque's limits.
inline constexpr damp::design::ActuatorLimits kTorque{.lower = {-6.0}, .upper = {6.0}};

/// The filter's noise: on the two disturbance channels, and on the four readings.
inline constexpr damp::design::KalmanNoise kNoise{
    .Q = damp::Matrix{{0.5, 0.0}, {0.0, 2.0}},
    .R = damp::Matrix{{1e-6, 0.0, 0.0, 0.0}, {0.0, 1e-4, 0.0, 0.0}, {0.0, 0.0, 1e-5, 0.0}, {0.0, 0.0, 0.0, 1e-4}},
};

/// The disturbances' walk, the .walk of their model.
inline constexpr damp::Matrix kLoadWalk{{0.1, 0.0}, {0.0, 0.1}};

/// Where the point ticks run (#402): at rest 2 m from the origin.
inline constexpr damp::design::OperatingPoint kPoint{.x = {2.0, 0.0, 0.0, 0.0}, .u = {0.0}, .y = {2.0, 0.0, 0.0, 0.0}};

/// A 4-vector read through a pointer, so the tick cannot fold it.
[[nodiscard]] inline damp::ColVec<4, float> read4(const float* p) {
    return damp::ColVec{p[0], p[1], p[2], p[3]};
}

} // namespace codegen
