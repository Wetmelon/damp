// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file heater_lqg_controller.hpp
 * @brief Heater with dead time — LQG with a disturbance model, the dead time in one sample: the fewest lines that design and step it
 *
 * The same hotend as heater_mpc/ (40 W cartridge, thermistor 5 s away, 5 s period) under the
 * law the MPC reduces to while no limit binds: LQR on the block temperature, the
 * disturbance-augmented Kalman filter, a steady-state target from the estimated heat loss. The
 * design takes the continuous block, the dead time and the 0 … Pmax limit as options: the law
 * clamps its power into the limit and its filter runs on the power it applied.
 */

#pragma once

#include "damp/control.hpp"

namespace damp::examples_heater_lqg {

// Nameplate
inline constexpr double kGain = 6.0;      // [°C/W] steady rise per watt
inline constexpr double kTau = 30.0;      // [s] block time constant
inline constexpr double kDeadTime = 5.0;  // [s] heater → thermistor
inline constexpr double kPmax = 40.0;     // [W]
inline constexpr double kAmbient = 25.0;  // [°C] assumed; the disturbance estimate absorbs the error
inline constexpr double kTs = 5.0;        // [s] control period: the dead time, so it is one sample
inline constexpr double kSensorStd = 0.1; // [°C] the thermistor's noise per reading, 1σ

// Plant: the block, first order in degrees above ambient, τ ẋ = −x + K P
inline constexpr StateSpace kPlant{.A = {{-1.0 / kTau}}, .B = {{kGain / kTau}}, .C = {{1}}};

/**
 * @brief The LQG with a disturbance model on the block, the dead time and the limit options of the design
 *
 * Continuous plant + kTs: the dead time is one delay state, the power sent last period, which
 * the filter carries; the cost and the noise are per second, integrated exactly over the period.
 * The cost is on the temperature error at Q = 1 per °C² and on the power's distance from what
 * holds the setpoint at R = 0.2 per W², which puts both of the loop's poles at about 0: the
 * temperature the power already sent will reach is brought to the setpoint in one period, with
 * no overshoot (see the derivation). The noise is the model's error on the block (0.01 °C²/s)
 * and the thermistor's variance per reading (σ = 0.1 °C); the heat loss, an input disturbance,
 * may drift 0.05 W²/s. The power is clamped to 0 … Pmax and the filter runs on the clamped
 * power, so its estimate of the heat loss stays true while the heater is at full power.
 */
inline constexpr auto kLaw = design::state_feedback(
    kPlant,
    kTs,
    design::LQRCost{.Q = 1.0, .R = 0.2},
    design::KalmanNoise{.Q = 0.01, .R = kSensorStd * kSensorStd},
    design::InputDisturbance{.walk = 0.05},
    design::InputDelay{kDeadTime},
    design::ActuatorLimits{.lower = {0.0}, .upper = {kPmax}}
);

/// One control period in degrees C: the thermistor reading in, the heater power out [W], within
/// 0 … Pmax. The law works in degrees above the assumed ambient.
[[nodiscard]] inline float heater_period(Law<kLaw, float>& law, float setpoint_c, float temperature_c) {
    const auto ambient = static_cast<float>(kAmbient);
    return law.step(setpoint_c - ambient, temperature_c - ambient);
}

} // namespace damp::examples_heater_lqg
