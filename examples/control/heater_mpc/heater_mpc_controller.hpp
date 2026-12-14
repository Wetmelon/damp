// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file heater_mpc_controller.hpp
 * @brief Heater with dead time — MPC with a disturbance model, the dead time in one sample (flashable)
 *
 * Folder layout:
 *
 *   heater_mpc_controller.hpp  — this file (nameplate, plant, design, the period in degrees C)
 *   heater_mpc_sketch.cpp      — Arduino setup/loop
 *   heater_mpc_sil.cpp         — host plant: the MPC vs the same MPC blind to the delay,
 *                                  and the setpoint known ahead vs held
 *   heater_mpc_derivation.md   — FOPDT, the delay state, the disturbance model, preview
 *
 * A 3D-printer hotend: a 40 W cartridge in an aluminium block, read by a thermistor. Heat
 * takes 5 s to reach the thermistor, one control period. The design takes the dead time as an
 * option, so the model carries the power already sent as a delay state: the MPC plans from where
 * the block will be when the power it decides now arrives, and stops heating before the
 * thermistor has seen the heat it already put in.
 */

#pragma once

#include <cstddef>

#include "damp/control.hpp"

namespace damp::examples_heater_mpc {

// Nameplate
inline constexpr double kGain = 6.0;     // [°C/W] steady rise per watt
inline constexpr double kTau = 30.0;     // [s] block time constant
inline constexpr double kDeadTime = 5.0; // [s] heater → thermistor
inline constexpr double kPmax = 40.0;    // [W]
inline constexpr double kAmbient = 25.0; // [°C] assumed; the disturbance estimate absorbs the error
inline constexpr double kTs = 5.0;       // [s] control period: the dead time, so it is one sample

// Plant: the block, first order in degrees above ambient, τ ẋ = −x + K P
inline constexpr StateSpace kPlant{.A = {{-1.0 / kTau}}, .B = {{kGain / kTau}}, .C = {{1}}};
/// Where that model sits in degrees C: at the assumed ambient with the heater off. The design takes
/// it, so the law reads and holds °C and its limits are the cartridge's watts.
inline constexpr design::OperatingPoint kAtAmbient{.x = {kAmbient}, .u = {0.0}, .y = {kAmbient}};

inline constexpr std::size_t kHorizon = 12; // [periods] 60 s, two time constants

/// Per second, the cost of heater_lqg/'s LQG: the temperature error at Qy = 1 per °C², the power's
/// distance from what holds the setpoint at R = 0.2 per W², and no weight on its moves. The MPC
/// weighs the power over its limit's range, 0 … Pmax, so R in its units is Ru = R·Pmax²; while no
/// limit binds, the MPC applies that LQG's law (see the derivation).
inline constexpr design::MPCCost kCost{.Qy = 1.0, .Rdu = 0.0, .Ru = 0.2 * kPmax * kPmax};
/// The cartridge: 0 … Pmax.
inline constexpr design::ActuatorLimits kLimits{.lower = {0.0}, .upper = {kPmax}};
/// The model's error on the block (0.01 °C²/s), a density, and the thermistor's variance per
/// reading (σ = 0.1 °C).
inline constexpr design::KalmanNoise kNoise{.Q = 0.01, .R = 0.01};
/// The unknown heat loss, at the heater's input: constant between changes, estimated as a random
/// walk that may drift 0.05 W²/s, about √(0.05 · 60) ≈ 1.7 W in a minute.
inline constexpr design::InputDisturbance kHeatLoss{.walk = 0.05};

/// 12 periods ahead, 4 moves, no offset under a heat loss at the heater's input (a disturbance model), the dead time
/// one delay state the filter carries, about the ambient point: in °C. Designed at compile time; a
/// failed design does not compile into a Law.
inline constexpr auto kLaw = design::mpc<kHorizon, 4>(kPlant, kTs, kCost, kLimits, kNoise, kHeatLoss, design::InputDelay{kDeadTime}, kAtAmbient);

/// One control period in degrees C: thermistor reading in, heater power out [W].
template<typename Mpc>
[[nodiscard]] inline float heater_period(Mpc& mpc, float setpoint_c, float temperature_c) {
    return mpc.step(setpoint_c, temperature_c);
}

/// The setpoint over the next kHorizon periods (°C), when the print job knows it ahead: entry k
/// holds over period k, the first the one starting now.
using SetpointAhead = damp::array<float, kHorizon>;

/// The same period with the setpoint known over the horizon: the MPC plans a change in the
/// setpoint before it happens (it stops heating ahead of a step down) instead of after.
template<typename Mpc>
[[nodiscard]] inline float heater_period(Mpc& mpc, const SetpointAhead& setpoint_c, float temperature_c) {
    typename Mpc::Preview r{};
    for (std::size_t k = 0; k < kHorizon; ++k) {
        r[k] = setpoint_c[k];
    }
    return mpc.step(r, temperature_c);
}

} // namespace damp::examples_heater_mpc
