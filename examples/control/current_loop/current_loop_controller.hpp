// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file current_loop_controller.hpp
 * @brief Current loop at 20 kHz: an explicit MPC, the online MPC's QP solved offline into a lookup
 *
 * Folder layout:
 *
 *   current_loop_controller.hpp  — this file (nameplate, plant, the MPC, its explicit form, the period)
 *   current_loop_sketch.cpp      — Arduino setup/loop
 *   current_loop_sil.cpp         — host plant: the explicit law in the loop, the online MPC beside
 *                                    it on the same readings
 *   current_loop_derivation.md   — the coil, the parameter θ, the regions, and what the lookup costs
 *
 * A winding of a small motor, read by a shunt and driven by a half bridge on a 12 V bus. The back-EMF
 * is a voltage nobody measures, which a disturbance model estimates. At 20 kHz there are 50 µs for
 * the whole tick: the MPC's QP is solved offline, over the range of currents, voltages, back-EMFs,
 * and references the loop meets, and the tick looks its command up in a table held in flash.
 */

#pragma once

#include <cstddef>

#include "damp/control.hpp"

namespace damp::examples_current_loop {

// Nameplate
inline constexpr double kR = 0.5;      // [Ω] winding resistance
inline constexpr double kL = 1e-3;     // [H] winding inductance: τ = L/R = 2 ms
inline constexpr double kVbus = 12.0;  // [V] the bridge's reach, ±Vbus
inline constexpr double kImax = 20.0;  // [A] the current the loop is asked for, at most
inline constexpr double kEmfMax = 6.0; // [V] the back-EMF at full speed
inline constexpr double kTs = 50e-6;   // [s] 20 kHz

// Plant: the winding, L di/dt = v − R i − e, the back-EMF e at the bridge's input
inline constexpr StateSpace kCoil{.A = {{-kR / kL}}, .B = {{1.0 / kL}}, .C = {{1.0}}};

inline constexpr std::size_t kHorizon = 20; // [periods] 1 ms, half a time constant

/// Per second: the current's error at 1 per A², and the voltage's moves at 10⁻⁸ per (V/s)².
inline constexpr design::MPCCost kCost{.Qy = 1.0, .Rdu = 1e-8};
/// The bridge: ±Vbus.
inline constexpr design::ActuatorLimits kBridge{.lower = {-kVbus}, .upper = {kVbus}};
/// The model's error (10³ A²/s), a density, and the shunt's variance per reading (σ = 0.1 A).
inline constexpr design::KalmanNoise kNoise{.Q = 1e3, .R = 0.01};
/// The back-EMF at the bridge's input, a random walk that may drift 10⁴ V²/s: about 1 V in 0.1 ms.
inline constexpr design::InputDisturbance kBackEmf{.walk = 1e4};

/// The online MPC: 20 periods ahead, 2 moves, the bridge's limits, no offset under the back-EMF.
inline constexpr auto kOnline = design::mpc<kHorizon, 2>(kCoil, kTs, kCost, kBridge, kNoise, kBackEmf, design::TrackedOutputs{});

/// What the explicit law covers: θ = [i; v_prev; ê; i_ref], each a little past what the loop meets.
inline constexpr design::ExplicitRange kRange{
    .state = Bounds{.lower = ColVec{-1.25 * kImax}, .upper = ColVec{1.25 * kImax}},
    .input = Bounds{.lower = ColVec{-kVbus}, .upper = ColVec{kVbus}},
    .disturbance = Bounds{.lower = ColVec{-1.25 * kEmfMax}, .upper = ColVec{1.25 * kEmfMax}},
    .reference = Bounds{.lower = ColVec{-kImax}, .upper = ColVec{kImax}},
};

/// The same MPC solved offline over kRange: 7 regions, each a fixed set of active limits and a
/// map of θ to the first move. Found at compile time; a failed design does not compile into a Law.
inline constexpr auto kExplicit = design::explicit_mpc<8, 16>(kOnline, kRange);

/// One period: the shunt's reading in, the bridge's voltage out [V].
template<typename Mpc>
[[nodiscard]] inline float current_period(Mpc& mpc, float i_ref, float i_measured) {
    return mpc.step(i_ref, i_measured);
}

} // namespace damp::examples_current_loop
