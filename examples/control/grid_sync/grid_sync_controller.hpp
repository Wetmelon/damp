// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file grid_sync_controller.hpp
 * @brief Grid-tied converter — the grid and filter nameplate, the PLL and current-loop designs, and the float tick the firmware deploys
 *
 * Folder layout (Arduino-style example):
 *
 *   grid_sync_controller.hpp — this file (nameplate, the designs, the tick)
 *   grid_sync_sketch.cpp     — the firmware loop: phase voltages and currents in, phase voltages out (float deploy)
 *   grid_sync_sil.cpp        — host SIL: the filter inductors on a grid that drifts and jumps in phase, under the sketch's tick
 *   grid_sync_derivation.md  — the model, the PLL's and the current loop's tuning, the command delay, and the scenario
 *
 * Copy this header + sketch onto target; replace the ADC reads and the PWM write. The designs run
 * at compile time; the firmware ticks GridCurrentLoop::step once per PWM period, at kTs.
 */

#pragma once

#include "damp/control.hpp"

namespace damp::examples_grid_sync {

// The grid: 230 V line to neutral, 50 Hz nominal
inline constexpr double kGridHz = 50.0;    // [Hz]
inline constexpr double kGridPeak = 325.0; // [V] a phase voltage's peak

// The converter's filter: one inductor a phase between its bridge and the grid
inline constexpr double kL = 5e-3; // [H]
inline constexpr double kR = 0.1;  // [Ω] the inductor's and the wiring's resistance

// Timing: the phase voltages and currents are sampled, the tick runs, and its command is loaded into the
// PWM for the next period. That command acts over the next period, whose middle is 1.5 periods after
// the sample.
inline constexpr double kTs = 1e-4;                // [s] 10 kHz
inline constexpr double kCommandDelay = 1.5 * kTs; // [s] from the sample to the middle of the period its command acts over

// The PLL: ωn = 2π·10 rad/s and ζ = 0.707 settle in about 4.6/(ζ·ωn) = 0.1 s, slow enough to pass over
// the grid's harmonics. The frequency is held in 45 to 55 Hz.
inline constexpr double kPllWn = 2.0 * numbers::pi_v<double> * 10.0; // [rad/s]
inline constexpr auto   kPll = design::pll({.frequency = kGridHz, .natural_frequency = kPllWn, .damping = 0.707}, kTs, design::FrequencyLimits{.lower = 45.0, .upper = 55.0});

// Each axis's current PI, on the filter 1/(L s + R) held over kTs: its poles at −ωc and at the filter's own,
// −R/L, which the PI's zero cancels, so the loop is ωc/(s + ωc). At ωc = 2π·300 rad/s the 1.5-period delay costs 16° of phase at ωc. The PI's own share of
// the command is held to ±100 V, its integral with it; the grid's voltage, fed forward, is the rest.
inline constexpr double kWc = 2.0 * numbers::pi_v<double> * 300.0; // [rad/s]
inline constexpr double kPiLimit = 100.0;                          // [V]
inline constexpr auto   kCurrentPi = design::pid(TransferFunction{.num = {1.0}, .den = {kL, kR}}, kTs, design::Poles{-kWc, -kR / kL}, design::ActuatorLimits{.lower = {-kPiLimit}, .upper = {kPiLimit}});

/**
 * @brief The converter's tick in float, as the firmware deploys it: the PLL on the grid's voltages, the
 *        currents in the grid's frame, a PI on each axis with the grid's voltage and the inductor's
 *        coupling fed forward, and the command back into phase voltages at the phase it acts at
 *
 * The PLL's step returns this sample's phase, the frame of the currents sampled with the voltages.
 * The command acts 1.5 periods later, at `phase_after(kCommandDelay)`, so it is rotated back there.
 */
class GridCurrentLoop {
public:
    /**
     * @brief One PWM period: the phase voltages and currents sampled together, and the current to put
     *        into the grid in its own frame (d in phase with the voltage, q 90° ahead of it)
     *
     * @return The phase voltages [V] for the bridge to make over the next period.
     */
    constexpr ColVec<3, float> step(const ColVec<3, float>& v_abc, const ColVec<3, float>& i_abc, const DirectQuadrature<float>& i_ref) {
        const TurnPhase<float>        theta = pll_.step(v_abc);                   // this sample's phase
        const auto                    v_dq = clarke_park_transform(v_abc, theta); // the grid's voltage in its frame: d is its amplitude
        const auto                    i_dq = clarke_park_transform(i_abc, theta);
        const float                   wl = kTwoPiL * pll_.frequency(); // ωL [Ω] at the grid's frequency
        const DirectQuadrature<float> v_cmd{
            .d = loop_d_.step(i_ref.d, i_dq.d) + v_dq.d - (wl * i_dq.q),
            .q = loop_q_.step(i_ref.q, i_dq.q) + v_dq.q + (wl * i_dq.d),
        };
        return inverse_park_clarke_transform(v_cmd, pll_.phase_after(kDelay));
    }

    /** @brief Returns the PLL, to read its phase and frequency. */
    [[nodiscard]] constexpr const Law<kPll, float>& pll() const { return pll_; }

private:
    static constexpr float kTwoPiL = static_cast<float>(2.0 * numbers::pi_v<double> * kL); // [H·rad]
    static constexpr float kDelay = static_cast<float>(kCommandDelay);                     // [s]

    Law<kPll, float>       pll_{};    // a ThreePhasePLL on the design's constants
    Law<kCurrentPi, float> loop_d_{}; // the d axis's PI
    Law<kCurrentPi, float> loop_q_{}; // the q axis's
};

} // namespace damp::examples_grid_sync
