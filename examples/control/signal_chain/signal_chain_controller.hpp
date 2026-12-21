// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file signal_chain_controller.hpp
 * @brief Pressure loop from ADC counts to a valve command — scaling and wire-break detection, a low-pass, a PI, its slew limit, and the valve's dead zone
 *
 * Folder layout:
 *
 *   signal_chain_controller.hpp  — this file (the hardware's numbers, the two designs, the tick)
 *   signal_chain_sketch.cpp      — the firmware loop: counts in, valve command out (float deploy)
 *   signal_chain_sil.cpp         — host SIL: the valve and the pressure around the same tick, checked
 *   signal_chain_derivation.md   — the chain, block by block, and the bands the SIL checks
 *
 * Copy this header + sketch onto target; replace the ADC read and the valve write, and the numbers
 * below with your transmitter's, your valve's, and a bump test's.
 */

#pragma once

#include "damp/control.hpp"

namespace damp::examples_signal_chain {

inline constexpr double kTs = 0.01; // [s] 100 Hz control

// The transmitter: 0.5 to 4.5 V for 0 to 10 bar, on a 12-bit ADC with a 5 V reference
inline constexpr double kCountsPerVolt = 4095.0 / 5.0;
inline constexpr double kFullScale = 10.0; // [bar]

// The plant: pressure from the valve's opening past its overlap, as a bump test fits it
inline constexpr design::FOPDT kPressure{.K = 0.1, .L = 0.02, .tau = 0.5}; // [bar per %], [s], [s]
inline constexpr double        kOverlap = 10.0;                            // [%] the valve passes nothing within ± this much of center

/// The low-pass on the pressure. Its cutoff is written once: the filter and the PI both read it
inline constexpr double kCutoff = 5.0; // [Hz]
inline constexpr auto   kSmooth = design::lowpass<1>({.cutoff = kCutoff}, kTs);

/**
 * @brief SIMC's PI on the pressure as the law reads it, behind the low-pass
 *
 * The filter's lag, 1/(2π·fc), is far shorter than τ and adds to the model's dead time, and the
 * InputDelay is the hold's half period. The law clamps and slews its own command, so its integral
 * holds against both limits. The clamp leaves the valve room for the overlap the tick adds.
 */
inline constexpr auto kPressurePi = design::pid(
    design::FOPDT{.K = kPressure.K, .L = kPressure.L + (1.0 / (2.0 * numbers::pi_v<double> * kCutoff)), .tau = kPressure.tau}, kTs, design::SIMC{.tau_c = 0.15},
    design::InputDelay{0.5 * kTs}, design::ActuatorLimits{.lower = {-(100.0 - kOverlap)}, .upper = {100.0 - kOverlap}},
    design::ActuatorRateLimits{.lower = {-400.0}, .upper = {400.0}}
);

/// The loop's tick, from the ADC's counts to the valve's command: the sketch and the SIL both call it
class PressureLoop {
public:
    /**
     * @brief One period: the valve's command [%] for the reference @p r [bar] and the reading @p counts
     *
     * On a broken wire the valve is centered and the law follows that 0, so it starts again from there.
     */
    constexpr float step(float r, float counts) {
        const float bar = gauge_.step(counts);
        if (gauge_.faulted()) {
            law_.track(0.0f, r, pressure_);
            return 0.0f;
        }
        pressure_ = lpf_.step(bar);
        return inverse_deadband(law_.step(r, pressure_), static_cast<float>(kOverlap));
    }

    /// The filtered pressure [bar], held through a fault
    [[nodiscard]] constexpr float pressure() const { return pressure_; }

    /// Whether the last reading was a broken or a shorted wire
    [[nodiscard]] constexpr bool faulted() const { return gauge_.faulted(); }

private:
    static constexpr float counts(double volts) { return static_cast<float>(volts * kCountsPerVolt); }

    // Counts to bar, and a wire fault under 0.25 V or over 4.75 V
    io::AnalogInput<float> gauge_{
        two_point_cal(counts(0.5), 0.0f, counts(4.5), static_cast<float>(kFullScale)),
        RangeMonitor<float>{{.valid = {.lower = counts(0.5), .upper = counts(4.5)}, .fault = {.lower = counts(0.25), .upper = counts(4.75)}}}
    };
    Law<kSmooth, float>     lpf_{};
    Law<kPressurePi, float> law_{};
    float                   pressure_{0.0f};
};

} // namespace damp::examples_signal_chain
