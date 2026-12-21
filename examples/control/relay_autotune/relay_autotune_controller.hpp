// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file relay_autotune_controller.hpp
 * @brief Relay autotune into a PID — the nameplate, the relay test, and the PID it tunes (single source of truth)
 *
 * The loop holds a process at its operating point, kSetpoint with the heater at kBias. A relay test
 * replaces the controller there: it switches the command kRelay above and below the bias, and the
 * process settles into a limit cycle whose period and amplitude give its ultimate point, Kᵤ and Tᵤ.
 * design::pid then moves that point onto the unit circle at −180° + 45° with a PID, about the same
 * operating point, and the loop runs on it.
 *
 * Folder layout (Arduino-style example):
 *
 *   relay_autotune_controller.hpp  — this file (nameplate, the relay test's design, the PID's design from its result)
 *   relay_autotune_sketch.cpp      — the firmware loop: the relay test, then the PID it tuned (float deploy)
 *   relay_autotune_sil.cpp         — host SIL: a process of three lags under the sketch's test and loop, checked
 *   relay_autotune_derivation.md   — the process, the ultimate point, and the design
 *
 * Copy this header + sketch onto target; replace the temperature read and the heater write.
 */

#pragma once

#include "damp/control.hpp"

namespace damp::examples_relay_autotune {

// Nameplate
inline constexpr double kTs = 0.05;         // 20 Hz loop [s]
inline constexpr double kSetpoint = 40.0;   // where the loop holds the process, and the relay oscillates about [°C]
inline constexpr double kBias = 10.0;       // the heater's command that holds it there [%]
inline constexpr double kRelay = 2.0;       // the relay's step above and below the bias [%]
inline constexpr double kHysteresis = 0.02; // the band around the setpoint the relay ignores, above the reading's noise [°C]

/** @brief The relay test: ±kRelay about kBias, switching as the reading crosses kSetpoint; 2 half-periods discarded, 6 measured, at most 90 s */
inline constexpr auto kTest = design::relay_test(
    {.amplitude = kRelay, .hysteresis = kHysteresis}, kTs, design::OperatingPoint{.x = {}, .u = {kBias}, .y = {kSetpoint}},
    design::ActuatorLimits{.lower = {0.0}, .upper = {100.0}}, design::Timeout{.seconds = 90.0}
);

/** @brief The PID the loop runs after the test: about the operating point, so its command and limits are absolute */
using TunedPid = PIDController<float, PIDMode::PID, void, Holds::point>;

/**
 * @brief The PID on the relay test's ultimate point: LoopShape at a 45° phase margin (Ti = 4·Td),
 *        its derivative on the reading alone (c = 0, no kick on a setpoint step), within the
 *        heater's range, about the test's operating point
 */
[[nodiscard]] inline design::PIDResult<float, Holds::point> tuned_pid(const RelayAutotuneOutput<float>& out) {
    return design::pid(
        design::Ultimate{.Ku = out.Ku, .Tu = out.Tu}, static_cast<float>(kTs), design::LoopShape{.phase_margin = 45.0},
        design::ActuatorLimits{.lower = {0.0f}, .upper = {100.0f}}, design::SetpointWeights{.b = 1.0f, .c = 0.0f},
        design::OperatingPoint{.x = {}, .u = {static_cast<float>(kBias)}, .y = {static_cast<float>(kSetpoint)}}
    );
}

} // namespace damp::examples_relay_autotune
