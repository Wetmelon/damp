// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file relay_autotune_controller.hpp
 * @brief Relay autotune into a PI — the nameplate, one design call for the datasheet and for the unit, and the loop that retunes itself (single source of truth)
 *
 * The loop holds a process at its operating point, kSetpoint with the heater at kBias, on a PI
 * designed at compile time from the datasheet's process. At commissioning a relay test takes the
 * loop over: it switches the command above and below the bias, and the process settles into a limit
 * cycle that gives its ultimate point, Kᵤ and Tᵤ, and its static gain Kₛ. The same call, tuned_pi,
 * then designs the unit's own PI, against the same margins. A design that misses them is refused and
 * the loop keeps the gains it had. Either way the PI resumes from the relay's last command.
 *
 * Folder layout (Arduino-style example):
 *
 *   relay_autotune_controller.hpp  — this file (nameplate, the relay test's design, the PI's design, the loop)
 *   relay_autotune_sketch.cpp      — the firmware loop: the datasheet's PI, and a retune at commissioning (float deploy)
 *   relay_autotune_sil.cpp         — host SIL: a unit retuned and a unit refused, under the sketch's loop, checked
 *   relay_autotune_derivation.md   — the process, the ultimate point, the design, and what it costs on the device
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
inline constexpr double kRelayUp = 3.0;     // the relay's step above the bias [%]
inline constexpr double kRelayDown = 2.0;   // and below it: unequal, so the test also measures the static gain [%]
inline constexpr double kHysteresis = 0.02; // the band around the setpoint the relay ignores, above the reading's noise [°C]

/** @brief Where the loop works: the heater's bias and the temperature it holds */
inline constexpr design::OperatingPoint kPoint{.x = {}, .u = {kBias}, .y = {kSetpoint}};

/** @brief The heater's range [%] */
inline constexpr design::ActuatorLimits kHeater{.lower = {0.0}, .upper = {100.0}};

/** @brief The datasheet's process, as a relay test on it reads: 2/(3s + 1)³ °C per % */
inline constexpr design::Ultimate kDatasheet{.Ku = 4.0, .Tu = 10.88, .K = 2.0};

/** @brief What every unit's loop must have: a fouled probe lags the reading by up to 6 s more */
inline constexpr design::Require kMargins{.phase_margin = 45.0, .delay_margin = 6.0, .Ms = 1.6};

/** @brief The relay test about the operating point: 2 half-periods discarded, 6 measured, at most 90 s */
inline constexpr auto kTest = design::relay_test(
    {.amplitude = kRelayUp, .hysteresis = kHysteresis, .amplitude_neg = kRelayDown}, kTs, kPoint, kHeater, design::Timeout{.seconds = 90.0}
);

/**
 * @brief The PI of a process, the datasheet's at compile time or the unit's at run time: AMIGO, about
 *        the operating point, and refused where it misses the margins when @p margins gives them
 */
template<typename T, typename... Margins>
[[nodiscard]] constexpr auto tuned_pi(const design::Ultimate<T>& process, const Margins&... margins) {
    return design::pid(process, static_cast<T>(kTs), design::AMIGO{}, kHeater, kPoint, margins...);
}

/** @brief The PI every unit ships with; the SIL holds it to kMargins, a check past clang's default constexpr step limit */
inline constexpr auto kPi = tuned_pi(kDatasheet);
static_assert(kPi);

/** @brief The loop: the PI, and in its place the relay test from start_test() until the test ends */
class HeaterLoop {
public:
    /** @brief Starts a relay test on the next tick; call it with the process at rest at kSetpoint */
    constexpr void start_test() {
        tuner_.reset();
        testing_ = true;
    }

    /** @brief One tick: the heater's command [%] for the setpoint @p r and the reading @p y [°C] */
    [[nodiscard]] constexpr float step(float r, float y) {
        if (!testing_) {
            return pi_.step(r, y);
        }
        const auto out = tuner_.step(y);
        if (out.status == RelayAutotuneStatus::Done) {
            measured_ = {.Ku = out.Ku, .Tu = out.Tu, .K = out.Ks};
            const auto res = tuned_pi(measured_, kMargins);
            retune_ = res.status;
            testing_ = false;
            (void)pi_.set_gains(res); // a refused design changes nothing: the PI keeps its gains, and retune() says why
        } else if (out.status == RelayAutotuneStatus::Failed) {
            testing_ = false;
        }
        pi_.track(out.u, r, y); // after the gains, so that the PI resumes from out.u on the ones it has
        return out.u;
    }

    /** @brief Whether a relay test has the loop */
    [[nodiscard]] constexpr bool testing() const { return testing_; }

    /** @brief The last retune's design: ok, or why it was refused (not_converged before the first) */
    [[nodiscard]] constexpr design::DesignStatus retune() const { return retune_; }

    /** @brief The process the last relay test measured */
    [[nodiscard]] constexpr design::Ultimate<float> measured() const { return measured_; }

    /** @brief The PI's gains */
    [[nodiscard]] constexpr design::PIDGains<float> gains() const { return pi_.gains(); }

private:
    RelayAutotuner<float>    tuner_{kTest.as<float>()};
    Law<kPi, float>::Tunable pi_{};
    design::Ultimate<float>  measured_{};
    design::DesignStatus     retune_{design::DesignStatus::not_converged};
    bool                     testing_{false};
};

} // namespace damp::examples_relay_autotune
