// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file totem_pole_pfc_controller.hpp
 * @brief Totem-pole power-factor corrector, 230 V line to a 400 V bus at 3 kW: a PLL on the line, a current loop, a bus loop, and the start-up
 *
 *   totem_pole_pfc_controller.hpp — this file (the converter, the designs, and the tick)
 *   totem_pole_pfc_sketch.cpp     — the PWM interrupt: three readings in, the gates of both legs out (float deploy)
 *   totem_pole_pfc_sil.cpp        — host SIL: the switched circuit on a distorted line, under the sketch's tick
 *   totem_pole_pfc_derivation.md  — the plant of each loop, the crossing, and the start-up
 *
 * Copy this header + sketch onto target, and replace the ADC reads and the timer writes. The designs run at compile time,
 * and the firmware calls Corrector::step once a PWM period.
 */

#pragma once

#include <cstddef>
#include <cstdint>

#include "damp/control.hpp"
#include "damp/power/totem_pole.hpp"

namespace damp::examples_totem_pole_pfc {

// The converter: an inductor from the line to a fast leg of GaN switches, and a slow leg that switches with the line
inline constexpr double kL = 300e-6;     // [H]
inline constexpr double kC = 1.2e-3;     // [F] of the bus
inline constexpr double kVbus = 400.0;   // [V]
inline constexpr double kAmps = 28.0;    // [A] the largest peak of the line's current: 3 kW from 70 % of 230 V is 26 A
inline constexpr double kLineHz = 50.0;  // [Hz]
inline constexpr double kTs = 10e-6;     // [s] 100 kHz, sampled and updated once a period
inline constexpr size_t kBusTicks = 100; // PWM periods to a tick of the bus loop
inline constexpr double kTb = kBusTicks * kTs;

// The duties from the voltage across the inductor. The upper limit is close to 1: until the line is above 1 % of the bus,
// nothing drives the current up again after a crossing
inline constexpr power::TotemPoleMap<> kBridge{.duty_limits = {.lower = 0.0f, .upper = 0.99f}};

// The line's phase: where it crosses 0, and the shape of the current, which then is a sine on a line that is not
inline constexpr auto kPll = design::pll(
    {.frequency = kLineHz, .omega_n = 2.0 * numbers::pi_v<double> * 10.0, .damping_ratio = 0.707}, kTs,
    design::SinglePhase{}, design::FrequencyLimits{.lower = 45.0, .upper = 55.0}
);

// The current loop. Behind the map its plant is the inductor, di/dt = v/L, through both half-cycles. The timer loads the
// duties a period after the sample
inline constexpr auto kCurrent = design::pid(
    TransferFunction{.num = {1.0}, .den = {kL, 0.0}}, kTs,
    design::LoopShape{.crossover = 4e4, .phase_margin = 50.0, .mode = PIDMode::PI}, design::InputDelay{kTs},
    design::Require{.phase_margin = 45.0, .gain_margin_db = 6.0}
);

// The bus loop commands the power drawn from the line. C·v·dv/dt is that power less the load's, so its plant is 1/(C·V·s),
// at any line voltage. The power of one phase pulses at twice the line's frequency and the bus with it: a notch keeps that
// out of the command, where it would distort the current. The SIL checks the margins with the notch in the loop
inline constexpr StateSpace kBusPlant{.A = Matrix{{0.0}}, .B = Matrix{{1.0 / (kC * kVbus)}}, .C = Matrix{{1.0}}};

inline constexpr auto kNotch = design::notch({.center = 2.0 * kLineHz, .Q = 1.0}, kTb);
inline constexpr auto kBus = design::pid(
    kBusPlant, kTb,
    design::LoopShape{.crossover = 100.0, .phase_margin = 55.0, .mode = PIDMode::PI},
    design::MeasurementFilter{kNotch}, design::ActuatorLimits{.lower = 0.0, .upper = 0.5 * kAmps * 325.0}
);

// The crossing and the start-up
inline constexpr float  kBlank = 10.0f;    // [V] all four switches stay off while the line is this close to 0, and the slow leg changes over in that time
inline constexpr float  kCharged = 0.98f;  // the bus over the line's peak at which the relay closes across the charging resistor
inline constexpr float  kInStep = 0.1f;    // the PLL's line is the line itself, to 10 % of its peak ...
inline constexpr size_t kLockTicks = 1000; // ... for a half-cycle
inline constexpr size_t kRelayTicks = 20;  // [bus ticks] for the relay's contact
inline constexpr float  kRamp = 1.0f;      // [V] the reference's rise in a bus tick, from the charged bus to kVbus

/**
 * @brief The corrector's tick in float, as the firmware deploys it
 *
 * The line's peak V and the power P from the bus loop give the current's peak, 2P/V, and the PLL gives its shape. The current
 * loop's command goes through the map to the two legs.
 *
 * It starts with every switch off. The legs' diodes charge the bus through a resistor, and once the bus is near the line's
 * peak and the PLL is in step, a relay shorts the resistor. Then it switches, and ramps the reference up. A bus that is
 * charged already starts at the lock.
 */
class Corrector {
public:
    /** @brief The readings, sampled together at the start of a PWM period. */
    struct Readings {
        float i{};    ///< [A] The inductor's current, from the line into the fast leg
        float v_ac{}; ///< [V] The line, to the neutral
        float v_dc{}; ///< [V] The bus
    };

    /** @brief What the next period runs. */
    struct Drive {
        ColVec<2, float> duties{};         ///< The high sides of the fast leg and of the slow leg, the low sides on their complements
        bool             switching{false}; ///< Whether any switch is on: false turns all four off
        bool             relay{false};     ///< Whether the relay is closed across the charging resistor
    };

    /** @brief Runs a PWM period's tick, and the bus loop's on one in kBusTicks. */
    constexpr Drive step(const Readings& y) {
        const float line = sincos_turns(pll_.step(y.v_ac)).cos; // over its peak
        ticks_in_step_ = (damp::abs(y.v_ac - (peak_ * line)) < kInStep * peak_) ? damp::min(ticks_in_step_ + 1, kLockTicks) : 0;
        if (tick_ == 0) {
            bus_tick(y);
        }
        tick_ = (tick_ + 1) % kBusTicks;

        if (stage_ != Stage::running || damp::abs(peak_ * line) < kBlank) {
            current_.reset(); // the next half-cycle starts from no current
            return {.duties = {}, .switching = false, .relay = stage_ != Stage::charging};
        }
        const auto pwm = kBridge.modulate({.v = current_.step(amps_ * line, y.i)}, {.i = y.i, .v_ac = y.v_ac, .v_dc = y.v_dc, .positive = line > 0.0f});
        current_.back_calculate(pwm.v_sat); // the voltage that the duties apply, so that the integral does not wind up at a limit
        return {.duties = pwm.duties, .switching = true, .relay = true};
    }

    /** @brief Returns whether the bus is up, and can feed its load. */
    [[nodiscard]] constexpr bool ready() const { return stage_ == Stage::running && v_ref_ >= static_cast<float>(kVbus); }

    /** @brief Returns the current's reference for the last sample [A], and the PLL. */
    [[nodiscard]] constexpr float                   current_reference() const { return amps_ * sincos_turns(pll_.phase()).cos; }
    [[nodiscard]] constexpr const Law<kPll, float>& pll() const { return pll_; }

private:
    enum class Stage : uint8_t {
        charging, ///< through the resistor and the diodes
        closing,  ///< the relay's contact is on its way
        running,
    };

    /** @brief The bus loop, the line's peak, and the start-up, every kTb. */
    constexpr void bus_tick(const Readings& y) {
        peak_ = damp::sqrt(2.0f * squares_.step(y.v_ac * y.v_ac)); // from the mean square over a half-cycle
        const float v_dc = notch_.step(y.v_dc);
        if (stage_ == Stage::charging) {
            stage_ = (ticks_in_step_ == kLockTicks && y.v_dc > kCharged * peak_) ? Stage::closing : Stage::charging;
        } else if (stage_ == Stage::closing) {
            wait_ -= 1;
            stage_ = wait_ == 0 ? Stage::running : Stage::closing;
            v_ref_ = v_dc;
        } else {
            v_ref_ = damp::min(v_ref_ + kRamp, static_cast<float>(kVbus));
            // The current's limit, as the power it carries at this line voltage
            static_cast<void>(bus_.set_limits(design::ActuatorLimits{.lower = 0.0f, .upper = 0.5f * static_cast<float>(kAmps) * peak_}));
            amps_ = 2.0f * bus_.step(v_ref_, v_dc) / peak_;
        }
    }

    Law<kPll, float>          pll_{};
    Law<kCurrent, float>      current_{};
    Law<kBus, float>::Tunable bus_{}; // its limits follow the line
    Law<kNotch, float>        notch_{};
    MovingAverage<10, float>  squares_{}; // of the line, over 10 ms
    float                     peak_{};    // [V] of the line
    float                     amps_{};    // [A] the current's peak
    float                     v_ref_{};   // [V] the bus's reference, on its ramp
    size_t                    tick_{};
    size_t                    ticks_in_step_{};
    size_t                    wait_{kRelayTicks};
    Stage                     stage_{Stage::charging};
};

} // namespace damp::examples_totem_pole_pfc
