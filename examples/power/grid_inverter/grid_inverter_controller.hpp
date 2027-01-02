// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file grid_inverter_controller.hpp
 * @brief Three-level grid inverter, 20 kVA from a split 800 V bus: a PLL, two current loops, the midpoint's balance, the dead time's correction, and a limit from the junction's temperature
 *
 *   grid_inverter_controller.hpp — this file (the inverter, the designs, and the tick)
 *   grid_inverter_sketch.cpp     — the PWM interrupt: the readings in, six compare levels out (float deploy)
 *   grid_inverter_sil.cpp        — host SIL: the T-type legs switched, with their dead time and their diodes, under the sketch's tick
 *   grid_inverter_derivation.md  — what three levels add to control/grid_sync, and the temperature's model
 *
 * control/grid_sync is the same PLL and current loops on an ideal two-level bridge, and explains the grid's frame and the
 * angle that a command acts at. Here the voltage becomes duties, and the bridge has limits of its own.
 *
 * Copy this header + sketch onto target, and replace the ADC reads and the timer write. The designs run at compile time,
 * and the firmware calls GridInverter::step once a PWM period.
 */

#pragma once

#include <cstddef>

#include "damp/control.hpp"
#include "damp/power/fet_loss.hpp"
#include "damp/power/modulation.hpp"
#include "damp/power/three_level.hpp"
#include "damp/thermal/derating.hpp"
#include "damp/thermal/junction.hpp"
#include "damp/thermal/network.hpp"

namespace damp::examples_grid_inverter {

// The inverter: three T-type legs on a split bus, and an inductor a phase to a 400 V, 50 Hz grid
inline constexpr double kVdc = 800.0;       // [V]
inline constexpr double kL = 2e-3;          // [H]
inline constexpr double kR = 0.05;          // [Ω]
inline constexpr double kGridHz = 50.0;     // [Hz]
inline constexpr double kAmps = 40.0;       // [A] the largest current, peak of a phase
inline constexpr double kTs = 50e-6;        // [s] 20 kHz, sampled and updated once a period
inline constexpr size_t kThermalTicks = 20; // PWM periods to a tick of the junction's estimate

// The legs: a midpoint that is off by 1 % of its voltage is moved by an offset of 2 %, and each duty gets back what the gate
// driver's dead time takes from it, by the sign of its leg's current. The sign is ramped within the ripple
inline constexpr power::ThreeLevelLegs<3> kLegs{
    .balance = {.gain = 2.0f},
    .dead_time = {.duration = 1e-6f, .pwm_frequency = static_cast<float>(1.0 / kTs), .current_band = 1.5f},
};
static_assert(kLegs.valid());

inline constexpr auto kPll = design::pll(
    {.frequency = kGridHz, .omega_n = 2.0 * numbers::pi_v<double> * 10.0, .damping_ratio = 0.707}, kTs,
    design::FrequencyLimits{.lower = 45.0, .upper = 55.0}
);

// Each axis's current loop, on the inductor. The timer loads the duties a period after the sample
inline constexpr auto kCurrent = design::pid(
    TransferFunction{.num = {1.0}, .den = {kL, kR}}, kTs,
    design::LoopShape{.crossover = 7e3, .phase_margin = 50.0, .mode = PIDMode::PI}, design::InputDelay{kTs},
    design::Require{.phase_margin = 45.0, .gain_margin_db = 6.0}
);

// The junction's temperature over the case's: the loss of one leg, whose switches turn off half the bus, through the
// module's thermal network, as its datasheet gives it
inline constexpr power::FETLossModel<float> kLoss{
    .rds_on = 0.032f,
    .rds_on_tempco = 0.005f,
    .switching_energy = 1.5e-3f,
    .v_ref = 400.0f,
    .i_ref = 30.0f,
    .pwm_frequency = static_cast<float>(1.0 / kTs),
    .leg_count = 1.0f
};
inline constexpr auto kNetwork = thermal::foster_network(array{0.3, 0.5}, array{5e-3, 50e-3}); // [K/W] and [s]
inline constexpr auto kSampledNetwork = discretize(*kNetwork, kThermalTicks* kTs, DiscretizationMethod::ZOH);

// The whole current up to 125 °C, and none at 150 °C. Past 160 °C it is a fault
inline constexpr thermal::Derating<2, float> kDerating{thermal::derate_window(125.0f, 150.0f), 160.0f};

/** @brief The inverter's tick in float, as the firmware deploys it. */
class GridInverter {
public:
    /** @brief The readings, sampled together at the start of a PWM period. */
    struct Readings {
        ColVec<3, float> v_grid{}; ///< [V] The grid's phases
        ColVec<3, float> i{};      ///< [A] Out of each leg
        float            v_dc{};   ///< [V] The whole bus
        float            v_mid{};  ///< [V] Its midpoint, from the negative rail
        float            t_case{}; ///< [°C] The module's case
    };

    /** @brief An inverter with @p legs: kLegs, as it is deployed, or with a part of them off, for the SIL's comparison. */
    constexpr explicit GridInverter(const power::ThreeLevelLegs<3>& legs = kLegs) : legs_(legs) {}

    /**
     * @brief Runs a PWM period's tick: the duties that bring the current @p asked into the grid, or as much of it as the junction's temperature allows
     * @param asked [A] In the grid's frame: d in phase with the voltage, and q a quarter-turn ahead of it
     * @param y     The readings
     * @return The duties of S1 and then of S2 of each leg, for the next period
     */
    constexpr power::ThreeLevelLegs<3>::Output step(const DirectQuadrature<float>& asked, const Readings& y) {
        const TurnPhase<float>        theta = pll_.step(y.v_grid);
        const TurnPhase<float>        acts_at = pll_.phase_after(static_cast<float>(1.5 * kTs)); // the middle of the period that the duties run in
        const DirectQuadrature<float> i = clarke_park_transform(y.i, theta);

        if (tick_ == 0) {
            const auto state = kDerating.evaluate(junction_.step(i.abs() * (numbers::sqrt2_v<float> / 2.0f), 0.5f * y.v_dc, y.t_case));
            limit_ = state.ok ? state.scale * static_cast<float>(kAmps) : 0.0f;
        }
        tick_ = (tick_ + 1) % kThermalTicks;
        const float                   size = asked.abs();
        const DirectQuadrature<float> i_ref = size > limit_ ? asked * (limit_ / size) : asked;

        // Ahead of the loops: the grid's voltage, and the inductors' coupling of the axes
        const float                   x = static_cast<float>(2.0 * numbers::pi_v<double> * kL) * pll_.frequency();
        const DirectQuadrature<float> ahead = clarke_park_transform(y.v_grid, theta) + DirectQuadrature<float>{.d = -x * i.q, .q = x * i.d};
        const AlphaBeta<float>        v = inverse_park_transform(ahead + DirectQuadrature<float>{.d = d_.step(i_ref.d, i.d), .q = q_.step(i_ref.q, i.q)}, acts_at);

        // To the legs, with the zero sequence that reaches V_dc/√3, and back from them the voltage that the duties do apply
        const float v0 = power::modulation_zero_sequence(inverse_clarke_transform(v), v, y.v_dc, power::PWMScheme::SVPWM);
        const auto  pwm = legs_.modulate(inverse_clarke_transform(v, v0), {.i = y.i, .v_dc = y.v_dc, .v_mid = y.v_mid});
        const auto  v_sat = park_transform(clarke_transform(pwm.v_sat), acts_at);
        d_.back_calculate(v_sat.d, ahead.d);
        q_.back_calculate(v_sat.q, ahead.q);
        return pwm;
    }

    /** @brief Returns the current's limit at the junction's temperature [A], 0 in a fault. */
    [[nodiscard]] constexpr float current_limit() const { return limit_; }

    /** @brief Returns the junction's temperature, as estimated [°C]. */
    [[nodiscard]] constexpr float junction_temperature() const { return junction_.junction_temperature(); }

private:
    power::ThreeLevelLegs<3>                                         legs_;
    Law<kPll, float>                                                 pll_{};
    Law<kCurrent, float>                                             d_{};
    Law<kCurrent, float>                                             q_{};
    thermal::JunctionEstimator<2, float, power::FETLossModel<float>> junction_{kLoss, kSampledNetwork->as<float>()};
    float                                                            limit_{};
    size_t                                                           tick_{};
};

} // namespace damp::examples_grid_inverter
