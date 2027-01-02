// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file boost_controller.hpp
 * @brief Boost converter, 9 to 16 V in and 24 V out at 5 A: a voltage loop over a current loop, designed on the averaged converter
 *
 *   boost_controller.hpp — this file (the converter, the designs, and the tick)
 *   boost_sketch.cpp     — the PWM interrupt: three readings in, the timer's compare level out (float deploy)
 *   boost_sil.cpp        — host SIL: the switched circuit under the sketch's tick
 *   boost_derivation.md  — the plant of each loop, the right-half-plane zero, and the limits
 *
 * Copy this header + sketch onto target, and replace the ADC reads and the timer write. The designs run at
 * compile time, and the firmware calls boost_tick once a PWM period.
 */

#pragma once

#include "damp/control.hpp"
#include "damp/power/boost.hpp"

namespace damp::examples_boost {

// The converter, with a synchronous rectifier
inline constexpr double            kVout = 24.0;                                                // [V]
inline constexpr double            kVinLeast = 9.0;                                             // [V] the battery, 12 V nominal
inline constexpr double            kVinMost = 16.0;                                             // [V]
inline constexpr double            kAmps = 18.0;                                                // [A] the most average current in the inductor
inline constexpr double            kTs = 5e-6;                                                  // [s] 200 kHz, sampled and updated once a period
inline constexpr power::BoostModel kConverter{.L = 10e-6, .C = 470e-6, .R = 4.8, .v_in = 12.0}; // at full load, 5 A

// The duty from the voltage across the inductor. 24 V from the least input takes 0.63
inline constexpr power::BoostMap<> kMap{.duty_limits = {.lower = 0.0f, .upper = 0.85f}};

// The timer loads a duty at the start of the period after the sample
inline constexpr design::InputDelay kLoad{kTs};

// The current loop. Behind the duty map its plant is the inductor alone, di/dt = v/L, at every input, output, and load
inline constexpr auto kCurrent = design::pid(
    TransferFunction{.num = {1.0}, .den = {kConverter.L, 0.0}}, kTs,
    design::LoopShape{.crossover = 8e4, .phase_margin = 50.0, .mode = PIDMode::PI}, kLoad,
    design::Require{.phase_margin = 45.0, .gain_margin_db = 6.0}
);

/**
 * @brief The plant of the voltage loop at an input voltage and a load: @p converter at 24 V with the duty map in front of it and
 *        the current loop around it, from the current's reference to the output voltage
 */
[[nodiscard]] constexpr auto current_controlled(const power::BoostModel<double>& converter) {
    const auto behind_map = [&](const ColVec<2>& x, const ColVec<1>& v) {
        return converter(x, kMap.as<double>().modulate({.v = v[0]}, {.i = x[0], .v_in = converter.v_in, .v_out = x[1]}).duties);
    };
    const auto at_rest = design::OperatingPoint{.x = converter.rest_point(kVout).x, .u = ColVec{0.0}};
    return design::close_loop(design::linearize(behind_map, at_rest), kCurrent, design::InnerOutputs{0}, design::OuterOutputs{1}, kLoad);
}

// The voltage loop, designed where its right-half-plane zero is lowest: at full load from the least input. Its command is the
// current, so its limits are the current's. Below 0 the output charges the battery, which takes it down after a load is gone.
// The SIL checks its margins at every input and load. A `Require` here would check them at this one, and would take more
// steps than clang allows a constant by default
inline constexpr auto kCurrentControlled = current_controlled({.L = kConverter.L, .C = kConverter.C, .R = kConverter.R, .v_in = kVinLeast});
inline constexpr auto kVoltage = design::pid(
    kCurrentControlled, design::LoopShape{.crossover = 8e3, .phase_margin = 60.0, .mode = PIDMode::PI},
    design::ActuatorLimits{.lower = -5.0, .upper = kAmps}
);

// The two as one law
inline constexpr auto kLoops = design::cascade(kVoltage, kCurrentControlled);

/**
 * @brief The tick of each PWM period: the loops give the voltage across the inductor, and the map the duty for it
 *
 * The map's `.v_sat` is the voltage that the duty does apply. With it neither integral winds up while the duty is at a limit.
 */
constexpr power::BoostMap<>::Output boost_tick(Law<kLoops, float>& loops, float v_ref, const power::DCDCFeedback<float>& y) {
    const auto pwm = kMap.modulate({.v = loops.step(v_ref, y.v_out, y.i)}, y);
    loops.back_calculate(pwm.v_sat);
    return pwm;
}

} // namespace damp::examples_boost
