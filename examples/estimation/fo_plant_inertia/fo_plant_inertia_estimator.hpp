// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file fo_plant_inertia_estimator.hpp
 * @brief Online J and b — the nameplate, the estimator and the excitation the firmware deploys (single source of truth)
 *
 * A mechanical axis J ω̇ + b ω = τ is a first-order plant with gain K = 1/b and time constant
 * τ_m = J/b. The grey-box estimator identifies K and τ_m from the torque it commands and the
 * speed it reads; the firmware maps them to b = 1/K and J = τ_m/K.
 *
 * Folder layout (Arduino-style example):
 *
 *   fo_plant_inertia_estimator.hpp  — this file (nameplate, the estimator and PRBS designs, the J and b map)
 *   fo_plant_inertia_sketch.cpp     — the firmware loop: a PRBS torque out, the speed in, J and b at the end (float deploy)
 *   fo_plant_inertia_sil.cpp        — host SIL: the axis under the sketch's identification, checked
 *   fo_plant_inertia_derivation.md  — the plant, the regression and the map
 *
 * Copy this header + sketch onto target; replace the speed read and the torque write.
 */

#pragma once

#include <cstddef>

#include "damp/control.hpp"

namespace damp::examples_fo_plant_inertia {

// Nameplate
inline constexpr double      kTs = 0.01;      // 100 Hz identification loop [s]
inline constexpr double      kTorque = 0.5;   // the excitation's level [N·m]
inline constexpr double      kChipTime = 0.1; // how long the excitation holds a level [s], on the order of the axis's τ_m
inline constexpr std::size_t kPrbsOrder = 7;  // 2⁷ − 1 = 127 levels, 12.7 s

/**
 * @brief The grey-box estimator: an RLS on y_k = a·y_{k−1} + b·u_{k−1} that remembers about 10 s
 *        (λ = e^(−Ts/τ) ≈ 0.999 a sample) from a weak prior, read back as K and τ_m
 */
inline constexpr auto kEst = design::first_order_plant_estimator({.memory = 10.0, .p0 = 1e4}, kTs);

/** @brief The excitation: a maximal-length PRBS of ±kTorque, one level every kChipTime, one period */
inline constexpr auto kPrbs = design::prbs({.amplitude = kTorque, .lfsr_order = kPrbsOrder, .clock_period_s = kChipTime}, kTs);

/** @brief The axis's inertia and viscous friction, and whether the estimate gives them */
struct MechanicalParams {
    float J{};          ///< [kg·m²]
    float b{};          ///< [N·m·s/rad]
    bool  valid{false}; ///< The estimator runs and its gain is positive
};

/** @brief J and b from the identified first-order plant: b = 1/K, J = τ_m/K, for a K that is finite and positive */
[[nodiscard]] inline MechanicalParams map_mechanical(const FirstOrderPlantEstimator<float>& est) {
    if (!est.valid() || !damp::finite_positive(est.steady_state_gain())) {
        return {};
    }
    return {.J = est.time_constant() / est.steady_state_gain(), .b = 1.0f / est.steady_state_gain(), .valid = true};
}

} // namespace damp::examples_fo_plant_inertia
