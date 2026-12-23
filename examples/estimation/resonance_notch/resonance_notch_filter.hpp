// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file resonance_notch_filter.hpp
 * @brief A notch from a measured resonance — the nameplate, the stepped sine and its estimator, and the notch (single source of truth)
 *
 * An axis has a structural resonance near 120 Hz that a speed loop must not excite. The firmware
 * measures the frequency response from its torque to its speed with a stepped sine and the
 * estimator designed from the same table, finds the resonance in the table, and designs a notch on
 * it at run time, which then filters every torque command.
 *
 * Folder layout (Arduino-style example):
 *
 *   resonance_notch_filter.hpp     — this file (nameplate, the stepped sine and the estimator, the notch from the table)
 *   resonance_notch_sketch.cpp     — the firmware loop: the sweep, then the commands through the notch (float deploy)
 *   resonance_notch_sil.cpp        — host SIL: the axis under the sketch's sweep, then the sweep again through its notch, checked
 *   resonance_notch_derivation.md  — the axis, the measurement, and the notch
 *
 * Copy this header + sketch onto target; replace the speed read, the torque write, and the command.
 */

#pragma once

#include <cstddef>

#include "damp/control.hpp"

namespace damp::examples_resonance_notch {

// Nameplate
inline constexpr double      kTs = 1.0 / 4000.0; // 4 kHz loop [s]
inline constexpr double      kTorque = 0.1;      // the sweep's amplitude [N·m]
inline constexpr double      kFirstHz = 90.0;    // the band searched for the resonance [Hz]
inline constexpr double      kStepHz = 1.0;      // its spacing, finer than the resonance's width [Hz]
inline constexpr std::size_t kPoints = 61;       // 90 to 150 Hz

/**
 * @brief The sweep: kPoints frequencies a kStepHz apart, 30 periods each for the resonance's
 *        transient to die out, then 20 measured in 2 blocks, which give the coherence
 */
inline constexpr design::SteppedSineSpec<kPoints, double> kTable = [] {
    design::SteppedSineSpec<kPoints, double> spec{.amplitude = kTorque, .cycles_per_freq = 20, .settle_cycles = 30, .blocks = 2};
    for (std::size_t i = 0; i < kPoints; ++i) {
        spec.frequencies[i] = kFirstHz + (static_cast<double>(i) * kStepHz);
    }
    return spec;
}();

/** @brief The generator of the sweep */
inline constexpr auto kSweep = design::stepped_sine(kTable, kTs);

/** @brief The estimator of the same table, which moves through it in step with the generator */
inline constexpr auto kResponse = design::frequency_response_estimator(kTable, kTs);

/**
 * @brief The notch on the strongest resonance of a measured table: at its frequency, four times as
 *        wide as the resonance's half-power band, 2ζf, so that it takes the shoulders too
 *        (Q = 1/(8ζ)); a failed design when the table shows none
 */
[[nodiscard]] inline design::BiquadResult<float> notch_for(const damp::array<FrfPoint<float>, kPoints>& table) {
    const auto modes = design::extract_modes<1>(table, {.min_coherence = 0.9f});
    if (!modes.success) {
        return {};
    }
    const ResonantMode<float>& mode = modes.modes[0];
    return design::notch(design::ResonanceSpec<float>{.center = mode.frequency, .Q = 1.0f / (8.0f * mode.damping_ratio)}, static_cast<float>(kTs));
}

} // namespace damp::examples_resonance_notch
