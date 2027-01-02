// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file examples/power/fundamental.hpp
 * @brief Host-only: a current's fundamental over whole cycles of the line, and its distortion, for the SILs of the converters on one
 */

#include <cmath>
#include <cstddef>

#include "damp/backend.hpp"
#include "damp/math/math.hpp"

namespace damp::examples_power {

/** @brief What a signal has at the line's frequency, and how much else. */
struct Fundamental {
    double amplitude{};  ///< Its peak
    double lag{};        ///< [deg] Behind the line
    double distortion{}; ///< The rms of all that is not the fundamental, over the fundamental's
};

/**
 * @brief Measures @p y(k) over the samples from @p first up to @p last, whole cycles of the line, whose phase at a sample is @p angle(k) [rad]
 *
 * With the average of each PWM period as the samples, the switching ripple is not in the distortion: a filter takes that.
 */
template<typename Signal, typename Angle>
[[nodiscard]] Fundamental fundamental(std::size_t first, std::size_t last, const Signal& y, const Angle& angle) {
    const auto n = static_cast<double>(last - first);
    double     in_phase = 0.0;
    double     behind = 0.0;
    for (std::size_t k = first; k < last; ++k) {
        in_phase += y(k) * std::cos(angle(k)) * 2.0 / n;
        behind += y(k) * std::sin(angle(k)) * 2.0 / n;
    }
    double rest = 0.0; // of y less its fundamental, and not a difference of squares, which a part of a sample more than a cycle would swamp
    for (std::size_t k = first; k < last; ++k) {
        const double other = y(k) - (in_phase * std::cos(angle(k))) - (behind * std::sin(angle(k)));
        rest += other * other / n;
    }
    const double amplitude = std::hypot(in_phase, behind);
    return {.amplitude = amplitude, .lag = std::atan2(behind, in_phase) * 180.0 / numbers::pi_v<double>, .distortion = std::sqrt(2.0 * rest) / amplitude};
}

} // namespace damp::examples_power
