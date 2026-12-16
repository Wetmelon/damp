// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file derating.hpp
 * @brief Temperature → derating factor: a curve and a hard fault threshold
 *
 * @code
 * constexpr thermal::ThermalLimits<2, float> limits{thermal::derate_window(100.0f, 120.0f), 125.0f};
 * const auto state = limits.evaluate(t_junction); // a reading, or thermal::JunctionEstimator's estimate
 * i_max = state.ok ? state.scale * kIMax : 0.0f;
 * @endcode
 */

#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/toolbox/lookup.hpp" // IWYU pragma: export

namespace damp::thermal {

/**
 * @brief Two-breakpoint derating curve: 1 below @p derate_start, 0 at @p cutoff
 * @param derate_start Temperature where derating begins [°C]
 * @param cutoff       Temperature where scale reaches 0 [°C]
 * @return 2-point Lut1D mapping temperature → scale ∈ [0, 1]
 */
template<typename T = double>
[[nodiscard]] constexpr Lut1D<2, T> derate_window(T derate_start, T cutoff) {
    return Lut1D<2, T>{.xs = {derate_start, cutoff}, .ys = {T{1}, T{0}}};
}

/**
 * @brief Result of a @ref ThermalLimits evaluation
 */
template<typename T = double>
struct ThermalState {
    T    scale{T{1}}; ///< Current/power derating factor in [0, 1]
    bool ok{true};    ///< False when the temperature is past fault_temp, or is none (not finite, or an invalid estimator's)
};

/**
 * @brief Derating curve plus a hard fault threshold
 */
template<size_t N = 2, typename T = double>
struct ThermalLimits {
    Lut1D<N, T> derate{};                                   ///< Temperature → scale ∈ [0, 1] lookup curve
    T           fault_temp{damp::numeric_limits<T>::max()}; ///< Hard fault threshold [°C]

    constexpr ThermalLimits() {
        for (size_t i = 0; i < N; ++i) {
            derate.xs[i] = static_cast<T>(i);
            derate.ys[i] = T{1};
        }
    }
    constexpr ThermalLimits(const Lut1D<N, T>& curve, T fault) : derate(curve), fault_temp(fault) {}

    /**
     * @brief Map temperature → current scale in [0,1] with a hard fault threshold
     *
     * A @p temp that is no temperature derates fully and is a fault (scale 0, ok false) whatever
     * the curve and the threshold: one that is not finite, or numeric_limits<T>::max(), which an
     * estimator that is not valid() reads (JunctionEstimator). So does a @c fault_temp that is not
     * finite.
     *
     * @param temp Measured or estimated temperature [°C]
     * @return ThermalState with derating scale and fault status
     */
    [[nodiscard]] constexpr ThermalState<T> evaluate(T temp) const {
        if (!damp::isfinite(temp) || !(temp < damp::numeric_limits<T>::max()) || !damp::isfinite(fault_temp)) {
            return ThermalState<T>{.scale = T{0}, .ok = false};
        }
        return ThermalState<T>{
            .scale = derate(temp),
            .ok = temp <= fault_temp,
        };
    }
};

} // namespace damp::thermal
