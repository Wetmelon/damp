// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file fet_loss.hpp
 * @brief Computes the watts an inverter's FETs dissipate from the current, the bus voltage, and the junction temperature.
 *
 * It is a thermal::ThermalLossModel, the heat source of a thermal::JunctionEstimator.
 */

#include "damp/backend.hpp"
#include "damp/detail/convert.hpp"

namespace damp::power {

/**
 * @brief Computes the conduction and switching losses of an inverter's FETs, summed over its legs.
 *
 * Per half-bridge leg of synchronous FETs, one device carries the phase current
 * at any instant, so the leg dissipates
 * @f[
 *   P_{\mathrm{leg}} = I_{\mathrm{rms}}^2\,R_{ds}(T_j)
 *     + f_{sw}\,E_{sw}\,\frac{V_{dc}}{V_{\mathrm{ref}}}\,\frac{I_{\mathrm{rms}}}{I_{\mathrm{ref}}},
 *   \qquad R_{ds}(T_j) = R_{ds,on}\,(1 + \alpha\,(T_j - T_{\mathrm{ref}}))
 * @f]
 * and the model returns @f$ n_{\mathrm{leg}}\,P_{\mathrm{leg}} @f$. @f$ E_{sw} @f$
 * is the turn-on + turn-off energy of one switching cycle at
 * (@f$ V_{\mathrm{ref}}, I_{\mathrm{ref}} @f$), scaled linearly. Using
 * @f$ I_{\mathrm{rms}} @f$ for the switching current is conservative for AC
 * (mean |i| of a sinusoid is @f$ 2\sqrt2/\pi \approx 0.90 @f$ of RMS) and exact
 * for DC.
 *
 * The total feeds @ref damp::thermal::JunctionEstimator, so its thermal network must describe
 * the path from that total loss to the junction of interest. For a lumped loss resistance from a
 * thin datasheet, give `.rds_on` and `.leg_count = 1` alone, or write a model of your own.
 */
template<typename T = double>
struct FETLossModel {
    T rds_on{T{0}};           ///< [Ω] on-resistance of one device at t_ref
    T rds_on_tempco{T{0}};    ///< [1/°C] linear R_ds,on tempco α
    T t_ref{T{25}};           ///< [°C] reference temperature for rds_on
    T switching_energy{T{0}}; ///< [J] E_on + E_off per switching cycle at (v_ref, i_ref)
    T v_ref{T{1}};            ///< [V] datasheet test voltage for switching_energy
    T i_ref{T{1}};            ///< [A] datasheet test current for switching_energy
    T pwm_frequency{T{0}};    ///< [Hz] PWM frequency
    T leg_count{T{3}};        ///< [-] half-bridge legs summed (3 for a three-phase inverter)

    /**
     * @brief Returns the total loss of all legs [W].
     * @param i_rms Phase (leg) RMS current [A]
     * @param v_dc  DC bus [V]
     * @param tj    Junction temperature for R_ds,on [°C]
     * @return Total dissipated power [W]
     */
    [[nodiscard]] constexpr T loss(T i_rms, T v_dc, T tj) const {
        const T rds = rds_on * (T{1} + (rds_on_tempco * (tj - t_ref)));
        const T conduction = i_rms * i_rms * rds;
        const T switching = pwm_frequency * switching_energy * (v_dc / v_ref) * (i_rms / i_ref);
        return leg_count * (conduction + switching);
    }

    /** @brief Returns the same model in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr FETLossModel<U> as() const {
        return ::damp::detail::convert<T, U>(*this);
    }
};

} // namespace damp::power
