// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file cuk.hpp
 * @brief Ćuk converter in CCM: duty map (CukMap) and averaged model (CukModel)
 *
 * CukMap is layer 3, and is BuckBoostMap: the same averaged inductor voltage
 * @f$ v_L = d (V_{\mathrm{in}} + V_o) - V_o @f$, with @f$ V_o @f$ the output
 * magnitude, and the same CCM ratio @f$ M(D) = -D/(1-D) @f$ (inverting; coupling
 * capacitor at @f$ V_{\mathrm{in}} + |V_o| @f$). Pair with CurrentStage;
 * design::inductor_current_pi for gains.
 *
 * Fourth-order plant: both inductors see the same averaged voltage only while
 * the coupling capacitor sits at its DC value, so @c Feedback::i may be either
 * inductor current. The map leaves out the coupling-capacitor resonance, which the
 * averaged model has: the residual @f$ 1/(sL) @f$ the current PI is designed on is
 * accurate only well above it.
 *
 * CCM only: in DCM the off-interval is shorter than @f$ 1-d @f$ and the
 * inverse no longer holds.
 *
 * @see "Fundamentals of Power Electronics" (Erickson & Maksimović, 2020), §2.4
 * @see CurrentStage
 */

#include "damp/backend.hpp"
#include "damp/concepts.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/power/buck_boost.hpp"        // IWYU pragma: export
#include "damp/power/concepts.hpp"          // IWYU pragma: export
#include "damp/systems/operating_point.hpp" // IWYU pragma: export

namespace damp::power {

/** @brief Ćuk CCM plant map: voltage command → duty (layer 3), the inverting buck-boost's */
template<typename T = float>
using CukMap = BuckBoostMap<T>;

/**
 * @brief Models a Ćuk converter's averaged CCM dynamics, x = [i₁, i₂, v₁, vₒ] and u = [d]
 *
 * @f[ \begin{aligned}
 *   L_1\,\dot i_1 &= V_{\mathrm{in}} - (1-d)\,v_1 \\
 *   L_2\,\dot i_2 &= d\,v_1 - v_o \\
 *   C_1\,\dot v_1 &= (1-d)\,i_1 - d\,i_2 \\
 *   C_2\,\dot v_o &= i_2 - v_o/R
 * \end{aligned} @f]
 * The states are the input and the output inductors' currents, the coupling capacitor's voltage
 * and the output voltage, the magnitude of the inverted one, positive.
 *
 * It is a `damp::Dynamics`: design::linearize(model, output, model.rest_point(v_out)) gives
 * the plant a design takes, design::trim finds a point under other constraints, and the sim::
 * solvers run it. It averages the CCM intervals over a PWM period, without the switching ripple
 * and the losses.
 *
 * @see "Fundamentals of Power Electronics" (Erickson & Maksimović, 2020), Ch. 2 and §7.2
 */
template<typename T = double>
struct CukModel {
    T L1{};   ///< Input inductance [H]
    T L2{};   ///< Output inductance [H]
    T C1{};   ///< Coupling capacitance [F]
    T C2{};   ///< Output capacitance [F]
    T R{};    ///< Load resistance [Ω]
    T v_in{}; ///< Input voltage [V]

    /** @brief ẋ = f(x, u), averaged over a PWM period. */
    [[nodiscard]] constexpr ColVec<4, T> operator()(const ColVec<4, T>& x, const ColVec<1, T>& u) const {
        const T d = u[0];
        const T off = T{1} - d;
        return ColVec<4, T>{
            (v_in - (off * x[2])) / L1,
            ((d * x[2]) - x[3]) / L2,
            ((off * x[0]) - (d * x[1])) / C1,
            (x[1] - (x[3] / R)) / C2,
        };
    }

    /** @brief The rest point at the output voltage @p v_out > 0 [V]: d = v_out/(V_in + v_out), i₂ = v_out/R, i₁ = i₂·v_out/V_in, v₁ = V_in + v_out. */
    [[nodiscard]] constexpr design::OperatingPoint<4, 1, 0, T> rest_point(T v_out) const {
        const T io = v_out / R;
        return {.x = ColVec<4, T>{io * (v_out / v_in), io, v_in + v_out, v_out}, .u = ColVec<1, T>{v_out / (v_in + v_out)}, .y = {}};
    }

    /** @brief The same model in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr CukModel<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

static_assert(Dynamics<CukModel<double>, 4, 1, double>);

} // namespace damp::power
