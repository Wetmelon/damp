// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file zeta.hpp
 * @brief Steps a voltage up or down without inverting it, with a Zeta converter, whose output current is smooth: `ZetaModel` is the plant a controller is designed on.
 *
 * The switch runs from V_in to node a for d of the period, L₁ from a to ground, C₁ from a to node b, the
 * rectifier from ground to b for the rest, and L₂ from b to the output. C₁ sits at vₒ, and stands on top of
 * V_in while the switch is closed. At rest vₒ = V_in·d/(1 − d). Its duty map is `BuckBoostMap`. It is also
 * called an inverse SEPIC.
 *
 * @see "Fundamentals of Power Electronics" (Erickson & Maksimović, 2020), Ch. 6 and §7.2
 */

#include "damp/backend.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/power/buck_boost.hpp" // IWYU pragma: export
#include "damp/systems/model_concepts.hpp"
#include "damp/systems/operating_point.hpp" // IWYU pragma: export

namespace damp::power {

/**
 * @brief Models a Zeta converter with a resistive load, averaged over a PWM period: x = [i₁, i₂, v₁, vₒ] and u = [d].
 *
 * @f[ \begin{aligned}
 *   L_1\,\dot i_1 &= d\,V_{\mathrm{in}} - (1-d)\,v_1 \\
 *   L_2\,\dot i_2 &= d\,(V_{\mathrm{in}} + v_1) - v_o \\
 *   C_1\,\dot v_1 &= (1-d)\,i_1 - d\,i_2 \\
 *   C_2\,\dot v_o &= i_2 - v_o/R
 * \end{aligned} @f]
 * The states are the currents of L₁, from node a to ground, and of the output inductor, the voltage across
 * the coupling capacitor, and the output voltage.
 *
 * It is the nonlinear model that `design::linearize` takes, with the point that `rest_point(v_out)` gives.
 * Every design takes the result as its plant. `BuckModel` shows the calls.
 *
 * From the duty to the output voltage the linearized model has two zeros, always in the right half-plane, the
 * roots of
 * @f[
 *   L_1 C_1\,s^2 - \frac{d^2 L_1}{(1-d) R}\,s + (1-d) = 0 ,
 * @f]
 * so a loop that regulates the voltage with the duty alone must cross over well below the slower one. C₁ also
 * resonates with the inductors, and only the load damps it. Feed back every state, or estimate them, to damp
 * it with the duty.
 *
 * It leaves out the switching ripple and the losses, and holds in continuous conduction, as the buck's
 * (@ref BuckModel).
 */
template<typename T = double>
struct ZetaModel {
    T L1{};   ///< Inductance from the switch to ground [H]
    T L2{};   ///< Output inductance [H]
    T C1{};   ///< Coupling capacitance [F]
    T C2{};   ///< Output capacitance [F]
    T R{};    ///< Load resistance [Ω]
    T v_in{}; ///< Input voltage [V]

    /** @brief Returns ẋ = f(x, u), averaged over a PWM period. */
    constexpr ColVec<4, T> operator()(const ColVec<4, T>& x, const ColVec<1, T>& u) const {
        const T d = u[0];
        const T off = T{1} - d;
        return ColVec<4, T>{
            ((d * v_in) - (off * x[2])) / L1,
            ((d * (v_in + x[2])) - x[3]) / L2,
            ((off * x[0]) - (d * x[1])) / C1,
            (x[1] - (x[3] / R)) / C2,
        };
    }

    /** @brief Returns the point where the model rests at the output voltage @p v_out ≥ 0 [V]: d = v_out/(V_in + v_out), i₂ = v_out/R, i₁ = i₂·v_out/V_in, and v₁ = v_out. */
    [[nodiscard]] constexpr design::OperatingPoint<4, 1, 0, T> rest_point(T v_out) const {
        const T io = v_out / R;
        return {.x = ColVec<4, T>{io * (v_out / v_in), io, v_out, v_out}, .u = ColVec<1, T>{v_out / (v_in + v_out)}, .y = {}};
    }

    /** @brief The same model in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr ZetaModel<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

static_assert(Dynamics<ZetaModel<double>, 4, 1, double>);

} // namespace damp::power
