// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file sepic.hpp
 * @brief SEPIC converter in CCM: duty map (SepicMap) and averaged model (SepicModel)
 *
 * SepicMap is layer 3: @c modulate maps the averaged inductor-voltage command @c v to
 * duty, @f$ d = (v + V_o)/(V_{\mathrm{in}} + V_o) @f$ (saturated), the inverse of
 * @f$ v_L = d (V_{\mathrm{in}} + V_o) - V_o @f$. CCM ratio @f$ M(D) = D/(1-D) @f$
 * (non-inverting; coupling capacitor at @f$ V_{\mathrm{in}} @f$). Pair with
 * CurrentStage; design::inductor_current_pi for gains. ZetaMap is the same map.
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
 * @see "Fundamentals of Power Electronics" (Erickson & Maksimović, 2020), Ch. 2 and Ch. 6
 * @see CurrentStage
 */

#include "damp/backend.hpp"
#include "damp/concepts.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/power/concepts.hpp"          // IWYU pragma: export
#include "damp/systems/operating_point.hpp" // IWYU pragma: export
#include "damp/toolbox/bounds.hpp"

namespace damp::power {

/**
 * @brief SEPIC CCM plant map: voltage command → duty (layer 3)
 *
 * @f$ d = \mathrm{sat}\bigl((v + V_o)/(V_{\mathrm{in}} + V_o)\bigr) @f$.
 */
template<typename T = float>
struct SepicMap {
    using scalar = T;                       ///< Scalar type
    static constexpr size_t num_duties = 1; ///< Duty channels

    using Command = VoltageCommand<T>;          ///< Averaged inductor-voltage command for this PWM period [V]
    using Feedback = DcDcFeedback<T>;           ///< Period-average current of either inductor, the input (> 0) and the output (≥ 0; a negative reading counts as 0) voltage
    using Output = SwitchDuties<num_duties, T>; ///< Active switch duty

    Bounds<1, T> duty_limits{.lower = T{0}, .upper = static_cast<T>(0.98)}; ///< Duty limits, fraction of the period; give both ends

    /** @brief True if the duty limits are usable: finite, 0 ≤ lower < upper ≤ 1. */
    [[nodiscard]] constexpr bool valid() const { return detail::duty_limits_valid(duty_limits); }

    /** @brief CCM inverse d = (v + Vₒ)/(V_in + Vₒ), the conversion ratio at v = 0; 0 when V_in is not finite and positive. */
    [[nodiscard]] static constexpr T duty_ff(T v_in, T v_out, T v = T{0}) {
        const T vo = damp::max(v_out, T{0});
        return damp::finite_positive(v_in) ? (v + vo) / (v_in + vo) : T{0};
    }

    /** @brief Averaged inductor voltage at duty @p d: v_L = d·(V_in + Vₒ) − Vₒ, Vₒ floored at 0. */
    [[nodiscard]] static constexpr T inductor_voltage(T v_in, T v_out, T d) {
        const T vo = damp::max(v_out, T{0});
        return (d * (v_in + vo)) - vo;
    }

    /**
     * @brief Voltage command → duty; when clipped, v_sat is the realized inductor voltage
     *
     * With V_in not finite and positive (the duty has no authority), duty limits that are
     * not usable (@c valid), or a reading or a command that is not finite, the switch is held off
     * (duty 0) and the output is clipped. @c v_sat is always finite.
     *
     * Duty 0 turns off the active switch only. A synchronous rectifier driven as its complement is
     * then on for the whole period and discharges a charged output through L₂: gate it off too
     * on the same readings.
     */
    [[nodiscard]] constexpr Output modulate(const Command& cmd, const Feedback& fb) const {
        const bool usable = damp::finite_positive(fb.v_in) && damp::isfinite(fb.v_out); // Vₒ itself: its floor at 0 can hide a NaN
        const auto d = detail::limited_duty(duty_ff(fb.v_in, fb.v_out, cmd.v), duty_limits, usable);
        return Output{
            .duties = ColVec<num_duties, T>{d.duty},
            .clipped = d.clipped,
            .v_sat = d.clipped ? detail::finite_or_zero(inductor_voltage(fb.v_in, fb.v_out, d.duty)) : T{0},
        };
    }

    /** @brief The same map in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr SepicMap<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

static_assert(SingleCurrentConverter<SepicMap<float>>);

/**
 * @brief Models a SEPIC converter's averaged CCM dynamics, x = [i₁, i₂, v₁, vₒ] and u = [d]
 *
 * @f[ \begin{aligned}
 *   L_1\,\dot i_1 &= V_{\mathrm{in}} - (1-d)\,(v_1 + v_o) \\
 *   L_2\,\dot i_2 &= d\,v_1 - (1-d)\,v_o \\
 *   C_1\,\dot v_1 &= (1-d)\,i_1 - d\,i_2 \\
 *   C_2\,\dot v_o &= (1-d)\,(i_1 + i_2) - v_o/R
 * \end{aligned} @f]
 * The states are the input and the output inductors' currents, the coupling capacitor's voltage
 * and the output voltage.
 *
 * It is a `damp::Dynamics`: design::linearize(model, output, model.rest_point(v_out)) gives
 * the plant a design takes, design::trim finds a point under other constraints, and the sim::
 * solvers run it. It averages the CCM intervals over a PWM period, without the switching ripple
 * and the losses.
 *
 * @see "Fundamentals of Power Electronics" (Erickson & Maksimović, 2020), Ch. 2 and §7.2
 */
template<typename T = double>
struct SepicModel {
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
            (v_in - (off * (x[2] + x[3]))) / L1,
            ((d * x[2]) - (off * x[3])) / L2,
            ((off * x[0]) - (d * x[1])) / C1,
            ((off * (x[0] + x[1])) - (x[3] / R)) / C2,
        };
    }

    /** @brief The rest point at the output voltage @p v_out > 0 [V]: d = v_out/(V_in + v_out), i₂ = v_out/R, i₁ = i₂·v_out/V_in, v₁ = V_in. */
    [[nodiscard]] constexpr design::OperatingPoint<4, 1, 0, T> rest_point(T v_out) const {
        const T io = v_out / R;
        return {.x = ColVec<4, T>{io * (v_out / v_in), io, v_in, v_out}, .u = ColVec<1, T>{v_out / (v_in + v_out)}, .y = {}};
    }

    /** @brief The same model in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr SepicModel<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

static_assert(Dynamics<SepicModel<double>, 4, 1, double>);

} // namespace damp::power
