// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file buck_boost.hpp
 * @brief Inverting buck-boost converter in CCM: duty map (BuckBoostMap) and averaged model (BuckBoostModel)
 *
 * BuckBoostMap is layer 3: @c modulate maps the averaged inductor-voltage command @c v to
 * duty, @f$ d = (v + V_o)/(V_{\mathrm{in}} + V_o) @f$ (saturated), the inverse of
 * @f$ v_L = d (V_{\mathrm{in}} + V_o) - V_o @f$ with @f$ V_o @f$ the output
 * magnitude. CCM ratio @f$ M(D) = -D/(1-D) @f$: the output is inverted, so
 * @c Feedback::v_out may carry either sign (its magnitude is used); positive
 * @c Feedback::i charges the inductor during the on-time. Pair with CurrentStage;
 * design::inductor_current_pi for gains. CukMap is the same map.
 *
 * CCM only: in DCM the off-interval is shorter than @f$ 1-d @f$ and the
 * inverse no longer holds.
 *
 * @see "Fundamentals of Power Electronics" (Erickson & Maksimović, 2020), Ch. 2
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
 * @brief Inverting buck-boost CCM plant map: voltage command → duty (layer 3)
 *
 * @f$ d = \mathrm{sat}\bigl((v + |V_o|)/(V_{\mathrm{in}} + |V_o|)\bigr) @f$.
 */
template<typename T = float>
struct BuckBoostMap {
    using scalar = T;                       ///< Scalar type
    static constexpr size_t num_duties = 1; ///< Duty channels

    using Command = VoltageCommand<T>;          ///< Averaged inductor-voltage command for this PWM period [V]
    using Feedback = DcDcFeedback<T>;           ///< Period-average inductor current, the input voltage (> 0) and the output's (either sign: its magnitude is used)
    using Output = SwitchDuties<num_duties, T>; ///< Active switch duty

    Bounds<1, T> duty_limits{.lower = T{0}, .upper = static_cast<T>(0.98)}; ///< Duty limits, fraction of the period; give both ends

    /** @brief True if the duty limits are usable: finite, 0 ≤ lower < upper ≤ 1. */
    [[nodiscard]] constexpr bool valid() const { return detail::duty_limits_valid(duty_limits); }

    /** @brief CCM inverse d = (v + Vₒ)/(V_in + Vₒ), the conversion ratio at v = 0; 0 when V_in is not finite and positive. */
    [[nodiscard]] static constexpr T duty_ff(T v_in, T v_out, T v = T{0}) {
        const T vo = damp::abs(v_out);
        return damp::finite_positive(v_in) ? (v + vo) / (v_in + vo) : T{0};
    }

    /** @brief Averaged inductor voltage at duty @p d: v_L = d·(V_in + Vₒ) − Vₒ, Vₒ the magnitude. */
    [[nodiscard]] static constexpr T inductor_voltage(T v_in, T v_out, T d) {
        const T vo = damp::abs(v_out);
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
     * then on for the whole period and discharges a charged output through L: gate it off too
     * on the same readings.
     */
    [[nodiscard]] constexpr Output modulate(const Command& cmd, const Feedback& fb) const {
        const auto d = detail::limited_duty(duty_ff(fb.v_in, fb.v_out, cmd.v), duty_limits, damp::finite_positive(fb.v_in));
        return Output{
            .duties = ColVec<num_duties, T>{d.duty},
            .clipped = d.clipped,
            .v_sat = d.clipped ? detail::finite_or_zero(inductor_voltage(fb.v_in, fb.v_out, d.duty)) : T{0},
        };
    }

    /** @brief The same map in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr BuckBoostMap<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

static_assert(SingleCurrentConverter<BuckBoostMap<float>>);

/**
 * @brief Models an inverting buck-boost converter's averaged CCM dynamics, x = [i_L, vₒ] and u = [d]
 *
 * @f[
 *   L\,\dot i_L = d\,V_{\mathrm{in}} - (1-d)\,v_o, \qquad C\,\dot v_o = (1-d)\,i_L - v_o/R
 * @f]
 * The output voltage state is the magnitude of the inverted output, positive.
 *
 * It is a `damp::Dynamics`: design::linearize(model, output, model.rest_point(v_out)) gives
 * the plant a design takes, design::trim finds a point under other constraints, and the sim::
 * solvers run it. It averages the CCM intervals over a PWM period, without the switching ripple
 * and the losses.
 *
 * @code
 * constexpr BuckBoostModel model{.L = 100e-6, .C = 220e-6, .R = 10.0, .v_in = 24.0};
 * constexpr auto current = [](const ColVec<2>& x, const ColVec<1>&) { return ColVec{x(0)}; };
 * constexpr auto lin = design::linearize(model, current, model.rest_point(12.0));
 * constexpr auto res = design::state_feedback(lin, kTs, design::LQRCost{.Q = diag(1.0, 0.1), .R = 100.0});
 * @endcode
 *
 * @see "Fundamentals of Power Electronics" (Erickson & Maksimović, 2020), §7.2
 */
template<typename T = double>
struct BuckBoostModel {
    T L{};    ///< Inductance [H]
    T C{};    ///< Output capacitance [F]
    T R{};    ///< Load resistance [Ω]
    T v_in{}; ///< Input voltage [V]

    /** @brief ẋ = f(x, u), averaged over a PWM period. */
    [[nodiscard]] constexpr ColVec<2, T> operator()(const ColVec<2, T>& x, const ColVec<1, T>& u) const {
        const T d = u[0];
        const T off = T{1} - d;
        return ColVec<2, T>{((d * v_in) - (off * x[1])) / L, ((off * x[0]) - (x[1] / R)) / C}; // vₒ signed: the map takes its magnitude
    }

    /** @brief The rest point at the output voltage @p v_out ≥ 0 [V], the magnitude: d = v_out/(V_in + v_out), i_L = v_out·(V_in + v_out)/(R·V_in). */
    [[nodiscard]] constexpr design::OperatingPoint<2, 1, 0, T> rest_point(T v_out) const {
        return {.x = ColVec<2, T>{(v_out / R) * ((v_in + v_out) / v_in), v_out}, .u = ColVec<1, T>{BuckBoostMap<T>::duty_ff(v_in, v_out)}, .y = {}};
    }

    /** @brief The same model in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr BuckBoostModel<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

static_assert(Dynamics<BuckBoostModel<double>, 2, 1, double>);

} // namespace damp::power
