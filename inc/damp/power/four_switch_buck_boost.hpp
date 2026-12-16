// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file four_switch_buck_boost.hpp
 * @brief Four-switch buck-boost converter: duty map with a blended buck / boost transition
 *        (FourSwitchBuckBoostMap) and averaged model (FourSwitchBuckBoostModel)
 *
 * The map is layer 3: it inverts the CCM inductor-voltage map of the two legs. Duties are
 * the high-side duties of the two legs, [Q1 (buck leg), Q3 (boost leg)]; the
 * low-side switches take the complement. Pair with CurrentStage;
 * design::inductor_current_pi for gains.
 *
 * Averaged inductor voltage with high-side duties @f$ d_1, d_3 @f$:
 * @f$ v_L = d_1 V_{\mathrm{in}} - d_3 V_o @f$. Buck operation holds
 * @f$ d_3 = 1 @f$, boost operation holds @f$ d_1 = 1 @f$.
 *
 * ## Transition (v_in ≈ v_out)
 *
 * Neither pure mode reaches @f$ V_o = V_{\mathrm{in}} @f$ with a duty below 1,
 * so a hard buck/boost switch limit-cycles there. The map instead blends the two
 * with a boost weight @f$ w \in [0, 1] @f$ and one switching variable @f$ u @f$
 * (the ON fraction: Q1 in buck, Q4 in boost):
 * @f[
 *   d_1 = w + (1 - w)\,u, \qquad d_3 = 1 - w\,u,
 *   \qquad v_L = u\,\bigl((1-w)V_{\mathrm{in}} + w V_o\bigr) + w V_{\mathrm{in}} - V_o .
 * @f]
 * @f$ w = 0 @f$ is the buck map, @f$ w = 1 @f$ the boost map; in between both legs
 * switch (at @f$ V_o = V_{\mathrm{in}} @f$, @f$ w = ½ @f$ and
 * @f$ d_1 = d_3 = ¾ @f$). @f$ w @f$ is a smoothstep of the measured conversion
 * ratio over @f$ V_o/V_{\mathrm{in}} \in [1 - b, 1 + b] @f$ (@c transition_band
 * @f$ = b @f$), so the duties are continuous in the input, output and command:
 * sweeping @f$ V_{\mathrm{in}} @f$ through @f$ V_o @f$ has no mode jump. Near the
 * band edges the blending leg makes narrow pulses (duty just below 1); a timer
 * that drops pulses below its minimum width leaves a small volt-second error that
 * the current loop absorbs.
 *
 * @see "Fundamentals of Power Electronics" (Erickson & Maksimović, 2020), §2.2 and Ch. 6
 * @see "Four Switch Buck-Boost Converter for Telecom DC-DC Power Supply Applications"
 *      (Ren, Ruan et al., 2008) — buck-boost mode with both legs switching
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
 * @brief Four-switch buck-boost map: voltage → Q1/Q3 duties (layer 3)
 *
 * Stateless: the buck / transition / boost weight follows the measured
 * @f$ V_o/V_{\mathrm{in}} @f$, so there is no region latch and no hysteresis.
 *
 * Duty limits: @c duty_limits bounds the high-side duty of the
 * regulating leg in pure buck (Q1) and pure boost (Q3); across the transition
 * the bounds on @f$ u @f$ are interpolated with @f$ w @f$. The band must let each
 * pure mode reach it: @f$ d_{\max}(1 + b) > 1 @f$ (see @ref valid). An input that is not
 * positive, invalid settings, or a non-finite duty, hold Q1 and Q3 off (Q2 and Q4 on: both inductor ends
 * grounded, @f$ v_L = 0 @f$, the output isolated: no transfer) and report clipped.
 */
template<typename T = float>
struct FourSwitchBuckBoostMap {
    using scalar = T;                       ///< Scalar type
    static constexpr size_t num_duties = 2; ///< Duty channels

    using Command = VoltageCommand<T>; ///< Average inductor-voltage command for this PWM period [V]
    using Feedback = DcDcFeedback<T>;  ///< Period-average inductor current, the input (> 0) and the output (≥ 0) voltage

    /** @brief SwitchDuties and the mode the legs are in. */
    struct Output {
        ColVec<num_duties, T> duties{};       ///< High-side duties [Q1, Q3] in [0, 1]
        bool                  clipped{false}; ///< True if the command was not realized (u at a limit, or no transfer)
        T                     v_sat{};        ///< Inductor voltage applied when clipped, for anti-windup [V]; 0 otherwise
        T                     boost_weight{}; ///< w: 0 = buck (Q3 = 1), 1 = boost (Q1 = 1), between = both legs switch
    };

    Bounds<1, T> duty_limits{.lower = T{0}, .upper = static_cast<T>(0.98)}; ///< High-side duty's limits on the regulating leg; give both ends
    T            transition_band{static_cast<T>(0.1)};                      ///< b: blend over Vₒ/V_in ∈ [1 − b, 1 + b]

    /** @brief True if usable: duty limits valid, b ∈ (0, 1) and d_max·(1 + b) > 1 (each pure mode reaches the band) */
    [[nodiscard]] constexpr bool valid() const {
        return detail::duty_limits_valid(duty_limits) && damp::isfinite(transition_band)
            && (transition_band > T{0}) && (transition_band < T{1}) && (duty_limits.upper[0] * (T{1} + transition_band) > T{1});
    }

    /**
     * @brief Boost weight w ∈ [0, 1] from the measured conversion ratio
     *
     * Smoothstep @f$ 3x^2 - 2x^3 @f$ of @f$ x = (V_o - (1-b)V_{\mathrm{in}})/(2bV_{\mathrm{in}}) @f$;
     * 0 when @f$ V_{\mathrm{in}} \le 0 @f$ or @f$ b \le 0 @f$.
     */
    [[nodiscard]] static constexpr T boost_weight(T v_in, T v_out, T band) {
        const T span = T{2} * band * v_in;
        if (!damp::finite_positive(v_in) || !damp::finite_positive(span)) {
            return T{0};
        }
        const T x = damp::clamp((v_out - ((T{1} - band) * v_in)) / span, T{0}, T{1});
        return x * x * (T{3} - (T{2} * x));
    }

    /** @brief Leg duties for weight @p w and ON fraction @p u: {w + (1 − w)u, 1 − wu} */
    [[nodiscard]] static constexpr ColVec<num_duties, T> leg_duties(T w, T u) {
        return ColVec<num_duties, T>{w + ((T{1} - w) * u), T{1} - (w * u)};
    }

    /**
     * @brief CCM inverse: ON fraction u for inductor voltage @p v at weight @p w
     *
     * @f$ u = (v + V_o - wV_{\mathrm{in}})/((1-w)V_{\mathrm{in}} + wV_o) @f$: the buck
     * duty @f$ (v + V_o)/V_{\mathrm{in}} @f$ at w = 0, the boost Q4 duty
     * @f$ 1 - (V_{\mathrm{in}} - v)/V_o @f$ at w = 1. Returns 0 when the divisor is
     * not positive (no authority).
     */
    [[nodiscard]] static constexpr T on_fraction(T v_in, T v_out, T v, T w) {
        const T den = ((T{1} - w) * v_in) + (w * v_out);
        if (!damp::finite_positive(den)) {
            return T{0};
        }
        return (v + v_out - (w * v_in)) / den;
    }

    /** @brief Averaged inductor voltage v_L = d₁·V_in − d₃·Vₒ */
    [[nodiscard]] static constexpr T inductor_voltage(T v_in, T v_out, T d1, T d3) { return (d1 * v_in) - (d3 * v_out); }

    /** @brief Voltage command → duties; when clipped, v_sat is the realized inductor voltage */
    [[nodiscard]] constexpr Output modulate(const Command& cmd, const Feedback& fb) const {
        const T v_in = fb.v_in;
        // No transfer: Q1 and Q3 off (Q2, Q4 on) ground both inductor ends, v_L = 0.
        const Output no_transfer{.duties = ColVec<num_duties, T>{T{0}, T{0}}, .clipped = true, .v_sat = T{0}, .boost_weight = T{0}};
        // Without an input too: the buck map's Q3 on, with Q2 on, would put a charged output across L.
        if (!valid() || !damp::finite_positive(v_in) || !damp::isfinite(fb.v_out) || !damp::isfinite(cmd.v)) {
            return no_transfer;
        }
        const T v_out = damp::max(fb.v_out, T{0});
        const T w = boost_weight(v_in, v_out, transition_band);
        const T u = on_fraction(v_in, v_out, cmd.v, w);
        if (!damp::isfinite(u)) {
            return no_transfer; // an overflow of finite readings
        }
        const T    d_lo = duty_limits.lower[0];
        const T    d_hi = duty_limits.upper[0];
        const T    off = w * (T{1} - d_hi - d_lo);
        const T    u_lo = d_lo + off;
        const T    u_hi = d_hi + off;
        const T    u_act = damp::clamp(u, u_lo, u_hi);
        const bool clipped = detail::clamp_cut(u_act, u);
        const auto d = leg_duties(w, u_act);
        return Output{
            .duties = d,
            .clipped = clipped,
            .v_sat = clipped ? inductor_voltage(v_in, v_out, d[0], d[1]) : T{0},
            .boost_weight = w,
        };
    }

    /** @brief The same map in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr FourSwitchBuckBoostMap<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

static_assert(SingleCurrentConverter<FourSwitchBuckBoostMap<float>>);
static_assert(FourSwitchBuckBoostMap<float>{}.valid());

/**
 * @brief Models a four-switch buck-boost converter's averaged CCM dynamics, x = [i_L, vₒ] and u = [d₁, d₃]
 *
 * @f[
 *   L\,\dot i_L = d_1 V_{\mathrm{in}} - d_3 v_o, \qquad C\,\dot v_o = d_3\,i_L - v_o/R
 * @f]
 * with the high-side duties of the buck leg (Q1) and the boost leg (Q3) as inputs.
 *
 * It is a `damp::Dynamics`: design::linearize(model, output, model.rest_point(v_out)) gives
 * the plant a design takes, design::trim finds a point under other constraints, and the sim::
 * solvers run it. It averages the CCM intervals over a PWM period, without the switching ripple
 * and the losses.
 *
 * @see "Fundamentals of Power Electronics" (Erickson & Maksimović, 2020), §7.2
 */
template<typename T = double>
struct FourSwitchBuckBoostModel {
    T L{};    ///< Inductance [H]
    T C{};    ///< Output capacitance [F]
    T R{};    ///< Load resistance [Ω]
    T v_in{}; ///< Input voltage [V]

    /** @brief ẋ = f(x, u), averaged over a PWM period. */
    [[nodiscard]] constexpr ColVec<2, T> operator()(const ColVec<2, T>& x, const ColVec<2, T>& u) const {
        return ColVec<2, T>{FourSwitchBuckBoostMap<T>::inductor_voltage(v_in, x[1], u[0], u[1]) / L, ((u[1] * x[0]) - (x[1] / R)) / C};
    }

    /**
     * @brief The rest point at the output voltage @p v_out > 0 [V], with the duties @p map gives there: i_L = v_out/(R·d₃)
     *
     * The duty limits of @p map must reach @p v_out: where they clip, the point is not at rest.
     */
    [[nodiscard]] constexpr design::OperatingPoint<2, 2, 0, T> rest_point(T v_out, const FourSwitchBuckBoostMap<T>& map = {}) const {
        const ColVec<2, T> d = map.modulate({.v = T{0}}, {.i = T{0}, .v_in = v_in, .v_out = v_out}).duties;
        return {.x = ColVec<2, T>{(v_out / R) / d[1], v_out}, .u = d, .y = {}};
    }

    /** @brief The same model in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr FourSwitchBuckBoostModel<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

static_assert(Dynamics<FourSwitchBuckBoostModel<double>, 2, 2, double>);

} // namespace damp::power
