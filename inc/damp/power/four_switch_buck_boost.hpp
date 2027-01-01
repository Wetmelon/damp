// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file four_switch_buck_boost.hpp
 * @brief Steps a voltage up or down without inverting it, with two legs around one inductor: `FourSwitchBuckBoostModel` is the plant a controller is designed on, and `FourSwitchBuckBoostMap` turns an inductor voltage into the two duties.
 *
 * The buck leg ties one end of L to V_in by Q1 or to ground by Q2, and the boost leg ties the other end to
 * the output by Q3 or to ground by Q4. With the high sides' duties d₁ and d₃ the inductor sees
 * d₁·V_in − d₃·vₒ on average, and the output gets d₃ of its current. At rest vₒ = V_in·d₁/d₃: a buck with
 * Q3 held on, and a boost with Q1 held on.
 *
 * All four switches are driven, so both hold for a current of either sign.
 *
 * @see "Fundamentals of Power Electronics" (Erickson & Maksimović, 2020), §6.1 (a buck cascaded with a
 *      boost) and §7.2
 * @see "Four Switch Buck-Boost Converter for Telecom DC-DC Power Supply Applications" (Ren et al., 2008),
 *      IEEE APEC, for both legs switching where the input is near the output
 */

#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/power/concepts.hpp" // IWYU pragma: export
#include "damp/systems/model_concepts.hpp"
#include "damp/systems/operating_point.hpp" // IWYU pragma: export
#include "damp/toolbox/bounds.hpp"

namespace damp::power {

/**
 * @brief Turns the average voltage across a four-switch buck-boost's inductor into the duties of its two
 *        legs, with no jump where the input passes the output.
 *
 * Far from that point one leg rests with its high side on and the other switches: the buck leg where the
 * output is below the input, and the boost leg where it is above. Neither reaches an output equal to the
 * input with a duty below 1, so a hard change from one to the other hunts there. This map blends them over
 * a band of the ratio vₒ/V_in, inside which both legs switch. It reads the ratio each tick and holds no
 * state, so there is no mode to latch.
 *
 * A current loop behind it is the same at every input and output voltage: its plant is L alone, di/dt = v/L.
 * `BuckMap` shows a loop around a map of this kind.
 *
 * @par Algorithm
 * The blend has a boost weight w, from 0 (buck) to 1 (boost), and one variable u, the part of the period
 * for which the switching leg drives the current up:
 * @f[
 *   d_1 = w + (1 - w)\,u, \qquad d_3 = 1 - w\,u,
 *   \qquad v_L = u\,\bigl((1-w)V_{\mathrm{in}} + w v_o\bigr) + w V_{\mathrm{in}} - v_o .
 * @f]
 * The map solves the last one for u. The weight is a smoothstep, 3x² − 2x³, of the ratio over the band, so
 * the duties are continuous in the voltages and the command. Where the output equals the input, both duties
 * are ¾. Near the ends of the band the leg that is about to rest makes short pulses. A timer that drops
 * pulses below its shortest leaves a small error there, which the current loop takes up.
 */
template<typename T = float>
struct FourSwitchBuckBoostMap {
    using scalar = T;                       ///< Scalar type
    static constexpr size_t num_duties = 2; ///< Duty channels

    using Command = VoltageCommand<T>;          ///< Average voltage across the inductor, from the buck leg to the boost leg
    using Feedback = DCDCFeedback<T>;           ///< Inductor current, input voltage (> 0), and output voltage (≥ 0; a negative reading counts as 0)
    using Output = SwitchDuties<num_duties, T>; ///< The duties of the high sides, [Q1, Q3]: Q2 and Q4 are their complements

    Bounds<1, T> duty_limits{.lower = T{0}, .upper = static_cast<T>(0.98)}; ///< Limits of the switching leg's high-side duty, in [0, 1]: give both ends
    T            transition_band{static_cast<T>(0.1)};                      ///< b, in (0, 1): both legs switch for vₒ/V_in in [1 − b, 1 + b]

    /**
     * @brief Returns whether the settings can be run: duty limits in [0, 1], a band b in (0, 1), and an upper
     *        limit of at least (1 + b)/(1 + 2b).
     *
     * With that upper limit the legs hold any output through the band: 0.917 for a band of 0.1. Below it, the
     * limit would cut the duty that a leg needs just inside an end of the band, where the other hardly switches.
     */
    [[nodiscard]] constexpr bool valid() const {
        return detail::duty_limits_valid(duty_limits) && damp::finite_positive(transition_band) && (transition_band < T{1})
            && (duty_limits.upper[0] * (T{1} + (T{2} * transition_band)) >= T{1} + transition_band);
    }

    /** @brief Returns how far the map is from buck to boost at these voltages: 0 where only the buck leg switches, 1 where only the boost leg does, and between them where both do. */
    [[nodiscard]] constexpr T boost_weight(T v_in, T v_out) const {
        const T span = T{2} * transition_band * v_in;
        if (!damp::finite_positive(span)) {
            return T{0};
        }
        const T x = damp::clamp((v_out - ((T{1} - transition_band) * v_in)) / span, T{0}, T{1});
        return x * x * (T{3} - (T{2} * x));
    }

    /** @brief Returns the average voltage across the inductor at the high sides' duties, d₁·v_in − d₃·v_out [V]. */
    [[nodiscard]] static constexpr T inductor_voltage(T v_in, T v_out, T d1, T d3) { return (d1 * v_in) - (d3 * v_out); }

    /**
     * @brief Returns the duties that apply the command, inside the limits, and the voltage they apply.
     *
     * An input voltage that is not positive, settings that are not `valid()`, and a reading or a command that
     * is not finite give both duties 0 and `clipped`. Q2 and Q4 then ground both ends of the inductor, and the
     * output is isolated from it.
     */
    [[nodiscard]] constexpr Output modulate(const Command& cmd, const Feedback& fb) const {
        const T v_in = fb.v_in;
        const T v_out = damp::max(fb.v_out, T{0});
        const T w = boost_weight(v_in, v_out);
        // v_out as it was read: its floor at 0 can hide a NaN
        const bool usable = valid() && damp::finite_positive(v_in) && damp::isfinite(fb.v_out);
        const T    u = usable ? (cmd.v + v_out - (w * v_in)) / (((T{1} - w) * v_in) + (w * v_out)) : T{0};
        if (!usable || !damp::isfinite(u)) {
            return detail::switch_duties(ColVec<num_duties, T>{}, true, cmd.v, T{0});
        }
        // The limits on u are the buck leg's own at w = 0, and at w = 1 the complement of the boost leg's
        const T d_lo = duty_limits.lower[0];
        const T d_hi = duty_limits.upper[0];
        const T shift = w * (T{1} - d_hi - d_lo);
        const T u_run = damp::clamp(u, d_lo + shift, d_hi + shift);
        const T d1 = w + ((T{1} - w) * u_run);
        const T d3 = T{1} - (w * u_run);
        return detail::switch_duties(ColVec<num_duties, T>{d1, d3}, detail::clamp_cut(u_run, u), cmd.v, inductor_voltage(v_in, v_out, d1, d3));
    }

    /** @brief The same map in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr FourSwitchBuckBoostMap<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

static_assert(SingleCurrentConverter<FourSwitchBuckBoostMap<float>>);

/**
 * @brief Models a four-switch buck-boost converter with a resistive load, averaged over a PWM period: x = [i_L, vₒ] and u = [d₁, d₃].
 *
 * @f[
 *   L\,\dot i_L = d_1 V_{\mathrm{in}} - d_3 v_o, \qquad C\,\dot v_o = d_3\,i_L - v_o/R
 * @f]
 * The inputs are the duties of the high sides, Q1 in the buck leg and Q3 in the boost leg.
 *
 * It is the nonlinear model that `design::linearize` takes, with the point that `rest_point(v_out)` gives.
 * Every design for several inputs takes the result as its plant, and `BuckModel` shows the calls. In buck or
 * in boost operation one duty rests at 1, the end of its range: give the design `ActuatorLimits` of 0 and 1.
 *
 * It leaves out the switching ripple and the losses. It follows the period's average while the currents and
 * the voltages change little inside a period, so up to a small part of the switching frequency.
 */
template<typename T = double>
struct FourSwitchBuckBoostModel {
    T L{};    ///< Inductance [H]
    T C{};    ///< Output capacitance [F]
    T R{};    ///< Load resistance [Ω]
    T v_in{}; ///< Input voltage [V]

    /** @brief Returns ẋ = f(x, u), averaged over a PWM period. */
    constexpr ColVec<2, T> operator()(const ColVec<2, T>& x, const ColVec<2, T>& u) const {
        return ColVec<2, T>{((u[0] * v_in) - (u[1] * x[1])) / L, ((u[1] * x[0]) - (x[1] / R)) / C};
    }

    /**
     * @brief Returns the point where the model rests at the output voltage @p v_out ≥ 0 [V], with the duties that @p map gives there: i_L = v_out/(R·d₃).
     *
     * Where the limits of @p map do not reach @p v_out, the point is not at rest, and a design on it is refused.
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
