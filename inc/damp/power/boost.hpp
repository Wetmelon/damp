// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file boost.hpp
 * @brief Steps a voltage up with a boost converter: `BoostModel` is the plant a controller is designed on, and `BoostMap` turns an inductor voltage into the duty.
 *
 * L runs from V_in to the switching node, the switch from it to ground for d of the period, and the
 * rectifier from it to the output for the rest. So the inductor sees V_in, then V_in − vₒ: on average
 * V_in − (1 − d)·vₒ, and at rest vₒ = V_in/(1 − d). The output gets the inductor's current for 1 − d alone.
 *
 * Both hold in continuous conduction, where the inductor current never rests at 0 inside a period. With a
 * synchronous rectifier that is always so, for a current of either sign. With a diode, a light load ends it:
 * the output then rises above V_in/(1 − d).
 *
 * @see "Fundamentals of Power Electronics" (Erickson & Maksimović, 2020), Ch. 2 and §7.2, §8.2 for the
 *      right-half-plane zero, and Ch. 5 for discontinuous conduction
 * @see "Duty-Ratio Feedforward for Digitally Controlled Boost PFC Converters" (Van de Sype et al., 2005),
 *      IEEE Trans. Ind. Electron. 52(1)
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
 * @brief Turns the average voltage across a boost converter's inductor into the duty that applies it.
 *
 * A current loop behind it is the same at every input and output voltage: its plant is L alone, di/dt = v/L.
 * The output's right-half-plane zero is not in that loop, but it is in the voltage loop around it.
 *
 * In a power-factor corrector behind a diode bridge, `v_in` is the rectified line voltage. Interleaved
 * phases with equal duties share one map: write its duty to each phase's timer.
 *
 * `BuckMap` shows a loop around a map of this kind.
 */
template<typename T = float>
struct BoostMap {
    using scalar = T;                       ///< Scalar type
    static constexpr size_t num_duties = 1; ///< Duty channels

    using Command = VoltageCommand<T>;          ///< Average voltage across the inductor, from the input to the switching node
    using Feedback = DCDCFeedback<T>;           ///< Inductor current, input voltage (≥ 0), and output voltage (> 0)
    using Output = SwitchDuties<num_duties, T>; ///< The active switch's duty

    Bounds<1, T> duty_limits{.lower = T{0}, .upper = static_cast<T>(0.98)}; ///< Limits of the duty, in [0, 1]: give both ends

    /** @brief Returns whether the duty limits can be run: finite, and 0 ≤ lower < upper ≤ 1. */
    [[nodiscard]] constexpr bool valid() const { return detail::duty_limits_valid(duty_limits); }

    /** @brief Returns the duty 1 − (v_in − v)/v_out, which applies @p v: the duty at rest for 0, and 0 where @p v_out is not finite and positive. */
    [[nodiscard]] static constexpr T duty_ff(T v_in, T v_out, T v = T{0}) {
        return damp::finite_positive(v_out) ? T{1} - ((v_in - v) / v_out) : T{0};
    }

    /** @brief Returns the average voltage across the inductor at the duty @p d, v_in − (1 − d)·v_out [V]. */
    [[nodiscard]] static constexpr T inductor_voltage(T v_in, T v_out, T d) { return v_in - ((T{1} - d) * v_out); }

    /**
     * @brief Returns the duty that applies the command, inside the limits, and the voltage it applies.
     *
     * An output voltage that is not positive, limits that are not `valid()`, and a reading or a command that
     * is not finite give duty 0 and `clipped`. An output still at 0 V is charged through the rectifier, which
     * no duty controls: limit that inrush another way.
     *
     * Duty 0 turns off the active switch only. A synchronous rectifier driven as its complement is then on
     * for the whole period and ties the output to the input through L: turn it off too on the same readings.
     */
    [[nodiscard]] constexpr Output modulate(const Command& cmd, const Feedback& fb) const {
        const auto d = detail::limited_duty(duty_ff(fb.v_in, fb.v_out, cmd.v), duty_limits, damp::finite_positive(fb.v_out));
        return detail::switch_duties(ColVec<num_duties, T>{d.duty}, d.clipped, cmd.v, inductor_voltage(fb.v_in, fb.v_out, d.duty));
    }

    /** @brief The same map in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr BoostMap<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

static_assert(HardSwitchingConverter<BoostMap<float>>);

/**
 * @brief Models a boost converter with a resistive load, averaged over a PWM period: x = [i_L, vₒ] and u = [d].
 *
 * @f[
 *   L\,\dot i_L = V_{\mathrm{in}} - (1-d)\,v_o, \qquad C\,\dot v_o = (1-d)\,i_L - v_o/R
 * @f]
 * It is the nonlinear model that `design::linearize` takes, with the point that `rest_point(v_out)` gives.
 * Every design takes the result as its plant. `BuckModel` shows the calls.
 *
 * A longer duty first takes current away from the output, and then gives it more. From the duty to the
 * output voltage the linearized model has a right-half-plane zero for it, at
 * @f[
 *   s = (1-d)^2 R / L ,
 * @f]
 * and a loop that regulates the voltage with the duty alone must cross over well below it. State feedback
 * also reads the inductor current, whose response to the duty has no such zero.
 *
 * It leaves out the switching ripple and the losses. It follows the period's average while the currents and
 * the voltages change little inside a period, so up to a small part of the switching frequency.
 */
template<typename T = double>
struct BoostModel {
    T L{};    ///< Inductance [H]
    T C{};    ///< Output capacitance [F]
    T R{};    ///< Load resistance [Ω]
    T v_in{}; ///< Input voltage [V]

    /** @brief Returns ẋ = f(x, u), averaged over a PWM period. */
    constexpr ColVec<2, T> operator()(const ColVec<2, T>& x, const ColVec<1, T>& u) const {
        const T off = T{1} - u[0];
        return ColVec<2, T>{(v_in - (off * x[1])) / L, ((off * x[0]) - (x[1] / R)) / C};
    }

    /** @brief Returns the point where the model rests at the output voltage @p v_out [V], v_out ≥ V_in: d = 1 − V_in/v_out and i_L = v_out²/(R·V_in). */
    [[nodiscard]] constexpr design::OperatingPoint<2, 1, 0, T> rest_point(T v_out) const {
        return {.x = ColVec<2, T>{(v_out / R) * (v_out / v_in), v_out}, .u = ColVec<1, T>{BoostMap<T>::duty_ff(v_in, v_out)}, .y = {}};
    }

    /** @brief The same model in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr BoostModel<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

static_assert(Dynamics<BoostModel<double>, 2, 1, double>);

} // namespace damp::power
