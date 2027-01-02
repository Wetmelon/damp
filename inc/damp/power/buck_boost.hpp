// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file buck_boost.hpp
 * @brief Steps a voltage up or down with an inverting buck-boost converter: `BuckBoostModel` is the plant a controller is designed on, and `BuckBoostMap` turns an inductor voltage into the duty.
 *
 * The switch runs from V_in to the switching node for d of the period, L from it to ground, and the
 * rectifier from the output to it for the rest. So the inductor sees V_in, then −vₒ: on average
 * d·V_in − (1 − d)·vₒ, and at rest vₒ = V_in·d/(1 − d). The output is below ground, and vₒ is how far.
 *
 * Both hold in continuous conduction, where the inductor current never rests at 0 inside a period. With a
 * synchronous rectifier that is always so, for a current of either sign. With a diode, a light load ends it:
 * the output's magnitude then rises above V_in·d/(1 − d).
 *
 * @see "Fundamentals of Power Electronics" (Erickson & Maksimović, 2020), Ch. 2 and §7.2, §8.2 for the
 *      right-half-plane zero, and Ch. 5 for discontinuous conduction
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
 * @brief Turns the average voltage across an inductor into the duty that applies it, on an inverting
 *        buck-boost, a Ćuk, a SEPIC, or a Zeta converter.
 *
 * The four share one map: their inductors see V_in with the switch closed and −vₒ with it open. A current
 * loop behind it is the same at every input and output voltage: its plant is L alone, di/dt = v/L.
 *
 * A Ćuk, a SEPIC, and a Zeta have two inductors, and both see this voltage while the coupling capacitor is
 * at its voltage at rest. What the map leaves out is the resonance of that capacitor with the inductors,
 * which the loop has to damp. Close it on the current of L₁, with a crossover above twice √(d/(L₂·C₁)): at
 * most values that damps it. A loop on the current of L₂ usually drives it up until the converter runs away.
 * `design::close_loop`, on the converter's model with this map in front, refuses a loop that does not hold.
 *
 * `BuckMap` shows a loop around a map of this kind.
 */
template<typename T = float>
struct BuckBoostMap {
    using scalar = T;                       ///< Scalar type
    static constexpr size_t num_duties = 1; ///< Duty channels

    using Command = VoltageCommand<T>;          ///< Average voltage across the inductor, positive where it raises the current
    using Feedback = DCDCFeedback<T>;           ///< Inductor current, input voltage (> 0), and output voltage, whose magnitude counts: the reading of an inverted output may have either sign
    using Output = SwitchDuties<num_duties, T>; ///< The active switch's duty

    Bounds<1, T> duty_limits{.lower = T{0}, .upper = static_cast<T>(0.98)}; ///< Limits of the duty, in [0, 1]: give both ends

    /** @brief Returns whether the duty limits can be run: finite, and 0 ≤ lower < upper ≤ 1. */
    [[nodiscard]] constexpr bool valid() const { return detail::duty_limits_valid(duty_limits); }

    /** @brief Returns the duty (v + |v_out|)/(v_in + |v_out|), which applies @p v: the duty at rest for 0, and 0 where @p v_in is not finite and positive. */
    [[nodiscard]] static constexpr T duty_ff(T v_in, T v_out, T v = T{0}) {
        const T vo = damp::abs(v_out);
        return damp::finite_positive(v_in) ? (v + vo) / (v_in + vo) : T{0};
    }

    /** @brief Returns the average voltage across the inductor at the duty @p d, d·v_in − (1 − d)·|v_out| [V]. */
    [[nodiscard]] static constexpr T inductor_voltage(T v_in, T v_out, T d) { return (d * v_in) - ((T{1} - d) * damp::abs(v_out)); }

    /**
     * @brief Returns the duty that applies the command, inside the limits, and the voltage it applies.
     *
     * An input voltage that is not positive, limits that are not `valid()`, and a reading or a command that
     * is not finite give duty 0 and `clipped`.
     *
     * Duty 0 turns off the active switch only. A synchronous rectifier driven as its complement is then on
     * for the whole period and discharges the output through an inductor: turn it off too on the same readings.
     */
    [[nodiscard]] constexpr Output modulate(const Command& cmd, const Feedback& fb) const {
        const auto d = detail::limited_duty(duty_ff(fb.v_in, fb.v_out, cmd.v), duty_limits, damp::finite_positive(fb.v_in));
        return detail::switch_duties(ColVec<num_duties, T>{d.duty}, d.clipped, cmd.v, inductor_voltage(fb.v_in, fb.v_out, d.duty));
    }

    /** @brief The same map in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr BuckBoostMap<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

static_assert(HardSwitchingConverter<BuckBoostMap<float>>);

/**
 * @brief Models an inverting buck-boost converter with a resistive load, averaged over a PWM period: x = [i_L, vₒ] and u = [d].
 *
 * @f[
 *   L\,\dot i_L = d\,V_{\mathrm{in}} - (1-d)\,v_o, \qquad C\,\dot v_o = (1-d)\,i_L - v_o/R
 * @f]
 * The output is below ground, and the state vₒ is its magnitude, positive: change the sign of a reading
 * taken from ground.
 *
 * It is the nonlinear model that `design::linearize` takes, with the point that `rest_point(v_out)` gives.
 * Every design takes the result as its plant. `BuckModel` shows the calls.
 *
 * As on a boost, a longer duty first takes current away from the output. From the duty to the output voltage
 * the linearized model has a right-half-plane zero for it, at
 * @f[
 *   s = \frac{(1-d)^2 R}{d L} ,
 * @f]
 * and a loop that regulates the voltage with the duty alone must cross over well below it.
 *
 * It leaves out the switching ripple and the losses. It follows the period's average while the currents and
 * the voltages change little inside a period, so up to a small part of the switching frequency.
 */
template<typename T = double>
struct BuckBoostModel {
    T L{};    ///< Inductance [H]
    T C{};    ///< Output capacitance [F]
    T R{};    ///< Load resistance [Ω]
    T v_in{}; ///< Input voltage [V]

    /** @brief Returns ẋ = f(x, u), averaged over a PWM period. */
    constexpr ColVec<2, T> operator()(const ColVec<2, T>& x, const ColVec<1, T>& u) const {
        const T off = T{1} - u[0];
        return ColVec<2, T>{((u[0] * v_in) - (off * x[1])) / L, ((off * x[0]) - (x[1] / R)) / C};
    }

    /** @brief Returns the point where the model rests at the output voltage's magnitude @p v_out ≥ 0 [V]: d = v_out/(V_in + v_out) and i_L = v_out·(V_in + v_out)/(R·V_in). */
    [[nodiscard]] constexpr design::OperatingPoint<2, 1, 0, T> rest_point(T v_out) const {
        return {.x = ColVec<2, T>{(v_out / R) * ((v_in + v_out) / v_in), v_out}, .u = ColVec<1, T>{v_out / (v_in + v_out)}, .y = {}};
    }

    /** @brief The same model in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr BuckBoostModel<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

static_assert(Dynamics<BuckBoostModel<double>, 2, 1, double>);

} // namespace damp::power
