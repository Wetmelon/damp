// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file buck.hpp
 * @brief Steps a voltage down with a buck converter: `BuckModel` is the plant a controller is designed on, and `BuckMap` turns an inductor voltage into the duty.
 *
 * The switch runs from V_in to the switching node for d of the period, the rectifier from ground to it for
 * the rest, and L from it to the output. So the inductor sees V_in − vₒ, then −vₒ: on average
 * d·V_in − vₒ, and at rest vₒ = d·V_in.
 *
 * Both hold in continuous conduction, where the inductor current never rests at 0 inside a period. With a
 * synchronous rectifier that is always so, for a current of either sign. With a diode, a light load ends it:
 * the output then rises above d·V_in.
 *
 * @see "Fundamentals of Power Electronics" (Erickson & Maksimović, 2020), Ch. 2 and §7.2, and Ch. 5 for
 *      discontinuous conduction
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
 * @brief Turns the average voltage across a buck converter's inductor into the duty that applies it.
 *
 * A current loop behind it is the same at every input and output voltage: its plant is L alone, di/dt = v/L.
 *
 * @code
 * constexpr float kTs = 10e-6f;
 * constexpr auto kPi = design::pid(TransferFunction{.num = {1.0f}, .den = {100e-6f, 0.0f}}, kTs,
 *                                  design::LoopShape{.crossover = 4e4f, .phase_margin = 50.0f, .mode = PIDMode::PI},
 *                                  design::InputDelay{kTs}); // the timer loads the duty a period after the sample
 * static constinit Law<kPi, float> current;
 * constexpr power::BuckMap<float> kBuck{.duty_limits = {.lower = 0.0f, .upper = 0.95f}};
 *
 * float tick(float i_ref, const power::DCDCFeedback<float>& y) {
 *     const auto pwm = kBuck.modulate({.v = current.step(i_ref, y.i)}, y);
 *     current.back_calculate(pwm.v_sat); // what the duty applies, so that the integral does not wind up on a limit
 *     return pwm.duties[0];
 * }
 * @endcode
 */
template<typename T = float>
struct BuckMap {
    using scalar = T;                       ///< Scalar type
    static constexpr size_t num_duties = 1; ///< Duty channels

    using Command = VoltageCommand<T>;          ///< Average voltage across the inductor, from the switching node to the output
    using Feedback = DCDCFeedback<T>;           ///< Inductor current, input voltage (> 0), and output voltage (≥ 0)
    using Output = SwitchDuties<num_duties, T>; ///< The active switch's duty

    Bounds<1, T> duty_limits{.lower = T{0}, .upper = static_cast<T>(0.98)}; ///< Limits of the duty, in [0, 1]: give both ends

    /** @brief Returns whether the duty limits can be run: finite, and 0 ≤ lower < upper ≤ 1. */
    [[nodiscard]] constexpr bool valid() const { return detail::duty_limits_valid(duty_limits); }

    /** @brief Returns the duty (v_out + v)/v_in, which applies @p v: the duty at rest for 0, and 0 where @p v_in is not finite and positive. */
    [[nodiscard]] static constexpr T duty_ff(T v_in, T v_out, T v = T{0}) {
        return damp::finite_positive(v_in) ? (v_out + v) / v_in : T{0};
    }

    /** @brief Returns the average voltage across the inductor at the duty @p d, d·v_in − v_out [V]. */
    [[nodiscard]] static constexpr T inductor_voltage(T v_in, T v_out, T d) { return (d * v_in) - v_out; }

    /**
     * @brief Returns the duty that applies the command, inside the limits, and the voltage it applies.
     *
     * An input voltage that is not positive, limits that are not `valid()`, and a reading or a command that
     * is not finite give duty 0 and `clipped`.
     *
     * Duty 0 turns off the active switch only. A synchronous rectifier driven as its complement is then on
     * for the whole period and discharges the output through L: turn it off too on the same readings.
     */
    [[nodiscard]] constexpr Output modulate(const Command& cmd, const Feedback& fb) const {
        const auto d = detail::limited_duty(duty_ff(fb.v_in, fb.v_out, cmd.v), duty_limits, damp::finite_positive(fb.v_in));
        return detail::switch_duties(ColVec<num_duties, T>{d.duty}, d.clipped, cmd.v, inductor_voltage(fb.v_in, fb.v_out, d.duty));
    }

    /** @brief The same map in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr BuckMap<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

static_assert(HardSwitchingConverter<BuckMap<float>>);

/**
 * @brief Models a buck converter with a resistive load, averaged over a PWM period: x = [i_L, vₒ] and u = [d].
 *
 * @f[
 *   L\,\dot i_L = d\,V_{\mathrm{in}} - v_o, \qquad C\,\dot v_o = i_L - v_o/R
 * @f]
 * It is the nonlinear model that `design::linearize` takes, with the point that `rest_point(v_out)` gives.
 * Every design takes the result as its plant, and its law then reads and commands absolute values:
 *
 * @code
 * constexpr double kTs = 10e-6;
 * constexpr power::BuckModel kBuck{.L = 100e-6, .C = 220e-6, .R = 10.0, .v_in = 24.0};
 * constexpr auto kPlant = design::linearize(kBuck, kBuck.rest_point(12.0));
 * constexpr auto kLqr = design::state_feedback(kPlant, kTs, design::BrysonWeights{.x_max = {1.0, 0.1}, .u_max = {0.1}},
 *                                              design::ActuatorLimits{.lower = 0.0, .upper = 0.95});
 * @endcode
 *
 * `design::trim` finds a point under other constraints, and the `sim::` solvers run the model. It leaves out
 * the switching ripple and the losses. It follows the period's average while the currents and the voltages
 * change little inside a period, so up to a small part of the switching frequency.
 */
template<typename T = double>
struct BuckModel {
    T L{};    ///< Inductance [H]
    T C{};    ///< Output capacitance [F]
    T R{};    ///< Load resistance [Ω]
    T v_in{}; ///< Input voltage [V]

    /** @brief Returns ẋ = f(x, u), averaged over a PWM period. */
    constexpr ColVec<2, T> operator()(const ColVec<2, T>& x, const ColVec<1, T>& u) const {
        return ColVec<2, T>{((u[0] * v_in) - x[1]) / L, (x[0] - (x[1] / R)) / C};
    }

    /** @brief Returns the point where the model rests at the output voltage @p v_out [V], 0 ≤ v_out ≤ V_in: d = v_out/V_in and i_L = v_out/R. */
    [[nodiscard]] constexpr design::OperatingPoint<2, 1, 0, T> rest_point(T v_out) const {
        return {.x = ColVec<2, T>{v_out / R, v_out}, .u = ColVec<1, T>{v_out / v_in}, .y = {}};
    }

    /** @brief The same model in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr BuckModel<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

static_assert(Dynamics<BuckModel<double>, 2, 1, double>);

} // namespace damp::power
