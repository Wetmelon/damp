// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file dc_motor.hpp
 * @brief Models the DC motors, with permanent magnets and with a field winding of their own, and finds the field current that weakens the second at speed.
 *
 * Both have a commutator, so there is no angle and no transform: the armature's current makes the torque directly.
 * Power flows into the motor, a positive current makes a positive torque, and that speeds the shaft up in its positive direction.
 *
 * @see "Analysis of Electric Machinery and Drive Systems" (Krause, Wasynczuk, Sudhoff & Pekarek, 2013), Ch. 3
 */

#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/motor/current_limits.hpp" // IWYU pragma: export
#include "damp/motor/detail/weakening.hpp"
#include "damp/systems/model_concepts.hpp"
#include "damp/systems/operating_point.hpp" // IWYU pragma: export

namespace damp::motor {

/**
 * @brief Models a brushed motor with permanent magnets, and the inertia on its shaft: x = [i, speed] and u = [v], with the speed in turns/s.
 *
 * @f[
 *   L\,\dot i = v - R\,i - K_t\cdot 2\pi n, \qquad 2\pi J\,\dot n = K_t\, i - T_L - B\cdot 2\pi n
 * @f]
 * `design::linearize` takes it, with the point that `rest_point(speed)` gives, and every design takes the result as its plant.
 * The model is linear, so one point serves every speed: the law's reference moves it.
 *
 * @code
 * constexpr motor::DCMotorModel kMotor{.R = 1.0, .L = 0.5e-3, .Kt = 0.05, .J = 2e-5, .B = 1e-5};
 * constexpr auto kPlant = design::linearize(kMotor, kMotor.rest_point(0.0)); // y = [i, speed]
 * @endcode
 *
 * The back-EMF constant is K_t itself, in V per rad/s: the power that leaves the winding is the power at the
 * shaft. Where a datasheet gives two numbers that differ in SI, a friction or a brush loss is usually in one of them.
 *
 * It leaves out the brushes' voltage drop, 1 to 2 V with carbon ones, and the shaft's dry friction.
 */
template<typename T = double>
struct DCMotorModel {
    T R{};  ///< Resistance of the armature, its brushes included [Ω]
    T L{};  ///< Inductance of the armature [H]
    T Kt{}; ///< Torque constant [N·m/A], the same number as the back-EMF constant in V per rad/s; 60/(2π·Kv) for a Kv in RPM/V

    T J{};           ///< Inertia of the shaft and what it turns [kg·m²]
    T B{};           ///< Viscous friction [N·m per rad/s, as datasheets give it]
    T load_torque{}; ///< Torque that the load takes from the shaft [N·m], > 0 against a positive speed

    /** @brief Returns ẋ = f(x, u). */
    constexpr ColVec<2, T> operator()(const ColVec<2, T>& x, const ColVec<1, T>& u) const {
        const T omega = detail::two_pi<T> * x[1];
        return ColVec<2, T>{(u[0] - (R * x[0]) - (Kt * omega)) / L, ((Kt * x[0]) - load_torque - (B * omega)) / (detail::two_pi<T> * J)};
    }

    /** @brief Returns the point where the model holds @p speed [turns/s] against its load and its friction. */
    [[nodiscard]] constexpr design::OperatingPoint<2, 1, 0, T> rest_point(T speed) const {
        const T omega = detail::two_pi<T> * speed;
        const T i = (load_torque + (B * omega)) / Kt;
        return {.x = ColVec<2, T>{i, speed}, .u = ColVec<1, T>{(R * i) + (Kt * omega)}, .y = {}};
    }

    /** @brief The same motor in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr DCMotorModel<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

static_assert(Dynamics<DCMotorModel<double>, 2, 1, double>);

/**
 * @brief Gives the two currents of a separately excited motor for a torque, and the torque they make.
 */
template<typename T = double>
struct FieldReference {
    T    i_a{};          ///< Armature current [A]
    T    i_f{};          ///< Field current [A]
    T    torque{};       ///< Torque that they make [N·m], the one asked for unless `limited`
    bool limited{false}; ///< Whether a limit took torque away
};

/**
 * @brief Models a separately excited DC motor (SEPEX), whose field has a winding and a bridge of its own: x = [i_a, i_f, speed] and u = [v_a, v_f], with the speed in turns/s.
 *
 * @f[
 *   L_a\,\dot i_a = v_a - R_a i_a - L_{af}\, i_f\cdot 2\pi n, \qquad L_f\,\dot i_f = v_f - R_f i_f, \qquad
 *   2\pi J\,\dot n = L_{af}\, i_f\, i_a - T_L - B\cdot 2\pi n
 * @f]
 * It is the nonlinear model that `design::linearize` takes, with the point that `rest_point(speed, i_f)` gives. `PMSMModel`
 * shows the calls.
 *
 * Less field lowers the back-EMF, which is how such a motor runs above its base speed: `current_reference` finds both
 * currents for a torque. Forklifts, golf carts, and the field of a generator work this way.
 *
 * It leaves out the brushes' drop, the field's saturation, and the armature's reaction on the field. Take L_af at the
 * rated field current, from the back-EMF there: L_af = E/(i_f·2π·n).
 */
template<typename T = double>
struct SEPEXModel {
    T Ra{};  ///< Resistance of the armature, its brushes included [Ω]
    T La{};  ///< Inductance of the armature [H]
    T Rf{};  ///< Resistance of the field winding [Ω]
    T Lf{};  ///< Inductance of the field winding [H]
    T Laf{}; ///< Mutual inductance of the field and the armature [H], the same number as N·m/A² and as V per A and rad/s

    T J{};           ///< Inertia of the shaft and what it turns [kg·m²]
    T B{};           ///< Viscous friction [N·m per rad/s, as datasheets give it]
    T load_torque{}; ///< Torque that the load takes from the shaft [N·m], > 0 against a positive speed

    /** @brief Returns ẋ = f(x, u). */
    constexpr ColVec<3, T> operator()(const ColVec<3, T>& x, const ColVec<2, T>& u) const {
        const T omega = detail::two_pi<T> * x[2];
        return ColVec<3, T>{
            (u[0] - (Ra * x[0]) - (Laf * x[1] * omega)) / La,
            (u[1] - (Rf * x[1])) / Lf,
            ((Laf * x[1] * x[0]) - load_torque - (B * omega)) / (detail::two_pi<T> * J),
        };
    }

    /** @brief Returns the point where the model holds @p speed [turns/s] with the field current @p i_f [A], > 0, against its load and its friction. */
    [[nodiscard]] constexpr design::OperatingPoint<3, 2, 0, T> rest_point(T speed, T i_f) const {
        const T omega = detail::two_pi<T> * speed;
        const T i_a = (load_torque + (B * omega)) / (Laf * i_f);
        return {.x = ColVec<3, T>{i_a, i_f, speed}, .u = ColVec<2, T>{(Ra * i_a) + (Laf * i_f * omega), Rf * i_f}, .y = {}};
    }

    /**
     * @brief Returns the field and the armature current for @p torque [N·m] at @p speed [turns/s], with the most field that the armature's voltage leaves.
     *
     * At low speed that is the rated field, so the armature needs the least current. Above the base speed the field goes down
     * just as far as the back-EMF and the armature's drop ask, and the torque stays the one asked for until the armature's limit
     * takes it away. Then it is the most torque there is. Both are roots of a quadratic.
     *
     * An argument that is not finite gives no current and `limited`.
     *
     * @param torque    The torque asked for [N·m], of either sign
     * @param speed     The shaft's speed [turns/s], of either sign
     * @param limit     The armature's voltage and current
     * @param i_f_rated The field current that is never exceeded [A], > 0
     */
    [[nodiscard]] constexpr FieldReference<T> current_reference(T torque, T speed, const DriveLimit<T>& limit, T i_f_rated) const {
        if (!damp::isfinite(torque) || !damp::isfinite(speed) || !damp::isfinite(limit.v_max) || !damp::isfinite(limit.i_max) || !damp::finite_positive(i_f_rated)) {
            return {.limited = true};
        }
        // Mirrored to a torque ≥ 0: v_a = R_a·i_a + e·i_f, where e < 0 while braking
        const T sign = (torque < T{0}) ? T{-1} : T{1};
        const T e = sign * Laf * detail::two_pi<T> * speed;
        const T v_max = damp::clamp(limit.v_max, T{0}, detail::largest_squared<T>);
        const T i_max = damp::clamp(limit.i_max, T{0}, detail::largest_squared<T>);

        // The most field for the torque: the rated one, or the larger root of |v_a| = v_max on the curve of i_a·i_f
        const T product = damp::abs(torque) / Laf;
        T       i_f = i_f_rated;
        bool    fits = damp::abs((Ra * (product / i_f)) + (e * i_f)) <= v_max;
        if (!fits && damp::abs(e) > T{0}) {
            const T disc = (v_max * v_max) - (T{4} * e * Ra * product);
            i_f = (v_max + damp::sqrt(damp::max(disc, T{0}))) / (T{2} * damp::abs(e));
            fits = !(disc < T{0}) && i_f > T{0} && i_f < i_f_rated;
        }
        if (fits && !(product > i_max * i_f)) {
            return {.i_a = sign * (product / i_f), .i_f = i_f, .torque = torque};
        }

        // The most torque: all of both currents, or the point of the voltage's line where neither's share can grow
        i_f = i_f_rated;
        if (e > T{0}) {
            i_f = damp::clamp(v_max / (T{2} * e), damp::min(damp::max(v_max - (Ra * i_max), T{0}) / e, i_f_rated), i_f_rated);
        } else if (e < T{0}) {
            i_f = damp::min((v_max + (Ra * i_max)) / -e, i_f_rated);
        }
        const T room = damp::max(v_max - (e * i_f), T{0}); // for the armature's drop
        const T i_a = (Ra * i_max > room) ? room / Ra : i_max;
        return {.i_a = sign * i_a, .i_f = i_f, .torque = sign * Laf * i_f * i_a, .limited = true};
    }

    /** @brief The same motor in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr SEPEXModel<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

static_assert(Dynamics<SEPEXModel<double>, 3, 2, double>);

} // namespace damp::motor
