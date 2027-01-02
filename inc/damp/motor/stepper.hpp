// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file stepper.hpp
 * @brief Models a hybrid stepper in the coordinates of its two windings, for microstepping and for the resonance of a shaft held by its magnets.
 *
 * With an encoder and field-oriented control, a stepper is a `PMSMModel` with `.pole_pairs = 50` and `.phases = 2`, and its two
 * windings are the α and β axes: no Clarke transform, and a torque constant of p·λ. This model is for running it without one.
 *
 * @see "Stepping Motors: a guide to theory and practice" (Acarnley, 2002), Ch. 3 and 4
 */

#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/motor/detail/weakening.hpp"
#include "damp/systems/model_concepts.hpp"
#include "damp/systems/operating_point.hpp" // IWYU pragma: export

namespace damp::motor {

/**
 * @brief Models a stepper in its windings' coordinates, and the inertia on its shaft: x = [i_a, i_b, position, speed] and u = [v_a, v_b], with the position in turns and the speed in turns/s.
 *
 * With @f$ \theta = 2\pi p\cdot\text{position} @f$ the electrical angle and @f$ \omega = 2\pi p\,n @f$:
 * @f[
 *   L\,\dot i_a = v_a - R\,i_a + \omega\lambda\sin\theta, \qquad L\,\dot i_b = v_b - R\,i_b - \omega\lambda\cos\theta, \qquad
 *   T = p\lambda\,(i_b\cos\theta - i_a\sin\theta) ,
 * @f]
 * @f[ 2\pi J\,\dot n = T - T_L - B\cdot 2\pi n . @f]
 * Currents I·(cos φ, sin φ) pull the shaft to θ = φ, which is how a driver microsteps: one turn of φ moves the shaft by 1/p
 * of a turn, four full steps. Away from there the torque pulls back as a spring that gives way, −p·λ·I·sin(θ − φ). Its peak is the
 * holding torque, and past half a turn of θ the shaft falls into the next position, 1/p of a turn on.
 *
 * So the shaft swings about its position at
 * @f[ f = \frac{1}{2\pi}\sqrt{p\,T_{\mathrm{hold}}/J}, @f]
 * the resonance that makes a stepper lose steps at some speeds. `design::linearize` at a `rest_point` has it as a pair of poles, and a
 * state feedback on that plant damps it.
 *
 * It leaves out the detent torque, a few percent of the holding torque that the magnets make without current and that repeats
 * every full step, and the iron's saturation, which takes some of the torque near the rated current.
 */
template<typename T = double>
struct StepperModel {
    T R{};      ///< Resistance of one winding [Ω]
    T L{};      ///< Inductance of one winding [H]
    T lambda{}; ///< Peak flux linkage of one winding from the magnets [Wb]; `flux_from_holding_torque` gives it from a datasheet

    uint32_t pole_pairs{50}; ///< The rotor's teeth: 50 for a 1.8° motor, 100 for a 0.9° one

    T J{};           ///< Inertia of the shaft and what it turns [kg·m²]
    T B{};           ///< Viscous friction [N·m per rad/s, as datasheets give it]
    T load_torque{}; ///< Torque that the load takes from the shaft [N·m], > 0 against a positive speed

    /** @brief Returns ẋ = f(x, u). */
    constexpr ColVec<4, T> operator()(const ColVec<4, T>& x, const ColVec<2, T>& u) const {
        const auto at = angle(x[2]);
        const T    emf = detail::two_pi<T> * static_cast<T>(pole_pairs) * x[3] * lambda;
        return ColVec<4, T>{
            (u[0] - (R * x[0]) + (emf * at.sin)) / L,
            (u[1] - (R * x[1]) - (emf * at.cos)) / L,
            x[3],
            (torque(ColVec<2, T>{x[0], x[1]}, x[2]) - load_torque - (B * detail::two_pi<T> * x[3])) / (detail::two_pi<T> * J),
        };
    }

    /**
     * @brief Returns the point where a current vector of length @p current [A] holds the shaft at @p position [turns] against the load.
     *
     * The vector leads the shaft by asin(load/holding torque). A load above the holding torque gives the vector a quarter turn ahead, which is no
     * rest point, and a design there is refused with `DesignStatus::not_at_rest`.
     */
    [[nodiscard]] constexpr design::OperatingPoint<4, 2, 0, T> rest_point(T position, T current) const {
        const T    lead = damp::asin(damp::clamp(load_torque / holding_torque(current), T{-1}, T{1}));
        const auto at = angle(position);
        const auto ahead = damp::sincos(lead);
        const T    i_a = current * ((at.cos * ahead.cos) - (at.sin * ahead.sin));
        const T    i_b = current * ((at.sin * ahead.cos) + (at.cos * ahead.sin));
        return {.x = ColVec<4, T>{i_a, i_b, position, T{0}}, .u = ColVec<2, T>{R * i_a, R * i_b}, .y = {}};
    }

    /** @brief Returns the torque of the windings' currents @p i [A] at @p position [turns] [N·m]. */
    [[nodiscard]] constexpr T torque(const ColVec<2, T>& i, T position) const {
        const auto at = angle(position);
        return static_cast<T>(pole_pairs) * lambda * ((i[1] * at.cos) - (i[0] * at.sin));
    }

    /** @brief Returns the most torque that holds the shaft against a load with a current vector of length @p current [A], p·λ·current [N·m]. */
    [[nodiscard]] constexpr T holding_torque(T current) const { return static_cast<T>(pole_pairs) * lambda * current; }

    /** @brief The same motor in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr StepperModel<U> as() const {
        return detail::convert<T, U>(*this);
    }

private:
    /** @brief The sine and the cosine of the electrical angle, its whole turns dropped first. */
    constexpr SinCos<T> angle(T position) const {
        const T turns = static_cast<T>(pole_pairs) * position;
        return damp::sincos(detail::two_pi<T> * (turns - damp::floor(turns + T{0.5})));
    }
};

static_assert(Dynamics<StepperModel<double>, 4, 2, double>);

/**
 * @brief Returns a stepper's flux linkage λ [Wb] from its datasheet: the holding torque @p torque [N·m] with the rated current @p current [A] in both windings.
 *
 * Both windings at the rated current are a vector √2 times as long, so λ = torque/(p·√2·current). The iron saturates at the
 * rated current, so at a small current the flux is somewhat higher than this.
 */
template<typename T>
[[nodiscard]] constexpr T flux_from_holding_torque(T torque, damp::type_identity_t<T> current, uint32_t pole_pairs = 50) {
    return torque * damp::numbers::inv_sqrt2_v<T> / (static_cast<T>(pole_pairs) * current);
}

} // namespace damp::motor
