// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file pmsm.hpp
 * @brief Models a synchronous motor in the rotor's dq frame, and finds the current for a torque: MTPA, and field weakening inside the drive's voltage and current.
 *
 * One model covers the synchronous machines. Surface magnets have L_d = L_q, interior magnets L_d < L_q, and a
 * synchronous reluctance motor λ = 0. A brushless DC motor is one too, its back-EMF taken as a sine. A hybrid
 * stepper under field-oriented control is one of 50 pole pairs and 2 phases.
 *
 * The conventions, which `damp::park_transform` shares:
 *
 *   - The d axis points along the magnets' flux, and q leads it by 90° electrical. At electrical angle 0 the d axis
 *     is on phase a. Without magnets, d is the axis of the inductance named L_d.
 *   - A positive speed turns d from phase a towards phase b, and a positive i_q makes a positive torque.
 *     Power flows into the motor, so torque times speed is > 0 as a motor and < 0 as a generator.
 *   - dq quantities are amplitude-invariant: a length is the peak of the phase quantity. So the power is
 *     (m/2)·(v_d·i_d + v_q·i_q) for m phases, 3/2 for three of them, and torques carry the same m/2. A two-phase
 *     machine's windings are the α and β axes themselves, and the factor is 1.
 *   - Resistances and inductances are those of one phase to the star point, half of what a meter shows between two
 *     terminals of a star winding.
 *
 * @see "Analysis of Electric Machinery and Drive Systems" (Krause, Wasynczuk, Sudhoff & Pekarek, 2013), Ch. 4
 * @see "Expansion of operating limits for permanent magnet motor by current vector control considering inverter
 *      capacity" (Morimoto, Takeda, Hirasa & Taniguchi, 1990), IEEE Trans. Ind. Appl. 26(5)
 */

#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/math/transforms.hpp" // IWYU pragma: export
#include "damp/matrix/matrix.hpp"
#include "damp/motor/current_limits.hpp" // IWYU pragma: export
#include "damp/motor/detail/weakening.hpp"
#include "damp/systems/model_concepts.hpp"
#include "damp/systems/operating_point.hpp" // IWYU pragma: export

namespace damp::motor {

/**
 * @brief Models a synchronous motor and the inertia on its shaft: x = [i_d, i_q, speed] and u = [v_d, v_q], with the speed in turns/s.
 *
 * @f[
 *   L_d\,\dot i_d = v_d - R\,i_d + \omega L_q i_q, \qquad L_q\,\dot i_q = v_q - R\,i_q - \omega (L_d i_d + \lambda), \qquad
 *   2\pi J\,\dot n = T - T_L - B\cdot 2\pi n
 * @f]
 * with n the speed, @f$ \omega = 2\pi p\,n @f$ for p pole pairs, and the torque of m phases
 * @f[
 *   T = \frac{m}{2}\,p\,\big[\lambda\, i_q + (L_d - L_q)\, i_d\, i_q\big] .
 * @f]
 * It is the nonlinear model that `design::linearize` takes, with the point that `rest_point(speed)` gives. Every
 * design takes the result as its plant:
 *
 * @code
 * constexpr motor::PMSMModel kMotor{.R = 0.1, .Ld = 0.2e-3, .Lq = 0.5e-3, .lambda = 0.01, .pole_pairs = 4, .J = 1e-4};
 * constexpr auto kPlant = design::linearize(kMotor, kMotor.rest_point(50.0)); // at 50 turns/s
 * @endcode
 *
 * The other functions are the maps of a drive, for the design or for the tick: `current_reference` turns a
 * torque into the current for it, at each speed and inside the drive's limits. They read no inertia, friction, or load.
 *
 * It leaves out the iron's losses and its saturation, and the back-EMF's harmonics. Saturation lowers L_q the most, by
 * half or so at the rated current of an interior-magnet motor: take the inductances at the current you run at.
 */
template<typename T = double>
struct PMSMModel {
    T R{};      ///< Resistance of one phase [Ω]
    T Ld{};     ///< d-axis inductance of one phase [H]
    T Lq{};     ///< q-axis inductance of one phase [H]
    T lambda{}; ///< Peak flux linkage of one phase from the magnets [Wb], the same number as V·s per electrical radian; `flux_from_Kv` gives it from a datasheet

    uint32_t pole_pairs{1}; ///< Electrical turns in a turn of the shaft
    uint32_t phases{3};     ///< 3, or 2 for a stepper

    T J{};           ///< Inertia of the shaft and what it turns [kg·m²]
    T B{};           ///< Viscous friction [N·m per rad/s, as datasheets give it]
    T load_torque{}; ///< Torque that the load takes from the shaft [N·m], > 0 against a positive speed

    // ---- the model ----------------------------------------------------------------------

    /** @brief Returns ẋ = f(x, u). */
    constexpr ColVec<3, T> operator()(const ColVec<3, T>& x, const ColVec<2, T>& u) const {
        const T omega = omega_e(x[2]);
        const T friction = B * detail::two_pi<T> * x[2];
        return ColVec<3, T>{
            (u[0] - (R * x[0]) + (omega * Lq * x[1])) / Ld,
            (u[1] - (R * x[1]) - (omega * ((Ld * x[0]) + lambda))) / Lq,
            (torque({.d = x[0], .q = x[1]}) - load_torque - friction) / (detail::two_pi<T> * J),
        };
    }

    /**
     * @brief Returns the point where the model holds @p speed [turns/s] against its load and its friction, with the least current inside @p limit.
     *
     * A load that the limits leave no torque for gives the current of the most torque. That is no rest point, and a design there is refused
     * with `DesignStatus::not_at_rest`.
     */
    [[nodiscard]] constexpr design::OperatingPoint<3, 2, 0, T> rest_point(T speed, const DriveLimit<T>& limit = {}) const {
        const auto i = current_reference(load_torque + (B * detail::two_pi<T> * speed), speed, limit).i;
        const auto v = voltage(i, speed);
        return {.x = ColVec<3, T>{i.d, i.q, speed}, .u = ColVec<2, T>{v.d, v.q}, .y = {}};
    }

    // ---- the maps -----------------------------------------------------------------------

    /** @brief Returns the torque that a current makes, the magnets' and the reluctance's [N·m]. */
    [[nodiscard]] constexpr T torque(const DirectQuadrature<T>& i) const { return torque_scale() * i.q * (lambda + ((Ld - Lq) * i.d)); }

    /** @brief Returns the magnets' torque per ampere of i_q [N·m/A], the torque constant of a motor run at i_d = 0. */
    [[nodiscard]] constexpr T torque_constant() const { return torque_scale() * lambda; }

    /** @brief Returns the electrical speed 2π·p·n [rad/s] at @p speed [turns/s], which `FOController::step` takes. */
    [[nodiscard]] constexpr T omega_e(T speed) const { return detail::two_pi<T> * static_cast<T>(pole_pairs) * speed; }

    /** @brief Returns the voltage that holds the current @p i at @p speed [turns/s], in steady state [V]. */
    [[nodiscard]] constexpr DirectQuadrature<T> voltage(const DirectQuadrature<T>& i, T speed) const {
        const T omega = omega_e(speed);
        return {.d = (R * i.d) - (omega * Lq * i.q), .q = (R * i.q) + (omega * ((Ld * i.d) + lambda))};
    }

    /** @brief Returns the electrical power into the motor [W], > 0 as a motor. */
    [[nodiscard]] constexpr T power(const DirectQuadrature<T>& v, const DirectQuadrature<T>& i) const { return half_phases() * ((v.d * i.d) + (v.q * i.q)); }

    /** @brief Returns the copper loss of a current [W]. */
    [[nodiscard]] constexpr T copper_loss(const DirectQuadrature<T>& i) const { return power(i * R, i); }

    /**
     * @brief Returns the current that makes @p torque with the least copper loss, the maximum torque per ampere (MTPA) [A].
     *
     * It knows no limits: `current_reference` does. Without saliency it is i_d = 0. With it, a part of the current
     * goes to i_d for the reluctance torque,
     * @f[
     *   i_d = \frac{2\,(L_d - L_q)\, i_q^2}{\lambda + \sqrt{\lambda^2 + 4\,(L_d - L_q)^2\, i_q^2}} ,
     * @f]
     * which is negative for an interior-magnet motor. On that curve the torque is
     * @f$ \tfrac m2 p\, i_q\,(\lambda + \sqrt{\cdot})/2 @f$, and Newton's method solves it for i_q from above in 4 steps. 0 for a
     * motor with neither magnets nor saliency, which makes no torque.
     */
    [[nodiscard]] constexpr DirectQuadrature<T> mtpa(T torque) const {
        const T    tau = damp::abs(torque) / torque_scale();
        const auto i = mtpa_of(tau);
        return {.d = i.d, .q = (torque < T{0}) ? -i.q : i.q};
    }

    /** @brief Returns the current of length @p i_max that makes the most torque, where the voltage does not limit it [A]. */
    [[nodiscard]] constexpr DirectQuadrature<T> mtpa_at_current(T i_max) const {
        const T dL = Ld - Lq;
        const T den = lambda + damp::hypot(lambda, T{2} * damp::numbers::sqrt2_v<T> * dL * i_max);
        const T i_d = (den > T{0}) ? T{2} * dL * i_max * (i_max / den) : T{0};
        return {.d = i_d, .q = detail::circle_rest(i_max, i_d)};
    }

    /**
     * @brief Returns the current that makes @p torque [N·m] at @p speed [turns/s] inside the drive's limits, with the least copper loss.
     *
     * Where the voltage allows it, this is the MTPA current. At higher speeds the back-EMF uses the voltage up, and i_d goes lower to
     * weaken the flux, no further than the voltage asks. It stays on the torque asked for until the limits leave none of it, and
     * then gives the most torque there is, `peak_torque`'s. The resistance's share of the voltage counts, so braking reaches
     * higher speeds than driving.
     *
     * It makes i_d and i_q together, for the tick of a torque or a speed loop: at most 4 steps for the MTPA, 5 for the weakening,
     * and 8 for the most torque, each a square root or two. Without saliency each of the first two takes one.
     *
     * The answer is as good as the model. Where the magnets are weaker when hot or L_q saturates, close a loop
     * on the voltage around it: an integral that lowers `limit.v_max` while the current loop's voltage is above
     * its limit, and gives it back below. Its plant is a gain of about 1 at every speed, so its Ki is the loop's bandwidth:
     *
     * @code
     * // 300 rad/s, well below the current loop's, and at most 5 V off the planned voltage
     * static constexpr auto kTrim = design::pid(design::Parallel{.Kp = 0.0, .Ki = 300.0}, kTs, design::ActuatorLimits{.lower = -5.0, .upper = 0.0});
     * static constinit Law<kTrim, float> trim;
     * // each tick, with v the last command of the current loop
     * const float v_plan = 0.95f * vsi.vmax(v_dc);
     * const auto  ref = kMotor.current_reference(torque, speed, {.v_max = v_plan + trim.step(v_plan, v.abs()), .i_max = 30.0f});
     * @endcode
     *
     * An argument that is not finite gives no current and `limited`. Past the motor's top speed, where no current for the torque or for less
     * of it fits the voltage, it gives no torque and the i_d of the least voltage: the inverter's diodes conduct there whatever it commands.
     *
     * @see "New field weakening technique for high saliency interior permanent magnet motor" (Bae, Patel, Schulz & Sul, 2003),
     *      IEEE IAS Annual Meeting, for the voltage loop that moves the planned voltage
     */
    [[nodiscard]] constexpr CurrentReference<T> current_reference(T torque, T speed, const DriveLimit<T>& limit) const {
        if (!damp::isfinite(torque) || !damp::isfinite(speed) || !damp::isfinite(limit.v_max) || !damp::isfinite(limit.i_max)) {
            return {.limited = true};
        }
        const T    sign = (torque < T{0}) ? T{-1} : T{1};
        const T    tau = damp::abs(torque) / torque_scale();
        const auto m = detail::SteadyVoltage<T>{R, Ld, Lq, lambda, sign * omega_e(speed)};
        const T    v_max = damp::clamp(limit.v_max, T{0}, detail::largest_squared<T>);
        const T    i_max = m.reach(v_max, damp::clamp(limit.i_max, T{0}, detail::largest_squared<T>));
        const auto found = detail::limited_current(m, tau, mtpa_of(tau).d, mtpa_at_current(i_max).d, v_max, i_max);
        const auto i = DirectQuadrature<T>{.d = found.i.d, .q = sign * found.i.q};
        return {.i = i, .torque = found.limited ? this->torque(i) : torque, .limited = found.limited};
    }

    /**
     * @brief Returns the current of the most torque at @p speed [turns/s] inside the drive's limits: a point of the motor's torque-speed curve.
     *
     * The torque is positive, so a negative speed gives the most braking torque. Give a limit on the current or, at a speed
     * above 0, on the voltage. Call it over the speeds for a table, a `LUT1D` of the torque that an outer loop may ask for.
     */
    [[nodiscard]] constexpr CurrentReference<T> peak_torque(T speed, const DriveLimit<T>& limit) const {
        auto out = current_reference(torque_scale() * detail::largest_squared<T> / static_cast<T>(1e6), speed, limit);
        out.limited = false;
        return out;
    }

    /**
     * @brief Returns the speed at which the current @p i needs all of @p v_max [turns/s], the base speed where @p i is the one of the rated torque.
     *
     * The resistance counts. 0 where the current needs more than that at standstill.
     */
    [[nodiscard]] constexpr T base_speed(const DirectQuadrature<T>& i, T v_max) const {
        const T flux = damp::hypot((Ld * i.d) + lambda, Lq * i.q);
        const T tau = damp::abs(torque(i)) / torque_scale();
        const T room = (v_max * v_max) - (R * R * ((i.d * i.d) + (i.q * i.q)));
        if (!(room > T{0}) || !(flux > T{0})) {
            return T{0};
        }
        return room / (((R * tau) + damp::hypot(R * tau, flux * damp::sqrt(room))) * omega_e(T{1}));
    }

    /** @brief The same motor in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr PMSMModel<U> as() const {
        return detail::convert<T, U>(*this);
    }

private:
    /** @brief m/2, the power of amplitude-invariant dq quantities. */
    [[nodiscard]] constexpr T half_phases() const { return static_cast<T>(phases) / T{2}; }

    /** @brief (m/2)·p: the torque over i_q·(λ + ΔL·i_d). */
    [[nodiscard]] constexpr T torque_scale() const { return half_phases() * static_cast<T>(pole_pairs); }

    /** @brief The MTPA current of the torque (m/2)·p·τ, τ ≥ 0. */
    [[nodiscard]] constexpr DirectQuadrature<T> mtpa_of(T tau) const {
        const T dL = Ld - Lq;
        const T s = damp::abs(dL);
        // The magnets alone, or the reluctance alone, needs more current than both: the smaller one starts above the root of a convex curve
        const bool magnets = s * tau < lambda * lambda;
        if (!magnets && !(s > T{0})) {
            return {};
        }
        T i_q = magnets ? tau / lambda : damp::sqrt(tau / s);
        T root = damp::hypot(lambda, T{2} * s * i_q);
        for (int k = 0; k < 4 && root > T{0}; ++k) {
            i_q -= ((i_q * (lambda + root)) - (T{2} * tau)) / (lambda + (T{2} * root) - (lambda * (lambda / root)));
            root = damp::hypot(lambda, T{2} * s * i_q);
        }
        const T den = lambda + root;
        return {.d = (den > T{0}) ? T{2} * dL * i_q * (i_q / den) : T{0}, .q = i_q};
    }
};

static_assert(Dynamics<PMSMModel<double>, 3, 2, double>);

/**
 * @brief Returns the flux linkage λ [Wb] of a three-phase motor from its speed constant Kv [RPM/V], as datasheets of hobby motors give it.
 *
 * Kv is the speed without load per volt between two terminals, at the back-EMF's peak. So λ = 60/(2π·√3·p·Kv). A star or
 * a delta winding makes no difference, as long as R and L are those of the equivalent star.
 */
template<typename T>
[[nodiscard]] constexpr T flux_from_Kv(T Kv, uint32_t pole_pairs) {
    return T{60} * damp::numbers::inv_sqrt3_v<T> / (detail::two_pi<T> * static_cast<T>(pole_pairs) * Kv);
}

/**
 * @brief Returns the flux linkage λ [Wb] from the torque constant @p Kt [N·m/A] at i_d = 0, per ampere of the phase current's peak.
 *
 * A datasheet that gives Kt per ampere RMS gives √2 times this one: divide it first.
 */
template<typename T>
[[nodiscard]] constexpr T flux_from_torque_constant(T Kt, uint32_t pole_pairs, uint32_t phases = 3) {
    return T{2} * Kt / (static_cast<T>(phases) * static_cast<T>(pole_pairs));
}

} // namespace damp::motor
