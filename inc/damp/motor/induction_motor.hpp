// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file induction_motor.hpp
 * @brief Models a squirrel-cage induction motor in the frame of its rotor flux, and finds the magnetizing and the torque current for a torque inside the drive's limits.
 *
 * The d axis points along the rotor's flux, which i_d builds over the rotor's time constant, and i_q makes the
 * torque. The frame turns ahead of the rotor by the slip. The other conventions are the ones of `PMSMModel`: amplitude-invariant dq
 * quantities, so a factor 3/2 on power and torque, and power flowing into the motor.
 *
 * The parameters are those of the T equivalent circuit, with the rotor's referred to the stator: L_s is the magnetizing
 * inductance plus the stator's leakage, and L_r the same plus the rotor's.
 *
 * @see "Analysis of Electric Machinery and Drive Systems" (Krause, Wasynczuk, Sudhoff & Pekarek, 2013), Ch. 6 and §14.5
 * @see "Control of Electric Machine Drive Systems" (Sul, 2011), Ch. 5, for the flux-oriented frame and its limits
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
 * @brief Models an induction motor and the inertia on its shaft: x = [i_d, i_q, flux, speed] and u = [v_d, v_q], with the speed in turns/s.
 *
 * With λ the rotor's flux linkage, σ = 1 − L_m²/(L_s·L_r), and the rotor's time constant T_r = L_r/R_r:
 * @f[
 *   \sigma L_s\,\dot i_d = v_d - R_s i_d + \omega_e \sigma L_s i_q - \tfrac{L_m}{L_r}\dot\lambda, \qquad
 *   \sigma L_s\,\dot i_q = v_q - R_s i_q - \omega_e \big(\sigma L_s i_d + \tfrac{L_m}{L_r}\lambda\big),
 * @f]
 * @f[
 *   T_r\,\dot\lambda = L_m i_d - \lambda, \qquad T = \tfrac32\,p\,\tfrac{L_m}{L_r}\,\lambda\, i_q, \qquad
 *   2\pi J\,\dot n = T - T_L - B\cdot 2\pi n .
 * @f]
 * The frame turns at @f$ \omega_e = 2\pi p\,n + L_m i_q/(T_r \lambda) @f$, the rotor's electrical speed plus the
 * slip, so the model holds for a flux above 0, and has no answer at 0: start from a magnetized motor.
 *
 * It is the nonlinear model that `design::linearize` takes, with the point that `rest_point(speed, flux)` gives.
 * `PMSMModel` shows the calls.
 *
 * The other functions are the maps of a field-oriented drive. Its tick keeps an estimate of the flux, λ̂, and the
 * angle of the frame:
 *
 * @code
 * const auto  ref = kMotor.current_reference(torque, speed, {.v_max = v_max, .i_max = 20.0f}, kIdRated);
 * const auto  i = clarke_park_transform(i_abc, theta);                                     // theta: a TurnPhase
 * flux += (kTs / kMotor.rotor_time_constant()) * ((kMotor.Lm * i.d) - flux);
 * const float f_slip = kMotor.slip_frequency(flux, i.q);                                   // [Hz]
 * theta += TurnStep{((static_cast<float>(kMotor.pole_pairs) * speed) + f_slip) * kTs};
 * @endcode
 *
 * Its current loops see the transient plant, `transient_inductance()` and `transient_resistance()`: give them to
 * `current_loop_pi`.
 *
 * A pump or a fan does without all of that. Its voltage follows the frequency (V/f), which keeps the flux about constant, and the motor
 * turns a slip below it, with neither an encoder nor a current loop:
 *
 * @code
 * frequency += clamp(frequency_ref - frequency, -kRamp * kTs, kRamp * kTs); // slowly enough for the motor to follow
 * theta += TurnStep{frequency * kTs};
 * const float length = min(kBoost + (kVoltsPerHertz * abs(frequency)), v_max); // the boost makes up for the resistance at a low speed
 * const auto  v_ab = inverse_park_transform(DirectQuadrature<float>{.d = length, .q = 0.0f}, theta);
 * @endcode
 *
 * It leaves out the iron's losses and its saturation, the winding's temperature, and the rotor bars' skin effect, which raises
 * R_r at a start on the mains.
 */
template<typename T = double>
struct InductionMotorModel {
    T Rs{}; ///< Resistance of a stator phase [Ω]
    T Rr{}; ///< Resistance of a rotor phase, referred to the stator [Ω]
    T Ls{}; ///< Inductance of a stator phase, L_m plus the stator's leakage [H]
    T Lr{}; ///< Inductance of a rotor phase, L_m plus the rotor's leakage, referred to the stator [H]
    T Lm{}; ///< Magnetizing inductance [H]

    uint32_t pole_pairs{1}; ///< Electrical turns in a turn of the shaft, without the slip

    T J{};           ///< Inertia of the shaft and what it turns [kg·m²]
    T B{};           ///< Viscous friction [N·m per rad/s, as datasheets give it]
    T load_torque{}; ///< Torque that the load takes from the shaft [N·m], > 0 against a positive speed

    // ---- the model ----------------------------------------------------------------------

    /** @brief Returns ẋ = f(x, u). */
    constexpr ColVec<4, T> operator()(const ColVec<4, T>& x, const ColVec<2, T>& u) const {
        const T i_d = x[0];
        const T i_q = x[1];
        const T flux = x[2];
        const T L = transient_inductance();
        const T coupling = Lm / Lr;
        const T omega = detail::two_pi<T> * ((static_cast<T>(pole_pairs) * x[3]) + slip_frequency(flux, i_q));
        const T dflux = ((Lm * i_d) - flux) / rotor_time_constant();
        const T friction = B * detail::two_pi<T> * x[3];
        return ColVec<4, T>{
            (u[0] - (Rs * i_d) + (omega * L * i_q) - (coupling * dflux)) / L,
            (u[1] - (Rs * i_q) - (omega * ((L * i_d) + (coupling * flux)))) / L,
            dflux,
            (torque(flux, i_q) - load_torque - friction) / (detail::two_pi<T> * J),
        };
    }

    /** @brief Returns the point where the model holds @p speed [turns/s] with the rotor flux @p flux [Wb], > 0, against its load and its friction. */
    [[nodiscard]] constexpr design::OperatingPoint<4, 2, 0, T> rest_point(T speed, T flux) const {
        const auto i = DirectQuadrature<T>{.d = flux / Lm, .q = (load_torque + (B * detail::two_pi<T> * speed)) / torque(flux, T{1})};
        const auto v = voltage(i, speed);
        return {.x = ColVec<4, T>{i.d, i.q, flux, speed}, .u = ColVec<2, T>{v.d, v.q}, .y = {}};
    }

    // ---- the maps -----------------------------------------------------------------------

    /** @brief Returns the torque of the rotor flux @p flux [Wb] and the torque current @p i_q [A] [N·m]. */
    [[nodiscard]] constexpr T torque(T flux, T i_q) const { return static_cast<T>(1.5) * static_cast<T>(pole_pairs) * (Lm / Lr) * flux * i_q; }

    /** @brief Returns how much faster than the rotor the flux turns, L_m·i_q/(2π·T_r·flux) [Hz, electrical], and 0 without flux. */
    [[nodiscard]] constexpr T slip_frequency(T flux, T i_q) const { return (flux > T{0}) ? Lm * i_q / (detail::two_pi<T> * rotor_time_constant() * flux) : T{0}; }

    /** @brief Returns the voltage that holds the current @p i, i_d > 0, at @p speed [turns/s], in steady state [V]. */
    [[nodiscard]] constexpr DirectQuadrature<T> voltage(const DirectQuadrature<T>& i, T speed) const {
        const T omega = detail::two_pi<T> * ((static_cast<T>(pole_pairs) * speed) + slip_frequency(Lm * i.d, i.q));
        return {.d = (Rs * i.d) - (omega * transient_inductance() * i.q), .q = (Rs * i.q) + (omega * Ls * i.d)};
    }

    /** @brief Returns the electrical power into the motor [W], > 0 as a motor. */
    [[nodiscard]] constexpr T power(const DirectQuadrature<T>& v, const DirectQuadrature<T>& i) const { return static_cast<T>(1.5) * ((v.d * i.d) + (v.q * i.q)); }

    /** @brief Returns the copper loss of the stator and the rotor at a current held, in steady state [W]. */
    [[nodiscard]] constexpr T copper_loss(const DirectQuadrature<T>& i) const {
        const T rotor = (Lm / Lr) * i.q; // the rotor's current lies on q alone once the flux has settled
        return static_cast<T>(1.5) * ((Rs * ((i.d * i.d) + (i.q * i.q))) + (Rr * rotor * rotor));
    }

    /** @brief Returns the time constant of the rotor's flux, L_r/R_r [s]. */
    [[nodiscard]] constexpr T rotor_time_constant() const { return Lr / Rr; }

    /** @brief Returns the inductance that the current loops see, σ·L_s = L_s − L_m²/L_r [H]. */
    [[nodiscard]] constexpr T transient_inductance() const { return Ls - (Lm * (Lm / Lr)); }

    /** @brief Returns the resistance that the current loops see, R_s + (L_m/L_r)²·R_r [Ω]: a fast change of the stator's current drives one in the rotor too. */
    [[nodiscard]] constexpr T transient_resistance() const { return Rs + ((Lm / Lr) * (Lm / Lr) * Rr); }

    /**
     * @brief Returns the magnetizing and the torque current for @p torque [N·m] at @p speed [turns/s] inside the drive's limits, with the most flux they leave.
     *
     * At low speed i_d is the rated magnetizing current, @p i_d_rated, so the flux is there when the torque is asked for. Above the base
     * speed it goes down as far as the voltage asks, and i_q up for the same torque. Where the limits leave none of it, it is
     * the most torque there is, `peak_torque`'s: first the current sets it, and then, at a multiple of the base speed, the pull-out torque.
     *
     * The slip and both resistances' shares of the voltage count. It is for the tick of a torque or a speed loop: at most 5 steps for the
     * weakening and 16 for the most torque, each a polynomial and a division.
     *
     * The flux follows i_d over the rotor's time constant, 0.1 to 1 s: until then the torque is `torque(flux, i_q)` at the flux there is.
     *
     * An argument that is not finite gives no current and `limited`.
     */
    [[nodiscard]] constexpr CurrentReference<T> current_reference(T torque, T speed, const DriveLimit<T>& limit, T i_d_rated) const {
        if (!damp::isfinite(torque) || !damp::isfinite(speed) || !damp::isfinite(limit.v_max) || !damp::isfinite(limit.i_max) || !damp::finite_positive(i_d_rated)) {
            return {.limited = true};
        }
        const T sign = (torque < T{0}) ? T{-1} : T{1};
        const T v_max = damp::clamp(limit.v_max, T{0}, detail::largest_squared<T>);
        const T v2 = v_max * v_max;
        const T i_max = damp::clamp(limit.i_max, T{0}, detail::largest_squared<T>);
        const T i_d_cap = damp::min(i_d_rated, i_max * damp::numbers::inv_sqrt2_v<T>); // with less current than that, half of it squared goes to the flux
        if (!(i_d_cap > T{0}) || !(v2 > T{0})) {
            return {.limited = true};
        }
        const auto m = detail::SlipVoltage<T>{Rs, Ls, transient_inductance(), rotor_time_constant(), sign * detail::two_pi<T> * static_cast<T>(pole_pairs) * speed};
        const T    product = damp::abs(torque) / this->torque(Lm, T{1}); // i_d·i_q in steady state
        if (!(product > T{0})) {
            return {.i = {.d = damp::min(i_d_cap, damp::sqrt(v2 / m.a0))}};
        }
        const auto x = m.weakened(product, product / (i_d_cap * i_d_cap), v2);
        if (x) {
            const T i_d = damp::sqrt(product / *x);
            if (!(i_d * damp::sqrt(T{1} + (*x * *x)) > i_max)) {
                return {.i = {.d = i_d, .q = sign * i_d * *x}, .torque = torque};
            }
        }
        const T    most = m.most_torque(v2, i_max, i_d_cap);
        const T    i_d = damp::min(damp::min(i_d_cap, i_max / damp::sqrt(T{1} + (most * most))), damp::sqrt(v2 / m.f(most)));
        const auto i = DirectQuadrature<T>{.d = i_d, .q = sign * i_d * most};
        return {.i = i, .torque = this->torque(Lm * i.d, i.q), .limited = true};
    }

    /**
     * @brief Returns the current of the most torque at @p speed [turns/s] inside the drive's limits: a point of the motor's torque-speed curve.
     *
     * The torque is positive, so a negative speed gives the most braking torque.
     */
    [[nodiscard]] constexpr CurrentReference<T> peak_torque(T speed, const DriveLimit<T>& limit, T i_d_rated) const {
        auto out = current_reference(static_cast<T>(pole_pairs) * detail::largest_squared<T> / static_cast<T>(1e6), speed, limit, i_d_rated);
        out.limited = false;
        return out;
    }

    /** @brief The same motor in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr InductionMotorModel<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

static_assert(Dynamics<InductionMotorModel<double>, 4, 2, double>);

} // namespace damp::motor
