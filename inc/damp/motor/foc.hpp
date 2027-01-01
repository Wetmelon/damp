// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file foc.hpp
 * @brief Machine-agnostic dq current regulator, its current-loop design, and related closed-form helpers.
 *
 * Stage-2 electrical pipeline primitive: PI + decoupling FF → clamped Vdq. Each axis's PI is a
 * design::pid design, current_loop_pi's internal-model gains on 1/(L s + R) held over Ts, or any rule
 * on it.
 * Frame transforms and modulation belong to the machine adapter. Plant torque /
 * capability maps live in kit headers (spm.hpp; the IPM one is not yet public), not here.
 */


#include "damp/backend.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/design/pid_design.hpp" // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/math/transforms.hpp"

namespace damp::motor {

/**
 * @brief Designs the PI of an R–L current loop 1/(L s + R) at the bandwidth ω_c, on the plant
 *        sampled at `Ts`: its zero cancels the plant's pole, and the closed loop's pole is at −ω_c.
 *
 * The internal-model current controller of Harnefors and Nee, designed on the R–L plant held over
 * `Ts`, a = e^{−R·Ts/L}: with w = (1 − e^{−ω_c·Ts})/Ts, Kᵢ = w·R and Kp = w·L·x/(e^x − 1), x = R·Ts/L.
 * They tend to the formula ODrive tunes its current loop with, Kp = ω_c·L and Kᵢ = ω_c·R, at a small
 * ω_c·Ts. The PI's zero cancels the plant's pole, so the closed loop from the reference, with b = 1, is
 * one pole at −ω_c whatever ω_c is against R/L: the gains of design::pid(plant, Ts, Poles{−ω_c, −R/L}).
 * The wait for the PWM's register load, one Ts more, is not in it: at ω_c·Ts = 0.5 it leaves the loop 56° of
 * phase margin, and at 0.75 44°. Give it to a design that counts it,
 * design::pid(plant, Ts, LoopShape{.crossover, .phase_margin}, InputDelay{Ts}), for a faster loop. The
 * cancelled pole stays in the response to a voltage disturbance, which decays at R/L; a law that
 * places it with the pair is design::pid(plant, Ts, PolePlacement{.omega_n, .damping_ratio}).
 *
 * @p opts are design::pid's options: a SetpointWeights{.b = 0} (I-P) keeps the gains and moves the
 * zero, so the reference sees the plant's pole too, ω_c·(R/L)/((s + R/L)(s + ω_c)); ActuatorLimits,
 * ActuatorRateLimits, DerivativeFilter, and AntiWindup as for any PID. With none, the integral holds
 * against a clamp (tracking time 0). R = 0, a pure inductance, gives Kᵢ = 0 and Kp = w·L.
 *
 * @code
 * constexpr double kTs = 1.0 / 20000.0;
 * constexpr auto kLoopD = motor::current_loop_pi(Ld, R, 2.0 * damp::numbers::pi_v<double> * 1000.0, kTs);
 * static constinit PIController<float> id_loop{kLoopD.as<float>()};
 * @endcode
 *
 * @see "Model-based current control of AC machines using the internal model control method"
 *      (Harnefors & Nee, 1998), IEEE Trans. Ind. Appl. 34(1)
 *
 * @param L       [H] inductance
 * @param R       [Ω] resistance
 * @param omega_c [rad/s] closed-loop bandwidth ω_c
 * @param Ts      [s] sample period of the current loop (finite, > 0)
 * @param opts    design::pid's options
 * @return design::pid(Parallel{.Kp, .Ki}, Ts, opts…) of those gains: refused as it refuses,
 *         invalid_parameter for a gain that is not finite or an option outside its domain,
 *         invalid_sample_time for a Ts
 */
template<typename T, typename... Opts>
constexpr design::PIDResult<T>
current_loop_pi(T L, damp::type_identity_t<T> R, damp::type_identity_t<T> omega_c, damp::type_identity_t<T> Ts, const Opts&... opts) {
    const T x = R * Ts / L;
    const T w = omega_c * detail::one_minus_exp_neg_over_x(omega_c * Ts);
    return design::pid(design::Parallel<T>{.Kp = (w * L) / detail::one_minus_exp_neg_over_x(-x), .Ki = w * R}, Ts, opts...);
}

/**
 * @defgroup foc_design Field-Oriented Control Design
 * @brief Closed-form maps for current loops and SVPWM geometry.
 */

/**
 * @brief Constant-power torque ceiling Tₘₐₓ = P_rated / |ω|.
 * @ingroup foc_design
 * @param P_rated   [W] rated / base-speed power
 * @param omega_rad [rad/s] mechanical speed
 * @param T_peak    [Nm] peak torque in the constant-torque region
 * @param omega_min [rad/s] speed floor (avoid /0)
 * @return Tₘₐₓ [Nm]
 */
template<typename T = double>
[[nodiscard]] constexpr T constant_power_torque_limit(T P_rated, T omega_rad, T T_peak, T omega_min = static_cast<T>(1e-3)) {
    const T w = damp::abs(omega_rad);
    if (w <= omega_min) {
        return T_peak;
    }
    return damp::min(T_peak, P_rated / w);
}

/**
 * @brief SVPWM voltage-circle radius Vₘₐₓ = m · Vdc / √3.
 * @ingroup foc_design
 * @param Vdc            [V] DC-bus voltage
 * @param max_modulation [-] fraction of the linear circle (default 1)
 * @return Vₘₐₓ [V]
 */
template<typename T = double>
[[nodiscard]] constexpr T voltage_circle_radius(T Vdc, T max_modulation = T{1}) {
    return max_modulation * Vdc * damp::numbers::inv_sqrt3_v<T>;
}

/**
 * @brief Decoupling + back-EMF feedforward at R = 0 (reference currents).
 * @ingroup foc_design
 *
 * @f$ v_d = -\omega L_q i_q,\quad v_q = \omega(L_d i_d + \lambda) @f$.
 * @p lambda is the flux used for FF (PM linkage or ACIM-referred rotor flux).
 */
template<typename T = double>
[[nodiscard]] constexpr DirectQuadrature<T> decoupling_feedforward(
    T omega_e, const DirectQuadrature<T>& Ldq, T lambda, const DirectQuadrature<T>& Idq_ref
) {
    return DirectQuadrature<T>{
        -(omega_e * Ldq.q * Idq_ref.q),
        omega_e * ((Ldq.d * Idq_ref.d) + lambda),
    };
}

/**
 * @brief Clamped dq voltage command from @ref FOController::step.
 * @tparam T Scalar type
 */
template<typename T = float>
struct DqCommand {
    DirectQuadrature<T> Vdq = {};             ///< [V] dq voltage target (|Vdq| ≤ Vmax)
    bool                is_saturated = false; ///< |Vdq| hit the voltage circle
    T                   v_excess = T{0};      ///< |Vdq|/Vmax before limit; 0 if unlimited
};

/**
 * @brief Regulates a machine's dq current: a PI per axis and a decoupling feedforward, to a clamped
 *        Vdq.
 *
 * Park / inv-Park and modulation stay on the machine adapter. Each axis's PI is a design::pid
 * design on that axis's 1/(L s + R), current_loop_pi(L, R, ω_c, Ts) or any rule: set_gains
 * retunes both from new designs, set_limits moves both PIs' limits, and d_axis() and q_axis() read
 * them.
 *
 * @code
 * constexpr float kTs = 1.0f / 20000.0f;
 * constexpr float kWc = 2.0f * damp::numbers::pi_v<float> * 1000.0f;
 * static constinit FOController<float> foc{
 *     Ldq, R, lambda, current_loop_pi(Ldq.d, R, kWc, kTs), current_loop_pi(Ldq.q, R, kWc, kTs)};
 *
 * // each tick: const auto cmd = foc.step(Idq_ref, Idq, omega_e, kTs, Vmax);
 * @endcode
 *
 * @tparam T Scalar type (embedded default float)
 */
template<typename T = float>
class FOController {
public:
    using DQ = DirectQuadrature<T>;

private:
    // ---- members ------------------------------------------------------------------------

    DQ              Ldq_ = {};                   ///< [H] The dq inductances the feedforward reads
    T               R_ = {};                     ///< [ohm] The phase resistance the plant inversion reads
    T               lambda_ = {};                ///< [Wb] The flux of the back-EMF feedforward (PM λ or ACIM-referred λr)
    bool            plant_inversion_ff_ = false; ///< R·i + L·Δi/Ts added to the feedforward (set_plant_inversion)
    PIController<T> d_ = {};                     ///< The d axis's current PI, ticked at the measured Ts
    PIController<T> q_ = {};                     ///< The q axis's current PI, the same

public:
    // ---- constructors -------------------------------------------------------------------

    constexpr FOController() noexcept = default;

    /**
     * @brief Construct from R–L–λ and each axis's current-loop design
     *
     * A failed design leaves its PI invalid (it commands 0), and does not compile when
     * constant-evaluated (constinit / constexpr).
     *
     * @param Ldq_in    [H] dq inductances
     * @param R_in      [ohm] phase resistance
     * @param lambda_in [Wb] FF flux
     * @param d         The d axis's PI: current_loop_pi(Ldq_in.d, R_in, ω_c, Ts), or any design::pid PI
     * @param q         The q axis's PI, the same on Ldq_in.q
     */
    template<typename U>
    constexpr FOController(DQ Ldq_in, T R_in, T lambda_in, const design::PIDResult<U>& d, const design::PIDResult<U>& q) noexcept
        : Ldq_(Ldq_in), R_(R_in), lambda_(lambda_in), d_(d), q_(q) {}

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief One current-loop step → clamped dq voltage.
     *
     * Decoupling FF → optional plant-inversion FF → PI → circular |Vdq|≤Vmax + AW.
     *
     * @param Idq_ref [A] dq current reference
     * @param Idq     [A] measured dq current
     * @param omega_e [rad/s] electrical speed
     * @param Ts      [s] sample time
     * @param Vmax    [V] voltage-circle radius (default: no limit). Non-positive
     *                forces zero voltage and unwinds the PI (collapsed bus).
     * @return Clamped Vdq plus saturation flags
     */
    [[nodiscard]] constexpr DqCommand<T> step(
        const DQ& Idq_ref,
        const DQ& Idq,
        const T   omega_e,
        const T   Ts,
        const T   Vmax = damp::numeric_limits<T>::max()
    ) {
        const DQ Vff = feedforward(Idq_ref, Idq, omega_e, Ts);

        const T ud = d_.step(Idq_ref.d, Idq.d, Ts);
        const T uq = q_.step(Idq_ref.q, Idq.q, Ts);
        DQ      Vdq{Vff.d + ud, Vff.q + uq};

        DqCommand<T> cmd;
        // Non-positive ceiling: the bus cannot support a voltage. Unwind the PI
        // toward zero; do not treat it as "no limit".
        if (!damp::finite_positive(Vmax)) {
            d_.back_calculate(T{0});
            q_.back_calculate(T{0});
            cmd.is_saturated = true;
            cmd.Vdq = {};
            return cmd;
        }

        const T Vmag = Vdq.abs();
        const T Vcap = damp::numeric_limits<T>::max();
        if (Vmag > Vmax) {
            const T scale = Vmax / Vmag;
            // Scale the summed command onto the circle, but charge the integrator
            // only for the PI's own scaled output. Feedforward (back-EMF) saturation
            // belongs to field weakening, not the current integrator.
            d_.back_calculate(scale * ud);
            q_.back_calculate(scale * uq);
            Vdq = Vdq * scale;
            cmd.is_saturated = true;
            cmd.v_excess = Vmag / Vmax;
        } else if (Vmax < Vcap && Vmag > T{0}) {
            cmd.v_excess = Vmag / Vmax;
        }

        cmd.Vdq = Vdq;
        return cmd;
    }

    /**
     * @brief In place of @ref step while another source drives the bridge
     *
     * Each PI tracks its share of the applied @p Vdq, the voltage less the feedforward the
     * current controller would add, so the next step at these currents, speed, and Ts starts from
     * @p Vdq (PIController::track).
     */
    constexpr void track(const DQ& Vdq, const DQ& Idq_ref, const DQ& Idq, const T omega_e, const T Ts) {
        const DQ Vff = feedforward(Idq_ref, Idq, omega_e, Ts);
        d_.track(Vdq.d - Vff.d, Idq_ref.d, Idq.d, Ts);
        q_.track(Vdq.q - Vff.q, Idq_ref.q, Idq.q, Ts);
    }

    /** @brief Clear both dq integrators. */
    constexpr void reset() {
        d_.reset();
        q_.reset();
    }

    // ---- gains --------------------------------------------------------------------------

    /**
     * @brief Retunes both axes from new designs, current_loop_pi on a re-identified L or R or at
     *        another bandwidth: each PI takes its design's gains with set_gains, its integral and
     *        limits kept. The feedforward's own L, R, and λ are set_model's.
     *
     * The gains are taken at each PI's own sample time. A failed design, or gains a PI refuses
     * (PIController::set_gains), changes neither axis and returns false.
     *
     * @return true if both axes took their gains
     * @note One context owns a law: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename U>
    [[nodiscard]] constexpr bool set_gains(const design::PIDResult<U>& d, const design::PIDResult<U>& q) noexcept {
        if (!d.success || !q.success) {
            return false;
        }
        PIController<T> dn = d_; // both or neither
        PIController<T> qn = q_;
        if (!dn.set_gains(damp::as<T>(d.gains)) || !qn.set_gains(damp::as<T>(q.gains))) {
            return false;
        }
        d_ = damp::move(dn);
        q_ = damp::move(qn);
        return true;
    }

    /** @brief Returns the d axis's current PI: its gains(), its limits, i_term(), and valid(). */
    [[nodiscard]] constexpr const PIController<T>& d_axis() const { return d_; }

    /** @brief Returns the q axis's current PI, the same. */
    [[nodiscard]] constexpr const PIController<T>& q_axis() const { return q_; }

    // ---- limits -------------------------------------------------------------------------

    /**
     * @brief Moves one limit of each axis's PI: PIController::set_limits on each, both or neither.
     *
     * @param d The d axis's limit: an ActuatorLimits, an ActuatorRateLimits, or an IntegralLimits
     * @param q The q axis's
     * @return false, nothing changed, when either PI refuses its limits
     * @note One context owns a law: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename D, typename Q>
        requires(requires(PIController<T>& pi, const D& d, const Q& q) { pi.set_limits(d); pi.set_limits(q); })
    [[nodiscard]] constexpr bool set_limits(const D& d, const Q& q) noexcept {
        PIController<T> dn = d_; // both or neither
        PIController<T> qn = q_;
        if (!dn.set_limits(d) || !qn.set_limits(q)) {
            return false;
        }
        d_ = damp::move(dn);
        q_ = damp::move(qn);
        return true;
    }

    // ---- the model ----------------------------------------------------------------------

    /** @brief Add the plant inversion R·i + L·Δi/Ts to the decoupling feedforward, or stop (off by default; retune the PIs when it is on). */
    constexpr void set_plant_inversion(bool on) { plant_inversion_ff_ = on; }

    /**
     * @brief Sets the R–L–λ the feedforward reads, re-identified: the decoupling terms and the
     *        plant inversion take them from the next step (the PIs are retuned with set_gains).
     *
     * @param Ldq    [H] dq inductances
     * @param R      [ohm] phase resistance
     * @param lambda [Wb] FF flux
     * @return false, nothing changed, when a value is not finite
     * @note One context owns a law: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_model(DQ Ldq, T R, T lambda) noexcept {
        if (!damp::isfinite(Ldq.d) || !damp::isfinite(Ldq.q) || !damp::isfinite(R) || !damp::isfinite(lambda)) {
            return false;
        }
        Ldq_ = Ldq;
        R_ = R;
        lambda_ = lambda;
        return true;
    }

private:
    // ---- the tick -----------------------------------------------------------------------

    /** @brief The decoupling feedforward, and with the plant inversion R·i + L·Δi/Ts. */
    [[nodiscard]] constexpr DQ feedforward(const DQ& Idq_ref, const DQ& Idq, const T omega_e, const T Ts) const {
        DQ Vff = decoupling_feedforward(omega_e, Ldq_, lambda_, Idq_ref);
        if (plant_inversion_ff_) {
            Vff.d += R_ * Idq.d;
            Vff.q += R_ * Idq.q;
            if (Ts > T{0}) {
                Vff.d += Ldq_.d * (Idq_ref.d - Idq.d) / Ts;
                Vff.q += Ldq_.q * (Idq_ref.q - Idq.q) / Ts;
            }
        }
        return Vff;
    }
};

} // namespace damp::motor
