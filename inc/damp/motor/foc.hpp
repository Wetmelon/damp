// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file foc.hpp
 * @brief Machine-agnostic dq current regulator, its current-loop design and related closed-form helpers.
 *
 * Stage-2 electrical pipeline primitive: PI + decoupling FF → clamped Vdq. Each axis's PI is
 * design::pid on 1/(L s + R), current_loop_pi's internal-model loop or any rule.
 * Frame transforms and modulation belong to the machine adapter. Plant torque /
 * capability maps live in kit headers (spm.hpp; the IPM one is not yet public), not here.
 */


#include "damp/backend.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/design/pid_design.hpp" // IWYU pragma: export
#include "damp/design/poles.hpp"
#include "damp/design/status.hpp"
#include "damp/math/math.hpp"
#include "damp/math/transforms.hpp"
#include "damp/systems/transfer_function.hpp"

namespace damp::motor {

/**
 * @brief The PI of an R–L current loop 1/(L s + R) at the bandwidth ω_c, sampled at @p Ts:
 *        design::pid on that plant with the rule Poles{−ω_c, −R/L}
 *
 * The internal-model current controller of Harnefors and Nee: the PI's zero cancels the plant's
 * pole, so the loop is ω_c/s and the closed loop from the reference, with b = 1, is first order at
 * ω_c. design::pid's Poles rule places that exactly at Ts on the ZOH model b/(z − a),
 * a = e^{−R·Ts/L}: the closed-loop poles are e^{−ω_c·Ts} and a, the PI's zero sits on a, and the
 * reference loop is the one z-plane pole e^{−ω_c·Ts}, the samples of 1 − e^{−ω_c·t}, at any ω_c·Ts.
 * As ω_c·Ts → 0 the gains tend to the continuous Kp = ω_c·L, Kᵢ = ω_c·R (the formula ODrive tunes
 * its current loop with), whose sampled loop drifts from first order as ω_c·Ts grows. The
 * cancelled pole stays in the response to a voltage disturbance, which decays at R/L; a law that
 * places it with the pair is design::pid(plant, Ts, PolePlacement{.omega, .zeta}).
 *
 * @p opts are design::pid's options: a SetpointWeights{.b = 0} (I-P) keeps the poles and moves the
 * zero, so the reference sees the plant's pole too, ω_c·(R/L)/((s + R/L)(s + ω_c)) in the limit;
 * InputLimits, InputRateLimits and AntiWindup as for any PID. The rule places an unfiltered law, so
 * a DerivativeFilter does not compile. With none, the integral holds against a clamp (tracking
 * time 0).
 *
 * @code
 * constexpr auto kLoopD = motor::current_loop_pi(Ld, R, 2.0 * damp::numbers::pi_v<double> * 1000.0, 1.0 / 20000.0);
 * static constinit PIController<float> id_loop{kLoopD.as<float>()};
 * @endcode
 *
 * @see "Model-based current control of AC machines using the internal model control method"
 *      (Harnefors & Nee, 1998), IEEE Trans. Ind. Appl. 34(1)
 *
 * @param L       [H] inductance (finite, > 0)
 * @param R       [Ω] resistance (finite, > 0: a pure inductance has no pole to cancel)
 * @param omega_c [rad/s] closed-loop bandwidth ω_c (finite, > 0)
 * @param Ts      [s] sample period of the current loop (finite, > 0)
 * @param opts    design::pid's options
 * @return design::pid's PIDResult; refused with invalid_parameter for an L, R or ω_c outside its
 *         domain, invalid_sample_time for a Ts, and design::pid's statuses otherwise
 */
template<typename T, typename... Opts>
[[nodiscard]] constexpr design::PIDResult<T>
current_loop_pi(T L, damp::type_identity_t<T> R, damp::type_identity_t<T> omega_c, damp::type_identity_t<T> Ts, const Opts&... opts) {
    if (!damp::finite_positive(L) || !damp::finite_positive(R)) {
        design::PIDResult<T> refused{};
        refused.status = design::DesignStatus::invalid_parameter; // R/L, the pole to cancel, is not one
        return refused;
    }
    return design::pid(TransferFunction<1, 2, T>{.num = {T{1}}, .den = {L, R}}, Ts, design::Poles{-omega_c, -(R / L)}, opts...);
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
 * @brief Clamped dq voltage command from @ref FOController::current_controller.
 * @tparam T Scalar type
 */
template<typename T = float>
struct DqCommand {
    DirectQuadrature<T> Vdq = {};             ///< [V] dq voltage target (|Vdq| ≤ Vmax)
    bool                is_saturated = false; ///< |Vdq| hit the voltage circle
    T                   v_excess = T{0};      ///< |Vdq|/Vmax before limit; 0 if unlimited
};

/**
 * @brief dq current regulator: PI + decoupling FF → clamped Vdq.
 *
 * Park / inv-Park and modulation stay on the machine adapter. Each axis's PI is a design::pid
 * design on that axis's 1/(L s + R), current_loop_pi(L, R, ω_c, Ts) or any rule, and set_gains
 * retunes both from new designs.
 *
 * @code
 * constexpr float kTs = 1.0f / 20000.0f;
 * constexpr float kWc = 2.0f * damp::numbers::pi_v<float> * 1000.0f;
 * static constinit FOController<float> foc{Ldq, R, lambda, current_loop_pi(Ldq.d, R, kWc, kTs), current_loop_pi(Ldq.q, R, kWc, kTs)};
 * // each tick: const auto cmd = foc.current_controller(Idq_ref, Idq, omega_e, kTs, Vmax);
 * @endcode
 *
 * @tparam T Scalar type (embedded default float)
 */
template<typename T = float>
struct FOController {
    using DQ = DirectQuadrature<T>;

    DQ Ldq = {};
    T  R = {};
    T  lambda = {}; ///< [Wb] flux for back-EMF FF (PM λ or ACIM-referred λr)

    /** @brief Optional R·i + L·Δi/Ts feedforward; retune PI if enabled (off by default). */
    bool plant_inversion_ff = false;

    PIController<T> dctrl = {}; ///< d-axis current PI, ticked at the measured Ts (its design's gains; set_gains / set_limits to change them)
    PIController<T> qctrl = {}; ///< q-axis current PI, the same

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
        : Ldq(Ldq_in), R(R_in), lambda(lambda_in), dctrl(d), qctrl(q) {}

    /**
     * @brief Retune both axes from new designs, current_loop_pi on a re-identified L or R or at
     *        another bandwidth: each PI takes its design's gains with set_gains, its integral and
     *        limits kept
     *
     * The gains are taken at each PI's own sample time. A failed design, or gains a PI refuses
     * (PIController::set_gains), changes neither axis and returns false.
     *
     * @return true if both axes took their gains
     */
    template<typename U>
    [[nodiscard]] constexpr bool set_gains(const design::PIDResult<U>& d, const design::PIDResult<U>& q) noexcept {
        if (!d.success || !q.success) {
            return false;
        }
        PIController<T> dn = dctrl; // both or neither
        PIController<T> qn = qctrl;
        if (!dn.set_gains(d.gains.template as<T>()) || !qn.set_gains(q.gains.template as<T>())) {
            return false;
        }
        dctrl = damp::move(dn);
        qctrl = damp::move(qn);
        return true;
    }

    /**
     * @brief In place of @ref current_controller while another source drives the bridge
     *
     * Each PI tracks its share of the applied @p Vdq, the voltage less the feedforward the
     * current controller would add, so the next current_controller at these currents, speed and
     * Ts starts from @p Vdq (PIController::track).
     */
    constexpr void track(const DQ& Vdq, const DQ& Idq_ref, const DQ& Idq, const T omega_e, const T Ts) {
        const DQ Vff = feedforward(Idq_ref, Idq, omega_e, Ts);
        dctrl.track(Vdq.d - Vff.d, Idq_ref.d, Idq.d, Ts);
        qctrl.track(Vdq.q - Vff.q, Idq_ref.q, Idq.q, Ts);
    }

    /** @brief Clear both dq integrators. */
    constexpr void reset() {
        dctrl.reset();
        qctrl.reset();
    }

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
    [[nodiscard]] constexpr DqCommand<T> current_controller(
        const DQ& Idq_ref,
        const DQ& Idq,
        const T   omega_e,
        const T   Ts,
        const T   Vmax = damp::numeric_limits<T>::max()
    ) {
        const DQ Vff = feedforward(Idq_ref, Idq, omega_e, Ts);

        const T ud = dctrl.step(Idq_ref.d, Idq.d, Ts);
        const T uq = qctrl.step(Idq_ref.q, Idq.q, Ts);
        DQ      Vdq{Vff.d + ud, Vff.q + uq};

        DqCommand<T> cmd;
        // Non-positive ceiling: the bus cannot support a voltage. Unwind the PI
        // toward zero; do not treat it as "no limit".
        if (!damp::finite_positive(Vmax)) {
            dctrl.back_calculate(T{0});
            qctrl.back_calculate(T{0});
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
            dctrl.back_calculate(scale * ud);
            qctrl.back_calculate(scale * uq);
            Vdq = Vdq * scale;
            cmd.is_saturated = true;
            cmd.v_excess = Vmag / Vmax;
        } else if (Vmax < Vcap && Vmag > T{0}) {
            cmd.v_excess = Vmag / Vmax;
        }

        cmd.Vdq = Vdq;
        return cmd;
    }

private:
    /** @brief The decoupling feedforward, and with plant_inversion_ff R·i + L·Δi/Ts. */
    [[nodiscard]] constexpr DQ feedforward(const DQ& Idq_ref, const DQ& Idq, const T omega_e, const T Ts) const {
        DQ Vff = decoupling_feedforward(omega_e, Ldq, lambda, Idq_ref);
        if (plant_inversion_ff) {
            Vff.d += R * Idq.d;
            Vff.q += R * Idq.q;
            if (Ts > T{0}) {
                Vff.d += Ldq.d * (Idq_ref.d - Idq.d) / Ts;
                Vff.q += Ldq.q * (Idq_ref.q - Idq.q) / Ts;
            }
        }
        return Vff;
    }
};

} // namespace damp::motor
