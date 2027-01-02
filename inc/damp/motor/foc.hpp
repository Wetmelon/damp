// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file foc.hpp
 * @brief Regulates a motor's current in the rotor's frame: the two current loops of field-oriented control, design::foc → motor::FOController,
 *        and the design of a single current loop, motor::current_loop_pi.
 */

#include "damp/backend.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/design/options.hpp"
#include "damp/design/pid_design.hpp"       // IWYU pragma: export
#include "damp/design/setpoint_weights.hpp" // IWYU pragma: export
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/law.hpp"
#include "damp/law.hpp" // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/math/transforms.hpp" // IWYU pragma: export
#include "damp/motor/detail/weakening.hpp"
#include "damp/motor/induction_motor.hpp" // IWYU pragma: export
#include "damp/motor/pmsm.hpp"            // IWYU pragma: export

namespace damp::motor {

namespace detail {
using ::damp::detail::one_minus_exp_neg_over_x; ///< The core's (1 − e^{−x})/x, named once in the motor pack
} // namespace detail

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

} // namespace damp::motor

namespace damp {

namespace design {

/**
 * @struct FOCSpec
 * @brief Sets the bandwidth of the two current loops of field-oriented control.
 *
 * Pass it to `design::foc`. A tenth of the sample rate in rad/s, 0.6/Ts, leaves about 50° of phase margin with a PWM that
 * loads its duty a period late, and is a common choice. Go lower where the current readings are noisy.
 */
template<typename T = double>
struct FOCSpec {
    T bandwidth{}; ///< Closed-loop bandwidth of both current loops [rad/s], finite and > 0

    /** @brief The same spec in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr FOCSpec<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Holds the design of a motor's two current loops: a PI for each axis, the voltages that the motor's speed adds,
 *        and whether and why it failed.
 */
template<typename T = double>
struct [[nodiscard]] FOCResult {
    PIDResult<T> d{}; ///< The d axis's PI
    PIDResult<T> q{}; ///< The q axis's

    T cross_d{};  ///< [V per turn/s and A] The voltage on d that the q current makes at a speed: 2πp·L_q
    T cross_q{};  ///< [V per turn/s and A] The voltage on q that the d current makes at a speed: 2πp·L_d
    T back_emf{}; ///< [V per turn/s] The magnets' voltage on q at a speed: 2πp·λ
    T Ts{};       ///< Period of the tick [s]

    bool         success{false};                          ///< True when status == DesignStatus::ok
    DesignStatus status{DesignStatus::invalid_parameter}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    constexpr FOCResult<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {

/** @brief The options design::foc takes. */
using foc_options = option_set<kind::SetpointWeights>;

/** @brief What the current loops see of a motor in its dq frame. */
template<typename T>
struct CurrentPlant {
    T R{};      ///< [Ω] Resistance of each axis
    T Ld{};     ///< [H] Inductance of the d axis's loop
    T Lq{};     ///< [H] Inductance of the q axis's loop
    T flux_d{}; ///< [H] Flux along d per ampere of i_d, held: what turns into a voltage on q
    T lambda{}; ///< [Wb] Flux along d without a current
    T pairs{};  ///< Pole pairs
};

/** @brief The current loops' design on @p plant. */
template<typename T, typename... Opts>
constexpr FOCResult<T> foc_on(const CurrentPlant<T>& plant, T Ts, const FOCSpec<T>& spec, const Opts&... opts) {
    using Result = FOCResult<T>;
    if (!damp::finite_positive(Ts)) {
        return refused<Result>(DesignStatus::invalid_sample_time);
    }
    const bool motor_known = damp::finite_non_negative(plant.R) && damp::finite_positive(plant.Ld) && damp::finite_positive(plant.Lq) && damp::finite_positive(plant.flux_d)
                          && damp::finite_non_negative(plant.lambda) && plant.pairs > T{0};
    if (!motor_known || !damp::finite_positive(spec.bandwidth)) {
        return refused<Result>(DesignStatus::invalid_parameter);
    }
    const T per_speed = T{2} * damp::numbers::pi_v<T> * plant.pairs;
    Result  out{
        .d = damp::motor::current_loop_pi(plant.Ld, plant.R, spec.bandwidth, Ts, opts...),
        .q = damp::motor::current_loop_pi(plant.Lq, plant.R, spec.bandwidth, Ts, opts...),
        .cross_d = per_speed * plant.Lq,
        .cross_q = per_speed * plant.flux_d,
        .back_emf = per_speed * plant.lambda,
        .Ts = Ts,
    };
    return set_status(out, out.d.success ? out.q.status : out.d.status);
}

} // namespace detail

/**
 * @brief Designs the current loops of a synchronous motor, for field-oriented control.
 *
 * Designs the two current loops of field-oriented control: a PI on each axis of the rotor's frame, and a feedforward of the voltages that the
 * motor's speed adds. At standstill each axis answers its reference as a first-order lag at the bandwidth you give.
 *
 * Deploy the result as `Law<kRes, T>`, or as `motor::FOController foc{res.as<float>()}` to install another design at run time.
 *
 * @code
 * constexpr double kTs = 1.0 / 20000.0;
 * constexpr motor::PMSMModel kMotor{.R = 0.1, .Ld = 0.2e-3, .Lq = 0.5e-3, .lambda = 0.01, .pole_pairs = 4};
 * constexpr auto kLoops = design::foc(kMotor, kTs, {.bandwidth = 2.0 * numbers::pi_v<double> * 1000.0});
 * static constinit Law<kLoops, float> foc;
 * // each tick, in the rotor's frame: const auto v = foc.step(i_ref, i, speed, v_max);
 * @endcode
 *
 * A PWM that loads its duty a period after the sample takes phase from the loops, which the gains do not count: at a bandwidth of 0.5/Ts it
 * leaves 56° of phase margin, and at 0.75/Ts 44°.
 *
 * @param motor Motor whose current is regulated: its R, L_d, L_q, λ, and pole pairs are read.
 * @param Ts    Period of the tick [s], finite and positive.
 * @param spec  Bandwidth of the two loops.
 * @param opts  Trailing options, in any order, at most one of each kind.
 * @return Design result (@ref FOCResult) holding each axis's PI, the speed's voltages, the period, and status.
 *
 * @par Options
 * - `SetpointWeights`: `.b = 0` keeps each loop's gains and takes its proportional part from the reading alone. A step of the reference
 *   then asks for less voltage, and is slower.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: the bandwidth is not finite and positive, or the motor has an inductance that is not, a negative R or λ, or no pole pairs.
 *
 * @par Algorithm
 * With @f$ n @f$ the speed in turns/s and @f$ \omega = 2\pi p\,n @f$, each axis's PI acts on @f$ 1/(Ls + R) @f$, on which
 * `motor::current_loop_pi` sets it, and
 * @f[
 *   v_d = u_d - \omega L_q\, i_q^\star, \qquad v_q = u_q + \omega\,(L_d\, i_d^\star + \lambda) .
 * @f]
 * The feedforward takes the references and not the readings. So it adds no loop of its own, and a wrong inductance or a late PWM cannot make
 * it unstable, which they can with the readings at a high speed. In return a step of one axis moves the other until the current has
 * followed: by up to half of @f$ \omega/\omega_c @f$ of the step, with @f$ \omega_c @f$ the bandwidth.
 *
 * @see "Model-based current control of AC machines using the internal model control method"
 *      (Harnefors & Nee, 1998), IEEE Trans. Ind. Appl. 34(1)
 */
template<typename T, typename... Opts>
constexpr FOCResult<T> foc(const damp::motor::PMSMModel<T>& motor, damp::type_identity_t<T> Ts, const damp::type_identity_t<FOCSpec<T>>& spec, const Opts&... opts) {
    detail::foc_options::check<Opts...>();
    return detail::foc_on(
        detail::CurrentPlant<T>{.R = motor.R, .Ld = motor.Ld, .Lq = motor.Lq, .flux_d = motor.Ld, .lambda = motor.lambda, .pairs = static_cast<T>(motor.pole_pairs)}, Ts, spec, opts...
    );
}

/**
 * @brief Designs the current loops of an induction motor, in the frame of its rotor's flux.
 *
 * Each PI acts on the motor's transient inductance and resistance. The feedforward on q is the back-EMF of the flux that the i_d asked for
 * holds, and it takes the field's speed for the rotor's: the slip and a flux that still changes are left to the PIs.
 *
 * @param motor Motor whose current is regulated: its resistances, inductances, and pole pairs are read.
 * @param Ts    Period of the tick [s], finite and positive.
 * @param spec  Bandwidth of the two loops.
 * @param opts  Trailing options, in any order, at most one of each kind.
 * @return Design result (@ref FOCResult) holding each axis's PI, the speed's voltages, the period, and status.
 */
template<typename T, typename... Opts>
constexpr FOCResult<T> foc(const damp::motor::InductionMotorModel<T>& motor, damp::type_identity_t<T> Ts, const damp::type_identity_t<FOCSpec<T>>& spec, const Opts&... opts) {
    detail::foc_options::check<Opts...>();
    const T L = motor.transient_inductance();
    return detail::foc_on(
        detail::CurrentPlant<T>{.R = motor.transient_resistance(), .Ld = L, .Lq = L, .flux_d = motor.Ls, .lambda = T{0}, .pairs = static_cast<T>(motor.pole_pairs)}, Ts, spec, opts...
    );
}

} // namespace design

namespace detail {

/** @brief What a current regulator's tick reads beside its PIs: the members it holds, or the constants of a `constexpr` design's Law<kRes, T>. */
template<typename T, Checked C = Checked::at_run_time>
struct FOCSet {
    static constexpr Checked checked = C; ///< Where its design is checked: where_declared for a `constexpr` design's Law, whose valid() is true

    T cross_d{};  ///< [V per turn/s and A] The voltage on d per ampere of i_q
    T cross_q{};  ///< [V per turn/s and A] The voltage on q per ampere of i_d
    T back_emf{}; ///< [V per turn/s] The magnets' voltage on q
    T Ts{};       ///< [s] The period
};

/** @brief The set of the design @p res, or nullopt for a value that is not finite. */
template<Checked C = Checked::at_run_time, typename T>
[[nodiscard]] constexpr damp::optional<FOCSet<T, C>> foc_set(const design::FOCResult<T>& res) {
    if (!damp::isfinite(res.cross_d) || !damp::isfinite(res.cross_q) || !damp::isfinite(res.back_emf)) {
        return damp::nullopt;
    }
    return FOCSet<T, C>{.cross_d = res.cross_d, .cross_q = res.cross_q, .back_emf = res.back_emf, .Ts = res.Ts};
}

} // namespace detail

namespace motor {

namespace detail {

using ::damp::detail::Checked;      ///< Where a runtime's design is checked, named once in the motor pack
using ::damp::detail::design_runs;  ///< Whether a runtime starts on its design, the same
using ::damp::detail::foc_set;      ///< What a current regulator's tick reads, the same
using ::damp::detail::FOCSet;       ///< Its type, the same
using ::damp::detail::gain_store_t; ///< A runtime's gain store, the same
using ::damp::detail::Validity;     ///< Whether a runtime has a design to run, the same

} // namespace detail

/**
 * @brief Regulates a motor's current in the rotor's frame, each tick of the PWM: the current loops of field-oriented control.
 *
 * Build it from `design::foc`, or as `Law<kRes, T>` of a `constexpr` one. `step` takes the currents asked for and read, both in the
 * rotor's frame, the shaft's speed, and the longest voltage that the inverter can make, and returns the voltage to apply:
 *
 * @code
 * // kLoops: as on design::foc's page. kInverter: a power::ThreePhaseVSI
 * static constinit Law<kLoops, float> foc;
 *
 * ColVec<3, float> current_tick(const DirectQuadrature<float>& i_ref, const ColVec<3, float>& i_abc, TurnPhase<float> theta, float speed, float v_dc) {
 *     const auto at = sincos_turns(theta); // once, for both transforms
 *     const auto v = foc.step(i_ref, clarke_park_transform(i_abc, at), speed, kInverter.vmax(v_dc));
 *     return kInverter.modulate(inverse_park_transform(v, at), {.v_dc = v_dc}).duties;
 * }
 * @endcode
 *
 * Where the voltage asked for is longer than @p v_max, the d axis keeps its part and the q axis gets the rest. So the flux stays under
 * control, which weakening it depends on, and the torque gives way. Neither integral winds up meanwhile. The limit is an argument of
 * the tick and not one of `set_limits`, as the bus's voltage is read on every tick.
 *
 * | Member | What it is |
 * | --- | --- |
 * | `step(i_ref, i, speed, v_max)` | One tick; returns the voltage [V], dq |
 * | `track(v, i_ref, i, speed)` | In place of `step` while another source drives the motor: the next `step` goes on from its voltage |
 * | `last_command()`, `saturated()` | The last voltage, and whether `v_max` cut it |
 * | `d_axis()`, `q_axis()` | Each axis's PI, for its `gains()` and its `i_term()` |
 * | `set_gains(res)` | Installs another design, for a motor identified again or another bandwidth, with the integrals kept |
 * | `reset()`, `valid()`, `sample_time()` | Empties both integrals; whether its design runs; and the period [s] |
 *
 * @tparam T     Scalar type, float or double
 * @tparam Gains Where the gains live: void, the default, for members, or the constants of a `constexpr` design's Law<kRes, T>
 */
template<typename T = float, typename Gains = void>
class FOController {
    using Store = detail::gain_store_t<Gains, detail::FOCSet<T>>; ///< The gains' storage
    static constexpr bool kHeld = !Store::constant;               ///< The gains are members: set_gains changes them

public:
    using DQ = DirectQuadrature<T>;                         ///< A current or a voltage in the rotor's frame
    using DAxis = Store::template sub<0, PIDController<T>>; ///< The d axis's PI, on the regulator's spelling
    using QAxis = Store::template sub<1, PIDController<T>>; ///< The q axis's

private:
    // ---- members ------------------------------------------------------------------------

    [[no_unique_address]] Store k_{}; ///< The speed's voltages and the period: members, or no storage on a `constexpr` design's Law<kRes, T>

    DAxis d_{};              ///< The d axis's PI
    QAxis q_{};              ///< The q axis's
    DQ    command_{};        ///< [V] The last voltage
    bool  saturated_{false}; ///< v_max cut it

    /** @brief Built from a successful design; always true, in no storage, on a `constexpr` design's Law and ::Tunable. */
    [[no_unique_address]] detail::Validity<Store::Set::checked> valid_{false};

public:
    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs a regulator with no design, which commands 0 V and is not `valid()` until it is assigned one. */
    constexpr FOController() = default;

    /** @brief Constructs the regulator from a design in another scalar. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr FOController(const design::FOCResult<U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : FOController(damp::as<T>(result)) {}

    /** @brief Constructs the regulator from its design. A failed one does not compile when constant-evaluated, and at run time leaves it not `valid()`. */
    constexpr FOController(const design::FOCResult<T>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : d_(result.d), q_(result.q), valid_(detail::design_runs(result.success, result.status, detail::foc_set(result).has_value())) {
        if constexpr (kHeld) {
            if (const auto set = detail::foc_set<Store::Set::checked>(result)) {
                k_.set = *set;
            }
        }
    }

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Runs one tick of both current loops, and returns the voltage to apply.
     *
     * @param i_ref Current asked for [A], dq: a `current_reference` of the motor's model, for a torque
     * @param i     Current read [A], dq
     * @param speed Speed of the shaft [turns/s], positive when the field turns from phase a towards phase b
     * @param v_max Longest voltage that the inverter makes [V], finite: `power::ThreePhaseVSI`'s `vmax(v_dc)`. 0 or less gives no voltage
     * @return The voltage [V], dq, no longer than @p v_max
     */
    constexpr DQ step(const DQ& i_ref, const DQ& i, T speed, T v_max) {
        if (!valid()) {
            return {};
        }
        const DQ added = feedforward(i_ref, speed);
        const DQ asked{.d = d_.step(i_ref.d, i.d) + added.d, .q = q_.step(i_ref.q, i.q) + added.q};

        const T room = damp::max(v_max, T{0});
        const T v_d = damp::clamp(asked.d, -room, room);
        const T rest = detail::circle_rest(room, v_d);
        const T v_q = damp::clamp(asked.q, -rest, rest);
        d_.back_calculate(v_d, added.d);
        q_.back_calculate(v_q, added.q);
        command_ = {.d = v_d, .q = v_q};
        saturated_ = damp::abs(asked.d) > room || damp::abs(asked.q) > rest;
        return command_;
    }

    /**
     * @brief Replaces `step` while another source drives the motor, such as an open-loop start: the next `step` goes on from its voltage.
     *
     * @param v     Voltage that it applied [V], dq
     * @param i_ref Current that the next step is to hold [A], dq
     * @param i     Current read [A], dq
     * @param speed Speed of the shaft [turns/s]
     */
    constexpr void track(const DQ& v, const DQ& i_ref, const DQ& i, T speed) {
        if (!valid()) {
            return;
        }
        const DQ added = feedforward(i_ref, speed);
        d_.track(v.d - added.d, i_ref.d, i.d);
        q_.track(v.q - added.q, i_ref.q, i.q);
        command_ = v;
        saturated_ = false;
    }

    /** @brief Returns the last voltage [V], dq. */
    [[nodiscard]] constexpr const DQ& last_command() const { return command_; }

    /** @brief Returns whether `v_max` cut the last voltage. */
    [[nodiscard]] constexpr bool saturated() const { return saturated_; }

    // ---- state --------------------------------------------------------------------------

    /** @brief Empties both axes' integrals. */
    constexpr void reset() {
        d_.reset();
        q_.reset();
        command_ = {};
        saturated_ = false;
    }

    /** @brief Returns true when the regulator was built from a successful design. */
    [[nodiscard]] constexpr bool valid() const { return valid_ && d_.valid() && q_.valid(); }

    /** @brief Returns the period that the design was made for [s]. */
    [[nodiscard]] constexpr T sample_time() const { return k_->Ts; }

    /** @brief Returns the d axis's PI. */
    [[nodiscard]] constexpr const DAxis& d_axis() const { return d_; }

    /** @brief Returns the q axis's PI. */
    [[nodiscard]] constexpr const QAxis& q_axis() const { return q_; }

    // ---- gains --------------------------------------------------------------------------

    /**
     * @brief Installs another design, in any scalar, with the integrals kept: for a motor whose R, L, or λ was measured again, or another bandwidth.
     *
     * @return False, with nothing changed, for a failed design, one for another `sample_time()`, or one that this scalar cannot hold
     * @note One context owns a law: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename U>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::FOCResult<U>& result) {
        const auto design = damp::as<T>(result);
        const auto set = detail::foc_set<Store::Set::checked>(design);
        if (!design.success || !set) {
            return false;
        }
        if (!valid()) {
            *this = FOController{design};
            return valid();
        }
        DAxis d = d_; // both axes or neither
        QAxis q = q_;
        if (!d.set_gains(design.d) || !q.set_gains(design.q)) {
            return false;
        }
        d_ = d;
        q_ = q;
        k_.set = *set;
        return true;
    }

private:
    /** @brief The voltages that the speed adds at the current asked for. */
    [[nodiscard]] constexpr DQ feedforward(const DQ& i_ref, T speed) const {
        return {.d = -(speed * k_->cross_d * i_ref.q), .q = speed * ((k_->cross_q * i_ref.d) + k_->back_emf)};
    }
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<typename T>
FOController(const design::FOCResult<T>&) -> FOController<T>;

} // namespace motor

namespace detail {

/** @brief A design of two current loops deploys as motor::FOController, each axis's PI a part. */
template<typename U>
struct law_family<design::FOCResult<U>> : gain_set_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = damp::motor::FOController<T, Gains>; ///< The runtime on a gain store
    /** @brief The design's set. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        return foc_set<Checked::where_declared>(damp::as<T>(Res));
    }
    /** @brief Each axis's PI: d, then q. */
    template<size_t I>
        requires(I < 2)
    [[nodiscard]] static constexpr auto part(const design::FOCResult<U>& result) { return (I == 0) ? result.d : result.q; }
};

} // namespace detail

} // namespace damp
