// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file flux_observer.hpp
 * @brief Finds a synchronous motor's angle and speed from its voltages and currents, without a sensor on the shaft: design::flux_observer → motor::FluxObserver.
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/law.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/update_status.hpp" // IWYU pragma: export
#include "damp/filters/pll.hpp"
#include "damp/law.hpp" // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/math/transforms.hpp" // IWYU pragma: export
#include "damp/math/turns.hpp"      // IWYU pragma: export
#include "damp/motor/detail/weakening.hpp"
#include "damp/motor/pmsm.hpp" // IWYU pragma: export

namespace damp {

namespace design {

/**
 * @struct FluxObserverSpec
 * @brief Sets how fast a flux observer corrects its flux, and how fast the loop behind it follows the flux's angle.
 *
 * Pass it to `design::flux_observer`. `motor::FluxObserver::gains()` and `set_gains()` read and change it at run time.
 */
template<typename T = double>
struct FluxObserverSpec {
    T                        flux_bandwidth{};    ///< Rate g at which the estimated flux returns to its known length [rad/s], finite and > 0
    damp::type_identity_t<T> omega_n{};           ///< Natural frequency ωn of the loop that follows the flux's angle [rad/s], finite and > 0
    damp::type_identity_t<T> damping_ratio{T{1}}; ///< Damping ratio ζ of that loop, finite and > 0 (default 1)

    /** @brief The same spec in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr FluxObserverSpec<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Holds the design of a flux observer: its spec, the motor it is for, its period, the loop that follows the flux's angle,
 *        and whether and why it failed.
 */
template<typename T = double>
struct [[nodiscard]] FluxObserverResult {
    FluxObserverSpec<T>       gains{};   ///< The bandwidth of the flux, and the natural frequency and damping of the angle's loop
    damp::motor::PMSMModel<T> motor{};   ///< The motor: its R, L_d, L_q, λ, and pole pairs are read
    T                         Ts{};      ///< Period of the tick [s]
    PLLResult<T, ThreePhase>  tracker{}; ///< The phase-locked loop on the flux, about 0 Hz and up to half the sample rate either way

    bool         success{false};                          ///< True when status == DesignStatus::ok
    DesignStatus status{DesignStatus::invalid_parameter}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    constexpr FluxObserverResult<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

} // namespace design

namespace detail {

/** @brief A flux observer's spec and what its tick reads: the members it holds, or the constants of a `constexpr` design's Law<kRes, T>. */
template<typename T, Checked C = Checked::at_run_time>
struct FluxObserverSet {
    static constexpr Checked checked = C; ///< Where its design is checked: where_declared for a `constexpr` design's Law, whose valid() is true

    design::FluxObserverSpec<T> gains{}; ///< The spec
    damp::motor::PMSMModel<T>   motor{}; ///< The motor

    T Ts{};             ///< [s] The period
    T drop{};           ///< [Ω·s] R·Ts/2: what each of a period's two currents takes of the flux
    T pull{};           ///< 1 − e^(−g·Ts): the share of the error in the flux's length that a tick takes out
    T per_pole_pair{1}; ///< 1/p: the shaft's share of the electrical frequency
};

/** @brief The set of a spec on a motor at @p Ts, or nullopt for a value the design refuses as invalid_parameter. */
template<Checked C = Checked::at_run_time, typename T>
[[nodiscard]] constexpr damp::optional<FluxObserverSet<T, C>> flux_observer_set(const design::FluxObserverSpec<T>& spec, const damp::motor::PMSMModel<T>& motor, T Ts) {
    const T    x = spec.flux_bandwidth * Ts;
    const bool motor_known = damp::finite_non_negative(motor.R) && damp::finite_positive(motor.Ld) && damp::finite_positive(motor.Lq)
                          && damp::finite_positive(motor.lambda) && motor.pole_pairs > 0;
    if (!motor_known || !damp::finite_positive(spec.flux_bandwidth) || !damp::finite_positive(x)) {
        return damp::nullopt;
    }
    return FluxObserverSet<T, C>{
        .gains = spec,
        .motor = motor,
        .Ts = Ts,
        .drop = motor.R * Ts / T{2},
        .pull = x * one_minus_exp_neg_over_x(x),
        .per_pole_pair = T{1} / static_cast<T>(motor.pole_pairs),
    };
}

} // namespace detail

namespace design {

namespace detail {
using ::damp::detail::flux_observer_set; ///< The observer's set under the designs' own detail: design::flux_observer refuses what the runtime's set_gains does
} // namespace detail

/**
 * @brief Designs an observer that finds a synchronous motor's electrical angle and speed from its voltages and currents.
 *
 * Designs a flux observer, for field-oriented control without an encoder. It integrates the voltage that the windings see into the
 * flux of the magnets, whose direction is the rotor's d axis, and corrects that flux to its known length. A phase-locked loop, a
 * `design::pll` about 0 Hz, follows its angle and gives the speed, in either direction.
 *
 * Deploy the result as `Law<kRes, T>`, or as `motor::FluxObserver observer{res.as<float>()}` to change its gains or its motor at run time.
 *
 * @code
 * constexpr double kTs = 1e-4;
 * constexpr motor::PMSMModel kMotor{.R = 0.1, .Ld = 0.2e-3, .Lq = 0.5e-3, .lambda = 0.01, .pole_pairs = 4};
 * constexpr auto kObserver = design::flux_observer(kMotor, kTs, {.flux_bandwidth = 300.0, .omega_n = 400.0});
 * static constinit Law<kObserver, float> observer;
 * // each tick: const auto theta = observer.step(v_ab, i_ab); // v_ab as applied since the last tick
 * @endcode
 *
 * While the motor turns, the errors of the model move the angle by about these amounts, with ω the electrical speed and g the `.flux_bandwidth`:
 *
 * | What is wrong | The angle's error [rad] |
 * | --- | --- |
 * | The voltage along q by ΔV: ΔR·i_q for a resistance off by ΔR, and 4/π of the voltage that the dead time takes of a leg | (g/ω)·ΔV/(ωλ) |
 * | The flux λ by Δλ | (g/ω)·Δλ/λ |
 * | The voltage, taken a period too late | ω·Ts |
 *
 * Choose g no higher than the lowest electrical speed the observer has to work at. At ω = g it holds the angle with a voltage that is
 * wrong by a fifth of the back-EMF ωλ, or a λ that is wrong by 30 %. With errors of half of them it loses the angle, if the resistance or
 * λ is too high while the motor drives. A lower g takes longer to find the angle, about 9/g at ω above g/2 and 4.6·g/ω² below it, and lets
 * more of a constant offset in the readings through.
 *
 * It needs the motor to turn, since only the back-EMF shows the angle. At standstill an error ΔV of the voltage turns the angle away
 * at ΔV/λ rad/s, and nothing corrects it, so a start needs another source of the angle. A reversal passes through the same speeds.
 * Compensate the dead time (`power::DeadTime`), and have the resistance right, before you rely on one. In simulation, a motor with
 * λ = 0.01 Wb reversed under a load of 6.7 A at 30 turns/s²:
 *
 * | The voltage | What the reversal did to the angle |
 * | --- | --- |
 * | Dead time compensated, R right | Kept it within 2° |
 * | Dead time of 0.24 V a leg, not compensated | Lost it by half a turn, and found it again as the speed rose |
 * | Dead time compensated, R 20 % too low | The same |
 * | Dead time compensated, R 20 % too high | Moved it by 50°. With a load that drives the shaft, the reversal stalled, with the angle 70° off |
 *
 * Without a load the current is too small for its sign to be known, and a reversal slower than about 30 turns/s² lost the angle with the
 * compensation too.
 *
 * A salient motor is covered with its L_d and L_q. Under a torque it then has a lowest speed of its own,
 * @f$ |\omega| > g\,|L_d - L_q|\,|i_q| / (\lambda + (L_d - L_q)\,i_d) @f$, below which the angle runs away while driving.
 *
 * @param motor Motor to observe: its R, L_d, L_q, λ, and pole pairs are read.
 * @param Ts    Period of the tick, the current loop's [s], finite and positive.
 * @param spec  Bandwidth of the flux's correction, and natural frequency and damping ratio of the loop that follows its angle.
 * @return Design result (@ref FluxObserverResult) holding the spec, the motor, the phase-locked loop's design, and status.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: an entry of the spec is not finite and positive, or its pair of poles oscillates at or above the Nyquist
 *   frequency; or the motor has an L_d, an L_q, or a λ that is not positive, a negative R, or no pole pairs. So a synchronous reluctance
 *   motor is refused, whose λ is 0: its flux along d is the current's alone, (L_d − L_q)·i_d, and has no length that the observer knows
 *   without the angle it is after.
 *
 * @par Algorithm
 * With @f$ \psi @f$ the flux along d, in the stator's αβ frame,
 * @f[
 *   \dot\psi = v - R\,i - L_q\,\frac{di}{dt} + \frac{g}{2}\Big(1 - \frac{|\psi|^2}{\lambda_a^2}\Big)\psi, \qquad \lambda_a = \lambda + (L_d - L_q)\,i_d .
 * @f]
 * For @f$ L_d = L_q @f$ this is the observer of Lee et al., whose gain is @f$ \gamma = g/\lambda^2 @f$. Those equations do not carry over to a salient
 * motor, whose windings' flux less @f$ L\,i @f$ has a part along q for @f$ L = L_d @f$, and a length that is not λ for @f$ L = L_q @f$. Less
 * @f$ L_q\,i @f$ it is Boldea's active flux, @f$ (\lambda + (L_d - L_q)\,i_d) @f$ along d at any current. That is the length used here, with @f$ i_d @f$ the
 * current's part along the estimated flux. The voltage is constant over a period, the current is taken by the trapezoidal rule, and the
 * correction alone is solved in closed form, so that no gain is too high for `Ts`.
 * In the rotor's frame the error of the flux has the characteristic polynomial @f$ s^2 + g s + \omega^2 @f$: nothing corrects it along q at standstill.
 *
 * @see "Sensorless Control of Surface-Mount Permanent-Magnet Synchronous Motors Based on a Nonlinear Observer" (Lee, Hong, Nam,
 *      Ortega, Praly & Astolfi, 2010), IEEE Trans. Power Electron. 25(2), https://doi.org/10.1109/TPEL.2009.2025276
 * @see "Active Flux Concept for Motion-Sensorless Unified AC Drives" (Boldea, Paicu & Andreescu, 2008), IEEE Trans. Power Electron. 23(5),
 *      https://doi.org/10.1109/TPEL.2008.2002394
 * @see "A Globally Exponentially Stable Position Observer for Interior Permanent Magnet Synchronous Motors" (Ortega, Yi, Vukosavić,
 *      Nam & Choi, 2020), eqs. (3) and (5) to (7), https://arxiv.org/abs/1905.00833, which restates both
 */
template<typename T>
    requires damp::floating_point<T>
constexpr FluxObserverResult<T> flux_observer(const damp::motor::PMSMModel<T>& motor, damp::type_identity_t<T> Ts, const damp::type_identity_t<FluxObserverSpec<T>>& spec) {
    using Result = FluxObserverResult<T>;
    if (!damp::finite_positive(Ts)) {
        return detail::refused<Result>(DesignStatus::invalid_sample_time);
    }
    const T    nyquist = T{1} / (T{2} * Ts);
    const auto tracker = design::pll(
        PLLSpec<T>{.frequency = T{0}, .omega_n = spec.omega_n, .damping_ratio = spec.damping_ratio}, Ts, FrequencyLimits<T>{.lower = -nyquist, .upper = nyquist}
    );
    if (!tracker.success || !detail::flux_observer_set(spec, motor, Ts)) {
        return detail::refused<Result>(DesignStatus::invalid_parameter);
    }
    Result out{.gains = spec, .motor = motor, .Ts = Ts, .tracker = tracker};
    return detail::set_status(out, DesignStatus::ok);
}

} // namespace design

namespace motor {

namespace detail {

using ::damp::detail::Checked;           ///< Where a runtime's design is checked, named once in the motor pack
using ::damp::detail::correct_estimate;  ///< The fence around a measurement update, the same
using ::damp::detail::design_runs;       ///< Whether a runtime starts on its design, the same
using ::damp::detail::flux_observer_set; ///< What a flux observer's tick reads, the same
using ::damp::detail::FluxObserverSet;   ///< Its type, the same
using ::damp::detail::gain_store_t;      ///< A runtime's gain store, the same
using ::damp::detail::Validity;          ///< Whether a runtime has a design to run, the same

} // namespace detail

/**
 * @brief Finds a synchronous motor's angle and speed from its voltages and currents, each tick of the current loop.
 *
 * Build it from `design::flux_observer`, or as `Law<kRes, T>` of a `constexpr` one. Once per period give `step` the voltage that the
 * inverter applied over the period that ends now, and the currents read now, both in αβ. It returns the electrical angle of this
 * moment, a `TurnPhase`, which the Park transforms take as it is.
 *
 * @code
 * constexpr double kTs = 1e-4;
 * constexpr motor::PMSMModel kMotor{.R = 0.1, .Ld = 0.2e-3, .Lq = 0.5e-3, .lambda = 0.01, .pole_pairs = 4};
 * constexpr auto kObserver = design::flux_observer(kMotor, kTs, {.flux_bandwidth = 300.0, .omega_n = 400.0});
 * static constinit Law<kObserver, float> observer;
 * // each tick, with v_ab the voltage that was applied since the last one:
 * const TurnPhase<float> theta = observer.step(v_ab, clarke_transform(i_abc));
 * const auto             i_dq = clarke_park_transform(i_abc, theta);
 * const float            speed = observer.speed(); // turns/s of the shaft
 * @endcode
 *
 * | Member | What it is |
 * | --- | --- |
 * | `step(v, i)` | One tick; returns the electrical angle |
 * | `phase()`, `phase_after(dt)` | The electrical angle at the last tick, and dt [s] after it, for a command applied then |
 * | `speed()` | The shaft's speed [turns/s], negative when it turns from phase a to c |
 * | `flux()` | The estimated flux [Wb], αβ: of the magnets, and on a salient motor of the reluctance's share beside them |
 * | `reset()`, `reset(theta, speed, i)` | Starts over at standstill and angle 0, or where the motor is known to be |
 * | `gains()`, `set_gains(spec)`, `set_gains(res)` | The spec; another one, or a design for another motor, with the estimate kept |
 * | `valid()`, `last_status()`, `sample_time()` | Whether its design runs, what the last tick did with its readings, and the period [s] |
 *
 * It knows the angle only while the motor turns. design::flux_observer's page has the lowest speed, and what moves the angle.
 *
 * @tparam T     Scalar type, float or double
 * @tparam Gains Where the gains live: void, the default, for members, or the constants of a `constexpr` design's Law<kRes, T>
 */
template<typename T = float, typename Gains = void>
class FluxObserver {
    using Store = detail::gain_store_t<Gains, detail::FluxObserverSet<T>>; ///< The gains' storage
    static constexpr bool kHeld = !Store::constant;                        ///< The gains are members: set_gains changes them

    using Tracker = Store::template sub<0, ThreePhasePLL<T>>; ///< The phase-locked loop, on the observer's spelling

    // ---- members ------------------------------------------------------------------------

    [[no_unique_address]] Store k_{}; ///< The spec, the motor, and what the tick reads: members, or no storage on a `constexpr` design's Law<kRes, T>

    Tracker      pll_{};                         ///< θ̂ and f̂, from the flux's angle
    AlphaBeta<T> flux_{};                        ///< [Wb] the magnets' flux, and the reluctance's share (L_d − L_q)·i_d along it
    AlphaBeta<T> current_{};                     ///< [A] the last tick's current
    UpdateStatus last_status_{UpdateStatus::ok}; ///< What the last step did with its readings

    /** @brief Built from a successful design; always true, in no storage, on a `constexpr` design's Law and ::Tunable. */
    [[no_unique_address]] detail::Validity<Store::Set::checked> valid_{false};

public:
    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs an observer with no design, which is not `valid()` until it is assigned one. */
    constexpr FluxObserver() = default;

    /** @brief Constructs the observer from a design in another scalar. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr FluxObserver(const design::FluxObserverResult<U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : FluxObserver(damp::as<T>(result)) {}

    /** @brief Constructs the observer from its design, at standstill and electrical angle 0. A failed design does not compile when constant-evaluated. */
    constexpr FluxObserver(const design::FluxObserverResult<T>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : pll_(result.tracker),
          flux_{.alpha = result.motor.lambda},
          valid_(detail::design_runs(result.success, result.status, detail::flux_observer_set(result.gains, result.motor, result.Ts).has_value())) {
        if constexpr (kHeld) {
            if (const auto set = detail::flux_observer_set<Store::Set::checked>(result.gains, result.motor, result.Ts)) {
                k_.set = *set;
            }
        }
    }

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Takes one period's voltage and the current at its end, and returns the electrical angle at this moment.
     *
     * A reading that is not finite is refused (`last_status()`): the flux and the angle go on turning at the last speed. On an
     * observer that is not `valid()` nothing changes.
     *
     * @param v Voltage that the inverter applied since the last step [V], the mean over the period, αβ. A command that the PWM
     *          applies a period late is the command of the step before
     * @param i Current at this step [A], αβ
     */
    constexpr TurnPhase<T> step(const AlphaBeta<T>& v, const AlphaBeta<T>& i) {
        const bool finite = damp::isfinite(v.alpha) && damp::isfinite(v.beta) && damp::isfinite(i.alpha) && damp::isfinite(i.beta);
        last_status_ = (valid() && finite) ? UpdateStatus::ok : UpdateStatus::refused;
        if (!valid()) {
            return phase();
        }
        if (finite) {
            detail::correct_estimate(flux_, [this, v, i](AlphaBeta<T>& flux) { take(flux, v, i); });
        } else {
            turn();
        }
        return pll_.step(flux_);
    }

    // ---- the estimate -------------------------------------------------------------------

    /** @brief Returns the electrical angle at the last step. */
    [[nodiscard]] constexpr TurnPhase<T> phase() const { return pll_.phase(); }

    /** @brief Returns the electrical angle @p dt [s] after the last step, at the estimated speed, for a voltage that the PWM applies then. */
    [[nodiscard]] constexpr TurnPhase<T> phase_after(T dt) const { return pll_.phase_after(dt); }

    /** @brief Returns the shaft's speed [turns/s], positive when the field turns from phase a towards phase b. */
    [[nodiscard]] constexpr T speed() const { return pll_.frequency() * k_->per_pole_pair; }

    /** @brief Returns the estimated flux along the rotor's d axis [Wb], αβ: λ long without saliency, and λ + (L_d − L_q)·i_d with it. */
    [[nodiscard]] constexpr AlphaBeta<T> flux() const { return flux_; }

    // ---- state --------------------------------------------------------------------------

    /** @brief Starts over at standstill and electrical angle 0, without current. */
    constexpr void reset() { static_cast<void>(reset(TurnPhase<T>{}, T{0})); } // an observer that is not valid() has nothing to reset

    /**
     * @brief Starts over where the motor is known to be, such as at the end of an open-loop start.
     *
     * @param theta Electrical angle at the step before the next one
     * @param speed Speed of the shaft [turns/s]
     * @param i     Current at that step [A], αβ: 0 with the inverter off
     * @return False, with nothing changed, on an observer that is not `valid()`, for a value that is not finite, or for a speed past half the
     *         sample rate
     */
    [[nodiscard]] constexpr bool reset(TurnPhase<T> theta, T speed, const AlphaBeta<T>& i = {}) {
        if (!valid() || !damp::isfinite(i.alpha) || !damp::isfinite(i.beta) || !pll_.reset(theta, speed * static_cast<T>(k_->motor.pole_pairs))) {
            return false;
        }
        const auto along = sincos_turns(theta);
        const T    l = length((i.alpha * along.cos) + (i.beta * along.sin));
        flux_ = {l * along.cos, l * along.sin};
        current_ = i;
        last_status_ = UpdateStatus::ok;
        return true;
    }

    /** @brief Returns true when the observer was built from a successful design. */
    [[nodiscard]] constexpr bool valid() const { return valid_ && pll_.valid(); }

    /** @brief Returns whether the last step took its readings (`ok`) or refused them (`refused`). */
    constexpr UpdateStatus last_status() const { return last_status_; }

    // ---- gains --------------------------------------------------------------------------

    /** @brief Returns the spec in force. */
    [[nodiscard]] constexpr design::FluxObserverSpec<T> gains() const { return k_->gains; }

    /**
     * @brief Changes the spec, with the estimate kept.
     *
     * @return False, with nothing changed, on an observer that is not `valid()`, or for a spec that `design::flux_observer` would refuse
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_gains(const design::FluxObserverSpec<T>& spec)
        requires kHeld
    {
        const auto set = detail::flux_observer_set<Store::Set::checked>(spec, k_->motor, k_->Ts);
        if (!valid() || !set || !pll_.set_gains(design::PLLSpec<T>{.frequency = T{0}, .omega_n = spec.omega_n, .damping_ratio = spec.damping_ratio})) {
            return false;
        }
        k_.set = *set;
        return true;
    }

    /**
     * @brief Installs another design, in any scalar, with the estimate kept: for a motor whose resistance or flux was measured again, for example.
     *
     * An observer that is not `valid()` starts on the design instead.
     *
     * @return False, with nothing changed, for a failed design, one for another `sample_time()`, or one that this scalar cannot hold
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename U>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::FluxObserverResult<U>& result) {
        const auto design = damp::as<T>(result);
        const auto set = detail::flux_observer_set<Store::Set::checked>(design.gains, design.motor, design.Ts);
        if (!design.success || !set) {
            return false;
        }
        if (!valid()) {
            *this = FluxObserver{design};
            return valid();
        }
        if (design.Ts != sample_time() || !pll_.set_gains(design.tracker)) {
            return false;
        }
        k_.set = *set;
        return true;
    }

    /** @brief Returns the period that the design was made for [s]. */
    [[nodiscard]] constexpr T sample_time() const { return k_->Ts; }

private:
    // ---- the tick -----------------------------------------------------------------------

    /** @brief One period of the flux's model on the readings, and the correction of its length. */
    constexpr void take(AlphaBeta<T>& flux, const AlphaBeta<T>& v, const AlphaBeta<T>& i) {
        // The windings' flux moves by the voltage less the resistance's drop. L_q·i of it is the current's own, and the rest lies along d
        const T before = k_->motor.Lq - k_->drop;
        const T now = k_->motor.Lq + k_->drop;
        flux.alpha += ((k_->Ts * v.alpha) - (now * i.alpha)) + (before * current_.alpha);
        flux.beta += ((k_->Ts * v.beta) - (now * i.beta)) + (before * current_.beta);
        current_ = i;

        // l' = (g/2)·l·(1 − l²/l_ref²) over the period, in closed form, so that no step is too long for it
        const T squared = (flux.alpha * flux.alpha) + (flux.beta * flux.beta);
        const T inner = (i.alpha * flux.alpha) + (i.beta * flux.beta);
        const T ref = length(inner / damp::max(damp::sqrt(squared), damp::numeric_limits<T>::min()));
        flux = flux * (ref / damp::sqrt((ref * ref) + (k_->pull * (squared - (ref * ref)))));
    }

    /** @brief The length of the flux at the current i_d [Wb]: λ + (L_d − L_q)·i_d, and λ/2 at least, for a start so wrong that i_d has the other sign. */
    [[nodiscard]] constexpr T length(T i_d) const {
        const auto& m = k_->motor;
        return damp::max(m.lambda + ((m.Ld - m.Lq) * i_d), m.lambda / T{2});
    }

    /** @brief A tick without readings: the flux and the current go on by the angle that the speed turns in a period. */
    constexpr void turn() {
        const auto by = sincos_turns(TurnPhase<T>{} + TurnStep{pll_.frequency() * k_->Ts});
        flux_ = inverse_park_transform(DirectQuadrature<T>{flux_.alpha, flux_.beta}, by);
        current_ = inverse_park_transform(DirectQuadrature<T>{current_.alpha, current_.beta}, by);
    }
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<typename T>
FluxObserver(const design::FluxObserverResult<T>&) -> FluxObserver<T>;

} // namespace motor

namespace detail {

/** @brief A flux observer's design deploys as motor::FluxObserver, its phase-locked loop the part. */
template<typename U>
struct law_family<design::FluxObserverResult<U>> : gain_set_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = damp::motor::FluxObserver<T, Gains>; ///< The runtime on a gain store
    /** @brief The design's set. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        const auto d = damp::as<T>(Res);
        return flux_observer_set<Checked::where_declared>(d.gains, d.motor, d.Ts);
    }
    /** @brief The phase-locked loop's design. */
    template<size_t I>
        requires(I == 0)
    [[nodiscard]] static constexpr auto part(const design::FluxObserverResult<U>& result) { return result.tracker; }
};

} // namespace detail

} // namespace damp
