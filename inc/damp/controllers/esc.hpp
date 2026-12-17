// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file esc.hpp
 * @brief Extremum-seeking control (ESC) — model-free real-time optimization of a
 *        measured objective by dither-and-demodulate gradient estimation.
 *
 * ESC drives an input û toward the extremum of an *unknown* input→objective map
 * J(u) using only the measured J — no model, no derivative. It adds a small
 * sinusoidal dither, correlates the resulting objective ripple with that dither
 * to estimate the local gradient, and integrates the gradient to climb (or
 * descend) the map. It is exactly the principled form of "perturb and observe":
 *
 *     u    = û + a·sin(ωt)                 // perturbed input
 *     J    = objective(u)                  // measured (plant + map)
 *     ξ    = HPF(J) · sin(ωt − φ)          // demodulated gradient estimate
 *     û̇    = ±k·LPF(ξ)                      // integrate (+ maximize, − minimize)
 *
 * The high-pass removes the operating-point DC so only the dither-induced ripple
 * remains; multiplying by the dither and averaging (the low-pass) yields a signal
 * whose mean is ∝ ∂J/∂u·a/2. Frequency separation makes it work: the dither ω is
 * fast, the high-pass corner sits below ω, and the integrator (gain k) is slow.
 *
 * Targets: PV/wind MPPT under changing irradiance, thermal/drivetrain efficiency
 * optimization, source seeking, online auto-tuning. Allocation-free, constexpr.
 *
 * @see Y. Tan, D. Nešić, I. Mareels, "On non-local stability properties of
 *      extremum seeking control," Automatica, 2006; K. B. Ariyur & M. Krstić,
 *      "Real-Time Optimization by Extremum-Seeking Control," Wiley, 2003.
 * @see Y. Tan et al., "Extremum seeking control for discrete-time systems," IEEE
 *      TAC, 2002, https://doi.org/10.1109/9.983370
 */


#include "damp/backend.hpp"
#include "damp/controllers/detail/esc_gains.hpp"
#include "damp/controllers/detail/siso_command.hpp" // IWYU pragma: export (limits() returns its limits types)
#include "damp/controllers/law.hpp"                 // IWYU pragma: export
#include "damp/design/actuator_limits.hpp"          // IWYU pragma: export
#include "damp/design/detail/siso_actuator_limits.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"      // damp::sin/cos, damp::clamp, numbers
#include "damp/toolbox/bounds.hpp" // Bounds

namespace damp {

/** @brief Whether ESC climbs to a maximum or descends to a minimum of the objective. */
enum class ExtremumType {
    Maximize,
    Minimize
};

namespace design {

/**
 * @brief Specifies an extremum-seeking controller's dither, adaptation gain, and filter corner
 *        frequencies; Ts is passed beside it.
 *
 * `design::esc` and `design::esc_mppt` take it, with every frequency in rad/s:
 * `design::esc({.dither_amplitude = 0.05, .dither_omega = 2.0 * pi * 40.0, .gain = 60.0, .lp_omega = 2.0 * pi * 8.0}, Ts)`.
 * The result holds `ESCGains`, a separate type, which the runtime retunes. The limits are options of
 * the design, not fields of the spec.
 *
 * `dither_amplitude`, `dither_omega`, and `gain` have no usable default: a design with one of them
 * left at 0 is refused with `DesignStatus::invalid_parameter`.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct ESCSpec {
    T            dither_amplitude{};           ///< Dither amplitude a [units of u], > 0
    T            dither_omega{};               ///< Dither frequency ω [rad/s], > 0, with at least 8 samples per period (ω·Ts ≤ π/4)
    T            gain{};                       ///< Adaptation (integrator) gain k, > 0
    ExtremumType type{ExtremumType::Maximize}; ///< Search direction: Maximize (default) or Minimize
    T            hp_omega{T{0}};               ///< High-pass corner frequency [rad/s], ≥ 0, below dither_omega; 0 (default) selects dither_omega / 5
    T            lp_omega{T{0}};               ///< Gradient low-pass corner frequency [rad/s], ≥ 0; 0 (default) is no low-pass
    T            u_init{T{0}};                 ///< Initial operating point û₀ [units of u], finite (default 0)
    T            demod_phase{T{0}};            ///< Demodulation phase offset φ, for the plant's phase lag [rad], finite (default 0)
};

/**
 * @struct ESCLimits
 * @brief The limits of an extremum-seeking law: on the input it applies, û + dither, and on its
 *        operating point û.
 *
 * Unbounded by default. `design::esc` sets `actuator` from an `ActuatorLimits` among its options and
 * `operating_point` from an `OperatingPointLimits`. The law reads and changes both at run time with
 * `ExtremumSeekingController::limits()` and `set_limits()`.
 *
 * û stays inside both boxes. With `actuator` alone it stays inside the actuator limits, as the
 * applied input does. `operating_point` narrows it further, for example by the dither's amplitude on
 * each side, so that the dither is never clipped. Where the two boxes do not overlap, the actuator
 * limits win.
 */
template<typename T = double>
struct ESCLimits {
    Bounds<1, T> actuator{};        ///< Bounds on the applied input û + a·sin(ωt) [lower, upper]
    Bounds<1, T> operating_point{}; ///< Bounds on the operating point û, which stays inside the actuator limits as well

    /** @brief The same limits in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr ESCLimits<U> as() const {
        return detail::convert<T, U>(*this);
    }

    /** @brief Both are boxes: every end finite and no lower end above its upper one. */
    [[nodiscard]] constexpr bool valid() const { return actuator.valid() && operating_point.valid(); }
};

/**
 * @struct OperatingPointLimits
 * @brief Bounds an extremum-seeking controller's operating point û.
 *
 * Each tick clamps û into these limits and into the `ActuatorLimits`, so the search stays inside the
 * band they give. To keep the dither from being clipped, set them inside the `ActuatorLimits` by the
 * dither's amplitude a on each side: `OperatingPointLimits{.lower = {lo + a}, .upper = {hi - a}}`.
 * Where the two boxes do not overlap, the `ActuatorLimits` win.
 *
 * Without this option, a `constexpr` design's `Law` and its `::Tunable` hold no box for û, and clamp
 * it only into the `ActuatorLimits`. The `::Tunable`'s `set_limits()` refuses to add one. The
 * runtime, `Law<kRes, T>::Dense`, always holds one (`ESCLimits::operating_point`). It is unbounded
 * until `set_limits()` changes it. The design refuses an end that is NaN or ±Inf, or a lower end
 * above its upper one, with `DesignStatus::invalid_parameter`.
 */
template<size_t N = 1, typename T = double>
struct OperatingPointLimits {
    static constexpr size_t inputs = N;             ///< Number of bounded inputs (must be 1)
    using option_kind = kind::OperatingPointLimits; ///< Design option kind
    // An end left out keeps its default first entry, which detail::end_left_out reads as unbounded.
    T lower[N] = {damp::numeric_limits<T>::max()};  ///< Lower bound on operating point û [units of u]; unbounded if omitted
    T upper[N] = {-damp::numeric_limits<T>::max()}; ///< Upper bound on operating point û [units of u]; unbounded if omitted
};

/**
 * @struct ESCGains
 * @brief The gains of an extremum-seeking law: its dither, its adaptation gain and its filter
 *        corners, what the result holds and the runtime retunes (ExtremumSeekingController::gains,
 *        ExtremumSeekingController::set_gains)
 *
 * The high-pass corner is the one in force: design::esc resolves a spec's 0 to dither_omega/5,
 * and set_gains does the same.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct ESCGains {
    T dither_amplitude{}; ///< a, the dither's amplitude in input units (> 0)
    T dither_omega{};     ///< [rad/s] ω, the dither's frequency (> 0, at least 8 samples per period: ω·Ts ≤ π/4)
    T gain{};             ///< k, the adaptation (integrator) gain (> 0)
    T hp_omega{};         ///< [rad/s] The high-pass corner, below the dither (≥ 0; 0 = dither_omega/5)
    T lp_omega{};         ///< [rad/s] The gradient low-pass corner (≥ 0; 0 = no low-pass)

    /** @brief The same gains in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr ESCGains<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Extremum-seeking design result: the gains, the direction and demodulation phase, the
 *        initial operating point, the limits and T_s the runtime starts from
 *
 * Built by @ref esc from an @ref ESCSpec. The runtime computes the dither's rotation and the
 * filters' coefficients at T_s from the gains (detail::esc_gain_set).
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct [[nodiscard]] ESCResult {
    ESCGains<T>  gains{};                             ///< Dither, adaptation gain, and filter corners (with default hp_omega resolved)
    T            demod_phase{};                       ///< Demodulation phase offset φ [rad], for the plant's phase lag
    T            direction{T{1}};                     ///< Search sign: +1 to maximize, −1 to minimize
    T            u_init{};                            ///< Initial operating point û₀
    ESCLimits<T> limits{};                            ///< Initial limits on the applied input and operating point
    T            Ts{};                                ///< Fixed-rate tick sample period [s]
    bool         success{false};                      ///< True when status == DesignStatus::ok
    DesignStatus status{DesignStatus::not_converged}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr ESCResult<damp::remove_const_t<U>> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {

/**
 * @brief The options design::esc and design::esc_mppt take. An ActuatorRateLimits is refused with its
 *        own message (check_esc_options): the input is an operating point plus a dither.
 */
using esc_options = option_set<kind::ActuatorLimits, kind::OperatingPointLimits>;

/**
 * @brief The compile-time check of an extremum-seeking design's options: an ActuatorRateLimits refused
 *        with its own message, then the rest against esc_options
 *
 * The input applied is û + a·sin φ, which moves by up to a·ω·T_s a tick for the dither alone. A
 * move limit on it would clip the dither, and with it the ripple the gradient is demodulated from,
 * or never bind; the seek's own pace is the gain k (k·T_s per unit gradient a tick), and its range
 * an OperatingPointLimits.
 */
template<typename... Opts>
consteval void check_esc_options() {
    constexpr bool kRate = option_count<kind::ActuatorRateLimits, Opts...> > 0;
    static_assert(
        !kRate,
        "An extremum-seeking law's input is its operating point plus a dither, which a move limit would clip, and with it the ripple the "
        "gradient is read from: it takes no ActuatorRateLimits. Its gain k sets how fast the operating point seeks, and "
        "an OperatingPointLimits its range."
    );
    if constexpr (!kRate) {
        check_siso_options<esc_options, Opts...>(); // the rest, once a move limit is refused with its own message
    }
    if constexpr (option_count<kind::OperatingPointLimits, Opts...> > 0) {
        static_assert(option_t<kind::OperatingPointLimits, void, Opts...>::inputs == 1, "An extremum-seeking law has one operating point: OperatingPointLimits{.lower = {lo}, .upper = {hi}}, one entry at each end.");
    }
}
} // namespace detail

/**
 * @brief Designs an extremum-seeking controller from its dither, adaptation gain, and filter
 *        corners, deployed at Ts.
 *
 * Designs an extremum-seeking controller, which drives an input û toward the extremum of an unknown
 * input-to-objective map J(u). It uses only the measured J: no model and no derivative. It adds a
 * small sinusoidal dither to the input, correlates the ripple in J with that dither to estimate the
 * local gradient, and integrates the gradient to climb or descend the map. It is the principled form
 * of perturb and observe. Deploy as `Law<kRes, T>` or construct an `ExtremumSeekingController` from
 * the result.
 *
 * The scalar type follows `Ts`, so a braced spec needs no template argument. The dither must be well
 * resolved by the sample rate, not merely below Nyquist, or it cannot be demodulated cleanly. The
 * design requires at least 8 samples per dither period, @f$\omega T_s \le \pi / 4@f$. Below that the
 * gradient estimate degrades, and the separation of the high-pass corner, the dither and Nyquist is
 * lost.
 *
 * An option other than one `ActuatorLimits` and one `OperatingPointLimits`, each on one input, does
 * not compile. An `ActuatorRateLimits` is refused with its own message. The applied input
 * @f$\hat u + a\sin(\omega t)@f$ moves by up to @f$a\omega T_s@f$ a tick for the dither alone, so a rate
 * limit would clip the dither, and with it the ripple the gradient is read from. The gain `k` sets
 * how fast the operating point seeks, and an `OperatingPointLimits` sets its range.
 *
 * @code
 * constexpr double kTs = 1e-4;
 * constexpr auto kMppt = design::esc({.dither_amplitude = 0.02, .dither_omega = 628.0, .gain = 200.0, .u_init = 0.5}, kTs,
 *                                    design::ActuatorLimits{.lower = {0.2}, .upper = {0.8}});
 * static constinit Law<kMppt, float> mppt; // each tick: u = mppt.step(J);
 * @endcode
 *
 * @param spec Dither amplitude a and frequency ω, adaptation gain k, search direction, filter corners, initial operating point û₀, and demodulation phase φ.
 * @param Ts Controller sample period [s], finite and positive.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Design result (@ref ESCResult) holding the resolved gains, search direction, demodulation
 *         phase, initial operating point, initial limits, and sample period Ts.
 *
 * @par Options
 * - `ActuatorLimits`: clamps the input `step()` returns, û plus the dither. The operating point û,
 *   the law's memory, stays inside them too.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: a spec field is out of domain, a limit is not a box (an end not finite, or
 *   `lower > upper`), the dither has fewer than 8 samples per period, or a coefficient overflows at
 *   `Ts`.
 *
 * @par Algorithm
 * @f[
 *   u = \hat u + a\sin(\omega t),\qquad
 *   \xi = \mathrm{HPF}(J)\,\sin(\omega t - \varphi),\qquad
 *   \dot{\hat u} = \pm k\,\mathrm{LPF}(\xi),
 * @f]
 * with the sign + to maximize and − to minimize. The high-pass removes the operating point's DC from
 * @f$J@f$, so only the dither's ripple remains. Multiplying that by the dither and averaging (the
 * low-pass) gives a signal whose mean is proportional to
 * @f$(\partial J / \partial u)\,(a/2)@f$. This works because the frequencies are separated: the dither
 * @f$\omega@f$ is fast, the high-pass corner is below @f$\omega@f$, and the integrator (gain
 * @f$k@f$) is slow.
 *
 * @see Y. Tan, D. Nešić, I. Mareels, "On non-local stability properties of
 *      extremum seeking control," Automatica, 2006; K. B. Ariyur & M. Krstić,
 *      "Real-Time Optimization by Extremum-Seeking Control," Wiley, 2003.
 * @see Y. Tan et al., "Extremum seeking control for discrete-time systems," IEEE
 *      TAC, 2002, https://doi.org/10.1109/9.983370
 */
template<typename T, typename... Opts>
[[nodiscard]] constexpr ESCResult<T> esc(const ESCSpec<T>& spec, T Ts, const Opts&... opts) {
    detail::check_esc_options<Opts...>();
    const ESCLimits<T> limits{.actuator = detail::siso_actuator_limits_of<T>(opts...), .operating_point = detail::siso_box_of<kind::OperatingPointLimits, T>(opts...)};
    if (!damp::finite_positive(Ts)) {
        return detail::refused<ESCResult<T>>(DesignStatus::invalid_sample_time);
    }
    const bool in_domain = damp::finite_positive(spec.dither_amplitude) && damp::finite_positive(spec.dither_omega)
                        && damp::finite_positive(spec.gain) && damp::finite_non_negative(spec.hp_omega)
                        && damp::finite_non_negative(spec.lp_omega) && damp::isfinite(spec.u_init)
                        && damp::isfinite(spec.demod_phase) && limits.valid();
    if (!in_domain) {
        return detail::refused<ESCResult<T>>(DesignStatus::invalid_parameter);
    }
    const T      omega = spec.dither_omega;
    ESCResult<T> out{
        .gains = {
            .dither_amplitude = spec.dither_amplitude,
            .dither_omega = omega,
            .gain = spec.gain,
            .hp_omega = (spec.hp_omega > T{0}) ? spec.hp_omega : omega / T{5},
            .lp_omega = spec.lp_omega,
        },
        .demod_phase = spec.demod_phase,
        .direction = (spec.type == ExtremumType::Maximize) ? T{1} : T{-1},
        .u_init = spec.u_init,
        .limits = limits,
        .Ts = Ts,
    };
    // The runtime's own check: a dither of 8 samples per period at least, and coefficients that do not overflow.
    if (!detail::esc_gain_set(out.gains, out.direction, out.demod_phase, out.u_init, Ts)) {
        return detail::refused<ESCResult<T>>(DesignStatus::invalid_parameter); // empty, as every refusal
    }
    detail::set_status(out, DesignStatus::ok);
    return out;
}

/**
 * @brief Designs an extremum-seeking controller that maximizes a measured power by perturbing the
 *        operating point (a converter's duty cycle or reference voltage), deployed at Ts.
 *
 * Designs a maximum-power-point tracker (MPPT): `design::esc` with two defaults of its own. It always
 * maximizes, so `spec.type` is ignored, and the gradient low-pass is at `dither_omega / 5` unless
 * `spec.lp_omega` sets one. Set the starting point in `spec.u_init` and the band in an
 * `ActuatorLimits`. It takes the same options as `design::esc`, and is refused in the same way.
 *
 * @param spec Dither, adaptation gain, and initial operating point, as for `design::esc`.
 * @param Ts Controller sample period [s], finite and positive.
 * @param opts Trailing options, in any order, at most one of each kind (`ActuatorLimits` and
 *             `OperatingPointLimits`).
 * @return Design result (@ref ESCResult).
 */
template<typename T, typename... Opts>
[[nodiscard]] constexpr ESCResult<T> esc_mppt(const ESCSpec<T>& spec, T Ts, const Opts&... opts) {
    ESCSpec<T> mppt = spec;
    mppt.type = ExtremumType::Maximize;
    if (damp::isfinite(mppt.lp_omega) && mppt.lp_omega == T{0}) {
        mppt.lp_omega = spec.dither_omega / T{5};
    }
    return esc(mppt, Ts, opts...);
}

} // namespace design

/**
 * @ingroup controllers
 * @brief Extremum-seeking controller runtime (model-free online optimizer).
 *
 * Usage each control tick: apply the controller's input to the plant, measure the
 * objective, and feed it back to get the next input:
 *
 * @code
 * auto esc = ExtremumSeekingController(design::esc({.dither_amplitude = 0.05, .dither_omega = 251.0, .gain = 60.0}, Ts));
 * double u = esc.input();                 // first input (= û₀)
 * for (;;) {
 *     double J = measure_objective(u);    // apply u, read the objective
 *     u = esc.step(J);                    // -> next perturbed input
 * }
 * double u_opt = esc.operating_point();   // converged operating point û
 * @endcode
 *
 * `step(J, measurement_valid)` *freezes* the estimator when the measurement is
 * flagged bad (sensor fault / transient): û and the high-/low-pass states hold
 * (the bad J never enters them) while the dither keeps running — the "freeze on
 * degraded measurement" safety behavior.
 *
 * | Member | What it is |
 * | --- | --- |
 * | step(J, valid) | one tick: the objective J measured at the last input, the next input returned |
 * | track(u) | in place of step while another source drives the plant: û starts from u |
 * | back_calculate(u_sat, u_ff) | a clamp after the law: û follows the input applied |
 * | gains(), set_gains(g) | the dither, the adaptation gain and the filter corners (design::ESCGains); change them at run time |
 * | limits(), set_limits(lim) | the applied input's and û's limits (design::ESCLimits); change them at run time |
 * | input(), operating_point(), gradient() | the input to apply; û; the filtered gradient estimate |
 * | last_command(), sample_time(), valid(), reset() | the last input; T_s; whether the design ran; back to û₀ |
 *
 * It is an optimizer, not a SISO law: it has no reference, and its tick takes the objective, so
 * its handover is track(u). While an operator or another law drives the plant at u, track(u)
 * takes the place of step: û ← u (inside the limits), and the gradient's filters restart (the
 * high-pass seeds on the next objective, the low-pass from 0), so no stale gradient moves û when
 * it resumes. The dither holds its phase. The step after it returns u plus the dither, and seeks
 * from there.
 *
 * The gains are tunable at run time, get-modify-set, and take effect at the next tick:
 * @code
 * auto g = esc.gains();
 * g.dither_amplitude = 0.01f; // a smaller ripple once converged
 * if (!esc.set_gains(g)) { }  // refused: nothing changed
 * @endcode
 *
 * @tparam T     Scalar type (float or double)
 * @tparam Gains Where the gains live: void, the default, for members (detail::ESCGainSet, settable), or the
 *               constants of a `constexpr` design's Law<kRes, T> (detail::ConstantGainSet)
 */
template<typename T = float, typename Gains = void>
class ExtremumSeekingController {
    using Store = detail::gain_store_t<Gains, detail::ESCGainSet<T>>;                                                         ///< The gains' storage
    using GainSet = Store::Set;                                                                                               ///< The set it holds: its type says which terms
    static constexpr bool                 kHeld = !Store::constant;                                                           ///< The gains are members: set_gains changes them
    static constexpr detail::ESCStructure kS = GainSet::structure;                                                            ///< The limits and the low-pass held: all on the runtime, the design's on its Law and ::Tunable
    using Fixed = detail::fixed_limits_t<Store>;                                                                              ///< void, the limits members; or the constants of the type they are (a `constexpr` design's Law)
    static constexpr bool kLimitsHeld = damp::is_same_v<Fixed, void>;                                                         ///< The limits are members: set_limits changes them
    static constexpr bool kActuatorLimit = kS.siso.actuator;                                                                  ///< The actuator limit is held: the runtime's, or a design's ActuatorLimits
    static constexpr bool kOperatingLimit = kS.operating_point;                                                               ///< û's limit is held: the runtime's, or a design's OperatingPointLimits
    using ActuatorLimit = detail::maybe<kActuatorLimit && kLimitsHeld, Bounds<1, T>, detail::OffSlot::siso_actuator>;         ///< The actuator limit, where held as a member
    using OperatingLimit = detail::maybe<kOperatingLimit && kLimitsHeld, Bounds<1, T>, detail::OffSlot::esc_operating_limit>; ///< û's limit, where held as a member
    using LowPassState = detail::maybe<kS.low_pass, T, detail::OffSlot::esc_low_pass_state>;                                  ///< The gradient low-pass's state, where the structure holds the low-pass

    template<typename, typename>
    friend class ExtremumSeekingController; // cross-precision converting ctor

public:
    constexpr ExtremumSeekingController() = default;

    /** @brief From a design result in another scalar: converts it with .as\<T\>() and builds from that. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr ExtremumSeekingController(const design::ESCResult<U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : ExtremumSeekingController(result.template as<T>()) {}

    /**
     * @brief From the design result, which carries the gains, the direction, the limits and T_s.
     *
     * A failed design, gains its runtime refuses at T_s, or limits that are not boxes are
     * ill-formed under constant evaluation; at run time they leave the controller invalid
     * (valid() false, û held).
     */
    constexpr ExtremumSeekingController(const design::ESCResult<T>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : actuator_lim_(detail::held_or_off<ActuatorLimit>(result.limits.actuator)),
          op_lim_(detail::held_or_off<OperatingLimit>(result.limits.operating_point)),
          uhat_(within(result.u_init)) {
        if (!result.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(result.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
        valid_ = result.success && admits(result.limits) && take(result.gains, result.direction, result.demod_phase, result.u_init, result.Ts);
        if (!valid_ && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(design::DesignStatus::invalid_parameter); // gains out of their domain, or a limit that is not a box
        }
        u_cmd_ = input();
    }

    /** @brief The same law, with its live state, in another scalar (or off a Law<kRes, T>'s gains, onto members). */
    template<typename U, typename G>
        requires kHeld
    constexpr explicit ExtremumSeekingController(const ExtremumSeekingController<U, G>& o)
        : actuator_lim_(detail::held_or_off<ActuatorLimit>(o.limits().actuator.template as<T>())),
          op_lim_(detail::held_or_off<OperatingLimit>(o.limits().operating_point.template as<T>())),
          uhat_(static_cast<T>(o.uhat_)),
          u_cmd_(static_cast<T>(o.u_cmd_)),
          dither_s_(static_cast<T>(o.dither_s_)),
          dither_c_(static_cast<T>(o.dither_c_)),
          hp_state_(static_cast<T>(o.hp_state_)),
          grad_state_(detail::held_or_off<LowPassState>(static_cast<T>(o.low_pass_state()))),
          gradient_(static_cast<T>(o.gradient_)),
          primed_(o.primed_) {
        valid_ = o.valid_ && admits(o.limits().template as<T>())
              && take(o.gains().template as<T>(), static_cast<T>(o.k_->direction), static_cast<T>(o.k_->demod_phase), static_cast<T>(o.k_->u_init), static_cast<T>(o.k_->Ts));
    }

    /**
     * @brief Current perturbed input to apply, û + a·sin φ.
     *
     * The *applied* command is clamped into limits().actuator: the estimate û is bounded, but
     * û + dither could otherwise ride a full dither amplitude past a hard actuator limit. Near a
     * bound this clips the perturbation asymmetrically (a small, benign gradient bias) in
     * exchange for never commanding past the limit; limits().operating_point can keep û a dither
     * amplitude inside.
     */
    [[nodiscard]] constexpr T input() const { return clamp_input(uhat_ + (k_->dither_amplitude * dither_s_)); }

    /**
     * @brief Feed back the measured objective; returns the next input to apply.
     * @param objective         Measured J at the previously applied input.
     * @param measurement_valid If false, ignore `objective`: hold û and the
     *                          filter states, advance only the dither.
     */
    [[nodiscard]] constexpr T step(T objective, bool measurement_valid = true) {
        if (!valid_) {
            return uhat_;
        }
        // A flagged sample is not evidence: keep it out of the filter states too,
        // or it reappears as a spurious gradient once measurements recover.
        if (!measurement_valid) {
            advance_dither();
            u_cmd_ = input();
            return u_cmd_;
        }
        // Seed the DC estimate to the first objective so the high-pass starts at 0
        // instead of dumping the full operating-point level through as a spurious
        // gradient on the first few ticks.
        if (!primed_) {
            hp_state_ = objective;
            primed_ = true;
        }
        // High-pass the objective: hp = J − LPF(J), removing the operating-point DC.
        const T hp = objective - hp_state_;
        hp_state_ += k_->hp_alpha * (objective - hp_state_);

        // Demodulate with the dither that produced this objective:
        // sin(φ − d) = sin φ cos d − cos φ sin d.
        const T demod = (dither_s_ * k_->demod_c) - (dither_c_ * k_->demod_s);
        const T raw_grad = hp * demod;
        if constexpr (kS.low_pass) {
            grad_state_ += k_->lp.alpha * (raw_grad - grad_state_);
            gradient_ = grad_state_;
        } else {
            gradient_ = raw_grad; // no low-pass: the demodulated gradient itself
        }

        // Integrate the gradient toward the extremum: ±k·T_s per unit gradient.
        uhat_ = within(uhat_ + (k_->k_ts * gradient_));

        // Advance the dither phase and form the next perturbed input.
        advance_dither();
        u_cmd_ = input();
        return u_cmd_;
    }

    /** @brief Not a SISO law: step(r, y) would read y as the validity flag, so it does not compile. */
    constexpr T step(T, T) = delete;

    /**
     * @brief In place of step while another source drives the plant at @p u, the input applied
     *
     * û ← @p u, inside the limits, and the gradient's filters restart: the high-pass seeds on
     * the next objective and the low-pass starts from 0, so the step after it seeks from u with no
     * stale gradient. The dither holds its phase. @p u is recorded as the last command.
     */
    constexpr void track(T u) {
        if (!valid_) {
            return;
        }
        uhat_ = within(u);
        if constexpr (kS.low_pass) {
            grad_state_ = T{0};
        }
        gradient_ = T{0};
        primed_ = false;
        u_cmd_ = u;
    }

    /**
     * @brief Record the input the plant received, @p u_sat, when a stage after this law clamped
     *        or replaced its command, and the feedforward @p u_ff added to the command before it
     *
     * The operating point moves by what the clamp cut off, û ← û + u_sat − (u + u_ff) with u the
     * input step() returned or track() recorded (last_command()), then into the limits: û stays
     * where the applied input was, less the dither, and does not integrate on behind the clamp. An
     * input applied as commanded changes nothing.
     */
    constexpr void back_calculate(T u_sat, T u_ff = T{0}) {
        const T asked = u_cmd_ + u_ff; // the command that went out, not input() recomputed: after track(u) that is u
        const T diff = u_sat - asked;
        const T tol = T{4} * eps<T>() * (damp::abs(u_sat) + damp::abs(asked));
        if (valid_ && damp::abs(diff) > tol) {
            uhat_ = within(uhat_ + diff);
        }
    }

    /** @brief The input the last step() returned, or the one track() recorded; before the first step, input(). */
    [[nodiscard]] constexpr T last_command() const { return u_cmd_; }

    /** @brief The gains in force: the design's, the high-pass corner resolved, or the last set_gains. */
    [[nodiscard]] constexpr design::ESCGains<T> gains() const {
        return design::ESCGains<T>{
            .dither_amplitude = k_->dither_amplitude,
            .dither_omega = k_->dither_omega,
            .gain = k_->gain,
            .hp_omega = k_->hp_omega,
            .lp_omega = low_pass_corner(),
        };
    }

    /**
     * @brief Change the gains at run time; the next tick uses them
     *
     * Recomputes the dither's rotation and the filters' coefficients at sample_time(), and keeps
     * the state: the operating point û, the dither's phase, and the filters' memory. û does not
     * move, so there is no jump in û. The dither continues from the phase it has, at the new
     * frequency from the next tick, and its term in the input, a·sin φ, takes the new amplitude at
     * once: the input applied steps by Δa·sin φ, at most |Δa|. The high-pass keeps its estimate of
     * the objective's level and the low-pass its gradient, which was demodulated at the old
     * amplitude and settles to the new one at the new corner; a new k scales the next step of û.
     * A high-pass corner of 0 is ω/5, as design::esc takes it. The direction, the demodulation
     * phase and û₀ are the design's.
     *
     * Refused (false, nothing changed) for an a, ω or k that is not finite and positive, a corner
     * below 0 or not finite, a dither with fewer than 8 samples per period at sample_time()
     * (ω·T_s > π/4), a coefficient that overflows, or on a `constexpr` design's ::Tunable designed
     * without a low-pass (lp_omega = 0) a corner other than 0: it holds no filter (`::Dense` takes any). A
     * `constexpr` design's Law<kRes, T>, whose gains are the type's, has none.
     * @note One context owns a law: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_gains(const design::ESCGains<T>& g)
        requires kHeld
    {
        return take(g, k_->direction, k_->demod_phase, k_->u_init, k_->Ts);
    }

    /** @brief The limits in force: the design's, or the last set_limits. */
    [[nodiscard]] constexpr design::ESCLimits<T> limits() const { return {.actuator = actuator_limits(), .operating_point = operating_limits()}; }

    /**
     * @brief Change the limits at run time; the next tick clamps into them, and û moves inside them at once
     *
     * Refused (false, nothing changed) when an end of either is NaN or ±Inf, a lower end is above
     * its upper one, or, on a `constexpr` design's Law, a limit bounds something where its design
     * gave none (an ActuatorLimits, an OperatingPointLimits): it holds no clamp for it (`::Dense`
     * takes any). Absent on a `constexpr` design's Law, whose limits are constants of the
     * type, as its gains are.
     * @note One context owns a law: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_limits(const design::ESCLimits<T>& lim)
        requires kLimitsHeld
    {
        if (!admits(lim)) {
            return false;
        }
        if constexpr (kActuatorLimit) {
            actuator_lim_ = Bounds<1, T>(lim.actuator);
        }
        if constexpr (kOperatingLimit) {
            op_lim_ = Bounds<1, T>(lim.operating_point);
        }
        uhat_ = within(uhat_);
        return true;
    }

    /** @brief The operating point û: the current estimate of the extremum's input, without the dither. */
    [[nodiscard]] constexpr T operating_point() const { return uhat_; }

    /** @brief The filtered gradient estimate the last step integrated. */
    [[nodiscard]] constexpr T gradient() const { return gradient_; }

    /** @brief [s] The tick's sample period T_s. */
    [[nodiscard]] constexpr T sample_time() const { return k_->Ts; }

    /** @brief False when default-constructed (no design: its T_s and dither are a design's, so set_gains alone does not make it run) and when built from a design it refuses: step() holds û. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /** @brief Back to û₀ (inside the limits as they stand), the dither at phase 0 and the filters cleared. */
    constexpr void reset() {
        uhat_ = within(k_->u_init);
        dither_s_ = T{0};
        dither_c_ = T{1};
        hp_state_ = T{0};
        if constexpr (kS.low_pass) {
            grad_state_ = T{0};
        }
        gradient_ = T{0};
        primed_ = false;
        u_cmd_ = input();
    }

private:
    /** @brief @p x inside the operating point's limits and the actuator limits, where held: the actuator limits win where the two do not meet. */
    [[nodiscard]] constexpr T within(T x) const {
        if constexpr (kOperatingLimit) {
            return clamp_input(operating_limits().saturate(x));
        } else {
            return clamp_input(x);
        }
    }

    /** @brief @p x clamped into the actuator limit, where held. */
    [[nodiscard]] constexpr T clamp_input(T x) const {
        if constexpr (kActuatorLimit) {
            return actuator_limits().saturate(x);
        } else {
            return x;
        }
    }

    /** @brief The actuator limits: the member, a `constexpr` design's Law's constant, or unbounded where none is held. */
    [[nodiscard]] constexpr Bounds<1, T> actuator_limits() const {
        if constexpr (!kActuatorLimit) {
            return Bounds<1, T>{};
        } else if constexpr (kLimitsHeld) {
            return actuator_lim_;
        } else {
            return Fixed::actuator;
        }
    }

    /** @brief û's limits: the member, a `constexpr` design's Law's constant, or unbounded where none is held. */
    [[nodiscard]] constexpr Bounds<1, T> operating_limits() const {
        if constexpr (!kOperatingLimit) {
            return Bounds<1, T>{};
        } else if constexpr (kLimitsHeld) {
            return op_lim_;
        } else {
            return Fixed::operating_point;
        }
    }

    /** @brief [rad/s] The gradient low-pass's corner: 0 where the structure holds none. */
    [[nodiscard]] constexpr T low_pass_corner() const {
        if constexpr (kS.low_pass) {
            return k_->lp.omega;
        } else {
            return T{0};
        }
    }

    /** @brief The gradient low-pass's state: the gradient itself where the structure holds no low-pass. */
    [[nodiscard]] constexpr T low_pass_state() const {
        if constexpr (kS.low_pass) {
            return grad_state_;
        } else {
            return gradient_;
        }
    }

    /** @brief Whether the limits @p lim fit the law: both boxes, and none bounding something where its structure leaves it out (a `constexpr` design's Law). */
    [[nodiscard]] static constexpr bool admits(const design::ESCLimits<T>& lim) {
        return lim.valid() && (kActuatorLimit || !detail::bounds_anything(lim.actuator)) && (kOperatingLimit || !detail::bounds_anything(lim.operating_point));
    }

    /**
     * @brief Store the gains @p g with the design's @p direction, @p demod_phase and @p u_init at
     *        the period @p Ts when they are in their domain; nothing changed otherwise. On a
     *        `constexpr` design's Law<kRes, T>, whose gains are the type's, whether they are.
     */
    [[nodiscard]] constexpr bool take(const design::ESCGains<T>& g, T direction, T demod_phase, T u_init, T Ts) {
        if constexpr (kHeld) {
            const auto set = detail::esc_gain_set<kS>(g, direction, demod_phase, u_init, Ts);
            if (!set) {
                return false;
            }
            k_.set = *set;
            return true;
        } else {
            static_cast<void>(g);
            static_cast<void>(direction);
            static_cast<void>(demod_phase);
            static_cast<void>(u_init);
            static_cast<void>(Ts);
            return Store::ok; // checked once, when the type was formed: no trigonometry at start-up
        }
    }

    // The dither phase φ advances by a fixed ωTs each tick, so it is carried as a unit phasor
    // (sin φ, cos φ) rotated by cos/sin(ωTs), computed when the gains are set: the tick path needs
    // no trig and no fmod. φ ← φ + ωTs, then |phasor| is pulled back to 1 with one Newton step of
    // 1/√(s² + c²) (no sqrt; holds the norm at 1 to roundoff indefinitely).
    constexpr void advance_dither() {
        const T s = (dither_s_ * k_->rot_c) + (dither_c_ * k_->rot_s);
        const T c = (dither_c_ * k_->rot_c) - (dither_s_ * k_->rot_s);
        const T k = (T{3} - ((s * s) + (c * c))) * static_cast<T>(0.5);
        dither_s_ = s * k;
        dither_c_ = c * k;
    }

    [[no_unique_address]] Store          k_{};            ///< The gains, T_s and the rotation, filter coefficients and ±k·T_s at it: members, or no storage on a constexpr design's Law<kRes, T>
    [[no_unique_address]] ActuatorLimit  actuator_lim_{}; ///< The actuator limits in force: none where a `constexpr` design leaves them out or they are the type's
    [[no_unique_address]] OperatingLimit op_lim_{};       ///< The operating point's limits in force: none where a `constexpr` design leaves them out or they are the type's

    T                                                             uhat_{T{0}};     ///< Converged operating point estimate û (the optimizer's answer)
    T                                                             u_cmd_{T{0}};    ///< The input the last step() returned, or the one track() recorded
    T                                                             dither_s_{T{0}}; ///< sin φ of the current dither phase
    T                                                             dither_c_{T{1}}; ///< cos φ
    T                                                             hp_state_{T{0}}; ///< The high-pass's estimate of the objective's level
    [[no_unique_address]] LowPassState                            grad_state_{};   ///< The low-pass's state: none where the structure holds no low-pass
    T                                                             gradient_{T{0}}; ///< Most recent (filtered) gradient estimate
    [[no_unique_address]] detail::Validity<GainSet::siso.checked> valid_{false};   ///< False when built from a design it refuses (step() holds û); always true, in no storage, on a `constexpr` design's Law and ::Tunable
    bool                                                          primed_{false};  ///< Whether hp_state_ has been seeded to the first objective
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<typename T>
ExtremumSeekingController(const design::ESCResult<T>&) -> ExtremumSeekingController<T>;

namespace detail {

/**
 * @brief An extremum-seeking design deploys as ExtremumSeekingController. The structure is the
 *        design's (ESCStructure): a gradient low-pass at lp_omega = 0 is no filter and no state, and
 *        a limit the design leaves out no clamp. ::Tunable's set_gains keeps û and the dither's
 *        phase, and refuses a low-pass corner other than 0 on a design without one.
 */
template<typename U>
struct law_family<design::ESCResult<U>> : gain_set_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = ExtremumSeekingController<T, Gains>; ///< The runtime on a gain store
    /** @brief The design's set. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        constexpr auto d = Res.template as<T>();
        return esc_gain_set<esc_structure(Res)>(d.gains, d.direction, d.demod_phase, d.u_init, d.Ts);
    }
};

} // namespace detail

} // namespace damp
