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
 * descend) the map. Perturb and observe, the stepped search of many MPPTs, is a
 * cruder form of the same idea:
 *
 *     u    = û + a·sin(ωt)                 // perturbed input
 *     J    = objective(u)                  // measured (plant + map)
 *     ξ    = HPF(J) · sin(ωt − φ)          // demodulated gradient estimate
 *     û̇    = ±k·LPF(ξ)                      // integrate (+ maximize, − minimize)
 *
 * The high-pass removes the objective's DC so only the dither-induced ripple
 * remains; multiplying by the dither and averaging (the low-pass) yields a signal
 * whose mean is ∝ ∂J/∂u·a/2. Frequency separation makes it work: the dither ω is
 * fast and the integrator (gain k) is slow. The high-pass corner normally sits below
 * ω, so that the ripple passes at full size.
 *
 * Targets: PV/wind MPPT under changing irradiance, thermal/drivetrain efficiency
 * optimization, source seeking, online auto-tuning. Allocation-free, constexpr.
 *
 * @see "On non-local stability properties of extremum seeking control" (Tan, Nešić & Mareels, 2006),
 *      Automatica 42(6)
 * @see "Real-Time Optimization by Extremum-Seeking Control" (Ariyur & Krstić, 2003), Wiley
 * @see "Extremum seeking control for discrete-time systems" (Choi, Krstić, Ariyur & Lee, 2002), IEEE
 *      TAC 47(2), https://doi.org/10.1109/9.983370
 */


#include "damp/backend.hpp"
#include "damp/controllers/detail/esc_gains.hpp"
#include "damp/controllers/detail/siso_command.hpp" // IWYU pragma: export
#include "damp/design/actuator_limits.hpp"          // IWYU pragma: export
#include "damp/design/detail/field.hpp"
#include "damp/design/detail/limit_options.hpp"
#include "damp/design/detail/siso_actuator_limits.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/law.hpp"            // IWYU pragma: export
#include "damp/math/math.hpp"      // damp::sin/cos, damp::clamp, numbers
#include "damp/toolbox/bounds.hpp" // Bounds

namespace damp {

/** @brief Selects whether an extremum-seeking law climbs to a maximum or descends to a minimum of the objective. */
enum class ExtremumType {
    Maximize,
    Minimize
};

namespace detail {

/** @brief The limits an extremum-seeking law's set_limits takes. */
using esc_limit_kinds = option_set<kind::ActuatorLimits, kind::OptimumLimits>;

/**
 * @brief The limits of an extremum-seeking law as it holds them: on the input it applies, û plus the
 *        dither, and on its estimate û of the optimum. Unbounded by default.
 */
template<typename T = double>
struct ESCLimits {
    Bounds<1, T> actuator{}; ///< Bounds on the applied input û + a·sin(ωt) [lower, upper]
    Bounds<1, T> optimum{};  ///< Bounds on the estimate û of the optimum, which stays inside the actuator limits as well

    /** @brief The same limits in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr ESCLimits<U> as() const {
        return detail::convert<T, U>(*this);
    }

    /** @brief Both are boxes: every end finite and no lower end above its upper one. */
    [[nodiscard]] constexpr bool valid() const { return actuator.valid() && optimum.valid(); }
};

} // namespace detail

namespace design {
namespace detail {

using ::damp::detail::ESCLimits;

} // namespace detail

/**
 * @brief Specifies an extremum-seeking controller's dither, adaptation gain, and filter corner
 *        frequencies.
 *
 * `design::esc` and `design::esc_mppt` take it, with every frequency in rad/s, and the sample period
 * beside it:
 * `design::esc({.dither_amplitude = 0.05, .dither_omega = 2.0 * numbers::pi_v<double> * 40.0, .gain = 60.0}, kTs)`.
 * `design::esc` says how to choose them.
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
    T            highpass_omega{T{0}};         ///< High-pass corner frequency [rad/s], ≥ 0, normally below dither_omega; 0 (default) selects dither_omega / 5
    T            lowpass_omega{T{0}};          ///< Gradient low-pass corner frequency [rad/s], ≥ 0; 0 (default) is no low-pass
    T            u_init{T{0}};                 ///< Initial estimate û₀ of the optimum [units of u], finite (default 0)
    T            demodulation_phase{T{0}};     ///< Demodulation phase φ [deg]: the plant's phase lag at the dither, from u to the measured J, less the high-pass's lead; finite (default 0)
};

/**
 * @struct OptimumLimits
 * @brief Bounds an extremum-seeking controller's estimate û of the optimum.
 *
 * Each tick clamps û into these limits and into the `ActuatorLimits`, so the search stays inside the
 * band they give. To keep the dither from being clipped, set them inside the `ActuatorLimits` by the
 * dither's amplitude a on each side: `OptimumLimits{.lower = lo + a, .upper = hi - a}`.
 * Where the two boxes do not overlap, the `ActuatorLimits` win.
 *
 * Without this option, a `constexpr` design's `Law` and its `::Tunable` hold no box for û, and clamp
 * it only into the `ActuatorLimits`: the `::Tunable`'s `set_limits()` of one does not compile. The
 * runtime, `Law<kRes, T>::Dense`, always holds one. It is unbounded until `set_limits()` changes
 * it, and `optimum_limits()` returns it. The design refuses an end that is NaN or ±Inf, or a lower end
 * above its upper one, with `DesignStatus::invalid_parameter`.
 */
template<size_t N = 1, typename T = double>
struct OptimumLimits {
    static constexpr size_t inputs = N;      ///< Number of bounded inputs (must be 1)
    using option_kind = kind::OptimumLimits; ///< Design option kind

    [[no_unique_address]] detail::NamedEnds named{}; ///< Refuses an end without its name; nothing to set

    // detail::end_left_out reads an end left out as unbounded.
    detail::EndField<N, T> lower = detail::no_end<N, T>(damp::numeric_limits<T>::max());  ///< Lower bound on û [units of u]; unbounded if omitted
    detail::EndField<N, T> upper = detail::no_end<N, T>(-damp::numeric_limits<T>::max()); ///< Upper bound on û [units of u]; unbounded if omitted
};

// From the ends, each a braced list, a number for one entry, or `{}` for zeros (detail/field.hpp): the
// count, and the scalar both ends convert to.
template<size_t N, typename SL = double, detail::LimitEnd<N> U = detail::NotGiven>
OptimumLimits(const SL (&)[N], U = {}) -> OptimumLimits<N, detail::end_scalar_t<SL, U>>;
template<size_t N, detail::LimitEnd<N> L = detail::NotGiven, typename SU = double>
OptimumLimits(L, const SU (&)[N]) -> OptimumLimits<N, detail::end_scalar_t<SU, L>>;
template<size_t N, typename SL = double, typename SU = SL>
OptimumLimits(const SL (&)[N], const SU (&)[N]) -> OptimumLimits<N, damp::common_type_t<SL, SU>>;
template<detail::FieldNumber L, detail::LimitEnd<1> U = detail::NotGiven>
OptimumLimits(L, U = {}) -> OptimumLimits<1, detail::end_scalar_t<detail::field_scalar_t<L>, U>>;

/**
 * @struct ESCGains
 * @brief Holds an extremum-seeking law's dither, adaptation gain, and filter corners, which
 *        `ExtremumSeekingController` retunes at run time.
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
    T highpass_omega{};   ///< [rad/s] The high-pass corner, normally below the dither (≥ 0; 0 = dither_omega/5)
    T lowpass_omega{};    ///< [rad/s] The gradient low-pass corner (≥ 0; 0 = no low-pass)

    /** @brief The same gains in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr ESCGains<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Holds an extremum-seeking design: the gains, the direction and demodulation phase, the
 *        initial estimate, the limits, and the Ts the runtime starts from.
 *
 * Built by @ref esc from an @ref ESCSpec. The runtime computes the dither's rotation and the
 * filters' coefficients at T_s from the gains (detail::esc_gain_set).
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct [[nodiscard]] ESCResult {
    ESCGains<T>          gains{};                             ///< Dither, adaptation gain, and filter corners (with default highpass_omega resolved)
    T                    demodulation_phase{};                ///< Demodulation phase φ [deg], for the plant's phase lag
    T                    direction{T{1}};                     ///< Search sign: +1 to maximize, −1 to minimize
    T                    u_init{};                            ///< Initial estimate û₀ of the optimum
    detail::ESCLimits<T> limits{};                            ///< Initial limits on the applied input and on û
    T                    Ts{};                                ///< Fixed-rate tick sample period [s]
    bool                 success{false};                      ///< True when status == DesignStatus::ok
    DesignStatus         status{DesignStatus::not_converged}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    constexpr ESCResult<damp::remove_const_t<U>> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {

/**
 * @brief The options design::esc and design::esc_mppt take. An ActuatorRateLimits is refused with its
 *        own message (check_esc_options): the input is the estimate û plus a dither.
 */
using esc_options = option_set<kind::ActuatorLimits, kind::OptimumLimits>;

/**
 * @brief The compile-time check of an extremum-seeking design's options: an ActuatorRateLimits refused
 *        with its own message, then the rest against esc_options
 *
 * The input applied is û + a·sin φ, which moves by up to a·ω·T_s a tick for the dither alone. A
 * move limit on it would clip the dither, and with it the ripple the gradient is demodulated from,
 * or never bind; the seek's own pace is the gain k (k·T_s per unit gradient a tick), and its range
 * an OptimumLimits.
 */
template<typename... Opts>
consteval void check_esc_options() {
    constexpr bool kRate = option_count<kind::ActuatorRateLimits, Opts...> > 0;
    static_assert(
        !kRate,
        "An extremum-seeking law's input is its estimate of the optimum plus a dither, which a move limit would clip, and with it the ripple the "
        "gradient is read from: it takes no ActuatorRateLimits. Its gain k sets how fast the estimate moves, and "
        "an OptimumLimits its range."
    );
    if constexpr (!kRate) {
        check_siso_options<esc_options, Opts...>(); // the rest, once a move limit is refused with its own message
    }
    if constexpr (option_count<kind::OptimumLimits, Opts...> > 0) {
        static_assert(
            option_t<kind::OptimumLimits, void, Opts...>::inputs == 1,
            "An extremum-seeking law has one input: OptimumLimits{.lower = lo, .upper = hi}, one entry at each end."
        );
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
 * local gradient, and integrates the gradient to climb or descend the map. Deploy as `Law<kRes, T>`
 * or construct an `ExtremumSeekingController` from the result. A maximum power point tracker (MPPT)
 * is the common case, which `design::esc_mppt` sets up.
 *
 * The scalar type follows `Ts`, so a braced spec needs no template argument. The dither must be well
 * resolved by the sample rate, not merely below Nyquist, or it cannot be demodulated cleanly. The
 * design requires at least 8 samples per dither period, @f$\omega T_s \le \pi / 4@f$. Below that the
 * gradient estimate degrades, and the separation of the high-pass corner, the dither, and Nyquist is
 * lost.
 *
 * Keep the high-pass corner `highpass_omega` below the dither, so that the ripple passes at full size. The
 * default is a fifth of it. The design accepts a higher corner: the law still finds the extremum, but a
 * corner far above the dither attenuates the ripple and slows the seek. On a plant whose lag delays the
 * ripple, a corner near the dither can be the faster choice, because the filter's phase lead offsets
 * part of that lag.
 *
 * An option other than one `ActuatorLimits` and one `OptimumLimits`, each on one input, does
 * not compile. An `ActuatorRateLimits` is refused with its own message. The applied input
 * @f$\hat u + a\sin(\omega t)@f$ moves by up to @f$a\omega T_s@f$ a tick for the dither alone, so a rate
 * limit would clip the dither, and with it the ripple the gradient is read from. The gain `k` sets
 * how fast the estimate û moves, and an `OptimumLimits` sets its range.
 *
 * @code
 * // The supply-air setpoint u [°C] that minimizes a chiller plant's measured power J [kW]
 * constexpr double kTs = 1.0;                                   // [s]
 * constexpr double kDither = 2.0 * numbers::pi_v<double> / 100; // a 100 s period, well past the plant's settling
 * constexpr auto   kSeek = design::esc({.dither_amplitude = 0.3, .dither_omega = kDither, .gain = 0.005,
 *                                      .type = ExtremumType::Minimize, .u_init = 13.0},
 *                                     kTs, design::ActuatorLimits{.lower = 10.0, .upper = 18.0});
 * static constinit Law<kSeek, float> seek; // each tick, J read: u = seek.step(J);
 * @endcode
 *
 * @par Choosing the dither and the gain
 * The three rates are kept apart: the plant settles faster than the dither's period, and the
 * estimate û moves slower still.
 * - `dither_omega`: below the frequencies at which the plant and the measurement of J respond, so
 *   that the map is near its steady state at ω, and with at least 8 samples per period.
 * - `dither_amplitude`: large enough that the ripple in J stands above its noise, and small enough
 *   that the ripple costs little at the extremum. It stays on the input once converged.
 * - `gain`: the gradient estimate is about @f$(\partial J/\partial u)\,(a/2)@f$, and û moves at
 *   k times it. Keep û's move over one dither period small against `dither_amplitude`.
 * - `demodulation_phase`: where the plant lags at ω, that lag, from the input to the measured J, less the
 *   high-pass's lead @f$\arctan(\omega_h/\omega)@f$, about 11° at the default corner. The
 *   estimate scales with the cosine of the error, and changes sign past 90°.
 *
 * @param spec Dither amplitude a and frequency ω, adaptation gain k, search direction, filter corners, initial estimate û₀, and demodulation phase φ.
 * @param Ts Controller sample period [s], finite and positive.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Design result (@ref ESCResult) holding the resolved gains, search direction, demodulation
 *         phase, initial estimate, initial limits, and sample period Ts.
 *
 * @par Options
 * - `ActuatorLimits`: clamps the input `step()` returns, û plus the dither. The estimate û,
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
 * with the sign + to maximize and − to minimize. The high-pass removes the objective's DC from
 * @f$J@f$, so only the dither's ripple remains. Multiplying that by the dither and averaging (the
 * low-pass) gives a signal whose mean is proportional to
 * @f$(\partial J / \partial u)\,(a/2)@f$. This works because the frequencies are separated: the dither
 * @f$\omega@f$ is fast and the integrator (gain @f$k@f$) is slow. With the high-pass corner
 * @f$\omega_h@f$ in the filter, the gradient on a map without lag is scaled by
 * @f$1 / (1 + (\omega_h/\omega)^2)@f$ when the dither has many samples per period: 0.96 at the default
 * corner, 0.5 at the dither.
 *
 * @see "On non-local stability properties of extremum seeking control" (Tan, Nešić & Mareels, 2006),
 *      Automatica 42(6)
 * @see "Real-Time Optimization by Extremum-Seeking Control" (Ariyur & Krstić, 2003), Wiley
 * @see "Extremum seeking control for discrete-time systems" (Choi, Krstić, Ariyur & Lee, 2002), IEEE
 *      TAC 47(2), https://doi.org/10.1109/9.983370
 * @see "Extremum Seeking From 1922 To 2010" (Tan et al., 2010), §2.3: the filters' corners, and the
 *      scheme without them
 */
template<typename T, typename... Opts>
    requires(!detail::design_option<T>)
constexpr ESCResult<T> esc(const ESCSpec<T>& spec, T Ts, const Opts&... opts) {
    detail::check_esc_options<Opts...>();
    const detail::ESCLimits<T> limits{.actuator = detail::siso_actuator_limits_of<T>(opts...), .optimum = detail::siso_box_of<kind::OptimumLimits, T>(opts...)};
    if (!damp::finite_positive(Ts)) {
        return detail::refused<ESCResult<T>>(DesignStatus::invalid_sample_time);
    }
    const bool in_domain = damp::finite_positive(spec.dither_amplitude) && damp::finite_positive(spec.dither_omega)
                        && damp::finite_positive(spec.gain) && damp::finite_non_negative(spec.highpass_omega)
                        && damp::finite_non_negative(spec.lowpass_omega) && damp::isfinite(spec.u_init)
                        && damp::isfinite(spec.demodulation_phase) && limits.valid();
    if (!in_domain) {
        return detail::refused<ESCResult<T>>(DesignStatus::invalid_parameter);
    }
    const T      omega = spec.dither_omega;
    ESCResult<T> out{
        .gains = {
            .dither_amplitude = spec.dither_amplitude,
            .dither_omega = omega,
            .gain = spec.gain,
            .highpass_omega = (spec.highpass_omega > T{0}) ? spec.highpass_omega : omega / T{5},
            .lowpass_omega = spec.lowpass_omega,
        },
        .demodulation_phase = spec.demodulation_phase,
        .direction = (spec.type == ExtremumType::Maximize) ? T{1} : T{-1},
        .u_init = spec.u_init,
        .limits = limits,
        .Ts = Ts,
    };
    // The runtime's own check: a dither of 8 samples per period at least, and coefficients that do not overflow.
    if (!detail::esc_gain_set(out.gains, out.direction, out.demodulation_phase, out.u_init, Ts)) {
        return detail::refused<ESCResult<T>>(DesignStatus::invalid_parameter); // empty, as every refusal
    }
    detail::set_status(out, DesignStatus::ok);
    return out;
}

/** @brief Refuses a call without `Ts`. */
template<typename T = double, typename... Opts>
    requires(!detail::gives_sample_time<Opts...>)
constexpr auto esc(const ESCSpec<T>& spec, const Opts&... opts) {
    detail::refuse_without_ts<T, Opts...>();
    return esc(spec, T{0}, opts...);
}

/**
 * @brief Designs an extremum-seeking controller that maximizes a measured power by perturbing the
 *        optimum (a converter's duty cycle or reference voltage), deployed at Ts.
 *
 * Designs a maximum-power-point tracker (MPPT): `design::esc` with two defaults of its own. It always
 * maximizes, so `spec.type` is ignored, and the gradient low-pass is at `dither_omega / 5` unless
 * `spec.lowpass_omega` sets one. Set the starting point in `spec.u_init` and the band in an
 * `ActuatorLimits`. It takes the same options as `design::esc`, and is refused in the same way.
 *
 * @code
 * // A converter's duty cycle, perturbed at 100 Hz to find the panel's maximum power
 * constexpr double kTs = 1e-4; // [s]
 * constexpr auto   kMppt = design::esc_mppt(
 *     {.dither_amplitude = 0.02, .dither_omega = 628.0, .gain = 200.0, .u_init = 0.5}, kTs,
 *     design::ActuatorLimits{.lower = 0.2, .upper = 0.8});
 *
 * static constinit Law<kMppt, float> mppt; // each tick, P the power measured: duty = mppt.step(P);
 * @endcode
 *
 * @param spec Dither, adaptation gain, and initial estimate, as for `design::esc`.
 * @param Ts Controller sample period [s], finite and positive.
 * @param opts Trailing options, in any order, at most one of each kind (`ActuatorLimits` and
 *             `OptimumLimits`).
 * @return Design result (@ref ESCResult), as `design::esc` returns it.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: a spec field other than `type` is out of domain, a limit is not a box, the
 *   dither has fewer than 8 samples per period, or a coefficient overflows at `Ts`.
 */
template<typename T, typename... Opts>
    requires(!detail::design_option<T>)
constexpr ESCResult<T> esc_mppt(const ESCSpec<T>& spec, T Ts, const Opts&... opts) {
    ESCSpec<T> mppt = spec;
    mppt.type = ExtremumType::Maximize;
    if (damp::isfinite(mppt.lowpass_omega) && mppt.lowpass_omega == T{0}) {
        mppt.lowpass_omega = spec.dither_omega / T{5};
    }
    return esc(mppt, Ts, opts...);
}

/** @brief Refuses a call without `Ts`. */
template<typename T = double, typename... Opts>
    requires(!detail::gives_sample_time<Opts...>)
constexpr auto esc_mppt(const ESCSpec<T>& spec, const Opts&... opts) {
    detail::refuse_without_ts<T, Opts...>();
    return esc_mppt(spec, T{0}, opts...);
}

} // namespace design

/**
 * @ingroup controllers
 * @brief Runs an extremum-seeking controller, which moves an input toward the maximum or the
 *        minimum of a measured objective without a model.
 *
 * Each tick takes the objective measured at the last input, and returns the next input: the
 * estimate û of the optimum plus a small sinusoidal dither.
 *
 * @code
 * constexpr double kTs = 1e-4;
 * constexpr auto kEsc = design::esc({.dither_amplitude = 0.05, .dither_omega = 251.0, .gain = 60.0}, kTs);
 * static constinit ExtremumSeekingController seek{kEsc.as<float>()};
 * float u = seek.input(); // the first input, û₀ at the dither's phase 0
 * // each tick:
 * u = seek.step(measure_objective(u));
 * // the extremum's input, without the dither:
 * const float u_opt = seek.optimum();
 * @endcode
 *
 * @par A bad measurement
 * `step(J, false)` ignores a measurement you flag as bad. û and the filters hold, and the dither
 * keeps running.
 *
 * @par Changing gains and limits
 * Read the gains, change them, and set them. They take effect at the next tick:
 * @code
 * auto g = seek.gains();
 * g.dither_amplitude = 0.01f; // a smaller ripple once converged
 * if (!seek.set_gains(g)) {
 *     // refused, and nothing changed: a field out of its range, or a dither under 8 samples a period
 * }
 * @endcode
 *
 * @par Handing over
 * While another source drives the plant (an operator, another law), call `track(u)` in place of
 * `step(J)`. It takes no objective and no reference: û follows u inside the limits, and the
 * gradient's filters restart, so no stale gradient moves û afterward. The dither holds its phase.
 * The next `step` returns u plus the dither, and seeks from there.
 *
 * @par A design that failed
 * A failed design does not compile when it is constant-evaluated. At run time it leaves `valid()`
 * false, and `step()` holds û.
 *
 * | Member | What it is |
 * | --- | --- |
 * | step(objective, measurement_valid) | one tick: takes the objective measured at the last input, returns the next input |
 * | track(u) | in place of `step` while another source drives the plant |
 * | back_calculate(u_sat, u_ff) | moves û by what a stage after the law cut off the input |
 * | gains(), set_gains(g) | the dither, the adaptation gain, and the filter corners (`design::ESCGains`); changes them at run time |
 * | set_gains(res) | installs another design of `design::esc` at the same sample period, and keeps û, the limits, and the memory |
 * | actuator_limits(), optimum_limits() | the limits on the input applied and on û, as the design's options |
 * | set_limits(opts...) | changes the limits given, and keeps the other |
 * | input(), optimum(), gradient() | the input to apply; û; the gradient estimate |
 * | last_command(), sample_time() | the last input; the sample period |
 * | saturated() | whether the last input is at an end of its limits |
 * | valid(), reset() | whether the law runs; returns to û₀ with the filters cleared |
 *
 * @tparam T     Scalar type (default: float)
 * @tparam Gains Where the gains live: in the object (void, the default), or as `Law<kRes, T>` and
 *               its `::Tunable` name it
 */
template<typename T = float, typename Gains = void>
class ExtremumSeekingController {
    using Store = detail::gain_store_t<Gains, detail::ESCGainSet<T>>; ///< The gains' storage
    using GainSet = Store::Set;                                       ///< The set it holds: its type says which terms
    using Fixed = detail::fixed_limits_t<Store>;                      ///< void, the limits members; or the constants of the type they are (a `constexpr` design's Law)

    static constexpr bool                 kHeld = !Store::constant;                   ///< The gains are members: set_gains changes them
    static constexpr detail::ESCStructure kS = GainSet::structure;                    ///< The limits and the low-pass held: all on the runtime, the design's on its Law and ::Tunable
    static constexpr bool                 kLimitsHeld = damp::is_same_v<Fixed, void>; ///< The limits are members: set_limits changes them
    static constexpr bool                 kActuatorLimit = kS.siso.actuator;          ///< The actuator limit is held: the runtime's, or a design's ActuatorLimits
    static constexpr bool                 kOptimumLimit = kS.optimum;                 ///< û's limit is held: the runtime's, or a design's OptimumLimits

    /** @brief The actuator limit, where held as a member. */
    using ActuatorLimit = detail::maybe<kActuatorLimit && kLimitsHeld, Bounds<1, T>, detail::SisoSlot::siso_actuator>;

    /** @brief û's limit, where held as a member. */
    using OptimumLimit = detail::maybe<kOptimumLimit && kLimitsHeld, Bounds<1, T>, detail::EscSlot::esc_optimum_limit>;

    using LowPassState = detail::maybe<kS.low_pass, T, detail::EscSlot::esc_low_pass_state>; ///< The gradient low-pass's state, where the structure holds the low-pass

    template<typename, typename>
    friend class ExtremumSeekingController; // cross-precision converting ctor

    friend struct detail::Access; // set_limits, on the limits as stored

    // ---- members ------------------------------------------------------------------------

    [[no_unique_address]] Store         k_{};            ///< The gains, T_s and the rotation, filter coefficients, and ±k·T_s at it: members, or no storage on a constexpr design's Law<kRes, T>
    [[no_unique_address]] ActuatorLimit actuator_lim_{}; ///< The actuator limits in force: none where a `constexpr` design leaves them out or they are the type's
    [[no_unique_address]] OptimumLimit  op_lim_{};       ///< û's limits in force: none where a `constexpr` design leaves them out or they are the type's

    T                                  uhat_{T{0}};     ///< The estimate û of the optimum (the optimizer's answer)
    T                                  u_cmd_{T{0}};    ///< The input the last step() returned, or the one track() recorded
    T                                  dither_s_{T{0}}; ///< sin φ of the current dither phase
    T                                  dither_c_{T{1}}; ///< cos φ
    T                                  hp_state_{T{0}}; ///< The high-pass's estimate of the objective's level
    [[no_unique_address]] LowPassState grad_state_{};   ///< The low-pass's state: none where the structure holds no low-pass
    T                                  gradient_{T{0}}; ///< Most recent (filtered) gradient estimate

    /** @brief False when built from a design it refuses (step() holds û); always true, in no storage, on a `constexpr` design's Law and ::Tunable. */
    [[no_unique_address]] detail::Validity<GainSet::siso.checked> valid_{false};

    bool primed_{false}; ///< Whether hp_state_ has been seeded to the first objective

public:
    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs a law with no design: `valid()` is false and `step()` holds û at 0, until a design is assigned. */
    constexpr ExtremumSeekingController() = default;

    /** @brief Runs a design in another scalar, converted to `T`. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr ExtremumSeekingController(const design::ESCResult<U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : ExtremumSeekingController(damp::as<T>(result)) {}

    /**
     * @brief Runs a design of `design::esc` or `design::esc_mppt`.
     *
     * A failed design, or a limit that is not a box, does not compile when it is
     * constant-evaluated. At run time it leaves `valid()` false, and `step()` holds û.
     */
    constexpr ExtremumSeekingController(const design::ESCResult<T>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : actuator_lim_(detail::held_or_off<ActuatorLimit>(result.limits.actuator)),
          op_lim_(detail::held_or_off<OptimumLimit>(result.limits.optimum)),
          uhat_(within(result.u_init)) {
        if (!result.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(result.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
        valid_ = result.success && admits(result.limits) && take(result.gains, result.direction, result.demodulation_phase, result.u_init, result.Ts);
        if (!valid_ && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(design::DesignStatus::invalid_parameter); // gains out of their domain, or a limit that is not a box
        }
        u_cmd_ = input();
    }

    /** @brief Copies a law, with its live state, from another scalar or from a `Law<kRes, T>`. */
    template<typename U, typename G>
        requires kHeld
    constexpr explicit ExtremumSeekingController(const ExtremumSeekingController<U, G>& o)
        : actuator_lim_(detail::held_or_off<ActuatorLimit>(damp::as<T>(o.limits().actuator))),
          op_lim_(detail::held_or_off<OptimumLimit>(damp::as<T>(o.limits().optimum))),
          uhat_(static_cast<T>(o.uhat_)),
          u_cmd_(static_cast<T>(o.u_cmd_)),
          dither_s_(static_cast<T>(o.dither_s_)),
          dither_c_(static_cast<T>(o.dither_c_)),
          hp_state_(static_cast<T>(o.hp_state_)),
          grad_state_(detail::held_or_off<LowPassState>(static_cast<T>(o.low_pass_state()))),
          gradient_(static_cast<T>(o.gradient_)),
          primed_(o.primed_) {
        valid_ = o.valid_ && admits(damp::as<T>(o.limits()))
              && take(damp::as<T>(o.gains()), static_cast<T>(o.k_->direction), static_cast<T>(o.k_->demodulation_phase), static_cast<T>(o.k_->u_init), static_cast<T>(o.k_->Ts));
    }

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Returns the input to apply, û plus the dither at its present phase.
     *
     * It is clamped into `actuator_limits()`. Near a bound the clamp cuts one side of the dither,
     * which puts a small bias on the gradient. Limits on û inside the actuator's by the dither's
     * amplitude (`optimum_limits()`) keep the dither whole.
     */
    [[nodiscard]] constexpr T input() const { return clamp_input(uhat_ + (k_->dither_amplitude * dither_s_)); }

    /**
     * @brief Runs one tick on the measured objective and returns the next input to apply.
     *
     * @param objective         The objective J, measured at the input applied last
     * @param measurement_valid False to ignore @p objective: û and the filters hold, and only the
     *                          dither moves
     * @return The next input, inside the limits; û on a law that is not `valid()`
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
        // instead of dumping the objective's whole level through as a spurious
        // gradient on the first few ticks.
        if (!primed_) {
            hp_state_ = objective;
            primed_ = true;
        }
        // High-pass the objective: hp = J − LPF(J), removing the objective's DC.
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

    /** @brief Refuses a call as a SISO law: step(r, y) would read y as the validity flag. */
    constexpr T step(T, T) = delete;

    /**
     * @brief Takes the place of `step(J)` while another source drives the plant at @p u.
     *
     * û becomes @p u, inside the limits, and the gradient's filters restart: the high-pass starts
     * from the next objective, and the low-pass from 0. The dither holds its phase. @p u is
     * recorded as the last command.
     *
     * @param u The input applied to the plant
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
     * @brief Records the input the plant received, so that û does not integrate on behind a clamp
     *        after the law.
     *
     * û moves by what the clamp cut off, `u_sat − (u + u_ff)` with u the last command, then into
     * the limits. An input applied as commanded changes nothing.
     *
     * @param u_sat The input the plant received
     * @param u_ff  What was added to the input before the clamp
     */
    constexpr void back_calculate(T u_sat, T u_ff = T{0}) {
        if (!valid_) {
            return;
        }
        const T asked = u_cmd_ + u_ff; // the command that went out, not input() recomputed: after track(u) that is u
        const T diff = u_sat - asked;
        const T tol = T{4} * eps<T>() * (damp::abs(u_sat) + damp::abs(asked));
        if (damp::abs(diff) > tol) {
            uhat_ = within(uhat_ + diff);
        }
    }

    // ---- limits -------------------------------------------------------------------------

    /** @brief Returns the limits on the input applied in force: the design's, or the last ones `set_limits` took. An end without a limit is ∓max(). */
    [[nodiscard]] constexpr design::ActuatorLimits<1, T> actuator_limits() const { return detail::limit_option<design::ActuatorLimits<1, T>>(limits()); }

    /** @brief Returns the limits on the estimate û of the optimum in force: the design's, or the last ones `set_limits` took. An end without a limit is ∓max(). */
    [[nodiscard]] constexpr design::OptimumLimits<1, T> optimum_limits() const { return detail::limit_option<design::OptimumLimits<1, T>>(limits()); }

    /**
     * @brief Changes the limits given, from the next tick on, and keeps the others.
     *
     * It takes the options that the design takes, `ActuatorLimits` and `OptimumLimits`: one or both, in
     * any order. û moves inside them at once. An end left out is unbounded. To move one end, change it on
     * what the getter returns: `auto lim = esc.optimum_limits(); lim.upper = 16.0f;`. Refused as a whole
     * (false, nothing changed) for an end that is NaN or ±Inf, or a lower end above its upper one.
     * A limit that the design of a `Law<kRes, T>::Tunable` left out does not compile, and `::Dense`
     * takes it. A `Law<kRes, T>`, whose limits are constants of the type, has no `set_limits`.
     *
     * @param opts The limits to change
     *
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     */
    template<typename... Opts>
        requires(kLimitsHeld && sizeof...(Opts) > 0)
    [[nodiscard]] constexpr bool set_limits(const Opts&... opts) {
        return detail::set_limit_options<detail::esc_limit_kinds>(*this, opts...);
    }

    // ---- state --------------------------------------------------------------------------

    /** @brief Returns the input of the last `step()`, or the one the last `track()` recorded. Before the first `step` it is `input()`. */
    [[nodiscard]] constexpr T last_command() const { return u_cmd_; }

    /** @brief Returns whether the last input is at an end of `actuator_limits()`: the dither is cut there, so the gradient reads low. After a `track` it says so of the input tracked. */
    [[nodiscard]] constexpr bool saturated() const { return detail::at_an_end(actuator_box(), ColVec<1, T>{u_cmd_}); }

    /** @brief Returns the estimate û of the optimum, the input at the extremum, without the dither. */
    [[nodiscard]] constexpr T optimum() const { return uhat_; }

    /** @brief Returns the gradient estimate the last `step` integrated, after the low-pass. */
    [[nodiscard]] constexpr T gradient() const { return gradient_; }

    /**
     * @brief Returns whether the law has a design it runs.
     *
     * False when default-constructed, and when built from a design it refuses: `step()` then holds
     * û. `set_gains(g)` alone does not make it valid, since the sample period comes from a design;
     * `set_gains(res)` does.
     */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /** @brief Returns û to û₀, inside the limits in force, and clears the dither's phase and the filters. */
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

    // ---- gains --------------------------------------------------------------------------

    /**
     * @brief Returns the gains in force: the design's, or the last ones `set_gains` took.
     *
     * The high-pass corner is the one in use: a 0 in the spec reads as `dither_omega / 5`.
     */
    [[nodiscard]] constexpr design::ESCGains<T> gains() const {
        return design::ESCGains<T>{
            .dither_amplitude = k_->dither_amplitude,
            .dither_omega = k_->dither_omega,
            .gain = k_->gain,
            .highpass_omega = k_->highpass_omega,
            .lowpass_omega = low_pass_corner(),
        };
    }

    /**
     * @brief Changes the gains, from the next tick on.
     *
     * û, the dither's phase, and the filters' memory stay, so û does not jump. The input does: the
     * dither takes its new amplitude at once, a step of at most the change in amplitude. The
     * low-pass settles from the gradient it had at the old amplitude to the new one. A high-pass
     * corner of 0 selects `dither_omega / 5`, as in `design::esc`. The direction, the demodulation
     * phase, and û₀ stay the design's.
     *
     * Refused (false, nothing changed) for:
     * - a dither amplitude, a dither frequency, or a gain that is not finite and positive;
     * - a filter corner that is below 0 or not finite;
     * - a dither with fewer than 8 samples per period;
     * - a coefficient that overflows;
     * - on a `Law<kRes, T>::Tunable`, a low-pass corner other than 0 on a design without a
     *   low-pass, which `::Dense` takes.
     *
     * A `Law<kRes, T>`, whose gains are constants of the type, has no `set_gains`.
     *
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_gains(const design::ESCGains<T>& g)
        requires kHeld
    {
        return take(g, k_->direction, k_->demodulation_phase, k_->u_init, k_->Ts);
    }

    /**
     * @brief Installs another design of `design::esc` or `design::esc_mppt`, in any scalar, from the
     *        next tick on: its gains, its direction, its demodulation phase, and the û₀ that
     *        `reset()` returns to.
     *
     * The limits, û, the dither's phase, and the filters' memory stay, so û does not jump. A
     * law that is not `valid()`, such as one default-constructed, starts as one built from the
     * design, with its limits and its sample period.
     *
     * @return false, nothing changed, for a failed design, one at another sample period, or gains
     *         `set_gains(g)` refuses
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     */
    template<typename U>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::ESCResult<U>& result) {
        const auto design = damp::as<T>(result);
        const auto set = detail::esc_gain_set<kS>(design.gains, design.direction, design.demodulation_phase, design.u_init, design.Ts);
        if (!set || !detail::install_redesign(*this, design)) {
            return false;
        }
        k_.set = *set; // with the direction, φ, and û₀, which set_gains(g) leaves
        return true;
    }

    /** @brief Returns the sample period Ts [s]. */
    [[nodiscard]] constexpr T sample_time() const { return k_->Ts; }

private:
    // ---- installing a design ------------------------------------------------------------

    /** @brief Whether the limits @p lim fit the law: both boxes, and none bounding something where its structure leaves it out (a `constexpr` design's Law). */
    [[nodiscard]] static constexpr bool admits(const detail::ESCLimits<T>& lim) {
        return lim.valid() && (kActuatorLimit || !detail::bounds_anything(lim.actuator)) && (kOptimumLimit || !detail::bounds_anything(lim.optimum));
    }

    /**
     * @brief Store the gains @p g with the design's @p direction, @p demodulation_phase, and @p u_init at
     *        the period @p Ts when they are in their domain; nothing changed otherwise. On a
     *        `constexpr` design's Law<kRes, T>, whose gains are the type's, whether they are.
     */
    [[nodiscard]] constexpr bool take(const design::ESCGains<T>& g, T direction, T demodulation_phase, T u_init, T Ts) {
        if constexpr (kHeld) {
            const auto set = detail::esc_gain_set<kS>(g, direction, demodulation_phase, u_init, Ts);
            if (!set) {
                return false;
            }
            k_.set = *set;
            return true;
        } else {
            static_cast<void>(g);
            static_cast<void>(direction);
            static_cast<void>(demodulation_phase);
            static_cast<void>(u_init);
            static_cast<void>(Ts);
            return Store::ok; // checked once, when the type was formed: no trigonometry at start-up
        }
    }

    // ---- the tick -----------------------------------------------------------------------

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

    // ---- the limits it holds ------------------------------------------------------------

    /** @brief Whether the law holds a limit of the option kind @p Kind: the runtime does; a `constexpr` design's Law and its ::Tunable only where the design gives it. */
    template<typename Kind>
    static constexpr bool holds_limit = damp::is_same_v<Kind, design::kind::OptimumLimits> ? kOptimumLimit : kActuatorLimit;

    /** @brief Returns the limits as the law stores them (detail::Access). */
    [[nodiscard]] constexpr detail::ESCLimits<T> limits() const { return {.actuator = actuator_box(), .optimum = optimum_box()}; }

    /** @brief Puts @p lim in force, and û inside them, or refuses it: false, nothing changed (set_limits). */
    [[nodiscard]] constexpr bool take_limits(const detail::ESCLimits<T>& lim)
        requires kLimitsHeld
    {
        if (!admits(lim)) {
            return false;
        }
        if constexpr (kActuatorLimit) {
            actuator_lim_ = Bounds<1, T>(lim.actuator);
        }
        if constexpr (kOptimumLimit) {
            op_lim_ = Bounds<1, T>(lim.optimum);
        }
        uhat_ = within(uhat_);
        return true;
    }

    /** @brief @p x inside û's limits and the actuator limits, where held: the actuator limits win where the two do not meet. */
    [[nodiscard]] constexpr T within(T x) const {
        if constexpr (kOptimumLimit) {
            return clamp_input(optimum_box().saturate(x));
        } else {
            return clamp_input(x);
        }
    }

    /** @brief @p x clamped into the actuator limit, where held. */
    [[nodiscard]] constexpr T clamp_input(T x) const {
        if constexpr (kActuatorLimit) {
            return actuator_box().saturate(x);
        } else {
            return x;
        }
    }

    /** @brief The actuator limits: the member, a `constexpr` design's Law's constant, or unbounded where none is held. */
    [[nodiscard]] constexpr Bounds<1, T> actuator_box() const {
        if constexpr (!kActuatorLimit) {
            return Bounds<1, T>{};
        } else if constexpr (kLimitsHeld) {
            return actuator_lim_;
        } else {
            return Fixed::actuator;
        }
    }

    /** @brief û's limits: the member, a `constexpr` design's Law's constant, or unbounded where none is held. */
    [[nodiscard]] constexpr Bounds<1, T> optimum_box() const {
        if constexpr (!kOptimumLimit) {
            return Bounds<1, T>{};
        } else if constexpr (kLimitsHeld) {
            return op_lim_;
        } else {
            return Fixed::optimum;
        }
    }
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<typename T>
ExtremumSeekingController(const design::ESCResult<T>&) -> ExtremumSeekingController<T>;

namespace detail {

/**
 * @brief An extremum-seeking design deploys as ExtremumSeekingController. The structure is the
 *        design's (ESCStructure): a gradient low-pass at lowpass_omega = 0 is no filter and no state, and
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
        constexpr auto d = damp::as<T>(Res);
        return esc_gain_set<esc_structure(Res)>(d.gains, d.direction, d.demodulation_phase, d.u_init, d.Ts);
    }
};

} // namespace detail

} // namespace damp
