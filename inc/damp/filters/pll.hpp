// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file pll.hpp
 * @brief Synchronizes to a grid or another periodic signal with a phase-locked loop: design::pll →
 *        ThreePhasePLL, SinglePhasePLL, and DSOGIPLL.
 *
 * Every PLL takes the same design call, `design::pll({.frequency, .omega_n, .damping_ratio}, Ts, opts...)`:
 * the loop filter's PI from the phase loop's natural frequency and damping, about the frequency it
 * starts at. An option names the input it locks to, and each input has its own runtime.
 */

#include "damp/backend.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/anti_windup.hpp"
#include "damp/design/detail/limit_options.hpp"
#include "damp/design/options.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/update_status.hpp" // IWYU pragma: export
#include "damp/filters/sogi.hpp"
#include "damp/law.hpp" // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/math/transforms.hpp"
#include "damp/math/turns.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {

namespace design {

/**
 * @struct PLLSpec
 * @brief Sets a PLL's nominal frequency, and its phase loop's natural frequency and damping ratio.
 *
 * Pass it to `design::pll`. Each PLL's `gains()` and `set_gains()` read and retune it at run time. The
 * input's frequency is in Hz, and the loop's natural frequency ωn in rad/s, as every closed loop's. ωn is
 * not the loop's −3 dB bandwidth, which is about 2.06·ωn at ζ = 0.707. The loop settles in about
 * 4.6/(ζ·ωn): ωn = 2π·10 rad/s and ζ = 0.707 settle in about 0.1 s, a usual choice on a 50 or 60 Hz grid.
 *
 * @code
 * constexpr double kTs = 1e-4;
 * constexpr double kWn = 2.0 * damp::numbers::pi_v<double> * 10.0; // ωn [rad/s]: settles in about 0.1 s
 * constexpr auto   kPll = design::pll({.frequency = 50.0, .omega_n = kWn, .damping_ratio = 0.707}, kTs);
 * @endcode
 *
 * The loop filter is a PI from the per-unit phase error
 * @f$e = \sin(\theta - \hat\theta) \approx \theta - \hat\theta@f$ to the frequency offset
 * @f$\Delta f@f$ about nominal, in Hz. The phase integrates @f$2\pi(f + \Delta f)@f$. The linearized
 * phase loop is @f$2\pi(K_p s + K_i) / (s^2 + 2\pi K_p s + 2\pi K_i)@f$, so its natural frequency
 * @f$\omega_n@f$ and damping @f$\zeta@f$ set @f$K_p = 2\zeta\omega_n / (2\pi)@f$ and
 * @f$K_i = \omega_n^2 / (2\pi)@f$.
 *
 * @tparam T Scalar type (deduced from the first field given when the type is named)
 */
template<typename T = double>
struct PLLSpec {
    T                        frequency{};         ///< Nominal frequency f [Hz], finite and > 0, or any in a band that reaches 0 Hz or below: the loop starts at it, and Δf is the offset from it
    damp::type_identity_t<T> omega_n{};           ///< Linearized phase-loop natural frequency ωn [rad/s], finite and > 0
    damp::type_identity_t<T> damping_ratio{T{1}}; ///< Linearized phase-loop damping ratio ζ, finite and > 0 (default 1)

    /** @brief The same spec in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr PLLSpec<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

// The scalar from the first field given (double for an integer), by guides, so clang deduces it
// inside a template too (llvm/llvm-project#114870). Every field is T, so one field alone, which a
// guide reads as the first, deduces the same type.

/** @brief PLLSpec{.frequency = f}, or another field alone: the scalar is the value's. */
template<typename T = double>
    requires damp::is_arithmetic_v<T>
PLLSpec(T) -> PLLSpec<detail::literal_scalar_t<T>>;
/** @brief PLLSpec{.frequency = f, .omega_n = w}: the scalar is f's. */
template<typename T = double>
    requires damp::is_arithmetic_v<T>
PLLSpec(T, damp::type_identity_t<detail::literal_scalar_t<T>>) -> PLLSpec<detail::literal_scalar_t<T>>;
/** @brief The same, with the damping ratio. */
template<typename T = double>
    requires damp::is_arithmetic_v<T>
PLLSpec(T, damp::type_identity_t<detail::literal_scalar_t<T>>, damp::type_identity_t<detail::literal_scalar_t<T>>) -> PLLSpec<detail::literal_scalar_t<T>>;

/**
 * @struct ThreePhase
 * @brief Locks a PLL to a balanced three-phase input, given as the phases [a, b, c].
 *
 * This is the default of `design::pll`. The design deploys as `ThreePhasePLL`, the
 * synchronous-reference-frame PLL, whose `step()` takes the three phase samples.
 */
template<typename T = double>
struct ThreePhase {
    using option_kind = kind::PLLInput; ///< Design option kind (PLL input mode)

    /** @brief The same input in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr ThreePhase<U> as() const {
        return {};
    }
};

/**
 * @struct SinglePhase
 * @brief Locks a PLL to a single-phase input, with a quadrature generator that builds its second axis.
 *
 * The design deploys as `SinglePhasePLL`, whose `step()` takes one sample. Its quadrature generator,
 * an `MSTOGI`, also rejects a DC offset. `sogi_gain` is the generator's damping gain: a lower one
 * filters harmonics harder and settles later.
 *
 * An `integrator_leak` above 0 bleeds the loop filter's integral toward 0, so that a transient or a
 * biased phase error does not leave a lasting frequency offset. The leak costs lock accuracy: away
 * from the nominal frequency it leaves a steady phase error.
 *
 * @code
 * constexpr double kTs = 1e-4;
 * constexpr double kWn = 2.0 * damp::numbers::pi_v<double> * 10.0; // ωn [rad/s]
 * constexpr auto   kPll = design::pll(
 *     {.frequency = 50.0, .omega_n = kWn}, kTs, design::SinglePhase{.integrator_leak = 0.5, .sogi_gain = 1.0});
 * @endcode
 */
template<typename T = double>
struct SinglePhase {
    using option_kind = kind::PLLInput;                            ///< Design option kind (PLL input mode)
    T                        integrator_leak{};                    ///< Rate the loop filter's integral bleeds at, 1 over its time constant [1/s], in [0, 1/Ts]; 0 (default) is a pure integrator
    damp::type_identity_t<T> sogi_gain{damp::numbers::sqrt2_v<T>}; ///< Quadrature-generator damping gain, finite and > 0 (typically 1–2; default √2)

    /** @brief The same input in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr SinglePhase<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/** @brief SinglePhase{.integrator_leak = a}, or .sogi_gain alone: the scalar is the value's, double for an integer. */
template<typename T = double>
    requires damp::is_arithmetic_v<T>
SinglePhase(T) -> SinglePhase<detail::literal_scalar_t<T>>;
/** @brief SinglePhase{.integrator_leak = a, .sogi_gain = k}: the scalar is a's. */
template<typename T = double>
    requires damp::is_arithmetic_v<T>
SinglePhase(T, damp::type_identity_t<detail::literal_scalar_t<T>>) -> SinglePhase<detail::literal_scalar_t<T>>;

/**
 * @struct PositiveSequence
 * @brief Locks a PLL to the positive sequence of an unbalanced or distorted three-phase input.
 *
 * The design deploys as `DSOGIPLL`, which separates the sequences with two quadrature generators
 * ahead of the same loop filter. Its `step()` takes the input's @f$\alpha\beta@f$ components,
 * `clarke_transform(v_abc)`. `sogi_gain` is the generators' damping gain: a lower one filters
 * harmonics harder and settles later. Set `reject_dc = true` when the components carry a DC offset,
 * a current sensor's for example. Each generator then takes the offset out of its quadrature.
 *
 * @code
 * constexpr double kTs = 1e-4;
 * constexpr double kWn = 2.0 * damp::numbers::pi_v<double> * 10.0; // ωn [rad/s]
 * constexpr auto   kPll = design::pll(
 *     {.frequency = 50.0, .omega_n = kWn}, kTs, design::PositiveSequence{.reject_dc = true});
 * @endcode
 */
template<typename T = double>
struct PositiveSequence {
    using option_kind = kind::PLLInput;        ///< Design option kind (PLL input mode)
    T    sogi_gain{damp::numbers::sqrt2_v<T>}; ///< Damping gain of both quadrature generators, finite and > 0 (typically 1–2; default √2)
    bool reject_dc{false};                     ///< Whether both generators take a DC offset out of the quadrature, an MSTOGI each in place of a SOGI (default false)

    /** @brief The same input in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr PositiveSequence<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/** @brief PositiveSequence{.sogi_gain = k}: the scalar is k's, double for an integer. */
template<typename T = double>
    requires damp::is_arithmetic_v<T>
PositiveSequence(T) -> PositiveSequence<detail::literal_scalar_t<T>>;
/** @brief The same, with .reject_dc. */
template<typename T = double>
    requires damp::is_arithmetic_v<T>
PositiveSequence(T, bool) -> PositiveSequence<detail::literal_scalar_t<T>>;

/**
 * @brief Holds the design of a phase-locked loop: its spec, its period, its frequency band, its
 *        loop filter's PI design, the input it locks to, and whether and why it failed.
 *
 * @tparam Input What it locks to: ThreePhase, SinglePhase, or PositiveSequence. It selects the runtime
 *               that `Law<kRes, T>` and `PLL pll{res}` are.
 */
template<typename T = double, template<typename> class Input = ThreePhase>
struct [[nodiscard]] PLLResult {
    PLLSpec<T>         gains{};       ///< Nominal frequency f, natural frequency ωn, and damping ζ
    T                  Ts{};          ///< Design sample period [s]
    FrequencyLimits<T> limits{};      ///< Band the frequency is clamped into [Hz], as given
    PIDResult<T>       loop_filter{}; ///< PI loop filter: Kp, Kᵢ, its tracking time Kp/Kᵢ, and its limits on Δf [Hz], the band less the nominal frequency
    Input<T>           input{};       ///< What it locks to, with its front end's settings

    bool         success{false};                          ///< True when status == DesignStatus::ok
    DesignStatus status{DesignStatus::invalid_parameter}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    constexpr PLLResult<U, Input> as() const {
        return detail::convert<T, U>(*this);
    }
};

} // namespace design

namespace detail {

/**
 * @brief The loop filter's gains of `spec` with a tick every @p Ts, per unit phase error, and the
 *        tracking time T_t = Tᵢ = Kp/Kᵢ that back-calculates it off a clamp; nullopt for what
 *        sampled_pole_pair refuses
 *
 * For a small error, each tick advances θ̂ by Ts·2π(Kp e + I) and adds Kᵢ Ts e to I, so the phase error has
 * the characteristic polynomial z² − (2 − P − Q) z + (1 − P), P = 2π Kp Ts and Q = 2π Kᵢ Ts². Its roots are
 * the spec's pair at z = e^{s·Ts} for P = 1 − z₁z₂ and Q = (1 − z₁)(1 − z₂). A quadrature generator ahead
 * of the loop only adds lag.
 */
template<typename T>
[[nodiscard]] constexpr damp::optional<design::PIDGains<T>> pll_loop_gains(const design::PLLSpec<T>& spec, T Ts) {
    const auto pair = sampled_pole_pair(spec.omega_n, spec.damping_ratio, Ts);
    if (!pair) {
        return damp::nullopt;
    }
    const T turn = T{2} * damp::numbers::pi_v<T> * Ts;
    const T Kp = pair->decay / turn;
    const T Ki = (pair->reach / turn) / Ts;
    if (!damp::finite_positive(Kp) || !damp::finite_positive(Ki)) {
        return damp::nullopt;
    }
    return design::PIDGains<T>{.Kp = Kp, .Ki = Ki, .tracking_time = Kp / Ki};
}

/** @brief The highest frequency [Hz] a PLL on a balanced three-phase input runs at over @p Ts: half the sample rate. */
template<typename T>
[[nodiscard]] constexpr T highest_pll_frequency(const design::ThreePhase<T>& /*input*/, T Ts) {
    return T{1} / (T{2} * Ts);
}

/** @brief The same behind a quadrature generator: the highest it runs at (highest_resonator_frequency); 0, which no band reaches, for settings a tick cannot run on. */
template<typename T>
[[nodiscard]] constexpr T highest_pll_frequency(const design::SinglePhase<T>& input, T Ts) {
    // a tick bleeds the integral toward 0 and not past it: a leak from 0 to 1/Ts
    const T    share = input.integrator_leak * Ts;
    const bool bleeds = damp::finite_non_negative(input.integrator_leak) && damp::finite_non_negative(share) && share <= T{1} + (T{2} * eps<T>()); // 1/Ts rounds in float
    return (bleeds && damp::finite_positive(input.sogi_gain)) ? highest_resonator_frequency<Washout::held>(input.sogi_gain, Ts) : T{0};
}

/** @brief The same behind two quadrature generators. */
template<typename T>
[[nodiscard]] constexpr T highest_pll_frequency(const design::PositiveSequence<T>& input, T Ts) {
    return damp::finite_positive(input.sogi_gain) ? highest_resonator_frequency<Washout::held>(input.sogi_gain, Ts) : T{0};
}

/** @brief Whether a PLL on @p input takes a DC offset out of the quadrature: what its reject_dc says, where it has one. */
template<typename Input>
[[nodiscard]] constexpr bool pll_rejects_dc(const Input& input) {
    if constexpr (requires { input.reject_dc; }) {
        return input.reject_dc;
    } else {
        static_cast<void>(input);
        return true;
    }
}

/**
 * @brief A PLL's spec, band, and input, beside its loop filter's own gains: the members it holds, or
 *        the constants of a `constexpr` design's Law<kRes, T>
 *
 * @tparam W Whether its quadrature generators hold a washout: none on the Law of a PositiveSequence without reject_dc
 */
template<typename T, template<typename> class Input, Washout W = Washout::held, Checked C = Checked::at_run_time>
struct PLLGainSet {
    static constexpr Checked checked = C; ///< Where its design is checked: where_declared for a `constexpr` design's Law, whose valid() is true
    static constexpr Washout washout = W; ///< Whether its quadrature generators hold a washout

    design::PLLSpec<T>         gains{};  ///< f, ω_n, and ζ
    design::FrequencyLimits<T> limits{}; ///< The band as given [Hz]

    [[no_unique_address]] Input<T> input{}; ///< Its front end's settings: none on a three-phase input

    /** @brief Whether the PLL holds what @p in needs: a washout to reject a DC offset. */
    [[nodiscard]] static constexpr bool admits(const Input<T>& in) { return W == Washout::held || !pll_rejects_dc(in); }
};

/** @brief The band [Hz] a PLL on @p input is clamped into (tracked_band). */
template<typename T, typename Input>
[[nodiscard]] constexpr damp::optional<Bounds<1, T>> pll_band(const design::FrequencyLimits<T>& limits, T frequency, const Input& /*input*/, T highest) {
    return tracked_band(limits, frequency, highest);
}

/**
 * @brief The same of a three-phase input, which has no quadrature generator to tune, so the vector may stand still or turn either
 *        way: a band whose lower end is 0 or below holds the frequency within ± @p highest, and the nominal one is any in it
 */
template<typename T>
[[nodiscard]] constexpr damp::optional<Bounds<1, T>> pll_band(const design::FrequencyLimits<T>& limits, T frequency, const design::ThreePhase<T>& /*input*/, T highest) {
    if (!limits.valid() || limits.lower > T{0}) {
        return tracked_band(limits, frequency, highest);
    }
    const T lower = damp::max(limits.lower, -highest);
    const T upper = damp::min(limits.upper, highest);
    if (!damp::isfinite(frequency) || !damp::isfinite(highest) || !(lower < upper) || !(frequency >= lower) || !(frequency <= upper)) {
        return damp::nullopt;
    }
    return Bounds<1, T>{.lower = ColVec<1, T>{lower}, .upper = ColVec<1, T>{upper}};
}

/**
 * @brief The box [Hz] on the loop filter's output, the offset about nominal, that holds the frequency
 *        in the band: @p limits (pll_band) less f
 *
 * nullopt for what design::pll refuses as invalid_parameter, and for a @p Ts that is not finite and
 * positive: the one check of the design, the constructors, set_gains, and set_limits.
 */
template<typename T, template<typename> class Input>
[[nodiscard]] constexpr damp::optional<Bounds<1, T>> pll_offset_box(const design::PLLSpec<T>& spec, const design::FrequencyLimits<T>& limits, const Input<T>& input, T Ts) {
    if (!pll_loop_gains(spec, Ts)) {
        return damp::nullopt;
    }
    const auto band = pll_band(limits, spec.frequency, input, highest_pll_frequency(input, Ts));
    if (!band) {
        return damp::nullopt;
    }
    return Bounds<1, T>{.lower = ColVec<1, T>{band->lower(0) - spec.frequency}, .upper = ColVec<1, T>{band->upper(0) - spec.frequency}};
}

} // namespace detail

namespace design {

/** @brief The loop filter's gains and its box under the designs' own detail: design::pll forms them as the PLL's set_gains does. */
namespace detail {

using ::damp::detail::pll_loop_gains;
using ::damp::detail::pll_offset_box;

/** @brief The options design::pll takes: the band it tracks in, and what it locks to. */
using pll_options = option_set<kind::FrequencyLimits, kind::PLLInput>;

/** @brief The result of a design in the scalar @p T on the input option @p Option. */
template<typename T, typename Option>
struct pll_result;

/** @brief The same, the option's template named. */
template<typename T, template<typename> class Input, typename U>
struct pll_result<T, Input<U>> {
    using type = PLLResult<T, Input>; ///< The result
};

} // namespace detail

/**
 * @brief Designs a phase-locked loop about a nominal frequency, its PI loop filter computed from the
 *        phase loop's natural frequency and damping ratio.
 *
 * Designs a phase-locked loop (PLL), which locks onto the phase and the frequency of a sine, such as a
 * grid's voltage. Give it the nominal frequency, and the natural frequency @f$\omega_n@f$ and the damping @f$\zeta@f$ of its
 * phase loop. An input option says what it locks to, and so which runtime runs it: `ThreePhasePLL` on
 * balanced phases, the default, `SinglePhasePLL` with a `SinglePhase`, and `DSOGIPLL` with a
 * `PositiveSequence`, on an unbalanced or distorted grid.
 *
 * The loop settles in about 4.6/(ζ·ωn) after a phase jump or a step in frequency. ωn = 2π·10 rad/s with
 * ζ = 0.707 settles in about 0.1 s, a usual choice on a 50 or 60 Hz grid, and 2π·30 rad/s in about 35 ms.
 * A slower loop passes over more of the grid's harmonics, and, on a `ThreePhase` input, over the ripple
 * at twice the line frequency that an unbalance leaves. A faster one follows a phase jump sooner.
 *
 * Deploy the result as `Law<kRes, T>`, or as `PLL pll{res.as<float>()}` to retune it at run time.
 * `step(…)` ticks at the design's `Ts`, and `step(…, Ts)` over a period you measure each time. θ̂ is a
 * `TurnPhase`, an angle held in turns on an integer count, which the Park transforms take as it is;
 * `theta.to_radians()` reads it in [−π, π]. A step advances θ̂ at f̂ to its sample, corrects f̂ from the
 * sample, and returns θ̂ of that sample, the angle that turns the sample's currents into the grid's
 * frame. `phase()` reads it again, and `phase_after(dt)` gives the phase dt later, for a command
 * applied then.
 *
 * @code
 * constexpr double kTs = 1e-4;
 * constexpr double kWn = 2.0 * damp::numbers::pi_v<double> * 10.0; // ωn [rad/s]: settles in about 0.1 s
 * constexpr auto   kPll = design::pll({.frequency = 50.0, .omega_n = kWn, .damping_ratio = 0.707}, kTs);
 * static constinit Law<kPll, float> pll; // a ThreePhasePLL on the design's constants
 * // each tick: const auto i_dq = clarke_park_transform(i_abc, pll.step(v_abc)); // the currents in this sample's frame
 * @endcode
 *
 * @param spec Nominal frequency [Hz], phase-loop natural frequency ωn [rad/s], and damping ratio ζ.
 * @param Ts Sample period [s], finite and positive.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Design result (@ref PLLResult) holding the spec, Ts, frequency limits, PI loop filter, and input configuration.
 *
 * @par Options
 * - `FrequencyLimits`: the loop filter's output is clamped so that the frequency stays in them. Its
 *   integral holds against that clamp, back-calculated with the tracking time Tᵢ = Kp/Kᵢ. Without
 *   this option the limits are half the nominal frequency either side of it, 25 to 75 Hz about
 *   50 Hz. The upper end is held to the highest frequency the input's front end runs at: 90 % of a
 *   quadrature generator's stability bound, or half the sample rate on a `ThreePhase` input. With a
 *   lower end of 0 or below, which only a `ThreePhase` input takes, the PLL follows a signal that
 *   stands still or turns either way, such as a motor's, and the nominal frequency may be 0.
 * - `ThreePhase`: the default, a balanced three-phase input.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: `frequency`, `omega_n`, or `damping_ratio` is not finite and positive, or
 *   the pair they set oscillates at or above the Nyquist frequency;
 *   `FrequencyLimits` has an end that is not finite, or nothing between its ends; a `SinglePhase` or a
 *   `PositiveSequence` has a lower limit of 0 Hz or below, where its quadrature generator cannot run;
 *   the nominal frequency is above the upper end or above what the front end runs at, or outside limits
 *   that reach 0 Hz or below; a `SinglePhase` has an `integrator_leak` outside [0, 1/Ts]; or a
 *   `sogi_gain` is not finite and positive.
 *
 * @par Algorithm
 * The loop filter is a PI from the per-unit phase error @f$e = \sin(\theta - \hat\theta)@f$ to the
 * frequency's offset @f$\Delta f@f$ about nominal, in Hz, and the phase integrates
 * @f$2\pi(f + \Delta f)@f$. For a small phase error, @f$e \approx \theta - \hat\theta@f$, the linearized
 * phase loop is
 * @f[
 *   \frac{2\pi(K_p s + K_i)}{s^2 + 2\pi K_p s + 2\pi K_i}.
 * @f]
 * The gains place its poles at @f$z = e^{s T_s}@f$, @f$s@f$ the roots of
 * @f$s^2 + 2\zeta\omega_n s + \omega_n^2@f$, on the loop as it ticks at `Ts`:
 * @f[
 *   K_p = \frac{1 - z_1 z_2}{2\pi T_s},\qquad K_i = \frac{(1 - z_1)(1 - z_2)}{2\pi T_s^2},
 * @f]
 * per unit phase error, which tend to @f$2\zeta\omega_n / (2\pi)@f$ and @f$\omega_n^2 / (2\pi)@f$ at a
 * small @f$\omega_n T_s@f$. The loop filter's tracking time is @f$T_i = K_p / K_i@f$, which back-calculates the integral when the frequency is at a limit.
 *
 * @see "Grid Converters for Photovoltaic and Wind Power Systems" (Teodorescu, Liserre &
 *      Rodríguez, 2011), ch. 8: the linearized SRF-PLL and its PI tuning
 */
template<typename T, typename... Opts>
    requires damp::floating_point<T>
[[nodiscard]] constexpr auto pll(const PLLSpec<T>& spec, T Ts, const Opts&... opts) {
    detail::pll_options::check<Opts...>();
    using Result = detail::pll_result<T, detail::option_t<kind::PLLInput, ThreePhase<T>, Opts...>>::type;
    if (!damp::finite_positive(Ts)) {
        (static_cast<void>(opts), ...);
        return detail::refused<Result>(DesignStatus::invalid_sample_time);
    }
    const auto               input = damp::as<T>(detail::option<kind::PLLInput>(ThreePhase<T>{}, opts...));
    const T                  half = spec.frequency / T{2};
    const FrequencyLimits<T> limits = damp::as<T>(detail::option<kind::FrequencyLimits>(FrequencyLimits<T>{.lower = half, .upper = spec.frequency + half}, opts...));
    const auto               box = detail::pll_offset_box(spec, limits, input, Ts);
    if (!box) {
        return detail::refused<Result>(DesignStatus::invalid_parameter);
    }
    const auto gains = detail::pll_loop_gains(spec, Ts);
    const auto loop = design::pid(
        Parallel<T>{.Kp = gains->Kp, .Ki = gains->Ki},
        Ts,
        AntiWindup<T>{.tracking_time = gains->tracking_time},
        ActuatorLimits<1, T>{.lower = {box->lower(0)}, .upper = {box->upper(0)}}
    );
    if (!loop.success) {
        return detail::refused<Result>(loop.status); // the loop filter's: empty, as every refusal
    }
    Result out{.gains = spec, .Ts = Ts, .limits = limits, .loop_filter = loop, .input = input};
    return detail::set_status(out, DesignStatus::ok);
}

/** @brief Refuses a call without `Ts`. */
template<typename T = double, typename... Opts>
    requires(!detail::gives_sample_time<Opts...>)
constexpr auto pll(const PLLSpec<T>& spec, const Opts&... opts) {
    detail::refuse_without_ts<T, Opts...>();
    return pll(spec, T{0}, opts...);
}

} // namespace design

namespace detail {

/** @brief PLL phase error v_q / |v| = sin(θ − θ̂); 0 where |v|² is below the smallest normal number.
 *
 * |v| is √(d² + q²), one square root and one division: a PLL's input is a voltage or a signal in
 * its own units, whose square cannot overflow, so hypot's scaling (a second division) buys nothing.
 * A lost input decays into the subnormals and can stop there, where a step too small to round
 * leaves the SOGI state unchanged. Without the floor the ratio stays full scale and keeps driving
 * the loop filter on any CPU that does not flush subnormals to zero; it reads an amplitude below
 * √min (1.1·10⁻¹⁹ in float) as no signal.
 */
template<typename T>
[[nodiscard]] constexpr T normalized_phase_error(const DirectQuadrature<T>& dq) {
    const T m2 = (dq.d * dq.d) + (dq.q * dq.q);
    return (m2 >= damp::numeric_limits<T>::min()) ? (dq.q / damp::sqrt(m2)) : T{0};
}

/**
 * @brief What the three PLLs share: the loop filter, the spec and the band, the phase and frequency
 *        estimates, and whether their design ran
 *
 * Built from design::pll's result for this input; gains() and set_gains() read and retune it in normal
 * units (PLLSpec), the loop filter taking Kp, Kᵢ, and its tracking time with its integral kept, and
 * set_gains(res) takes another design's whole. frequency_limits() and set_limits(opts...) are its band.
 *
 * @tparam Input What it locks to (design::ThreePhase, SinglePhase, or PositiveSequence)
 * @tparam Gains Where its gains live: void, the default, for members, or a `constexpr` design's Law's store
 */
template<typename T, template<typename> class Input, typename Gains = void>
class PLLLoop {
protected:
    using Store = gain_store_t<Gains, PLLGainSet<T, Input>>; ///< Where the spec, the band, and the input's settings live: members, or a `constexpr` design's constants
    static constexpr bool kHeld = !Store::constant;          ///< They are members: set_gains and set_limits change them

private:
    using LoopFilter = Store::template sub<0, PIController<T>>; ///< The PI, on the PLL's spelling

protected:
    // ---- members ------------------------------------------------------------------------

    [[no_unique_address]] Store k_{};         ///< f, ω_n, ζ, the band, and the input's settings: members, or no storage on a `constexpr` design's Law<kRes, T>
    TurnPhase<T>                phase_{};     ///< θ̂ of the last sample taken
    T                           frequency_{}; ///< [Hz] f̂

private:
    LoopFilter   loop_{};                        ///< The PI: its fixed-rate tick at the design's Ts, its tick over a measured one
    UpdateStatus last_status_{UpdateStatus::ok}; ///< What the last step did with its sample

    /** @brief Built from a successful design; always true, in no storage, on a `constexpr` design's Law and ::Tunable. */
    [[no_unique_address]] Validity<Store::Set::checked> valid_{false};

public:
    // ---- constructors -------------------------------------------------------------------

    constexpr PLLLoop() = default;

    /** @brief From its design, at its nominal frequency clamped into the band, as reset() starts it. */
    constexpr explicit PLLLoop(const design::PLLResult<T, Input>& result)
        : loop_(result.loop_filter),
          // not one this scalar cannot hold
          valid_(design_runs(result.success, result.status) && pll_offset_box(result.gains, result.limits, result.input, result.Ts).has_value()) {
        if constexpr (kHeld) {
            k_.set = {.gains = result.gains, .limits = result.limits, .input = result.input};
        }
        frequency_ = start_frequency();
    }

    // ---- gains --------------------------------------------------------------------------

    /** @brief Returns the nominal frequency f [Hz], and the phase loop's natural frequency ωn [rad/s] and damping ζ in force. */
    [[nodiscard]] constexpr design::PLLSpec<T> gains() const { return k_->gains; }

    /**
     * @brief Retunes the phase loop from a new spec, which sets the loop filter's Kp, Kᵢ, and tracking time.
     *
     * The phase, the frequency it tracks, and the band are kept. A new nominal frequency is the one the next
     * reset() starts from and an integrator_leak bleeds toward.
     * @return True when it is set. False, with nothing changed, on a PLL that is not valid() or for a spec
     *         design::pll would refuse in this band.
     */
    [[nodiscard]] constexpr bool set_gains(const design::PLLSpec<T>& spec)
        requires kHeld
    {
        return take(spec, k_->limits, k_->input);
    }

    /**
     * @brief Installs another design for this input, in any scalar: its spec and its input's settings.
     *
     * The phase, the frequency it tracks, and the band are kept. A PLL that is not valid() starts on the
     * design instead, its band included, as one built from it.
     * @return True when it is installed. False, with nothing changed, for a failed design, one for another
     *         sample_time(), one whose spec does not fit the band in force, one this scalar cannot hold, or,
     *         on a `constexpr` design's ::Tunable, a reject_dc its design left out.
     */
    template<typename U>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::PLLResult<U, Input>& result) {
        const auto design = damp::as<T>(result);
        if (!design.success || !pll_offset_box(design.gains, design.limits, design.input, design.Ts)) {
            return false;
        }
        if (!valid()) {
            *this = PLLLoop{design};
            return true;
        }
        return design.Ts == sample_time() && take(design.gains, k_->limits, design.input);
    }

    /** @brief Returns what it locks to, with its front end's settings in force. */
    [[nodiscard]] constexpr Input<T> input() const { return k_->input; }

    /** @brief Returns the period the design was made for [s], which step(…) without a Ts ticks at. */
    [[nodiscard]] constexpr T sample_time() const { return loop_.sample_time(); }

    // ---- limits -------------------------------------------------------------------------

    /** @brief Returns the band the frequency is clamped into [Hz], as given: its upper end is also held to what the front end runs at. */
    [[nodiscard]] constexpr design::FrequencyLimits<T> frequency_limits() const { return k_->limits; }

    /**
     * @brief Moves the band the frequency is clamped into, at once.
     *
     * It takes `FrequencyLimits`, as the design does.
     *
     * @param opts The new band
     * @return True when it is moved. False, with nothing changed, on a PLL that is not valid(), for a band
     *         that is not one, or for one that leaves the nominal frequency above it.
     */
    template<typename... Opts>
        requires(kHeld && sizeof...(Opts) > 0)
    [[nodiscard]] constexpr bool set_limits(const Opts&... opts) {
        return detail::set_limit_options<detail::option_set<design::kind::FrequencyLimits>>(*this, opts...);
    }

    // ---- state --------------------------------------------------------------------------

    /** @brief Returns the PI loop filter, to read: its gains, its integral, and its limits on the frequency's offset [Hz] about nominal. */
    [[nodiscard]] constexpr const auto& loop_filter() const { return loop_; }

    /** @brief Returns the frequency estimate f̂ [Hz], inside the band. */
    [[nodiscard]] constexpr T frequency() const { return frequency_; }

    /** @brief Returns the phase estimate θ̂ of the last sample step() took, in turns: the angle park_transform takes for that sample, 0 before the first. */
    [[nodiscard]] constexpr TurnPhase<T> phase() const { return phase_; }

    /**
     * @brief Returns θ̂ advanced at f̂ over @p dt [s]: the phase a command applied dt after the last sample meets.
     *
     * `phase_after(sample_time())` is exactly what the next step() returns: θ̂ of a sample is predicted from the
     * samples before it, and the sample itself corrects only f̂ and the phase after it. A converter whose command takes effect 1.5 periods after its sample, the computation's
     * period and half the PWM's, rotates it with `phase_after(1.5f * pll.sample_time())`.
     */
    [[nodiscard]] constexpr TurnPhase<T> phase_after(T dt) const { return phase_ + TurnStep{frequency_ * dt}; }

    /** @brief Returns false when it was built from a failed design, or default-constructed: every sample is then refused. */
    [[nodiscard]] constexpr bool valid() const { return valid_ && loop_.valid(); }

    /**
     * @brief Returns what the last step did with its sample: taken, or refused.
     *
     * A step refuses every sample on a PLL that is not valid(), a sample or a measured period that is not
     * finite, and a negative period. On a running PLL a refused sample leaves the loop filter and the front
     * end as they were, and θ̂ advances at f̂ over the period, so a dropped sample costs no phase. A period
     * that is refused moves nothing. A measured period of 0 is taken and moves nothing.
     */
    constexpr UpdateStatus last_status() const { return last_status_; }

protected:
    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Whether a step ticks the loop on its sample, @p finite or not, over @p Ts; on a refused
     *        one θ̂ advances at f̂ over a usable period to the sample's time, and nothing else moves. Kept
     *        for last_status().
     */
    [[nodiscard]] constexpr bool take_sample(bool finite, T Ts) {
        const bool runs = valid() && period_usable(Ts);
        last_status_ = (runs && finite) ? UpdateStatus::ok : UpdateStatus::refused;
        if (runs && !finite) {
            advance_phase(phase_, Ts);
        }
        return runs && finite && Ts > T{0}; // over no time nothing moves
    }

    /** @brief The frequency and the phase back at the design's start, the loop filter at rest and the last status forgotten: what every PLL's reset() shares. */
    constexpr void restart() {
        loop_.reset();
        phase_ = TurnPhase<T>{};
        frequency_ = start_frequency();
        last_status_ = UpdateStatus::ok;
    }

    /** @brief The same at a known phase and frequency: the loop filter's integral holds the frequency's offset. False, nothing changed, for a frequency the band does not hold. */
    [[nodiscard]] constexpr bool restart(TurnPhase<T> theta, T frequency) {
        const auto offset = detail::Access::limits(loop_).actuator; // the band less nominal
        const T    off = formed(frequency - k_->gains.frequency);
        if (!valid() || !damp::isfinite(frequency) || !(off >= offset.lower(0)) || !(off <= offset.upper(0))) {
            return false;
        }
        restart();
        loop_.set_i_term(off);
        phase_ = theta;
        frequency_ = frequency;
        return true;
    }

    /** @brief The loop filter's integral less the share of it that a @p leak [1/s] bleeds over @p Ts: emptied by a late sample's, not past zero. */
    constexpr void bleed(T leak, T Ts) {
        loop_.set_i_term(loop_.i_term() - (damp::min(leak * Ts, T{1}) * loop_.i_term()));
    }

    /**
     * @brief One tick of the loop on the phase error @p e of this sample: the frequency, nominal plus
     *        the loop filter's offset, which the next step advances θ̂ at
     *
     * @tparam Rate The loop filter's fixed-rate tick at the design's T_s (@p Ts is sample_time()),
     *              or its tick over the measured @p Ts
     */
    template<detail::TickRate Rate>
    constexpr void lock(T e, T Ts) {
        T offset{};
        if constexpr (Rate == detail::TickRate::fixed) {
            offset = loop_.step(e, T{0});
        } else {
            offset = loop_.step(e, T{0}, Ts);
        }
        frequency_ = k_->gains.frequency + offset;
    }

    /** @brief @p theta advanced at f̂ over @p Ts, from the last sample to the one a step takes: an integer addition, which wraps at one turn. */
    constexpr void advance_phase(TurnPhase<T>& theta, T Ts) const { theta += TurnStep{frequency_ * Ts}; }

private:
    // ---- installing a design ------------------------------------------------------------

    // ---- the limits it holds ------------------------------------------------------------

    friend struct detail::Access; // set_limits, on the limits as stored

    /** @brief Returns the band as the loop stores it (detail::Access). */
    [[nodiscard]] constexpr design::FrequencyLimits<T> limits() const { return k_->limits; }

    /** @brief Puts @p lim in force, or refuses it: false, nothing changed (set_limits). */
    [[nodiscard]] constexpr bool take_limits(const design::FrequencyLimits<T>& lim)
        requires kHeld
    {
        return take(k_->gains, lim, k_->input);
    }

    /** @brief Where the PLL starts: the nominal frequency, or the end of the band it lies below. */
    [[nodiscard]] constexpr T start_frequency() const {
        const auto offset = detail::Access::limits(loop_).actuator; // the band less nominal
        return k_->gains.frequency + damp::clamp(T{0}, offset.lower(0), offset.upper(0));
    }

    /** @brief Install @p spec, @p lim, and @p input, the tracked frequency kept but for the band's clamp: false, nothing changed, where the design would refuse them. */
    [[nodiscard]] constexpr bool take(const design::PLLSpec<T>& spec, const design::FrequencyLimits<T>& lim, const Input<T>& input) {
        const auto box = pll_offset_box(spec, lim, input, sample_time());
        if (!valid() || !box || !Store::Set::admits(input)) {
            return false;
        }
        const T integral = loop_.i_term() + formed(k_->gains.frequency - spec.frequency); // the integral is about nominal: the frequency it holds stays
        if (!loop_.set_gains(*pll_loop_gains(spec, sample_time()))) {
            return false;
        }
        static_cast<void>(loop_.set_limits(design::ActuatorLimits<1, T>{.lower = box->lower(0), .upper = box->upper(0)})); // a box, as pll_offset_box gives it
        loop_.set_i_term(integral);
        k_.set.gains = spec;
        k_.set.limits = lim;
        k_.set.input = input;
        frequency_ = damp::clamp(frequency_, spec.frequency + box->lower(0), spec.frequency + box->upper(0));
        return true;
    }
};

} // namespace detail

/**
 * @brief Locks to the phase and the frequency of a single-phase signal.
 *
 * Build it from a `design::pll` with a `design::SinglePhase`: another input's design does not compile.
 * Call `step(v)` once per sample at the design's `Ts`, or `step(v, Ts)` over a period you measure each
 * time, and `frequency()` gives f̂ [Hz]. At lock θ̂ is the θ of an input A·cos θ. The lock does not depend
 * on the amplitude A. A step returns θ̂ of its sample, which `phase()` then reads, and `phase_after(dt)`
 * gives the phase dt later, for a command applied then.
 *
 * @code
 * constexpr double kTs = 1e-4;
 * constexpr double kWn = 2.0 * damp::numbers::pi_v<double> * 10.0; // ωn [rad/s]: settles in about 0.1 s
 * constexpr auto   kPll = design::pll(
 *     {.frequency = 50.0, .omega_n = kWn, .damping_ratio = 0.707}, kTs, design::SinglePhase{});
 *
 * static constinit Law<kPll, float> pll; // a SinglePhasePLL on the design's constants
 * // each tick: const TurnPhase<float> theta = pll.step(v); // this sample's phase
 * @endcode
 *
 * It is an estimator, not a controller. Give its phase or its frequency to a law, such as the
 * `PRController` of a current loop. It has no reference, so it is not a `SISOController`, and `design::cascade`
 * does not take it.
 *
 * `gains()` and `set_gains(spec)` read and retune the phase loop, and `frequency_limits()` and `set_limits(opts...)`
 * read and move the band the frequency is clamped into. The loop filter's integral holds against that
 * clamp. Call them between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
 *
 * θ̂ is a `TurnPhase`, which `park_transform` takes as it is: `theta.to_radians()` reads it in radians, in
 * [−π, π], and `sincos_turns(theta)` gives its sine and cosine.
 *
 * @tparam T     Scalar type, float or double.
 * @tparam Gains Where the gains live: void, the default, for members, or the constants of a
 *               `constexpr` design's Law<kRes, T>.
 *
 * @par Algorithm
 * A quadrature generator that rejects a DC offset, an `MSTOGI` at the estimated frequency, builds the pair
 * @f$(v', qv')@f$ from the input. The Park transform on the phase estimate projects it onto the
 * @f$q@f$ axis, @f$v_q = A\sin(\theta - \hat\theta)@f$. Divided by the detected amplitude, that is the
 * phase error, so the loop gains are per unit. The PI loop filter turns it into the frequency's offset
 * from nominal, and the phase integrates the frequency, in turns on an integer count that wraps at one turn.
 */
template<typename T = float, typename Gains = void>
class SinglePhasePLL : public detail::PLLLoop<T, design::SinglePhase, Gains> {
public:
    /** @brief Constructs a PLL with no design to run: it is not valid() until it is assigned one. */
    constexpr SinglePhasePLL() = default;

    /** @brief Constructs the PLL from a design with a SinglePhase, in any scalar, at its nominal frequency. A failed design does not compile when constant-evaluated. */
    template<typename U>
    constexpr SinglePhasePLL(const design::PLLResult<U, design::SinglePhase>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : detail::PLLLoop<T, design::SinglePhase, Gains>(damp::as<T>(result)) {}

    /**
     * @brief Advances the PLL one sample at the design's Ts and returns the phase estimate θ̂ of that sample.
     *
     * A sample that is not finite is refused (last_status()): θ̂ advances at f̂ and nothing else moves. On a
     * PLL that is not valid() nothing changes.
     *
     * @param input Input sample, in any unit.
     */
    constexpr TurnPhase<T> step(T input) {
        const T Ts = this->sample_time();
        if (this->take_sample(damp::isfinite(input), Ts)) {
            tick<detail::TickRate::fixed>(input, Ts);
        }
        return this->phase_;
    }

    /**
     * @brief Advances the PLL over a measured period and returns the phase estimate θ̂ of that sample.
     *
     * A sample that is not finite is refused (last_status()): θ̂ advances at f̂ and nothing else moves.
     * Nothing changes for a period that is not finite or is negative, nor on a PLL that is not valid().
     *
     * @param input Input sample, in any unit.
     * @param Ts    Time since the last sample [s].
     */
    constexpr TurnPhase<T> step(T input, const T Ts) {
        if (this->take_sample(damp::isfinite(input), Ts)) {
            tick<detail::TickRate::measured>(input, Ts);
        }
        return this->phase_;
    }

    /** @brief Restarts at the nominal frequency, clamped into the band, with the phase at 0, which the first step advances from, and the front end, the loop filter, and the last status cleared. */
    constexpr void reset() {
        generator_ = {};
        this->restart();
    }

private:
    /** @brief One step over `Ts`: the loop filter's fixed-rate tick at the fixed rate (@p Rate, Ts its sample_time()), else its tick over Ts. */
    template<detail::TickRate Rate>
    constexpr void tick(T input, T Ts) {
        // SOGI quadrature pair: for input A·cos θ, v′ → A·cos θ and qv′ → A·sin θ
        // (90° lag). Treat (v′, qv′) as a stationary αβ vector and Park it onto the
        // current estimate: v_q = A·sin(θ − θ̂) is the phase detector (SOGI-PLL).
        const auto [in_phase, quadrature] = generator_.step(input, this->k_->input.sogi_gain, detail::ResonatorTurn<T>::of(this->frequency_, Ts));
        const AlphaBeta<T> v{in_phase, quadrature};

        // The phase detector and the integrator read one stored θ̂ (detail::correct_estimate).
        detail::correct_estimate(this->phase_, [this, v, Ts](TurnPhase<T>& theta) {
            this->advance_phase(theta, Ts); // to this sample
            const T phase_error = detail::normalized_phase_error(park_transform(v, theta));

            // Optional leaky integrator: bleed any parked offset toward zero.
            const T leak = this->k_->input.integrator_leak;
            if (leak != T{0}) {
                this->bleed(leak, Ts);
            }

            // PI loop filter (with anti-windup) on the phase error → frequency offset, r = phase_error
            // and y = 0: Kp·phase_error + Ki·∫phase_error; the next step's phase integrates it.
            this->template lock<Rate>(phase_error, Ts);
        });
    }

    detail::QuadratureGenerator<T, detail::Washout::held> generator_{}; // an MSTOGI: it rejects a DC offset
};

/**
 * @brief Locks to the phase and the frequency of a balanced three-phase signal.
 *
 * Build it from a `design::pll` without an input option, or with a `design::ThreePhase`: another input's
 * design does not compile. Call `step(abc)` once per sample at the design's `Ts`, or `step(abc, Ts)` over
 * a period you measure each time, and `frequency()` gives f̂ [Hz]. The lock does not depend on the
 * signal's amplitude. A step returns θ̂ of its sample, which `phase()` then reads, and `phase_after(dt)`
 * gives the phase dt later, for a command applied then.
 *
 * @code
 * constexpr double kTs = 1e-4;
 * constexpr double kWn = 2.0 * damp::numbers::pi_v<double> * 10.0; // ωn [rad/s]: settles in about 0.1 s
 * constexpr auto   kPll = design::pll({.frequency = 50.0, .omega_n = kWn, .damping_ratio = 0.707}, kTs);
 * static constinit Law<kPll, float> pll; // a ThreePhasePLL on the design's constants
 * // each tick: const auto theta = pll.step(v_abc);                // this sample's phase
 * //            const auto i_dq = clarke_park_transform(i_abc, theta); // its currents in the grid's frame
 * @endcode
 *
 * The input must be balanced, with no negative or zero sequence. On an unbalanced or distorted grid use
 * a `DSOGIPLL`, which separates the sequences ahead of the same loop.
 *
 * It is an estimator, not a controller: give its phase or its frequency to a law. It has no reference,
 * so it is not a `SISOController`.
 *
 * `gains()` and `set_gains(spec)` read and retune the phase loop, and `frequency_limits()` and `set_limits(opts...)`
 * read and move the band the frequency is clamped into. The loop filter's integral holds against that
 * clamp. Call them between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
 *
 * θ̂ is a `TurnPhase`, which `park_transform` takes as it is: `theta.to_radians()` reads it in radians, in
 * [−π, π], and `sincos_turns(theta)` gives its sine and cosine.
 *
 * @tparam T     Scalar type, float or double.
 * @tparam Gains Where the gains live: void, the default, for members, or the constants of a
 *               `constexpr` design's Law<kRes, T>.
 *
 * @par Algorithm
 * This is the synchronous-reference-frame (SRF) PLL. The Clarke and Park transforms project the phases
 * onto the phase estimate, @f$v_q = |v|\sin(\varphi - \hat\theta)@f$, and @f$v_q / |v|@f$ is the phase
 * error, so the loop gains are per unit. The PI loop filter turns it into the frequency's offset from
 * nominal, and the phase integrates the frequency, in turns on an integer count that wraps at one turn. At lock @f$v_q@f$ is 0 and
 * @f$v_d@f$ is @f$|v|@f$.
 */
template<typename T = float, typename Gains = void>
class ThreePhasePLL : public detail::PLLLoop<T, design::ThreePhase, Gains> {
public:
    /** @brief Constructs a PLL with no design to run: it is not valid() until it is assigned one. */
    constexpr ThreePhasePLL() = default;

    /** @brief Constructs the PLL from a design for a balanced three-phase input, in any scalar, at its nominal frequency. A failed design does not compile when constant-evaluated. */
    template<typename U>
    constexpr ThreePhasePLL(const design::PLLResult<U, design::ThreePhase>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : detail::PLLLoop<T, design::ThreePhase, Gains>(damp::as<T>(result)) {}

    /**
     * @brief Advances the PLL one sample at the design's Ts and returns the phase estimate θ̂ of that sample.
     *
     * A sample that is not finite is refused (last_status()): θ̂ advances at f̂ and nothing else moves. On a
     * PLL that is not valid() nothing changes.
     *
     * @param abc Balanced phase voltages [a, b, c], in any unit
     */
    constexpr TurnPhase<T> step(const damp::ColVec<3, T>& abc) {
        const T Ts = this->sample_time();
        if (this->take_sample(detail::entries_finite(abc), Ts)) {
            tick<detail::TickRate::fixed>(clarke_transform(abc), Ts);
        }
        return this->phase_;
    }

    /**
     * @brief Advances the PLL over a measured period and returns the phase estimate θ̂ of that sample.
     *
     * A sample that is not finite is refused (last_status()): θ̂ advances at f̂ and nothing else moves.
     * Nothing changes for a period that is not finite or is negative, nor on a PLL that is not valid().
     *
     * @param abc Balanced phase voltages [a, b, c], in any unit
     * @param Ts  Time since the last sample [s]
     */
    constexpr TurnPhase<T> step(const damp::ColVec<3, T>& abc, const T Ts) {
        if (this->take_sample(detail::entries_finite(abc), Ts)) {
            tick<detail::TickRate::measured>(clarke_transform(abc), Ts);
        }
        return this->phase_;
    }

    /**
     * @brief Advances the PLL one sample at the design's Ts on the signal's vector αβ, and returns the phase estimate θ̂ of that sample.
     *
     * For a signal that is a vector to begin with: a sine and cosine encoder's two tracks, or a motor's flux. It is otherwise the
     * step on three phases.
     *
     * @param v_ab The vector αβ, as `clarke_transform(v_abc)` gives it, in any unit
     */
    constexpr TurnPhase<T> step(const AlphaBeta<T>& v_ab) {
        const T Ts = this->sample_time();
        if (this->take_sample(damp::isfinite(v_ab.alpha) && damp::isfinite(v_ab.beta), Ts)) {
            tick<detail::TickRate::fixed>(v_ab, Ts);
        }
        return this->phase_;
    }

    /** @brief The same step over the measured @p Ts [s], for a sample that varies, as `step(v_abc, Ts)` takes it. */
    constexpr TurnPhase<T> step(const AlphaBeta<T>& v_ab, const T Ts) {
        if (this->take_sample(damp::isfinite(v_ab.alpha) && damp::isfinite(v_ab.beta), Ts)) {
            tick<detail::TickRate::measured>(v_ab, Ts);
        }
        return this->phase_;
    }

    /** @brief Restarts at the nominal frequency, clamped into the band, with the phase at 0, which the first step advances from, and the loop filter and the last status cleared. */
    constexpr void reset() { this->restart(); }

    /**
     * @brief Restarts on a signal whose phase and frequency are known, so that the loop starts locked.
     *
     * @param theta     The signal's phase at the sample before the next step's.
     * @param frequency Its frequency [Hz].
     * @return True when the loop restarted. False, with nothing changed, on a PLL that is not valid(), or for a frequency that is not
     *         finite or is outside the limits.
     */
    [[nodiscard]] constexpr bool reset(TurnPhase<T> theta, T frequency) { return this->restart(theta, frequency); }

private:
    /** @brief One step over `Ts`: the loop filter's fixed-rate tick at the fixed rate (@p Rate, Ts its sample_time()), else its tick over Ts. */
    template<detail::TickRate Rate>
    constexpr void tick(const AlphaBeta<T>& v_ab, T Ts) {
        // The phase detector and the integrator read one stored θ̂ (detail::correct_estimate).
        detail::correct_estimate(this->phase_, [this, v_ab, Ts](TurnPhase<T>& theta) {
            // θ̂ advanced to this sample; the q-axis projection on it, over |v|, is the phase error; the
            // PI loop filter (with anti-windup) turns it into the frequency, which the next step integrates.
            this->advance_phase(theta, Ts);
            this->template lock<Rate>(detail::normalized_phase_error(park_transform(v_ab, theta)), Ts);
        });
    }
};

/**
 * @brief Computes the positive-sequence part of an unbalanced αβ signal from the signal and its quadrature.
 * @ingroup transforms
 *
 * It is the Fortescue transform in the αβ frame, on instantaneous values. Give it the vector @p v and
 * its quadrature @p qv, the same vector 90° behind, as a `SOGI` or an `MSTOGI` on each axis gives it.
 * With @f$q@f$ the 90° lag, @f$q = e^{-j\pi/2}@f$, the positive sequence is
 * @f[
 *   \begin{bmatrix} v_\alpha^+ \\ v_\beta^+ \end{bmatrix}
 *   = \frac{1}{2}\begin{bmatrix} 1 & -q \\ q & 1 \end{bmatrix}
 *     \begin{bmatrix} v_\alpha \\ v_\beta \end{bmatrix}
 *   = \frac{1}{2}\begin{bmatrix} v_\alpha - q v_\beta \\ q v_\alpha + v_\beta \end{bmatrix}
 * @f]
 *
 * @param v  The vector αβ.
 * @param qv Its quadrature, 90° behind, from a quadrature generator on each axis.
 * @return The positive sequence αβ at this sample.
 *
 * @see "Method of symmetrical co-ordinates applied to the solution of polyphase networks" (Fortescue, 1918)
 * @see "Decoupled double synchronous reference frame PLL for power converters control" (P. Rodríguez et
 *      al., 2007), IEEE Trans. Power Electron. 22(2), https://doi.org/10.1109/TPEL.2006.890000
 */
template<typename T = float>
[[nodiscard]] constexpr AlphaBeta<T> positive_sequence_ab(const AlphaBeta<T>& v, const AlphaBeta<T>& qv) {
    return {static_cast<T>(0.5) * (v.alpha - qv.beta), static_cast<T>(0.5) * (qv.alpha + v.beta)};
}

/**
 * @brief Computes the negative-sequence part of an unbalanced αβ signal from the signal and its quadrature.
 * @ingroup transforms
 *
 * It is the companion of positive_sequence_ab(), with @f$q@f$ the same 90° lag:
 * @f[
 *   \begin{bmatrix} v_\alpha^- \\ v_\beta^- \end{bmatrix}
 *   = \frac{1}{2}\begin{bmatrix} 1 & q \\ -q & 1 \end{bmatrix}
 *     \begin{bmatrix} v_\alpha \\ v_\beta \end{bmatrix}
 *   = \frac{1}{2}\begin{bmatrix} v_\alpha + q v_\beta \\ -q v_\alpha + v_\beta \end{bmatrix}
 * @f]
 *
 * @param v  The vector αβ.
 * @param qv Its quadrature, 90° behind.
 * @return The negative sequence αβ at this sample.
 */
template<typename T = float>
[[nodiscard]] constexpr AlphaBeta<T> negative_sequence_ab(const AlphaBeta<T>& v, const AlphaBeta<T>& qv) {
    return {static_cast<T>(0.5) * (v.alpha + qv.beta), static_cast<T>(0.5) * (-qv.alpha + v.beta)};
}

/**
 * @brief Locks to the phase and the frequency of an unbalanced or distorted three-phase signal's positive sequence.
 *
 * Build it from a `design::pll` with a `design::PositiveSequence`: another input's design does not
 * compile. Its input is the stationary-frame vector αβ, `clarke_transform(v_abc)`. Call `step(v_ab)` once per
 * sample at the design's `Ts`, or `step(v_ab, Ts)` over a period you measure each time, and `frequency()`
 * gives f̂ [Hz]. The lock does not depend on the signal's amplitude. A step returns θ̂ of its sample,
 * which `phase()` then reads, and `phase_after(dt)` gives the phase dt later, for a command applied
 * then. `positive_sequence()` and
 * `negative_sequence()` give the two sequences, to monitor the unbalance or to control each one.
 *
 * @code
 * constexpr double kTs = 1e-4;
 * constexpr double kWn = 2.0 * damp::numbers::pi_v<double> * 10.0; // ωn [rad/s]: settles in about 0.1 s
 * constexpr auto   kPll = design::pll(
 *     {.frequency = 50.0, .omega_n = kWn, .damping_ratio = 0.707}, kTs, design::PositiveSequence{});
 *
 * static constinit Law<kPll, float> pll; // a DSOGIPLL on the design's constants
 * // each tick: const TurnPhase<float> theta = pll.step(clarke_transform(v_abc)); // this sample's phase
 * @endcode
 *
 * The option's `reject_dc` makes both quadrature generators reject a DC offset, as `MSTOGI` does.
 *
 * It is an estimator, not a controller: give its phase or its frequency to a law. It has no reference,
 * so it is not a `SISOController`.
 *
 * `gains()` and `set_gains(spec)` read and retune the phase loop, and `frequency_limits()` and `set_limits(opts...)`
 * read and move the band the frequency is clamped into. The loop filter's integral holds against that
 * clamp. Call them between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
 *
 * θ̂ is a `TurnPhase`, which `park_transform` takes as it is: `theta.to_radians()` reads it in radians, in
 * [−π, π], and `sincos_turns(theta)` gives its sine and cosine.
 *
 * @tparam T     Scalar type, float or double.
 * @tparam Gains Where the gains live: void, the default, for members, or the constants of a
 *               `constexpr` design's Law<kRes, T>.
 *
 * @par Algorithm
 * This is the dual-SOGI PLL. A quadrature generator on each axis, at the estimated frequency, gives
 * @f$v_\alpha@f$ and @f$v_\beta@f$ filtered, with their quadratures. The positive sequence is
 * @f[
 *   v_\alpha^+ = \tfrac{1}{2}(v_\alpha - q v_\beta), \qquad
 *   v_\beta^+ = \tfrac{1}{2}(q v_\alpha + v_\beta),
 * @f]
 * where @f$q@f$ is the 90° lag the generators give. The Park transform projects it onto the phase
 * estimate, and @f$v_q^+ / |v^+|@f$ is the phase error of the same loop as `ThreePhasePLL`'s.
 *
 * @see "Decoupled double synchronous reference frame PLL for power converters control" (P. Rodríguez et
 *      al., 2007), IEEE Trans. Power Electron. 22(2), https://doi.org/10.1109/TPEL.2006.890000
 */
template<typename T = float, typename Gains = void>
class DSOGIPLL : public detail::PLLLoop<T, design::PositiveSequence, Gains> {
    using Loop = detail::PLLLoop<T, design::PositiveSequence, Gains>;            ///< What the PLLs share
    using Generator = detail::QuadratureGenerator<T, Loop::Store::Set::washout>; ///< A SOGI, or with the washout an MSTOGI

public:
    /** @brief Constructs a PLL with no design to run: it is not valid() until it is assigned one. */
    constexpr DSOGIPLL() = default;

    /** @brief Constructs the PLL from a design with a PositiveSequence, in any scalar, at its nominal frequency. A failed design does not compile when constant-evaluated. */
    template<typename U>
    constexpr DSOGIPLL(const design::PLLResult<U, design::PositiveSequence>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : Loop(damp::as<T>(result)) {}

    /**
     * @brief Advances the PLL one sample at the design's Ts and returns the phase estimate θ̂ of that sample.
     *
     * A sample that is not finite is refused (last_status()): θ̂ advances at f̂ and nothing else moves. On a
     * PLL that is not valid() nothing changes.
     *
     * @param v_ab Input vector αβ, `clarke_transform(v_abc)`, in any unit
     */
    constexpr TurnPhase<T> step(const AlphaBeta<T>& v_ab) {
        const T Ts = this->sample_time();
        if (this->take_sample(damp::isfinite(v_ab.alpha) && damp::isfinite(v_ab.beta), Ts)) {
            tick<detail::TickRate::fixed>(v_ab, Ts);
        }
        return this->phase_;
    }

    /**
     * @brief Advances the PLL over a measured period and returns the phase estimate θ̂ of that sample.
     *
     * A sample that is not finite is refused (last_status()): θ̂ advances at f̂ and nothing else moves.
     * Nothing changes for a period that is not finite or is negative, nor on a PLL that is not valid().
     *
     * @param v_ab Input vector αβ, `clarke_transform(v_abc)`, in any unit
     * @param Ts   Time since the last sample [s]
     */
    constexpr TurnPhase<T> step(const AlphaBeta<T>& v_ab, const T Ts) {
        if (this->take_sample(damp::isfinite(v_ab.alpha) && damp::isfinite(v_ab.beta), Ts)) {
            tick<detail::TickRate::measured>(v_ab, Ts);
        }
        return this->phase_;
    }

    /** @brief Returns the input's positive sequence αβ at the last sample taken. */
    [[nodiscard]] constexpr AlphaBeta<T> positive_sequence() const { return positive_ab_; }
    /** @brief Returns the input's negative sequence αβ at the last sample taken, which measures its unbalance. */
    [[nodiscard]] constexpr AlphaBeta<T> negative_sequence() const { return negative_ab_; }
    /** @brief Returns the positive sequence in the frame of θ̂: at lock q is 0 and d is the sequence's magnitude. */
    [[nodiscard]] constexpr DirectQuadrature<T> positive_dq() const { return positive_dq_; }

    /** @brief Restarts at the nominal frequency, clamped into the band, with the phase at 0, which the first step advances from, and the front ends, the loop filter, and the last status cleared. */
    constexpr void reset() {
        alpha_ = {};
        beta_ = {};
        positive_ab_ = {};
        negative_ab_ = {};
        positive_dq_ = {};
        this->restart();
    }

private:
    /** @brief One step over `Ts`: the loop filter's fixed-rate tick at the fixed rate (@p Rate, Ts its sample_time()), else its tick over Ts. */
    template<detail::TickRate Rate>
    constexpr void tick(const AlphaBeta<T>& v_ab, T Ts) {
        // Per-axis quadrature signal generation at the current frequency estimate.
        const auto input = this->input();
        const auto turn = detail::ResonatorTurn<T>::of(this->frequency_, Ts); // one sine and cosine for both
        const auto [va, qva] = alpha_.step(v_ab.alpha, input.sogi_gain, turn, input.reject_dc);
        const auto [vb, qvb] = beta_.step(v_ab.beta, input.sogi_gain, turn, input.reject_dc);

        const AlphaBeta<T> v = {va, vb};
        const AlphaBeta<T> qv = {qva, qvb};
        positive_ab_ = positive_sequence_ab(v, qv);
        negative_ab_ = negative_sequence_ab(v, qv);

        // The phase detector and the integrator read one stored θ̂ (detail::correct_estimate).
        detail::correct_estimate(this->phase_, [this, Ts](TurnPhase<T>& theta) {
            // SRF-PLL on θ̂ advanced to this sample: q-axis projection of the positive sequence is the
            // phase error (v_q = |v⁺|·sin(φ − θ̂) → 0 at lock, with v_d → +|v⁺|); the PI loop filter
            // (with anti-windup) turns it into the frequency, which the next step integrates.
            this->advance_phase(theta, Ts);
            positive_dq_ = park_transform(positive_ab_, theta);
            this->template lock<Rate>(detail::normalized_phase_error(positive_dq_), Ts);
        });
    }

    Generator           alpha_{};       ///< The α axis's quadrature generator
    Generator           beta_{};        ///< The β axis's
    AlphaBeta<T>        positive_ab_{}; ///< The positive sequence
    AlphaBeta<T>        negative_ab_{}; ///< The negative sequence
    DirectQuadrature<T> positive_dq_{}; ///< The positive sequence on θ̂
};

namespace detail {

/** @brief The PLL that locks to @p Input, on the gain store @p Gains: a balanced three-phase input's. */
template<template<typename> class Input, typename T, typename Gains = void>
struct pll_runtime {
    using type = ThreePhasePLL<T, Gains>; ///< The runtime
};

/** @brief A single-phase input's. */
template<typename T, typename Gains>
struct pll_runtime<design::SinglePhase, T, Gains> {
    using type = SinglePhasePLL<T, Gains>; ///< The runtime
};

/** @brief A positive sequence's. */
template<typename T, typename Gains>
struct pll_runtime<design::PositiveSequence, T, Gains> {
    using type = DSOGIPLL<T, Gains>; ///< The runtime
};

/**
 * @brief A PLL's design deploys as the PLL of its input, its loop filter (the part) the PID's own
 *        runtime. ::Tunable's set_gains retunes the PLL or takes a redesign, the tracked frequency
 *        kept, and set_limits moves its band.
 */
template<typename U, template<typename> class Input>
struct law_family<design::PLLResult<U, Input>> : gain_set_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = pll_runtime<Input, T, Gains>::type; ///< The runtime on a gain store
    /** @brief The design's set. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        using Set = PLLGainSet<T, Input, pll_rejects_dc(Res.input) ? Washout::held : Washout::none, Checked::where_declared>;
        const auto d = damp::as<T>(Res);
        return pll_offset_box(d.gains, d.limits, d.input, d.Ts) ? damp::optional<Set>{Set{.gains = d.gains, .limits = d.limits, .input = d.input}} : damp::nullopt;
    }
    /** @brief The loop filter's design. */
    template<size_t I>
        requires(I == 0)
    [[nodiscard]] static constexpr auto part(const design::PLLResult<U, Input>& result) { return result.loop_filter; }
};

} // namespace detail

/**
 * @brief Runs a phase-locked loop, which follows the phase and the frequency of a single-phase or a three-phase sine.
 *
 * `PLL pll{res.as<float>()}` is a `ThreePhasePLL`, a `SinglePhasePLL`, or a `DSOGIPLL`, as the design has
 * no input option, a `design::SinglePhase` or a `design::PositiveSequence`. Its gains are members, which
 * `set_gains()` changes at run time. `Law<kRes, float>` names the same three on a `constexpr` design's
 * constants. The page of each one says how to run it.
 *
 * @code
 * constexpr double kTs = 1e-4;
 * constexpr double kWn = 2.0 * damp::numbers::pi_v<double> * 10.0; // ωn [rad/s]: settles in about 0.1 s
 * constexpr auto   kPll = design::pll(
 *     {.frequency = 50.0, .omega_n = kWn, .damping_ratio = 0.707}, kTs, design::SinglePhase{});
 *
 * static constinit PLL pll{kPll.as<float>()}; // a SinglePhasePLL<float>, whose gains set_gains changes
 * // each tick: const TurnPhase<float> theta = pll.step(v); // this sample's phase
 * @endcode
 *
 * | Member | What it is |
 * | --- | --- |
 * | step(x), step(x, Ts) | one tick on the sample x, at the design's Ts or over a measured period; returns θ̂ of that sample, a `TurnPhase`. x is the phases [a, b, c], the single-phase sample, or the vector αβ, as the PLL takes |
 * | phase(), phase_after(dt) | θ̂ of the last sample taken, in turns (`.to_radians()` in [−π, π]); θ̂ advanced at f̂ over dt [s], for a command applied then |
 * | frequency() | the frequency estimate f̂ [Hz] |
 * | gains(), set_gains(spec), set_gains(res) | the nominal frequency, ωn, and ζ of the phase loop (design::PLLSpec); change them, or install another design, with the tracked frequency kept |
 * | frequency_limits(), set_limits(opts...) | the band f̂ is clamped into, as the option `FrequencyLimits`; moves it |
 * | input(), loop_filter() | the input option with its settings; the PI loop filter, to read |
 * | sample_time(), valid(), last_status() | the design's Ts [s]; whether the design runs; whether the last sample was taken or refused |
 * | reset() | back to the nominal frequency and phase 0 |
 * | positive_sequence(), negative_sequence(), positive_dq() | on a DSOGIPLL: the two sequences αβ, and the positive one in the frame of θ̂ |
 *
 * Retune and move the band between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
 *
 * @tparam T     Scalar type, float or double.
 * @tparam Input design::ThreePhase, design::SinglePhase, or design::PositiveSequence.
 */
template<typename T = float, template<typename> class Input = design::ThreePhase>
struct PLL : detail::pll_runtime<Input, T>::type {
    /** @brief Constructs a PLL with no design to run: it is not valid() until it is assigned one. */
    constexpr PLL() = default;

    /** @brief Constructs the PLL from a design for this input, in any scalar. A failed design does not compile when constant-evaluated. */
    template<typename U>
    constexpr PLL(const design::PLLResult<U, Input>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : detail::pll_runtime<Input, T>::type(result) {}
};

/** @brief Deduce the PLL from its design: its input and its scalar. */
template<typename T, template<typename> class Input>
PLL(const design::PLLResult<T, Input>&) -> PLL<T, Input>;

} // namespace damp
