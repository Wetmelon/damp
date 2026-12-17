// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file pll.hpp
 * @brief Phase-locked loops for grid and signal synchronization: design::pll → SinglePhasePLL,
 *        ThreePhasePLL, DSOGIPLL
 *
 * Every PLL takes the same design call, `design::pll({.frequency, .bandwidth, .damping}, Ts, opts...)`:
 * the loop filter's PI from the phase loop's natural frequency and damping, about the frequency it
 * starts at. An option names the input it locks to, and each input has its own runtime.
 */

#include "damp/backend.hpp"
#include "damp/controllers/law.hpp" // IWYU pragma: export
#include "damp/controllers/pid.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/anti_windup.hpp"
#include "damp/design/options.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/sqrt_covariance.hpp"
#include "damp/filters/sogi.hpp"
#include "damp/math/math.hpp"
#include "damp/math/transforms.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {

namespace design {

/**
 * @struct PLLSpec
 * @brief Sets a PLL's nominal frequency, and its phase loop's natural frequency and damping ratio.
 *
 * Pass it to `design::pll`: `design::pll({.frequency = 50.0, .bandwidth = 60.0}, kTs)`. Each PLL's
 * `gains()` and `set_gains()` read and retune it at run time. The input's frequency is in Hz. The
 * loop's `bandwidth`, its natural frequency, is in rad/s, as every closed loop's.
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
    T                        frequency{};   ///< Nominal frequency f [Hz], finite and > 0: the loop starts at it, and Δf is the offset from it
    damp::type_identity_t<T> bandwidth{};   ///< Linearized phase-loop natural frequency ωn [rad/s], finite and > 0
    damp::type_identity_t<T> damping{T{1}}; ///< Linearized phase-loop damping ratio ζ, finite and > 0 (default 1)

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
/** @brief PLLSpec{.frequency = f, .bandwidth = w}: the scalar is f's. */
template<typename T = double>
    requires damp::is_arithmetic_v<T>
PLLSpec(T, damp::type_identity_t<detail::literal_scalar_t<T>>) -> PLLSpec<detail::literal_scalar_t<T>>;
/** @brief The same, with the damping. */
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
 * @brief Design result for a phase-locked loop: its spec, its period, its frequency band, its loop
 *        filter's PI design, the input it locks to, and whether and why it failed.
 *
 * @tparam Input What it locks to: ThreePhase, SinglePhase or PositiveSequence. It selects the runtime
 *               that `Law<kRes, T>` and `PLL pll{res}` are.
 */
template<typename T = double, template<typename> class Input = ThreePhase>
struct [[nodiscard]] PLLResult {
    PLLSpec<T>         gains{};                                 ///< Nominal frequency f, natural frequency ωn, and damping ζ
    T                  Ts{};                                    ///< Design sample period [s]
    FrequencyLimits<T> limits{};                                ///< Band the frequency is clamped into [Hz], as given
    PIDResult<T>       loop_filter{};                           ///< PI loop filter: Kp, Kᵢ, its tracking time Kp/Kᵢ and its limits on Δf [Hz], the band less the nominal frequency
    Input<T>           input{};                                 ///< What it locks to, with its front end's settings
    bool               success{false};                          ///< True when status == DesignStatus::ok
    DesignStatus       status{DesignStatus::invalid_parameter}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr PLLResult<U, Input> as() const {
        return detail::convert<T, U>(*this);
    }
};

} // namespace design

namespace detail {

/**
 * @brief The loop filter's gains of `spec`: Kp = 2ζω_n/(2π), Kᵢ = ω_n²/(2π) per unit phase error,
 *        and the tracking time T_t = Tᵢ = Kp/Kᵢ that back-calculates it off a clamp; nullopt for an
 *        ω_n or ζ that is not finite and positive
 */
template<typename T>
[[nodiscard]] constexpr damp::optional<design::PIDGains<T>> pll_loop_gains(const design::PLLSpec<T>& spec) {
    if (!damp::finite_positive(spec.bandwidth) || !damp::finite_positive(spec.damping)) {
        return damp::nullopt;
    }
    const T two_pi = T{2} * damp::numbers::pi_v<T>;
    const T Kp = T{2} * spec.damping * spec.bandwidth / two_pi;
    const T Ki = spec.bandwidth * spec.bandwidth / two_pi;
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
    const T    share = input.integrator_leak * Ts;                                                                                                 // a tick bleeds the integral toward 0 and not past it: a leak from 0 to 1/Ts
    const bool bleeds = damp::finite_non_negative(input.integrator_leak) && damp::finite_non_negative(share) && share <= T{1} + (T{2} * eps<T>()); // 1/Ts rounds in float
    return (bleeds && damp::finite_positive(input.sogi_gain)) ? highest_resonator_frequency<true>(input.sogi_gain, Ts) : T{0};
}

/** @brief The same behind two quadrature generators. */
template<typename T>
[[nodiscard]] constexpr T highest_pll_frequency(const design::PositiveSequence<T>& input, T Ts) {
    return damp::finite_positive(input.sogi_gain) ? highest_resonator_frequency<true>(input.sogi_gain, Ts) : T{0};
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
 * @brief A PLL's spec, band and input, beside its loop filter's own gains: the members it holds, or
 *        the constants of a `constexpr` design's Law<kRes, T>
 *
 * @tparam Washout Its quadrature generators hold a washout: false on the Law of a PositiveSequence without reject_dc
 */
template<typename T, template<typename> class Input, bool Washout = true, bool Checked = false>
struct PLLGainSet {
    static constexpr bool checked = Checked; ///< A `constexpr` design's, checked where its Law is declared: valid() is true
    static constexpr bool washout = Washout; ///< Its quadrature generators hold a washout

    design::PLLSpec<T>         gains{};  ///< f, ω_n and ζ
    design::FrequencyLimits<T> limits{}; ///< The band as given [Hz]

    [[no_unique_address]] Input<T> input{}; ///< Its front end's settings: none on a three-phase input

    /** @brief Whether the PLL holds what @p in needs: a washout to reject a DC offset. */
    [[nodiscard]] static constexpr bool admits(const Input<T>& in) { return Washout || !pll_rejects_dc(in); }
};

/**
 * @brief The box [Hz] on the loop filter's output, the offset about nominal, that holds the frequency
 *        in the band: @p limits (tracked_band) less f
 *
 * nullopt for what design::pll refuses as invalid_parameter, and for a @p Ts that is not finite and
 * positive: the one check of the design, the constructors, set_gains and set_limits.
 */
template<typename T, template<typename> class Input>
[[nodiscard]] constexpr damp::optional<Bounds<1, T>> pll_offset_box(const design::PLLSpec<T>& spec, const design::FrequencyLimits<T>& limits, const Input<T>& input, T Ts) {
    if (!damp::finite_positive(Ts) || !pll_loop_gains(spec)) {
        return damp::nullopt;
    }
    const auto band = tracked_band(limits, spec.frequency, highest_pll_frequency(input, Ts));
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
 * Designs a phase-locked loop (PLL) for grid and signal synchronization. Its loop filter is a PI from
 * the per-unit phase error `sin(θ − θ̂)` to the frequency offset `Δf` about nominal, in Hz, and its
 * phase integrates `2π(f + Δf)`. The design computes that PI from the linearized phase loop's
 * natural frequency and damping ratio. Deploy the result as `Law<kRes, T>` or
 * `PLL pll{res.as<float>()}`. The input option selects the runtime: `ThreePhasePLL`,
 * `SinglePhasePLL` or `DSOGIPLL`. Call `step(…)` to tick at the design's `Ts`, on the loop filter's
 * fixed-rate coefficients, or `step(…, Ts)` to tick over a period you measure each time.
 *
 * @code
 * constexpr double kTs = 1e-4;
 * constexpr auto kPll = design::pll({.frequency = 50.0, .bandwidth = 2.0 * damp::numbers::pi_v<double> * 10.0, .damping = 0.707}, kTs);
 * static constinit Law<kPll, float> pll; // a ThreePhasePLL on the design's constants
 * // each tick: pll.step(v_abc); theta = pll.phase();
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
 *   quadrature generator's stability bound, or half the sample rate on a `ThreePhase` input.
 * - `ThreePhase`: the default, a balanced three-phase input.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: `frequency`, `bandwidth` or `damping` is not finite and positive;
 *   `FrequencyLimits` has an end that is not finite, a lower end that is not positive, or nothing
 *   between its ends; the nominal frequency is above the upper end, or above what the front end runs
 *   at; a `SinglePhase` has an `integrator_leak` outside [0, 1/Ts]; or a `sogi_gain` is not finite
 *   and positive.
 *
 * @par Algorithm
 * For a small phase error, e ≈ θ − θ̂, the linearized phase loop is
 * @f[
 *   \frac{2\pi(K_p s + K_i)}{s^2 + 2\pi K_p s + 2\pi K_i}.
 * @f]
 * The gains @f$K_p = 2\zeta\omega_n / (2\pi)@f$ and @f$K_i = \omega_n^2 / (2\pi)@f$, per unit phase
 * error, give it the characteristic polynomial @f$s^2 + 2\zeta\omega_n s + \omega_n^2@f$. This is a
 * continuous-time design, which holds while @f$\omega_n T_s@f$ is small. The loop filter's tracking
 * time is @f$T_i = K_p / K_i@f$, which back-calculates the integral when the frequency is at a limit.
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
    const auto               input = detail::option<kind::PLLInput>(ThreePhase<T>{}, opts...).template as<T>();
    const T                  half = spec.frequency / T{2};
    const FrequencyLimits<T> limits = detail::option<kind::FrequencyLimits>(FrequencyLimits<T>{.lower = half, .upper = spec.frequency + half}, opts...).template as<T>();
    const auto               box = detail::pll_offset_box(spec, limits, input, Ts);
    if (!box) {
        return detail::refused<Result>(DesignStatus::invalid_parameter);
    }
    const auto gains = detail::pll_loop_gains(spec);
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
 * units (PLLSpec), the loop filter taking Kp, Kᵢ and its tracking time with its integral kept, and
 * set_gains(res) takes another design's whole. limits() and set_limits() are its band.
 *
 * @tparam Input What it locks to (design::ThreePhase, SinglePhase or PositiveSequence)
 * @tparam Gains Where its gains live: void, the default, for members, or a `constexpr` design's Law's store
 */
template<typename T, template<typename> class Input, typename Gains = void>
class PLLLoop {
protected:
    using Store = gain_store_t<Gains, PLLGainSet<T, Input>>; ///< Where the spec, the band and the input's settings live: members, or a `constexpr` design's constants
    static constexpr bool kHeld = !Store::constant;          ///< They are members: set_gains and set_limits change them

public:
    constexpr PLLLoop() = default;

    /** @brief From its design, at its nominal frequency clamped into the band, as reset() starts it. */
    constexpr explicit PLLLoop(const design::PLLResult<T, Input>& design)
        : loop_(design.loop_filter),
          valid_(design_runs(design.success, design.status) && pll_offset_box(design.gains, design.limits, design.input, design.Ts).has_value()) { // not one this scalar cannot hold
        if constexpr (kHeld) {
            k_.set = {.gains = design.gains, .limits = design.limits, .input = design.input};
        }
        frequency_ = start_frequency();
    }

    /** @brief The nominal frequency f [Hz], and the phase loop's natural frequency ω_n [rad/s] and damping ζ in force. */
    [[nodiscard]] constexpr design::PLLSpec<T> gains() const { return k_->gains; }

    /**
     * @brief Retune the PLL: the loop filter's Kp, Kᵢ and tracking time from @p spec
     *
     * The phase, the frequency it tracks and the band are kept: a new nominal frequency is where the
     * next reset() starts and what an integrator_leak bleeds toward.
     * @return false, nothing changed, on a PLL that is not valid() or for a spec design::pll would
     *         refuse in this band
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_gains(const design::PLLSpec<T>& spec)
        requires kHeld
    {
        return take(spec, k_->limits, k_->input);
    }

    /**
     * @brief Install another design for this input, in any scalar: its spec and its input's settings
     *
     * The phase, the frequency it tracks and the band are kept. A PLL that is not valid() starts on the
     * design instead, its band included, as one built from it.
     * @return false, nothing changed, for a failed design, one for another sample_time(), one whose
     *         spec does not fit the band in force, one this scalar cannot hold, or, on a `constexpr`
     *         design's ::Tunable, a reject_dc its design left out
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename U>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::PLLResult<U, Input>& result) {
        const auto design = result.template as<T>();
        if (!design.success || !pll_offset_box(design.gains, design.limits, design.input, design.Ts)) {
            return false;
        }
        if (!valid()) {
            *this = PLLLoop{design};
            return true;
        }
        return design.Ts == sample_time() && take(design.gains, k_->limits, design.input);
    }

    /** @brief The band the frequency is clamped into [Hz], as given: its upper end is held to what the front end runs at besides. */
    [[nodiscard]] constexpr design::FrequencyLimits<T> limits() const { return k_->limits; }

    /**
     * @brief Move the band; the frequency is clamped into it at once
     * @return false, nothing changed, on a PLL that is not valid(), for a band that is not one, or one
     *         that leaves the nominal frequency above it
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_limits(const design::FrequencyLimits<T>& lim)
        requires kHeld
    {
        return take(k_->gains, lim, k_->input);
    }

    /** @brief What it locks to, with its front end's settings in force. */
    [[nodiscard]] constexpr Input<T> input() const { return k_->input; }

    /**
     * @brief The PI loop filter, to read: its gains, its integral and its limits on the frequency
     *        offset [Hz] about nominal. The PLL's own set_gains and set_limits change it.
     */
    [[nodiscard]] constexpr const auto& loop_filter() const { return loop_; }

    /** @brief [s] The period the design was made for, which step(…) without a Ts ticks at. */
    [[nodiscard]] constexpr T sample_time() const { return loop_.sample_time(); }

    /** @brief Estimated frequency [Hz]. */
    [[nodiscard]] constexpr T frequency() const { return frequency_; }

    /** @brief Estimated phase [rad], wrapped to [0, 2π). */
    [[nodiscard]] constexpr T phase() const { return phase_; }

    /** @brief False when it was built from a failed design (or default-constructed): the loop filter adds no offset. */
    [[nodiscard]] constexpr bool valid() const { return valid_ && loop_.valid(); }

    /**
     * @brief What the last step did with its sample: taken, or refused (a PLL that is not valid(), a
     *        sample or a measured period that is not finite, a negative period)
     *
     * A refused sample on a running PLL leaves the loop filter and the front end as they were, and
     * θ̂ advances at f̂ over the period, the prediction: a dropped sample costs no phase. A measured
     * period of 0 is taken and moves nothing.
     */
    [[nodiscard]] constexpr UpdateStatus last_status() const { return last_status_; }

protected:
    /**
     * @brief Whether a step ticks the loop on its sample, @p finite or not, over @p Ts; on a refused
     *        one θ̂ advances at f̂ over a usable period and nothing else moves. Kept for last_status().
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
        phase_ = T{0};
        frequency_ = start_frequency();
        last_status_ = UpdateStatus::ok;
    }

    /** @brief The loop filter's integral less the share of it that a @p leak [1/s] bleeds over @p Ts: emptied by a late sample's, not past zero. */
    constexpr void bleed(T leak, T Ts) {
        loop_.set_i_term(loop_.i_term() - (damp::min(leak * Ts, T{1}) * loop_.i_term()));
    }

    /**
     * @brief One tick of the loop on the phase error @p e: the frequency, nominal plus the loop
     *        filter's offset, and @p theta advanced by 2π·f·@p Ts into [0, 2π)
     *
     * @tparam Fixed The loop filter's fixed-rate tick at the design's T_s (@p Ts is sample_time()),
     *               or its tick over the measured @p Ts
     */
    template<bool Fixed>
    constexpr void lock(T& theta, T e, T Ts) {
        T offset{};
        if constexpr (Fixed) {
            offset = loop_.step(e, T{0});
        } else {
            offset = loop_.step(e, T{0}, Ts);
        }
        frequency_ = k_->gains.frequency + offset;
        advance_phase(theta, Ts);
    }

    [[no_unique_address]] Store k_{};         ///< f, ω_n, ζ, the band and the input's settings: members, or no storage on a `constexpr` design's Law<kRes, T>
    T                           phase_{};     ///< [rad] θ̂
    T                           frequency_{}; ///< [Hz] f̂

private:
    using LoopFilter = Store::template sub<0, PIController<T>>; ///< The PI, on the PLL's spelling

    /** @brief Where the PLL starts: the nominal frequency, or the end of the band it lies below. */
    [[nodiscard]] constexpr T start_frequency() const {
        const auto offset = loop_.limits().actuator; // the band less nominal
        return k_->gains.frequency + damp::clamp(T{0}, offset.lower(0), offset.upper(0));
    }

    /** @brief @p theta advanced by f̂ over @p Ts into [0, 2π): a step moves it by less than a turn, so one conditional 2π wraps it (wrap_once). */
    constexpr void advance_phase(T& theta, T Ts) const {
        theta = wrap_once(theta + (T{2} * damp::numbers::pi_v<T> * frequency_ * Ts), T{0}, T{2} * damp::numbers::pi_v<T>);
    }

    /** @brief Install @p spec, @p lim and @p input, the tracked frequency kept but for the band's clamp: false, nothing changed, where the design would refuse them. */
    [[nodiscard]] constexpr bool take(const design::PLLSpec<T>& spec, const design::FrequencyLimits<T>& lim, const Input<T>& input) {
        const auto box = pll_offset_box(spec, lim, input, sample_time());
        if (!valid() || !box || !Store::Set::admits(input)) {
            return false;
        }
        const T integral = loop_.i_term() + formed(k_->gains.frequency - spec.frequency); // the integral is about nominal: the frequency it holds stays
        if (!loop_.set_gains(*pll_loop_gains(spec))) {
            return false;
        }
        auto loop_limits = loop_.limits();
        loop_limits.actuator = *box;
        static_cast<void>(loop_.set_limits(loop_limits)); // a box, as pll_offset_box gives it
        loop_.set_i_term(integral);
        k_.set.gains = spec;
        k_.set.limits = lim;
        k_.set.input = input;
        frequency_ = damp::clamp(frequency_, spec.frequency + box->lower(0), spec.frequency + box->upper(0));
        return true;
    }

    LoopFilter                                          loop_{};                        ///< The PI: its fixed-rate tick at the design's Ts, its tick over a measured one
    UpdateStatus                                        last_status_{UpdateStatus::ok}; ///< What the last step did with its sample
    [[no_unique_address]] Validity<Store::Set::checked> valid_{false};                  ///< Built from a successful design; always true, in no storage, on a `constexpr` design's Law and ::Tunable
};

} // namespace detail

/**
 * @brief Single-Phase PLL
 *
 * SOGI-PLL: a DC-rejecting SOGI (@ref MSTOGI) builds the quadrature pair
 * (v′, qv′) of the input, which is Park-projected onto the phase estimate; the
 * q-axis component @f$ v_q = A\sin(\theta - \hat\theta) @f$ is the phase error.
 * At lock @ref phase is θ for an input @f$ A\cos\theta @f$ (same convention as
 * @ref ThreePhasePLL). The phase error is @f$ v_q @f$ divided by the detected
 * amplitude, @f$ \sin(\theta - \hat\theta) @f$, so the loop gains are per unit and
 * the lock dynamics do not depend on the input level.
 *
 * Built from design::pll with a design::SinglePhase; another input's design does not compile. The
 * loop filter is a @ref PIController, acting on the phase error and producing a frequency *offset*
 * about nominal: `step(input)` ticks it at its fixed rate, the design's Ts, and `step(input, Ts)` over
 * a period measured each tick. gains() / set_gains() read and retune it as the nominal frequency and
 * the phase loop's ω_n and ζ, limits() / set_limits() read and move its band, and the design's
 * SinglePhase gives its integral a leak. The output clamp
 * plus back-calculation give proper anti-windup (the integrator is bled back out
 * of saturation rather than merely clipped). The phase is a wrapping integrator, kept in
 * @f$[0,2\pi)@f$ each step (a step moves it less than a turn: one conditional 2π) so the seam is a
 * full turn (lock about 0 is away from the discontinuity; 180° split-phase is not on
 * an edge). Long runs also stay inside the accurate range of the fast @ref damp
 * math backend.
 *
 * @note A phase-locked loop is a tracker, not a reference-following controller,
 *       and does not satisfy SisoController -- its entry points are
 *       `step(T input)` and `step(T input, T Ts)` returning the phase estimate θ̂, with the rest read
 *       out via member accessors. Use it as a frequency / phase estimator that feeds *into* a
 *       SisoController (e.g. a current-loop PR controller riding the PLL's
 *       phase estimate), not as a block inside `Cascade<Outer, Inner>`.
 */
template<typename T = float, typename Gains = void>
class SinglePhasePLL : public detail::PLLLoop<T, design::SinglePhase, Gains> {
public:
    /** @brief A PLL with no design to run: not valid() until it is assigned one. */
    constexpr SinglePhasePLL() = default;

    /** @brief From a design with a SinglePhase, in any scalar: the loop at its nominal frequency. A failed design does not compile when constant-evaluated. */
    template<typename U>
    constexpr SinglePhasePLL(const design::PLLResult<U, design::SinglePhase>& design) // NOLINT(google-explicit-constructor): assign-from-design
        : detail::PLLLoop<T, design::SinglePhase, Gains>(design.template as<T>()) {}

    /** @brief One synchronization step on the input sample @p input at the design's Ts, the loop filter's fixed-rate tick; a sample that is not finite is refused (last_status()), and nothing changes on a PLL that is not valid(). Returns the phase estimate θ̂ [rad], phase(). */
    constexpr T step(T input) {
        const T Ts = this->sample_time();
        if (this->take_sample(damp::isfinite(input), Ts)) {
            tick<true>(input, Ts);
        }
        return this->phase_;
    }

    /** @brief One synchronization step on the input sample @p input over the measured period @p Ts [s]; a sample or a period that is not finite, or a negative period, is refused (last_status()), and nothing changes on a PLL that is not valid(). Returns the phase estimate θ̂ [rad], phase(). */
    constexpr T step(T input, const T Ts) {
        if (this->take_sample(damp::isfinite(input), Ts)) {
            tick<false>(input, Ts);
        }
        return this->phase_;
    }

    /** @brief Back to nominal frequency, zero phase, and the front end and loop filter at rest; the last status forgotten. */
    constexpr void reset() {
        generator_ = {};
        this->restart();
    }

private:
    /** @brief One step over `Ts`: the loop filter's fixed-rate tick when @p Fixed (Ts its sample_time()), else its tick over Ts. */
    template<bool Fixed>
    constexpr void tick(T input, T Ts) {
        // SOGI quadrature pair: for input A·cos θ, v′ → A·cos θ and qv′ → A·sin θ
        // (90° lag). Treat (v′, qv′) as a stationary αβ vector and Park it onto the
        // current estimate: v_q = A·sin(θ − θ̂) is the phase detector (SOGI-PLL).
        const auto [in_phase, quadrature] = generator_.step(input, this->k_->input.sogi_gain, detail::ResonatorTurn<T>::of(this->frequency_, Ts));
        const AlphaBeta<T> v{in_phase, quadrature};

        // The phase detector and the integrator read one stored θ̂ (detail::correct_estimate).
        detail::correct_estimate(this->phase_, [this, v, Ts](T& theta) {
            const T phase_error = detail::normalized_phase_error(park_transform(v, theta));

            // Optional leaky integrator: bleed any parked offset toward zero.
            const T leak = this->k_->input.integrator_leak;
            if (leak != T{0}) {
                this->bleed(leak, Ts);
            }

            // PI loop filter (with anti-windup) on the phase error → frequency offset, r = phase_error
            // and y = 0: Kp·phase_error + Ki·∫phase_error; the phase integrates it into [0, 2π).
            this->template lock<Fixed>(theta, phase_error, Ts);
        });
    }

    detail::QuadratureGenerator<T, true> generator_{}; // an MSTOGI: it rejects a DC offset
};

/**
 * @brief Synchronous-reference-frame (SRF) PLL for balanced three-phase input
 *
 * The textbook three-phase PLL: Clarke-Park the input onto the current phase
 * estimate, then drive the q-axis projection to zero with a PI loop filter.
 * At lock @f$ v_q = |v|\sin(\varphi - \hat\theta) \to 0 @f$ and @f$ v_d \to +|v| @f$.
 * The phase error is @f$ v_q / |v| @f$, so the loop gains are per unit.
 *
 * Built from design::pll with no input option or a design::ThreePhase; another input's design does not
 * compile. The loop filter is a @ref PIController ticked at the design's Ts by
 * `step(abc)` and at the measured one by `step(abc, Ts)` (same proper-anti-windup and
 * wrapping-integrator treatment as @ref SinglePhasePLL).
 *
 * Assumes a balanced set (no negative- or zero-sequence). For unbalanced or
 * distorted grids use @ref DSOGIPLL, which adds SOGI-based sequence separation
 * ahead of the same loop filter.
 *
 * @note Like @ref SinglePhasePLL this is a tracker, not a SisoController:
 *       its entry points are `step(abc)` and `step(abc, Ts)` returning the phase estimate θ̂, with the
 *       rest read out via accessors.
 */
template<typename T = float, typename Gains = void>
class ThreePhasePLL : public detail::PLLLoop<T, design::ThreePhase, Gains> {
public:
    /** @brief A PLL with no design to run: not valid() until it is assigned one. */
    constexpr ThreePhasePLL() = default;

    /** @brief From a design for a balanced three-phase input, in any scalar: the loop at its nominal frequency. A failed design does not compile when constant-evaluated. */
    template<typename U>
    constexpr ThreePhasePLL(const design::PLLResult<U, design::ThreePhase>& design) // NOLINT(google-explicit-constructor): assign-from-design
        : detail::PLLLoop<T, design::ThreePhase, Gains>(design.template as<T>()) {}

    /**
     * @brief One synchronization step at the design's Ts, the loop filter's fixed-rate tick; a
     *        sample that is not finite is refused (last_status()), and nothing changes on a PLL
     *        that is not valid()
     *
     * @param abc [V] Phase voltages (balanced)
     * @return The phase estimate θ̂ [rad], phase()
     */
    constexpr T step(const damp::ColVec<3, T>& abc) {
        const T Ts = this->sample_time();
        if (this->take_sample(detail::entries_finite(abc), Ts)) {
            tick<true>(abc, Ts);
        }
        return this->phase_;
    }

    /**
     * @brief One synchronization step over the measured period @p Ts; a sample or a period that
     *        is not finite, or a negative period, is refused (last_status()), and
     *        nothing changes on a PLL that is not valid()
     *
     * @param abc [V] Phase voltages (balanced)
     * @param Ts  [s] Sample time
     * @return The phase estimate θ̂ [rad], phase()
     */
    constexpr T step(const damp::ColVec<3, T>& abc, const T Ts) {
        if (this->take_sample(detail::entries_finite(abc), Ts)) {
            tick<false>(abc, Ts);
        }
        return this->phase_;
    }

    /** @brief Back to nominal frequency, zero phase, and the loop filter at rest; the last status forgotten. */
    constexpr void reset() { this->restart(); }

private:
    /** @brief One step over `Ts`: the loop filter's fixed-rate tick when @p Fixed (Ts its sample_time()), else its tick over Ts. */
    template<bool Fixed>
    constexpr void tick(const damp::ColVec<3, T>& abc, T Ts) {
        // The phase detector and the integrator read one stored θ̂ (detail::correct_estimate).
        detail::correct_estimate(this->phase_, [this, abc, Ts](T& theta) {
            // q-axis projection on the current phase estimate, over |v|, is the phase error; the PI
            // loop filter (with anti-windup) turns it into the frequency, which the phase integrates.
            this->template lock<Fixed>(theta, detail::normalized_phase_error(clarke_park_transform(abc, theta)), Ts);
        });
    }
};

/**
 * @brief Instantaneous positive-sequence αβ from a quadrature signal pair
 * @ingroup transforms
 *
 * The αβ-domain analogue of the (phasor) Fortescue transform. Given the αβ vector
 * @p v and its 90°-lagged quadrature @p qv (the `q = e^{-j\pi/2}` operator,
 * supplied by a SOGI/MSTOGI quadrature-signal generator), the instantaneous
 * positive-sequence component is
 * @f[
 *   \begin{bmatrix} v_\alpha^+ \\ v_\beta^+ \end{bmatrix}
 *   = \frac{1}{2}\begin{bmatrix} 1 & -q \\ q & 1 \end{bmatrix}
 *     \begin{bmatrix} v_\alpha \\ v_\beta \end{bmatrix}
 *   = \frac{1}{2}\begin{bmatrix} v_\alpha - q v_\beta \\ q v_\alpha + v_\beta \end{bmatrix}
 * @f]
 *
 * @param v  αβ vector
 * @param qv 90°-lagged quadrature of @p v (per-axis SOGI quadrature output)
 * @return Instantaneous positive-sequence αβ
 *
 * @see https://en.wikipedia.org/wiki/Symmetrical_components
 * @see P. Rodríguez et al., "Decoupled double synchronous reference frame PLL for
 *      power converters control," IEEE Trans. Power Electron., vol. 22, no. 2,
 *      pp. 584-592, 2007. doi:10.1109/TPEL.2006.890000
 */
template<typename T = float>
[[nodiscard]] constexpr AlphaBeta<T> positive_sequence_ab(const AlphaBeta<T>& v, const AlphaBeta<T>& qv) {
    return {static_cast<T>(0.5) * (v.alpha - qv.beta), static_cast<T>(0.5) * (qv.alpha + v.beta)};
}

/**
 * @brief Instantaneous negative-sequence αβ from a quadrature signal pair
 * @ingroup transforms
 *
 * Companion to positive_sequence_ab():
 * @f[
 *   \begin{bmatrix} v_\alpha^- \\ v_\beta^- \end{bmatrix}
 *   = \frac{1}{2}\begin{bmatrix} 1 & q \\ -q & 1 \end{bmatrix}
 *     \begin{bmatrix} v_\alpha \\ v_\beta \end{bmatrix}
 *   = \frac{1}{2}\begin{bmatrix} v_\alpha + q v_\beta \\ -q v_\alpha + v_\beta \end{bmatrix}
 * @f]
 *
 * @param v  αβ vector
 * @param qv 90°-lagged quadrature of @p v
 * @return Instantaneous negative-sequence αβ
 */
template<typename T = float>
[[nodiscard]] constexpr AlphaBeta<T> negative_sequence_ab(const AlphaBeta<T>& v, const AlphaBeta<T>& qv) {
    return {static_cast<T>(0.5) * (v.alpha + qv.beta), static_cast<T>(0.5) * (-qv.alpha + v.beta)};
}

/**
 * @brief Dual-SOGI three-phase positive-sequence PLL (DSOGI-PLL)
 *
 * Grid synchronization for three-phase systems under unbalance and
 * distortion. Two quadrature-signal generators (one per αβ axis) feed an
 * instantaneous positive-sequence calculator (positive_sequence_ab()); a
 * synchronous-reference-frame (SRF) PLL then locks to the extracted positive
 * sequence, driving its q-axis projection to zero.
 *
 * Pipeline per step (input is the αβ grid vector, e.g. clarke_transform(v_abc)):
 *   1. SOGI-QSG on @f$ v_\alpha @f$ and @f$ v_\beta @f$ → in-phase + quadrature.
 *   2. Positive-sequence αβ via the `q`-operator matrix.
 *   3. Park to dq on the current phase estimate; the q-axis is the phase error.
 *   4. PI loop filter → frequency, integrated to phase.
 *
 * Built from design::pll with a design::PositiveSequence; another input's design does not compile. The
 * loop filter is a @ref PIController ticked at the design's Ts by
 * `step(v_ab)` and at the measured one by `step(v_ab, Ts)`, and the phase a wrapping integrator —
 * the same treatment as @ref SinglePhasePLL. The phase error is @f$ v_q^+ / |v^+| @f$, so the
 * loop gains are per unit.
 *
 * The generators' damping gain is the PositiveSequence's sogi_gain, and its reject_dc says whether they
 * take a DC offset out of the quadrature, as @ref MSTOGI does.
 *
 * @note Like SinglePhasePLL this is a tracker, not a SisoController: its entry
 *       points are `step(const AlphaBeta&)` and `step(const AlphaBeta&, T Ts)` returning the phase estimate θ̂,
 *       with the rest read via accessors. The negative-sequence component is also exposed for
 *       unbalance monitoring / sequence-domain control.
 *
 * @tparam T     Scalar type
 * @tparam Gains Where the gains live: void, the default, for members, or the constants of a
 *               `constexpr` design's Law<kRes, T>
 *
 * @see P. Rodríguez et al., "Decoupled double synchronous reference frame PLL for
 *      power converters control," IEEE Trans. Power Electron., 22(2), 2007.
 */
template<typename T = float, typename Gains = void>
class DSOGIPLL : public detail::PLLLoop<T, design::PositiveSequence, Gains> {
    using Loop = detail::PLLLoop<T, design::PositiveSequence, Gains>;            ///< What the PLLs share
    using Generator = detail::QuadratureGenerator<T, Loop::Store::Set::washout>; ///< A SOGI, or with the washout an MSTOGI

public:
    /** @brief A PLL with no design to run: not valid() until it is assigned one. */
    constexpr DSOGIPLL() = default;

    /** @brief From a design with a PositiveSequence, in any scalar: the loop at its nominal frequency. A failed design does not compile when constant-evaluated. */
    template<typename U>
    constexpr DSOGIPLL(const design::PLLResult<U, design::PositiveSequence>& design) // NOLINT(google-explicit-constructor): assign-from-design
        : Loop(design.template as<T>()) {}

    /** @brief One synchronization step from the stationary-frame αβ grid vector at the design's Ts, the loop filter's fixed-rate tick; a sample that is not finite is refused (last_status()), and nothing changes on a PLL that is not valid(). Returns the phase estimate θ̂ [rad], phase(). */
    constexpr T step(const AlphaBeta<T>& v_ab) {
        const T Ts = this->sample_time();
        if (this->take_sample(damp::isfinite(v_ab.alpha) && damp::isfinite(v_ab.beta), Ts)) {
            tick<true>(v_ab, Ts);
        }
        return this->phase_;
    }

    /** @brief One synchronization step from the stationary-frame αβ grid vector over the measured period @p Ts [s]; a sample or a period that is not finite, or a negative period, is refused (last_status()), and nothing changes on a PLL that is not valid(). Returns the phase estimate θ̂ [rad], phase(). */
    constexpr T step(const AlphaBeta<T>& v_ab, const T Ts) {
        if (this->take_sample(damp::isfinite(v_ab.alpha) && damp::isfinite(v_ab.beta), Ts)) {
            tick<false>(v_ab, Ts);
        }
        return this->phase_;
    }

    [[nodiscard]] constexpr AlphaBeta<T>        positive_sequence() const { return positive_ab_; }
    [[nodiscard]] constexpr AlphaBeta<T>        negative_sequence() const { return negative_ab_; }
    [[nodiscard]] constexpr DirectQuadrature<T> positive_dq() const { return positive_dq_; }

    /** @brief Back to nominal frequency, zero phase, and the front ends and loop filter at rest; the last status forgotten. */
    constexpr void reset() {
        alpha_ = {};
        beta_ = {};
        positive_ab_ = {};
        negative_ab_ = {};
        positive_dq_ = {};
        this->restart();
    }

private:
    /** @brief One step over `Ts`: the loop filter's fixed-rate tick when @p Fixed (Ts its sample_time()), else its tick over Ts. */
    template<bool Fixed>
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
        detail::correct_estimate(this->phase_, [this, Ts](T& theta) {
            // SRF-PLL: q-axis projection of the positive sequence is the phase error
            // (v_q = |v⁺|·sin(φ − θ̂) → 0 at lock, with v_d → +|v⁺|); the PI loop filter (with
            // anti-windup) turns it into the frequency, which the phase integrates.
            positive_dq_ = park_transform(positive_ab_, theta);
            this->template lock<Fixed>(theta, detail::normalized_phase_error(positive_dq_), Ts);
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
        using Set = PLLGainSet<T, Input, pll_rejects_dc(Res.input), true>;
        const auto d = Res.template as<T>();
        return pll_offset_box(d.gains, d.limits, d.input, d.Ts) ? damp::optional{Set{.gains = d.gains, .limits = d.limits, .input = d.input}} : damp::nullopt;
    }
    /** @brief The loop filter's design. */
    template<size_t I>
        requires(I == 0)
    [[nodiscard]] static constexpr auto part(const design::PLLResult<U, Input>& res) { return res.loop_filter; }
};

} // namespace detail

/**
 * @brief The PLL of a design's input, deduced from it: `PLL pll{design::pll(…).as<float>()};` is a
 *        ThreePhasePLL, a SinglePhasePLL or a DSOGIPLL, on members
 *
 * @tparam Input design::ThreePhase, design::SinglePhase or design::PositiveSequence
 */
template<typename T = float, template<typename> class Input = design::ThreePhase>
struct PLL : detail::pll_runtime<Input, T>::type {
    /** @brief A PLL with no design to run: not valid() until it is assigned one. */
    constexpr PLL() = default;

    /** @brief From a design for this input, in any scalar. A failed design does not compile when constant-evaluated. */
    template<typename U>
    constexpr PLL(const design::PLLResult<U, Input>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : detail::pll_runtime<Input, T>::type(result) {}
};

/** @brief Deduce the PLL from its design: its input and its scalar. */
template<typename T, template<typename> class Input>
PLL(const design::PLLResult<T, Input>&) -> PLL<T, Input>;

} // namespace damp
