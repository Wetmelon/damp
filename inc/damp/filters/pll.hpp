// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file pll.hpp
 * @brief Phase-locked loops for grid and signal synchronization: design::pll → SinglePhasePLL,
 *        ThreePhasePLL, DsogiPll
 *
 * Every PLL takes the same design call, `design::pll(f_nom, Ts, design::PLLSpec{.bandwidth, .damping}, opts...)`:
 * the loop filter's PI from the phase loop's natural frequency and damping. The SOGI and MSTOGI
 * front ends keep their own α.
 */

#include "damp/backend.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/design/anti_windup.hpp"
#include "damp/design/input_limits.hpp"
#include "damp/design/options.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/sqrt_covariance.hpp"
#include "damp/filters/sogi.hpp"
#include "damp/math/math.hpp"
#include "damp/math/transforms.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/matrix.hpp"

namespace damp {

namespace design {

/**
 * @struct PLLSpec
 * @brief Sets a PLL's phase loop in physical units; design::pll takes it, and each PLL's gains and
 *        set_gains read and write it.
 *
 * The loop filter is a PI from the per-unit phase error e = sin(θ − θ̂) ≈ θ − θ̂ to the frequency
 * offset Δf about nominal, in Hz, and the phase integrates 2π(f_nom + Δf). Linearized, the phase
 * loop is 2π(Kp s + Kᵢ)/(s² + 2π Kp s + 2π Kᵢ): its natural frequency @f$\omega_n@f$ and damping
 * ζ set @f$K_p = 2\zeta\omega_n/(2\pi)@f$ and @f$K_i = \omega_n^2/(2\pi)@f$.
 *
 * design::pll takes it after f_nom and Ts, spelled: `PLLSpec{.bandwidth = …, .damping = …}`; bare
 * braces do not compile. The design converts it to f_nom's scalar.
 *
 * @tparam T Scalar type (deduced from bandwidth when the type is named)
 */
template<typename T = double>
struct PLLSpec {
    using option_kind = kind::PLLSpec;      ///< Its kind: design::pll's spec
    T                        bandwidth{};   ///< The linearized phase loop's natural frequency ωn [rad/s], finite and > 0
    damp::type_identity_t<T> damping{T{1}}; ///< Its damping ratio ζ, finite and > 0; default 1

    /** @brief The same spec in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr PLLSpec<U> as() const {
        return PLLSpec<U>{static_cast<U>(bandwidth), static_cast<U>(damping)};
    }
};

// The scalar from the first field given (double for an integer), by guides, so clang deduces it
// inside a template too (llvm/llvm-project#114870). Both fields are T, so `.damping` alone, which a
// guide reads as the first field, deduces the same type.

/** @brief PLLSpec{.bandwidth = w}, or .damping alone: the scalar is the value's. */
template<typename T = double>
    requires damp::is_arithmetic_v<T>
PLLSpec(T) -> PLLSpec<detail::literal_scalar_t<T>>;
/** @brief PLLSpec{.bandwidth = w, .damping = z}: the scalar is w's. */
template<typename T = double>
    requires damp::is_arithmetic_v<T>
PLLSpec(T, damp::type_identity_t<detail::literal_scalar_t<T>>) -> PLLSpec<detail::literal_scalar_t<T>>;

/**
 * @brief A PLL's design: its phase loop, its nominal frequency, the loop filter's PI design, and
 *        whether and why it failed. SinglePhasePLL, ThreePhasePLL and DsogiPll each run one.
 */
template<typename T = double>
struct [[nodiscard]] PLLResult {
    PLLSpec<T>   gains{};                                 ///< The phase loop's natural frequency ωn and damping ζ
    T            nominal_frequency{};                     ///< The nominal frequency f_nom the loop starts at and offsets from [Hz]
    T            Ts{};                                    ///< The period the loop is designed for [s]
    PIDResult<T> loop_filter{};                           ///< The loop filter: Kp, Kᵢ, its tracking time Kp/Kᵢ and its limits on Δf [Hz]
    bool         success{false};                          ///< status == DesignStatus::ok
    DesignStatus status{DesignStatus::invalid_parameter}; ///< ok, or why the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr PLLResult<U> as() const {
        return PLLResult<U>{gains.template as<U>(), static_cast<U>(nominal_frequency), static_cast<U>(Ts), loop_filter.template as<U>(), success, status};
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

} // namespace detail

namespace design {

/** @brief The loop filter's gains under the designs' own detail: design::pll forms them as the PLL's set_gains does. */
namespace detail {

using ::damp::detail::pll_loop_gains;

/** @brief The options design::pll takes: an InputLimits on the loop filter's output, the frequency offset Δf [Hz] about nominal. */
using pll_options = option_set<kind::InputLimits>;

/** @brief The kinds design::pll's spec takes: a PLLSpec, by its type. */
using pll_spec = spec_set<kind::PLLSpec>;

} // namespace detail

/**
 * @brief Designs a phase-locked loop at a nominal frequency, its loop filter's PI from the phase
 *        loop's natural frequency and damping.
 *
 * A phase-locked loop for grid and signal synchronization. Its loop filter is a PI from the
 * per-unit phase error sin(θ − θ̂) to the frequency offset Δf about nominal, in Hz, and its phase
 * integrates 2π(f_nom + Δf). The design gives that PI from the linearized phase loop's natural
 * frequency and damping. SinglePhasePLL, ThreePhasePLL and DsogiPll each run the result: step(…)
 * at the design's Ts, on the loop filter's fixed-rate coefficients, or step(…, Ts) at a period
 * measured each tick. The SOGI and MSTOGI front ends keep their own α. An option other than an
 * InputLimits does not compile.
 *
 * @code
 * constexpr double kTs = 1e-4;
 * constexpr auto kPll = design::pll(50.0, kTs, design::PLLSpec{.bandwidth = 2.0 * damp::numbers::pi * 10.0, .damping = 0.707});
 * static constinit ThreePhasePLL<float> pll{kPll.as<float>()};
 * // each tick: pll.step(v_abc); theta = pll.phase();
 * @endcode
 *
 * @param f_nom The nominal frequency f_nom [Hz], finite and positive.
 * @param Ts The loop's sample period [s], finite and positive.
 * @param given The phase loop: its natural frequency ωn and its damping ζ.
 * @param opts The options, in any order, at most one of each kind.
 * @return The design, a @ref PLLResult with the phase loop, the nominal frequency, Ts and the
 *         loop filter's PI design.
 *
 * @par Options
 * - `InputLimits`: the loop filter's output, the frequency offset Δf about nominal [Hz], is
 *   clamped into them, and its integral holds against that clamp, back-calculated with the loop
 *   filter's tracking time Tᵢ = Kp/Kᵢ. Left out, the box is ±f_nom/2. The PLL's
 *   loop_filter.limits().input moves it at run time.
 *
 * @par Errors
 * - `invalid_sample_time`: Ts is not finite and positive.
 * - `invalid_parameter`: an f_nom, ωn or ζ that is not finite and positive, or an InputLimits
 *   that is not a box.
 *
 * @par Algorithm
 * With the phase error e ≈ θ − θ̂, the linearized phase loop is
 * @f[
 *   \frac{2\pi(K_p s + K_i)}{s^2 + 2\pi K_p s + 2\pi K_i},
 * @f]
 * so @f$K_p = 2\zeta\omega_n/(2\pi)@f$ and @f$K_i = \omega_n^2/(2\pi)@f$ per unit phase error give
 * it the characteristic polynomial @f$s^2 + 2\zeta\omega_n s + \omega_n^2@f$. It is a continuous
 * design, which holds while @f$\omega_n T_s@f$ is small. The loop filter's tracking time is
 * @f$T_i = K_p/K_i@f$, which back-calculates the integrator off the clamp.
 *
 * @see "Grid Converters for Photovoltaic and Wind Power Systems" (Teodorescu, Liserre &
 *      Rodríguez, 2011), ch. 8: the linearized SRF-PLL and its PI tuning
 */
template<typename T, typename Spec = detail::Unspelled, typename... Opts>
    requires damp::floating_point<T>
[[nodiscard]] constexpr PLLResult<T> pll(T f_nom, damp::type_identity_t<T> Ts, const Spec& given = Spec{}, const Opts&... opts) {
    detail::pll_options::check<Opts...>();
    using Result = PLLResult<T>;
    if constexpr (!detail::pll_spec::check<Spec>()) {
        static_cast<void>(f_nom);
        static_cast<void>(Ts);
        static_cast<void>(given);
        (static_cast<void>(opts), ...);
        return Result{}; // the message says why: nothing further
    } else {
        const PLLSpec<T> spec = given.template as<T>();
        const auto       gains = detail::pll_loop_gains(spec);
        if (!damp::finite_positive(Ts)) {
            return detail::refused<Result>(DesignStatus::invalid_sample_time);
        }
        if (!damp::finite_positive(f_nom) || !gains) {
            return detail::refused<Result>(DesignStatus::invalid_parameter);
        }
        const Parallel<T>   pi{.Kp = gains->Kp, .Ki = gains->Ki};
        const AntiWindup<T> aw{.tracking_time = gains->tracking_time};
        const auto          loop = [&] {
            if constexpr (detail::option_count<kind::InputLimits, Opts...> > 0) {
                return design::pid(pi, Ts, aw, opts...);
            } else {
                const T deviation = f_nom / T{2}; // ±50 % of nominal
                return design::pid(pi, Ts, aw, InputLimits<1, T>{.lower = {-deviation}, .upper = {deviation}});
            }
        }();
        if (!loop.success) {
            return detail::refused<Result>(loop.status); // the loop filter's (an InputLimits that is not a box): empty, as every refusal
        }
        Result out{.gains = spec, .nominal_frequency = f_nom, .Ts = Ts, .loop_filter = loop};
        return detail::set_status(out, DesignStatus::ok);
    }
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
 * @brief What the three PLLs share: the loop filter, the nominal frequency, the phase loop's
 *        spec, and whether their design ran
 *
 * Built from design::pll's result; gains() and set_gains() read and retune the phase loop in normal
 * units (PLLSpec), the loop filter taking Kp, Kᵢ and its tracking time with its integral kept.
 */
template<typename T>
struct PllLoop {
    /**
     * @brief PI loop filter, ticked at its fixed rate (the design's Ts) by `step(…)` and over the
     *        measured period by `step(…, Ts)`. Its output is the frequency offset [Hz] about
     *        nominal; its limits().input bound that offset and its tracking time back-calculates
     *        the integrator out of saturation.
     */
    PIController<T> loop_filter{};

    constexpr PllLoop() = default;

    /** @brief From its design. */
    constexpr explicit PllLoop(const design::PLLResult<T>& design)
        : loop_filter(design.loop_filter),
          nominal_frequency_(design.nominal_frequency),
          gains_(design.gains),
          valid_(design_runs(design.success, design.status)) {}

    /** @brief The phase loop's natural frequency ω_n and damping ζ in force. */
    [[nodiscard]] constexpr design::PLLSpec<T> gains() const { return gains_; }

    /**
     * @brief Retune the phase loop: the loop filter's Kp, Kᵢ and tracking time from @p spec, its
     *        integral and limits kept
     * @return false, nothing changed, on a PLL that is not valid() or for an ω_n or ζ design::pll
     *         would refuse
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_gains(const design::PLLSpec<T>& spec) {
        const auto g = pll_loop_gains(spec);
        if (!valid_ || !g || !loop_filter.set_gains(*g)) {
            return false;
        }
        gains_ = spec;
        return true;
    }

    /** @brief [Hz] The nominal frequency the loop offsets from. */
    [[nodiscard]] constexpr T nominal_frequency() const { return nominal_frequency_; }

    /** @brief False when it was built from a failed design (or default-constructed): the loop filter adds no offset. */
    [[nodiscard]] constexpr bool valid() const { return valid_ && loop_filter.valid(); }

    /**
     * @brief What the last step did with its sample: taken, or refused (a PLL that is not valid(), a
     *        sample or a measured period that is not finite, a period that is not positive)
     *
     * A refused sample on a running PLL leaves the loop filter and the front end as they were, and
     * θ̂ advances at f̂ over the period, the prediction: a dropped sample costs no phase.
     */
    [[nodiscard]] constexpr UpdateStatus last_status() const { return last_status_; }

protected:
    /** @brief Whether a step takes its sample: a valid() PLL, a sample that is @p finite and a period @p Ts finite and positive; kept for last_status(). */
    [[nodiscard]] constexpr bool take(bool finite, T Ts) {
        const bool taken = valid() && finite && damp::finite_positive(Ts);
        last_status_ = taken ? UpdateStatus::ok : UpdateStatus::refused;
        return taken;
    }

    /** @brief A refused sample: on a running PLL with a usable period @p Ts, @p theta advances at @p f [Hz] into [0, 2π); nothing else moves. */
    constexpr void coast(T& theta, T f, T Ts) const {
        if (valid() && damp::finite_positive(Ts)) {
            theta = detail::wrap_once(theta + (T{2} * damp::numbers::pi_v<T> * f * Ts), T{0}, T{2} * damp::numbers::pi_v<T>);
        }
    }

    /**
     * @brief One tick of the loop: the frequency [Hz], nominal plus the loop filter's offset on the
     *        phase error @p e, and @p theta advanced by 2π·f·@p Ts into [0, 2π)
     *
     * A step moves θ̂ by less than a turn, so one conditional 2π wraps it (detail::wrap_once).
     *
     * @tparam Fixed The loop filter's fixed-rate tick at the design's T_s (@p Ts is sample_time()),
     *               or its tick over the measured @p Ts
     */
    template<bool Fixed>
    [[nodiscard]] constexpr T lock(T& theta, T e, T Ts) {
        T offset{};
        if constexpr (Fixed) {
            offset = loop_filter.step(e, T{0});
        } else {
            offset = loop_filter.step(e, T{0}, Ts);
        }
        const T f = nominal_frequency_ + offset;
        theta = detail::wrap_once(theta + (T{2} * damp::numbers::pi_v<T> * f * Ts), T{0}, T{2} * damp::numbers::pi_v<T>);
        return f;
    }

    T                  nominal_frequency_{};           ///< [Hz] f_nom
    design::PLLSpec<T> gains_{};                       ///< ω_n and ζ
    UpdateStatus       last_status_{UpdateStatus::ok}; ///< What the last step did with its sample
    bool               valid_{false};                  ///< Built from a successful design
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
 * Built from design::pll. The loop filter is a @ref PIController, acting on the phase error and
 * producing a frequency *offset* about nominal: `step(input)` ticks it at its fixed rate, the
 * design's Ts, and `step(input, Ts)` over a period measured each tick. gains() / set_gains() read
 * and retune it as the phase loop's ω_n and ζ. The inverter-style output clamp
 * plus back-calculation give proper anti-windup (the integrator is bled back out
 * of saturation rather than merely clipped). The phase is a wrapping integrator, kept in
 * @f$[0,2\pi)@f$ each step (a step moves it less than a turn: one conditional 2π) so the seam is a
 * full turn (lock about 0 is away from the discontinuity; 180° split-phase is not on
 * an edge). Long runs also stay inside the accurate range of the fast @ref damp
 * math backend.
 *
 * @note A phase-locked loop is a tracker, not a reference-following controller,
 *       and does not satisfy SISOController -- its entry points are
 *       `step(T input)` and `step(T input, T Ts)` returning the phase estimate θ̂, with the rest read
 *       out via member accessors. Use it as a frequency / phase estimator that feeds *into* a
 *       SISOController (e.g. a current-loop PR controller riding the PLL's
 *       phase estimate), not as a block inside `Cascade<Outer, Inner>`.
 */
template<typename T>
struct SinglePhasePLL : detail::PllLoop<T> {
    /**
     * @brief [1/s] Integrator bleed rate (0 = pure integrator). The leak pulls the
     * accumulated frequency offset back toward zero with time constant 1/leak, so
     * a transient or biased phase error doesn't park a permanent offset.
     */
    T integrator_leak{};

    /** @brief A PLL with no design to run: not valid() until it is assigned one. */
    constexpr SinglePhasePLL() = default;

    /** @brief From a design result in another scalar: converts it with .as\<T\>() and builds from that. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr SinglePhasePLL(const design::PLLResult<U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : SinglePhasePLL(result.template as<T>()) {}

    /** @brief From its design: the loop at its nominal frequency. A failed design does not compile when constant-evaluated. */
    constexpr SinglePhasePLL(const design::PLLResult<T>& design) // NOLINT(google-explicit-constructor): assign-from-design
        : detail::PllLoop<T>(design), frequency_estimate(design.nominal_frequency) {}

    /** @brief One synchronization step on the input sample @p input at the design's Ts, the loop filter's fixed-rate tick; a sample that is not finite is refused (last_status()), and nothing changes on a PLL that is not valid(). Returns the phase estimate θ̂ [rad], phase(). */
    constexpr T step(T input) {
        const T Ts = this->loop_filter.sample_time();
        if (this->take(damp::isfinite(input), Ts)) {
            tick<true>(input, Ts);
        } else {
            this->coast(phase_estimate, frequency_estimate, Ts);
        }
        return phase_estimate;
    }

    /** @brief One synchronization step on the input sample @p input over the measured period @p Ts [s]; a sample or a period that is not finite, or a period that is not positive, is refused (last_status()), and nothing changes on a PLL that is not valid(). Returns the phase estimate θ̂ [rad], phase(). */
    constexpr T step(T input, const T Ts) {
        if (this->take(damp::isfinite(input), Ts)) {
            tick<false>(input, Ts);
        } else {
            this->coast(phase_estimate, frequency_estimate, Ts);
        }
        return phase_estimate;
    }

    /** @brief Estimated frequency [Hz]. */
    [[nodiscard]] constexpr T frequency() const {
        return frequency_estimate;
    }

    /** @brief Estimated phase [rad], wrapped to [0, 2π). */
    [[nodiscard]] constexpr T phase() const {
        return phase_estimate;
    }

    /** @brief Back to nominal frequency, zero phase, and the front end and loop filter at rest; the last status forgotten. */
    constexpr void reset() {
        mstogi.reset();
        this->loop_filter.reset();
        phase_estimate = T{0};
        frequency_estimate = this->nominal_frequency_;
        this->last_status_ = UpdateStatus::ok;
    }

private:
    /** @brief One step over `Ts`: the loop filter's fixed-rate tick when @p Fixed (Ts its sample_time()), else its tick over Ts. */
    template<bool Fixed>
    constexpr void tick(T input, T Ts) {
        // SOGI quadrature pair: for input A·cos θ, v′ → A·cos θ and qv′ → A·sin θ
        // (90° lag). Treat (v′, qv′) as a stationary αβ vector and Park it onto the
        // current estimate: v_q = A·sin(θ − θ̂) is the phase detector (SOGI-PLL).
        const auto [in_phase, quadrature] = mstogi(input, frequency_estimate, damp::numbers::sqrt2_v<T>, Ts);
        const AlphaBeta<T> v{in_phase, quadrature};

        // The phase detector and the integrator read one stored θ̂ (detail::correct_estimate).
        detail::correct_estimate(phase_estimate, [this, v, Ts](T& theta) {
            const T phase_error = detail::normalized_phase_error(park_transform(v, theta));

            // Optional leaky integrator: bleed any parked offset toward zero (skip on a
            // non-positive Ts, which would bleed with the wrong sign).
            if (integrator_leak != T{0} && Ts > T{0}) {
                this->loop_filter.set_i_term(this->loop_filter.i_term() - (integrator_leak * this->loop_filter.i_term() * Ts));
            }

            // PI loop filter (with anti-windup) on the phase error → frequency offset, r = phase_error
            // and y = 0: Kp·phase_error + Ki·∫phase_error; the phase integrates it into [0, 2π).
            frequency_estimate = this->template lock<Fixed>(theta, phase_error, Ts);
        });
    }

    MSTOGI<T> mstogi{}; // MSTOGI is used to reject DC offset

    T phase_estimate{};     // Estimated phase of the input signal
    T frequency_estimate{}; // Estimated frequency of the input signal
};

/**
 * @brief Synchronous-reference-frame (SRF) PLL for balanced three-phase input
 *
 * The textbook three-phase PLL: Clarke-Park the input onto the current phase
 * estimate, then drive the q-axis projection to zero with a PI loop filter.
 * At lock @f$ v_q = |v|\sin(\varphi - \hat\theta) \to 0 @f$ and @f$ v_d \to +|v| @f$.
 * The phase error is @f$ v_q / |v| @f$, so the loop gains are per unit.
 *
 * Built from design::pll. The loop filter is a @ref PIController ticked at the design's Ts by
 * `step(abc)` and at the measured one by `step(abc, Ts)` (same proper-anti-windup and
 * wrapping-integrator treatment as @ref SinglePhasePLL).
 *
 * Assumes a balanced set (no negative- or zero-sequence). For unbalanced or
 * distorted grids use @ref DsogiPll, which adds SOGI-based sequence separation
 * ahead of the same loop filter.
 *
 * @note Like @ref SinglePhasePLL this is a tracker, not a SISOController:
 *       its entry points are `step(abc)` and `step(abc, Ts)` returning the phase estimate θ̂, with the
 *       rest read out via accessors.
 */
template<typename T>
struct ThreePhasePLL : detail::PllLoop<T> {
    /** @brief A PLL with no design to run: not valid() until it is assigned one. */
    constexpr ThreePhasePLL() = default;

    /** @brief From a design result in another scalar: converts it with .as\<T\>() and builds from that. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr ThreePhasePLL(const design::PLLResult<U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : ThreePhasePLL(result.template as<T>()) {}

    /** @brief From its design: the loop at its nominal frequency. A failed design does not compile when constant-evaluated. */
    constexpr ThreePhasePLL(const design::PLLResult<T>& design) // NOLINT(google-explicit-constructor): assign-from-design
        : detail::PllLoop<T>(design), frequency_estimate(design.nominal_frequency) {}

    /**
     * @brief One synchronization step at the design's Ts, the loop filter's fixed-rate tick; a
     *        sample that is not finite is refused (last_status()), and nothing changes on a PLL
     *        that is not valid()
     *
     * @param abc [V] Phase voltages (balanced)
     * @return The phase estimate θ̂ [rad], phase()
     */
    constexpr T step(const damp::ColVec<3, T>& abc) {
        const T Ts = this->loop_filter.sample_time();
        if (this->take(detail::entries_finite(abc), Ts)) {
            tick<true>(abc, Ts);
        } else {
            this->coast(phase_estimate, frequency_estimate, Ts);
        }
        return phase_estimate;
    }

    /**
     * @brief One synchronization step over the measured period @p Ts; a sample or a period that
     *        is not finite, or a period that is not positive, is refused (last_status()), and
     *        nothing changes on a PLL that is not valid()
     *
     * @param abc [V] Phase voltages (balanced)
     * @param Ts  [s] Sample time
     * @return The phase estimate θ̂ [rad], phase()
     */
    constexpr T step(const damp::ColVec<3, T>& abc, const T Ts) {
        if (this->take(detail::entries_finite(abc), Ts)) {
            tick<false>(abc, Ts);
        } else {
            this->coast(phase_estimate, frequency_estimate, Ts);
        }
        return phase_estimate;
    }

    /** @brief Estimated frequency [Hz]. */
    [[nodiscard]] constexpr T frequency() const {
        return frequency_estimate;
    }

    /** @brief Estimated phase [rad], wrapped to [0, 2π). */
    [[nodiscard]] constexpr T phase() const {
        return phase_estimate;
    }

    /** @brief Back to nominal frequency, zero phase, and the loop filter at rest; the last status forgotten. */
    constexpr void reset() {
        this->loop_filter.reset();
        phase_estimate = T{0};
        frequency_estimate = this->nominal_frequency_;
        this->last_status_ = UpdateStatus::ok;
    }

private:
    /** @brief One step over `Ts`: the loop filter's fixed-rate tick when @p Fixed (Ts its sample_time()), else its tick over Ts. */
    template<bool Fixed>
    constexpr void tick(const damp::ColVec<3, T>& abc, T Ts) {
        // The phase detector and the integrator read one stored θ̂ (detail::correct_estimate).
        detail::correct_estimate(phase_estimate, [this, abc, Ts](T& theta) {
            // q-axis projection on the current phase estimate, over |v|, is the phase error; the PI
            // loop filter (with anti-windup) turns it into the frequency, which the phase integrates.
            const T phase_error = detail::normalized_phase_error(clarke_park_transform(abc, theta));
            frequency_estimate = this->template lock<Fixed>(theta, phase_error, Ts);
        });
    }

    T phase_estimate{};     // [rad] Estimated phase of the input signal
    T frequency_estimate{}; // [Hz] Estimated frequency of the input signal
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
 * Built from design::pll. The loop filter is a @ref PIController ticked at the design's Ts by
 * `step(v_ab)` and at the measured one by `step(v_ab, Ts)`, and the phase a wrapping integrator —
 * the same treatment as @ref SinglePhasePLL. The phase error is @f$ v_q^+ / |v^+| @f$, so the
 * loop gains are per unit.
 *
 * The quadrature generator is a template parameter: the default SOGI is adequate
 * for clean inputs; substitute MSTOGI when the αβ signals carry DC offset (its
 * extra TOGI state rejects DC in the quadrature channel).
 *
 * @note Like SinglePhasePLL this is a tracker, not a SISOController: its entry
 *       points are `step(const AlphaBeta&)` and `step(const AlphaBeta&, T Ts)` returning the phase estimate θ̂,
 *       with the rest read via accessors. The negative-sequence component is also exposed for
 *       unbalance monitoring / sequence-domain control.
 *
 * @tparam T         Scalar type
 * @tparam Resonator Quadrature-signal generator (SOGI or MSTOGI)
 *
 * @see P. Rodríguez et al., "Decoupled double synchronous reference frame PLL for
 *      power converters control," IEEE Trans. Power Electron., 22(2), 2007.
 */
template<typename T = float, template<typename> class Resonator = SOGI>
class DsogiPll : public detail::PllLoop<T> {
public:
    /** @brief SOGI damping gain (√2 ≈ unity-Q). */
    T sogi_gain{damp::numbers::sqrt2_v<T>};

    /** @brief A PLL with no design to run: not valid() until it is assigned one. */
    constexpr DsogiPll() = default;

    /** @brief From a design result in another scalar: converts it with .as\<T\>() and builds from that. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr DsogiPll(const design::PLLResult<U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : DsogiPll(result.template as<T>()) {}

    /** @brief From its design: the loop at its nominal frequency. A failed design does not compile when constant-evaluated. */
    constexpr DsogiPll(const design::PLLResult<T>& design) // NOLINT(google-explicit-constructor): assign-from-design
        : detail::PllLoop<T>(design), frequency_estimate(design.nominal_frequency) {}

    /** @brief One synchronization step from the stationary-frame αβ grid vector at the design's Ts, the loop filter's fixed-rate tick; a sample that is not finite is refused (last_status()), and nothing changes on a PLL that is not valid(). Returns the phase estimate θ̂ [rad], phase(). */
    constexpr T step(const AlphaBeta<T>& v_ab) {
        const T Ts = this->loop_filter.sample_time();
        if (this->take(damp::isfinite(v_ab.alpha) && damp::isfinite(v_ab.beta), Ts)) {
            tick<true>(v_ab, Ts);
        } else {
            this->coast(phase_estimate, frequency_estimate, Ts);
        }
        return phase_estimate;
    }

    /** @brief One synchronization step from the stationary-frame αβ grid vector over the measured period @p Ts [s]; a sample or a period that is not finite, or a period that is not positive, is refused (last_status()), and nothing changes on a PLL that is not valid(). Returns the phase estimate θ̂ [rad], phase(). */
    constexpr T step(const AlphaBeta<T>& v_ab, const T Ts) {
        if (this->take(damp::isfinite(v_ab.alpha) && damp::isfinite(v_ab.beta), Ts)) {
            tick<false>(v_ab, Ts);
        } else {
            this->coast(phase_estimate, frequency_estimate, Ts);
        }
        return phase_estimate;
    }

    /** @brief Estimated frequency [Hz]. */
    [[nodiscard]] constexpr T frequency() const { return frequency_estimate; }
    /** @brief Estimated phase [rad], wrapped to [0, 2π). */
    [[nodiscard]] constexpr T                   phase() const { return phase_estimate; }
    [[nodiscard]] constexpr AlphaBeta<T>        positive_sequence() const { return positive_ab_; }
    [[nodiscard]] constexpr AlphaBeta<T>        negative_sequence() const { return negative_ab_; }
    [[nodiscard]] constexpr DirectQuadrature<T> positive_dq() const { return positive_dq_; }

    /** @brief Back to nominal frequency, zero phase, and the front ends and loop filter at rest; the last status forgotten. */
    constexpr void reset() {
        sogi_alpha = {};
        sogi_beta = {};
        this->loop_filter.reset();
        phase_estimate = T{0};
        frequency_estimate = this->nominal_frequency_;
        this->last_status_ = UpdateStatus::ok;
        positive_ab_ = {};
        negative_ab_ = {};
        positive_dq_ = {};
    }

private:
    /** @brief One step over `Ts`: the loop filter's fixed-rate tick when @p Fixed (Ts its sample_time()), else its tick over Ts. */
    template<bool Fixed>
    constexpr void tick(const AlphaBeta<T>& v_ab, T Ts) {
        // Per-axis quadrature signal generation at the current frequency estimate.
        const auto [va, qva] = sogi_alpha(v_ab.alpha, frequency_estimate, sogi_gain, Ts);
        const auto [vb, qvb] = sogi_beta(v_ab.beta, frequency_estimate, sogi_gain, Ts);

        const AlphaBeta<T> v = {va, vb};
        const AlphaBeta<T> qv = {qva, qvb};
        positive_ab_ = positive_sequence_ab(v, qv);
        negative_ab_ = negative_sequence_ab(v, qv);

        // The phase detector and the integrator read one stored θ̂ (detail::correct_estimate).
        detail::correct_estimate(phase_estimate, [this, Ts](T& theta) {
            // SRF-PLL: q-axis projection of the positive sequence is the phase error
            // (v_q = |v⁺|·sin(φ − θ̂) → 0 at lock, with v_d → +|v⁺|); the PI loop filter (with
            // anti-windup) turns it into the frequency, which the phase integrates.
            positive_dq_ = park_transform(positive_ab_, theta);
            const T phase_error = detail::normalized_phase_error(positive_dq_);
            frequency_estimate = this->template lock<Fixed>(theta, phase_error, Ts);
        });
    }

    Resonator<T> sogi_alpha{};
    Resonator<T> sogi_beta{};

    T phase_estimate{};
    T frequency_estimate{};

    AlphaBeta<T>        positive_ab_{};
    AlphaBeta<T>        negative_ab_{};
    DirectQuadrature<T> positive_dq_{};
};

} // namespace damp
