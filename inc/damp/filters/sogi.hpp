// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file sogi.hpp
 * @brief Second-order generalized integrator (SOGI) filters
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/law_detail.hpp"
#include "damp/controllers/law.hpp" // IWYU pragma: export
#include "damp/design/model_result.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/sqrt_covariance.hpp" // UpdateStatus
#include "damp/math/math.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/core.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {

namespace design {

namespace detail {

/** @brief A resonator needs f0 > 0 and alpha > 0, both finite. */
template<typename T>
[[nodiscard]] constexpr bool valid_resonator(T f0, T alpha) {
    return (f0 > T{0}) && (alpha > T{0}) && damp::isfinite(f0) && damp::isfinite(alpha);
}

/** @brief The exact ZOH model at Ts of a continuous design result, or the reason it is refused. */
template<size_t NX, typename T>
[[nodiscard]] constexpr StateSpaceResult<NX, 1, 2, T> sampled(const StateSpaceResult<NX, 1, 2, T>& continuous, T Ts) {
    if (!(Ts > T{0}) || !damp::isfinite(Ts)) {
        return refused<StateSpaceResult<NX, 1, 2, T>>(DesignStatus::invalid_sample_time);
    }
    if (!continuous.success) {
        return continuous;
    }
    const auto sys_d = discretize(continuous.sys, Ts, DiscretizationMethod::ZOH);
    if (!sys_d) {
        return refused<StateSpaceResult<NX, 1, 2, T>>(DesignStatus::singular);
    }
    return designed(*sys_d);
}

} // namespace detail

/**
 * @struct SOGISpec
 * @brief Sets a generalized integrator's center frequency and damping gain.
 */
template<typename T = double>
struct SOGISpec {
    T                        frequency{};                     ///< [Hz] The center frequency f₀, > 0
    damp::type_identity_t<T> gain{damp::numbers::sqrt2_v<T>}; ///< The damping gain α, > 0, typically 1 to 2; left out, √2
};

/** @brief SOGISpec{…}: the scalar is its first field's, double for an integer. */
template<typename T = double>
    requires damp::is_arithmetic_v<T>
SOGISpec(T) -> SOGISpec<detail::literal_scalar_t<T>>;
/** @brief The same, with the field after it. */
template<typename T = double>
    requires damp::is_arithmetic_v<T>
SOGISpec(T, damp::type_identity_t<detail::literal_scalar_t<T>>) -> SOGISpec<detail::literal_scalar_t<T>>;

/**
 * @brief Second-Order Generalized Integrator (SOGI) design
 *
 * SOGI provides bandpass filtering for grid synchronization.
 * Produces quadrature signals (90° phase shift).
 *
 * Transfer functions, ω₀ = 2π f0:
 * H_bp(s) = (alpha*ω₀*s) / (s² + alpha*ω₀*s + ω₀²)    [bandpass]
 * H_q(s) = (alpha*ω₀²) / (s² + alpha*ω₀*s + ω₀²)     [quadrature]
 * H_notch(s) = (s² + ω₀²) / (s² + alpha*ω₀*s + ω₀²) [notch]
 *
 * @param spec The center frequency and the damping gain
 * @return StateSpaceResult with the SOGI system; refused (invalid_parameter) if f0 or alpha is not positive
 */
template<typename T = double>
[[nodiscard]] constexpr StateSpaceResult<2, 1, 2, T> sogi(const SOGISpec<T>& spec) {
    const T f0 = spec.frequency;
    const T alpha = spec.gain;
    if (!detail::valid_resonator(f0, alpha)) {
        return detail::refused<StateSpaceResult<2, 1, 2, T>>(DesignStatus::invalid_parameter);
    }
    const T w0 = T{2} * damp::numbers::pi_v<T> * f0;
    return detail::designed(StateSpace{
        .A = Matrix<2, 2, T>{
            {-alpha * w0, -w0},
            {w0, T{0}},
        },

        .B = Matrix<2, 1, T>{
            {alpha * w0},
            {T{0}},
        },

        .C = Matrix<2, 2, T>{
            {T{1}, T{0}},
            {T{0}, T{1}},
        },

        .D = Matrix<2, 1, T>::zeros(),
    });
}

/**
 * @brief Second-Order Generalized Integrator (SOGI) design (discrete-time)
 *
 * Exact ZOH discretization of the continuous SOGI for simulation/analysis at a
 * fixed sample rate. (The runtime @ref SOGI class rebuilds its own resonator each
 * tick from the live frequency and does not use this.)
 *
 * @param spec The center frequency and the damping gain
 * @param Ts Sample time [s]
 * @return StateSpaceResult with the discrete SOGI system; refused with invalid_sample_time if
 *         Ts ≤ 0, invalid_parameter for f0 / alpha, singular if the discretization fails
 */
template<typename T = float>
[[nodiscard]] constexpr StateSpaceResult<2, 1, 2, T> sogi(const SOGISpec<T>& spec, T Ts) {
    return detail::sampled(sogi(spec), Ts);
}

/**
 * @brief Mixed Second/Third-Order Generalized Integrator (MSTOGI)
 *
 * A standard SOGI-QSG augmented with a Third-Order Generalized Integrator
 * (TOGI) that estimates and removes the DC / offset component the plain
 * SOGI-QSG quadrature output would otherwise pass. The plain `qv′` channel of a
 * SOGI-QSG is a low-pass that has unity gain at DC; a biased or offset grid
 * signal therefore corrupts the quadrature estimate. The MSTOGI subtracts a
 * co-tuned TOGI estimate so the quadrature channel rejects DC.
 *
 * States `[v′, v″, v‴]` = [in-phase, quadrature, TOGI-tracker]. With ω₀ = 2π f0 and the
 * post-gain bus `w = alpha·ω₀·(v − v′)`:
 *
 *     v̇′  = alpha·ω₀·(v − v′) − ω₀·v″   (SOGI in-phase integrator)
 *     v̇″  = ω₀·v′                   (SOGI quadrature integrator)
 *     v̇‴  = alpha·ω₀·(v − v′) − ω₀·v‴   (TOGI first-order, self-damped)
 *
 * Outputs: `v_o = v′` (band-pass, unity at ω₀) and `q·v_o = v″ − v‴`
 * (DC-rejecting quadrature). The transfer functions are
 *
 *     v_o / v   = alpha·ω₀·s / (s² + alpha·ω₀·s + ω₀²)
 *     q·v_o / v = alpha·ω₀·s·(ω₀ − s) / [ (s + ω₀)·(s² + alpha·ω₀·s + ω₀²) ]
 *
 * The q·v_o numerator has a zero at s = 0 (DC rejection) and the pair evaluates
 * to (1∠0°, 1∠−90°) at s = jω₀ — a clean unity-magnitude quadrature pair.
 *
 * @note The discrete `mstogi({.frequency = f0, .gain = alpha}, Ts)` overload is the exact ZOH
 *       discretization for simulation/analysis. The runtime @ref MSTOGI class uses
 *       a separate, lighter realization (open-loop resonator + forward-Euler
 *       washout) and does not share this state-space.
 *
 * @see Rodríguez et al., "Discrete-time implementation of second order
 *      generalized integrators for grid converters," IECON 2008,
 *      https://doi.org/10.1109/IECON.2008.4757983
 *
 * @param spec The center frequency and the damping gain
 * @return StateSpaceResult with the MSTOGI system (outputs: v_o, q·v_o); refused
 *         (invalid_parameter) if f0 or alpha is not positive
 */
template<typename T = double>
[[nodiscard]] constexpr StateSpaceResult<3, 1, 2, T> mstogi(const SOGISpec<T>& spec) {
    const T f0 = spec.frequency;
    const T alpha = spec.gain;
    if (!detail::valid_resonator(f0, alpha)) {
        return detail::refused<StateSpaceResult<3, 1, 2, T>>(DesignStatus::invalid_parameter);
    }
    const T w0 = T{2} * damp::numbers::pi_v<T> * f0;
    const T alpha_omega = alpha * w0;

    return detail::designed(StateSpace{
        .A = Matrix<3, 3, T>{
            {-alpha_omega, -w0, T{0}},
            {w0, T{0}, T{0}},
            {-alpha_omega, T{0}, -w0},
        },

        .B = Matrix<3, 1, T>{
            {alpha_omega},
            {T{0}},
            {alpha_omega},
        },

        .C = Matrix<2, 3, T>{
            {T{1}, T{0}, T{0}},  // v_o   = v′      (band-pass)
            {T{0}, T{1}, T{-1}}, // q·v_o = v″ − v‴ (DC-rejecting quadrature)
        },

        .D = Matrix<2, 1, T>::zeros(),
    });
}

/**
 * @brief Mixed Second/Third-Order Generalized Integrator (MSTOGI) design (discrete-time)
 *
 * Exact ZOH discretization of the continuous MSTOGI for simulation/analysis at a
 * fixed sample rate (no Tustin frequency warping).
 *
 * @param spec The center frequency and the damping gain
 * @param Ts Sample time [s]
 * @return StateSpaceResult with the discrete MSTOGI system; refused with invalid_sample_time if
 *         Ts ≤ 0, invalid_parameter for f0 / alpha, singular if the discretization fails
 */
template<typename T = float>
[[nodiscard]] constexpr StateSpaceResult<3, 1, 2, T> mstogi(const SOGISpec<T>& spec, T Ts) {
    return detail::sampled(mstogi(spec), Ts);
}

} // namespace design

namespace detail {

/** @brief One tick's turn of a resonator: the angle it moves by, with its sine and cosine. */
template<typename T>
struct ResonatorTurn {
    T angle{};      ///< [rad] 2π·f·Ts
    T sine{};       ///< Its sine
    T cosine{T{1}}; ///< Its cosine

    /** @brief The turn at @p f [Hz] over @p Ts [s]. */
    [[nodiscard]] static constexpr ResonatorTurn of(T f, T Ts) {
        const T angle = T{2} * damp::numbers::pi_v<T> * f * Ts;
        const auto [s, c] = damp::sincos(angle);
        return {.angle = angle, .sine = s, .cosine = c};
    }

    /** @brief The resonator's state @p x = [quadrature, band-pass] turned by one tick, with @p u, held over it, as its input. */
    constexpr void advance(ColVec<2, T>& x, T u) const {
        const T quadrature = x(0);
        const T bandpass = x(1);
        x(0) = (cosine * quadrature) + (sine * bandpass) + ((T{1} - cosine) * u);
        x(1) = (-sine * quadrature) + (cosine * bandpass) + (sine * u);
    }
};

/**
 * @brief A quadrature generator's state and its tick on a turn formed outside, so that two
 *        generators at one frequency share its sine and cosine (DSOGIPLL)
 *
 * @tparam Washout It holds the washout that takes a DC offset out of the quadrature (MSTOGI)
 */
template<typename T, bool Washout>
struct QuadratureGenerator {
    /**
     * @brief One tick on the sample @p in at the damping gain @p gain: {v′ (band-pass), qv′ (quadrature)}
     *
     * @param in        Input sample
     * @param gain      Damping gain α
     * @param turn      This tick's turn
     * @param reject_dc Whether the quadrature is returned less its DC offset, where the washout is held
     */
    [[nodiscard]] constexpr damp::pair<T, T> step(T in, T gain, const ResonatorTurn<T>& turn, [[maybe_unused]] bool reject_dc = true) {
        // The error and the step read one stored x (detail::correct_estimate).
        return correct_estimate(x_, [this, in, gain, turn, reject_dc](ColVec<2, T>& x) {
            const T                u = (in - x(1)) * gain;
            const damp::pair<T, T> y{x(1), x(0)};
            turn.advance(x, u);
            if constexpr (Washout) {
                offset_ += (u - offset_) * turn.angle;
                return reject_dc ? damp::pair<T, T>{y.first, y.second - offset_} : y;
            } else {
                static_cast<void>(this);
                static_cast<void>(reject_dc);
                return y;
            }
        });
    }

    /** @brief The pair at the state held: what a refused sample returns. */
    [[nodiscard]] constexpr damp::pair<T, T> held() const {
        if constexpr (Washout) {
            return {x_(1), x_(0) - offset_};
        } else {
            return {x_(1), x_(0)};
        }
    }

private:
    ColVec<2, T>                                                   x_{};      ///< [quadrature, band-pass]
    [[no_unique_address]] maybe<Washout, T, OffSlot::sogi_washout> offset_{}; ///< The quadrature's DC offset, as the washout tracks it
};

/** @brief What SOGI and MSTOGI share: a quadrature generator whose frequency, gain and period are given each tick. */
template<typename T, bool Washout>
class LiveQuadratureGenerator {
public:
    /**
     * @brief One tick: {v′ (band-pass), qv′ (quadrature, 90° behind)}, the resonator advanced at @p at over @p Ts
     *
     * Refused (last_status()), the state held, for a sample, a frequency, a gain or a Ts that is not
     * finite, or a negative Ts.
     *
     * @param in Input sample
     * @param at The center frequency f₀ [Hz] and the damping gain α this tick: `{.frequency = f, .gain = a}`, α √2 when left out (stable while α < cot(π f₀ Ts), and an MSTOGI's washout while π f₀ Ts < 1)
     * @param Ts Time since the last sample [s]
     */
    [[nodiscard]] constexpr damp::pair<T, T> step(T in, const design::SOGISpec<T>& at, T Ts) {
        const bool taken = damp::isfinite(in) && damp::isfinite(at.frequency) && damp::isfinite(at.gain) && period_usable(Ts);
        last_status_ = taken ? UpdateStatus::ok : UpdateStatus::refused;
        return taken ? generator_.step(in, at.gain, ResonatorTurn<T>::of(at.frequency, Ts)) : generator_.held();
    }

    /** @brief What the last step did with its sample: taken, or refused (a sample, a frequency, a gain or a Ts that is not finite, or a negative Ts), the state held. */
    [[nodiscard]] constexpr UpdateStatus last_status() const { return last_status_; }

    /** @brief Back to rest, the last status forgotten. */
    constexpr void reset() {
        generator_ = {};
        last_status_ = UpdateStatus::ok;
    }

private:
    QuadratureGenerator<T, Washout> generator_{};                   ///< The resonator, and its washout
    UpdateStatus                    last_status_{UpdateStatus::ok}; ///< What the last step did with its sample
};

} // namespace detail

/**
 * @brief Runtime SOGI quadrature-signal generator (live-frequency resonator)
 *
 * This minimal runtime object stores state and performs one-step updates each
 * call:
 *
 *   y = Cx
 *   x = Ax + Bu,   u = alpha·(in − v′)
 *
 * where A = [[cos ω₀Ts, sin ω₀Ts], [−sin ω₀Ts, cos ω₀Ts]] and B = [1 − cos ω₀Ts, sin ω₀Ts]
 * are the exact ZOH step of the undamped resonator at ω₀ = 2π·f₀, rebuilt
 * each tick so f₀ may track a PLL/FLL estimate. The damping term enters
 * through u, held over the step (so this is not the same realization as
 * `design::sogi({.frequency = f0}, Ts)`, which discretizes the damped system).
 * `sogi.step(v, {.frequency = f0, .gain = alpha}, Ts)` returns {v′ (band-pass), qv′ (quadrature, 90° lag)}.
 *
 * It is a primitive with no gains to set: the frequency, α and Ts are arguments of its tick, because
 * the PLL or FLL around it moves them. design::sogi_fll is the designed tracker built on it.
 *
 * Feeding u back from the previous sample bounds the damping gain: the closed loop
 * z² + (α sin ω₀Ts − 2 cos ω₀Ts) z + (1 − α sin ω₀Ts) is stable only while
 * α < cot(ω₀Ts / 2), i.e. ω₀Ts < 2 atan(1/α) (f/fs < 0.196 for α = √2).
 *
 * @see "Understanding Digital Signal Processing" (Lyons, 2011), §13.36
 *
 * @tparam T Scalar type (float for embedded deployment)
 */
template<typename T = float>
class SOGI : public detail::LiveQuadratureGenerator<T, false> {};

/**
 * @brief Runtime MSTOGI with exact resonator and forward-Euler washout
 *
 * @ref SOGI with a washout that takes a DC offset of the input out of the quadrature, with the same
 * tick, `mstogi.step(v, {.frequency = f0, .gain = alpha}, Ts)`.
 *
 * Runtime keeps the resonator on the exact sin/cos discretization and uses a
 * forward-Euler step for the TOGI washout branch:
 *
 *   x_t[k+1] = (1 - w0*Ts) * x_t[k] + alpha*w0*Ts * (u[k] - bp[k])
 *
 * This removes the per-sample exp() from the hot path while preserving DC
 * rejection behavior for practical sample rates (w0*Ts << 1). The resonator loop
 * is the one of @ref SOGI, stable while alpha < cot(w0*Ts / 2), and the washout while w0*Ts < 2.
 *
 * @see design::mstogi() for the discrete design model and transfer functions
 * @see Rodríguez et al., IECON 2008, https://doi.org/10.1109/IECON.2008.4757983
 *
 * @tparam T Scalar type (float for embedded deployment)
 */
template<typename T = float>
class MSTOGI : public detail::LiveQuadratureGenerator<T, true> {};

namespace design {

/**
 * @struct SOGIFLLSpec
 * @brief Sets a SOGI-FLL's starting frequency, its resonator's damping gain and how fast it locks.
 *
 * Pass it to `design::sogi_fll`. `SOGIFLL::gains()` and `set_gains()` read and retune it at run time.
 */
template<typename T = double>
struct SOGIFLLSpec {
    T                        frequency{};                     ///< Frequency the loop starts at [Hz], > 0
    damp::type_identity_t<T> gain{damp::numbers::sqrt2_v<T>}; ///< Resonator damping gain k, > 0 (default √2)
    damp::type_identity_t<T> fll_gain{T{2}};                  ///< Normalized frequency-loop gain Γ [1/s], ≥ 0 (larger locks faster and less smoothly; default 2)

    /** @brief The same spec in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr SOGIFLLSpec<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @struct FrequencyLimits
 * @brief Bounds the frequency tracked by a SOGI-FLL or PLL, in Hz.
 *
 * The tracked frequency is clamped into the limits each tick. They bound the frequency itself, not
 * its offset from nominal: `FrequencyLimits{.lower = 45.0, .upper = 65.0}` suits a 50 Hz grid. If
 * you leave out `.lower`, it is 0.5 Hz. If you leave out `.upper`, it is the highest frequency the
 * loop's front end can run at, and a higher `.upper` is held to that too. The runtime's `limits()`
 * and `set_limits()` read and move the limits.
 */
template<typename T = double>
struct FrequencyLimits {
    using option_kind = kind::FrequencyLimits; ///< Design option kind
    T lower{static_cast<T>(0.5)};              ///< Lower frequency bound [Hz], > 0 (default 0.5 Hz)
    T upper{damp::numeric_limits<T>::max()};   ///< Upper frequency bound [Hz] (default, and at most, the highest frequency the loop's front end can run at)

    /** @brief The same limits in another scalar: an end left out stays one. */
    template<typename U>
    [[nodiscard]] constexpr FrequencyLimits<U> as() const {
        const auto b = Bounds<1, T>{.lower = ColVec<1, T>{lower}, .upper = ColVec<1, T>{upper}}.template as<U>();
        return {.lower = b.lower(0), .upper = b.upper(0)};
    }
};

/** @brief Design result for a SOGI-FLL: its spec, its period, its frequency limits, and whether and why it failed. SOGIFLL runs it. */
template<typename T = double>
struct [[nodiscard]] SOGIFLLResult {
    SOGIFLLSpec<T>     gains{};                                 ///< Starting frequency and both loops' gains
    T                  Ts{};                                    ///< Sample period [s]
    FrequencyLimits<T> limits{};                                ///< Band the frequency is clamped into [Hz], as given
    bool               success{false};                          ///< True when status == DesignStatus::ok
    DesignStatus       status{DesignStatus::invalid_parameter}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr SOGIFLLResult<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

} // namespace design

namespace detail {

/**
 * @brief The band [Hz] a tracker that starts at @p frequency is clamped into: @p limits, its upper end
 *        held to @p highest, the highest frequency its front end runs at; nullopt for an end that is not
 *        finite, a lower one that is not positive, a band with nothing in it, or a start above it
 */
template<typename T>
[[nodiscard]] constexpr damp::optional<Bounds<1, T>> tracked_band(const design::FrequencyLimits<T>& limits, T frequency, T highest) {
    if (!damp::finite_positive(limits.lower) || !damp::isfinite(limits.upper) || !damp::finite_positive(frequency) || !damp::finite_positive(highest)) {
        return damp::nullopt;
    }
    const T upper = damp::min(limits.upper, highest);
    if (!(limits.lower < upper) || !(frequency <= upper)) {
        return damp::nullopt;
    }
    return Bounds<1, T>{.lower = ColVec<1, T>{limits.lower}, .upper = ColVec<1, T>{upper}};
}

/**
 * @brief The highest frequency [Hz] a quadrature generator of damping gain @p gain is run at over
 *        @p Ts: 90 % of its stability bound, since the damping is fed back from the sample before and
 *        the resonator is stable for ω·Ts < 2·atan(1/k), and a washout (@p Washout), stepped by
 *        forward Euler, for ω·Ts < 2
 */
template<bool Washout, typename T>
[[nodiscard]] constexpr T highest_resonator_frequency(T gain, T Ts) {
    const T half_turn = damp::atan(T{1} / gain); // ω·Ts/2 at the bound
    return static_cast<T>(0.9) * (Washout ? damp::min(half_turn, T{1}) : half_turn) / (damp::numbers::pi_v<T> * Ts);
}

/** @brief A SOGIFLL's gains, its band and its period: the members it holds, or the constants of a `constexpr` design's Law<kRes, T>. */
template<typename T, bool Checked = false>
struct SOGIFLLSet {
    static constexpr bool checked = Checked; ///< A `constexpr` design's, checked where its Law is declared: valid() is true

    design::SOGIFLLSpec<T>     gains{};  ///< The starting frequency and both loops' gains
    design::FrequencyLimits<T> limits{}; ///< The band as given [Hz]
    T                          Ts{};     ///< [s] The sample time
    Bounds<1, T>               band{};   ///< [Hz] The band in force, its upper end at most what the resonator runs at
};

/**
 * @brief The gain set of @p spec in the band @p limits at the period @p Ts, or nullopt for a value that
 *        is not finite, a Ts, a frequency or a gain that is not positive, Γ < 0, or a band tracked_band
 *        refuses
 */
template<bool Checked = false, typename T>
[[nodiscard]] constexpr damp::optional<SOGIFLLSet<T, Checked>> sogi_fll_set(const design::SOGIFLLSpec<T>& spec, const design::FrequencyLimits<T>& limits, T Ts) {
    if (!damp::finite_positive(Ts) || !damp::finite_positive(spec.gain) || !damp::finite_non_negative(spec.fll_gain)) {
        return damp::nullopt;
    }
    const auto band = tracked_band(limits, spec.frequency, highest_resonator_frequency<false>(spec.gain, Ts));
    if (!band) {
        return damp::nullopt;
    }
    return SOGIFLLSet<T, Checked>{.gains = spec, .limits = limits, .Ts = Ts, .band = *band};
}

} // namespace detail

namespace design {

/** @brief The SOGI-FLL's checks under the designs' own detail: design::sogi_fll refuses a spec as the tracker's set_gains does. */
namespace detail {

using ::damp::detail::sogi_fll_set;

/** @brief The options design::sogi_fll takes: the band it tracks in. */
using sogi_fll_options = option_set<kind::FrequencyLimits>;

} // namespace detail

/**
 * @brief Designs a frequency-locked loop on a quadrature generator, which tracks and filters its
 *        input's dominant tone from a starting guess.
 *
 * Designs a second-order generalized integrator (SOGI) with a frequency loop that tunes the
 * integrator's center frequency to the input's dominant tone. It gives the tone's frequency and the
 * tone filtered, as an in-phase and quadrature pair. It needs only a starting guess, where a PLL
 * needs a nominal frequency. Deploy the result as `Law<kRes, T>` or `SOGIFLL fll{res.as<float>()}`.
 *
 * @code
 * constexpr double kTs = 1e-4;
 * constexpr auto kFll = design::sogi_fll({.frequency = 50.0}, kTs, design::FrequencyLimits{.lower = 45.0, .upper = 65.0});
 * static constinit Law<kFll, float> fll;
 * // each tick: fll.step(v); f = fll.frequency();
 * @endcode
 *
 * @param spec Starting frequency [Hz], the resonator's damping gain k and the frequency loop's gain Γ [1/s].
 * @param Ts Sample period [s], finite and positive.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Design result (@ref SOGIFLLResult) holding the spec, Ts, frequency limits, and status.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: `frequency` or `gain` is not finite and positive, `fll_gain` is negative or
 *   not finite, or `FrequencyLimits` is not a band (an end is not finite, `.lower` is not positive,
 *   or `.lower` is not below `.upper`). Also refused are a band that lies wholly above the highest
 *   frequency the resonator is run at, and a starting `frequency` above the upper limit in force.
 *
 * @par Algorithm
 * The frequency follows
 * @f[
 *   \dot\omega = -\Gamma\,\omega\,\frac{\varepsilon\, qv'}{v'^2 + qv'^2},
 * @f]
 * where @f$\varepsilon = v - v'@f$ is the resonator's error and @f$qv'@f$ its quadrature output. The
 * mean of their product vanishes at lock. The division by the tone's squared amplitude makes the
 * lock dynamics independent of the input's level. The resonator is the exact discrete one at the
 * current @f$\omega@f$, stable for @f$\omega T_s < 2\arctan(1/k)@f$. The upper limit is held to 90 %
 * of that bound.
 *
 * @see "Multiresonant Frequency-Locked Loops" (P. Rodriguez et al., 2011), IEEE TIE 58(1),
 *      https://doi.org/10.1109/TIE.2010.2042420
 */
template<typename T, typename... Opts>
    requires damp::floating_point<T>
[[nodiscard]] constexpr SOGIFLLResult<T> sogi_fll(const SOGIFLLSpec<T>& spec, T Ts, const Opts&... opts) {
    detail::sogi_fll_options::check<Opts...>();
    if (!damp::finite_positive(Ts)) {
        (static_cast<void>(opts), ...);
        return detail::refused<SOGIFLLResult<T>>(DesignStatus::invalid_sample_time);
    }
    const FrequencyLimits<T> limits = detail::option<kind::FrequencyLimits>(FrequencyLimits<T>{}, opts...).template as<T>();
    if (!detail::sogi_fll_set(spec, limits, Ts)) {
        return detail::refused<SOGIFLLResult<T>>(DesignStatus::invalid_parameter);
    }
    SOGIFLLResult<T> out{.gains = spec, .Ts = Ts, .limits = limits};
    return detail::set_status(out, DesignStatus::ok);
}

} // namespace design

/**
 * @ingroup filters
 * @brief SOGI with a Frequency-Locked Loop — self-tuning single-tone tracker.
 *
 * A SOGI quadrature generator whose center frequency ω *adapts* to lock onto the
 * dominant frequency of the input, with no sweep and no prior knowledge beyond an
 * initial guess. Outputs the locked frequency, the in-phase (band-pass) and
 * quadrature signals, and the amplitude. Unlike the fixed-ω `SOGI`, you don't tell
 * it the frequency — it finds it.
 *
 * Uses:
 *  - Grid synchronization: lock to the line frequency for a single-phase PLL
 *    under frequency drift.
 *  - Online resonance tracking: lock onto a structure's vibratory mode and
 *    follow it as it drifts (temperature, payload), e.g. to re-tune an input
 *    shaper or a notch online — the streaming counterpart to an offline
 *    Goertzel/DFT sweep (filters/spectral.hpp), which needs the frequency known.
 *
 * SOGI band-pass D(s)=v′/v and quadrature Q(s)=qv′/v at center ω:
 *
 *     D(s) = k·ω·s / (s² + k·ω·s + ω²),   Q(s) = k·ω² / (s² + k·ω·s + ω²)
 *
 * The FLL drives ω from the frequency-error signal ε_f = ε·qv′ (ε = v − v′), whose
 * DC component vanishes at lock. The update is amplitude-normalized so the lock
 * dynamics are independent of input level:
 *
 *     ω̇ = −Γ·ω·(ε·qv′) / (v′² + qv′²)
 *
 * @note The SOGI step uses the exact discrete resonator at the current ω each tick,
 *       with the damping fed back from the previous sample, which is stable only for
 *       ω·Ts < 2·atan(1/k) (f/fs < 0.196 at k = √2). The upper clamp is held to 90 %
 *       of that bound; the FLL integrates ω by forward Euler. All constexpr,
 *       allocation-free.
 *
 * @see "Multiresonant Frequency-Locked Loops" (P. Rodriguez et al., IEEE TIE),
 *      https://doi.org/10.1109/TIE.2010.2042420
 *
 * Built from design::sogi_fll. gains() and set_gains(spec) read and retune it, limits() and
 * set_limits(lim) the band f̂ is clamped into.
 *
 * @tparam T     Scalar type (float for embedded deployment)
 * @tparam Gains Where the gains and the band live: void, the default, for members, or the constants of
 *               a `constexpr` design's Law<kRes, T> (detail::ConstantGainSet)
 */
template<typename T = float, typename Gains = void>
class SOGIFLL {
    using Store = detail::gain_store_t<Gains, detail::SOGIFLLSet<T>>; ///< The gains' and the band's storage
    static constexpr bool kHeld = !Store::constant;                   ///< They are members: set_gains and set_limits change them

public:
    /** @brief A tracker with no design to run: not valid() until it is assigned one. */
    constexpr SOGIFLL() = default;

    /** @brief From a design result in another scalar: converts it with .as\<T\>() and builds from that. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr SOGIFLL(const design::SOGIFLLResult<U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : SOGIFLL(result.template as<T>()) {}

    /** @brief From its design, at its starting frequency clamped to the band, as reset() starts it. A failed design does not compile when constant-evaluated. */
    constexpr SOGIFLL(const design::SOGIFLLResult<T>& design) // NOLINT(google-explicit-constructor): assign-from-design
        : valid_(detail::design_runs(design.success, design.status)) {
        if constexpr (kHeld) {
            const auto set = detail::sogi_fll_set<Store::Set::checked>(design.gains, design.limits, design.Ts);
            valid_ = detail::design_runs(design.success, design.status, set.has_value()); // not one whose band is empty in this scalar
            if (set) {
                k_.set = *set;
            }
        }
        reset(design.gains.frequency);
    }

    /** @brief The starting frequency and both loops' gains in force. */
    [[nodiscard]] constexpr design::SOGIFLLSpec<T> gains() const { return k_->gains; }

    /** @brief [s] The period the design was made for. */
    [[nodiscard]] constexpr T sample_time() const { return k_->Ts; }

    /**
     * @brief Retune both loops; the resonator and f̂ stay, f̂ clamped into the band, whose upper end
     *        moves with k's stability bound. A new starting frequency is the next reset()'s.
     * @return false, nothing changed, on a tracker that is not valid() or for a spec design::sogi_fll
     *         would refuse
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_gains(const design::SOGIFLLSpec<T>& spec)
        requires kHeld
    {
        return take(spec, k_->limits);
    }

    /**
     * @brief Install another design, in any scalar: the starting frequency and both loops' gains
     *
     * The resonator, the tracked frequency and the band stay. It starts a runtime that is not valid(), as one built from the design.
     * @return false, nothing changed, for a failed design, one for another sample_time(), one that does not fit the band in force, or one this scalar cannot hold
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename U>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::SOGIFLLResult<U>& result) {
        return detail::install_redesign(*this, result.template as<T>());
    }

    /** @brief The band f̂ is clamped into [Hz], as given: its upper end is held to the stability bound besides. */
    [[nodiscard]] constexpr design::FrequencyLimits<T> limits() const { return k_->limits; }

    /**
     * @brief Move the band; f̂ is clamped into it at once
     * @return false, nothing changed, on a tracker that is not valid(), for a band that is not one, or
     *         one that leaves the starting frequency above it
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_limits(const design::FrequencyLimits<T>& lim)
        requires kHeld
    {
        return take(k_->gains, lim);
    }

    /** @brief One tick with a new input sample: advance the resonator, then the FLL frequency. Returns the locked frequency f̂ [Hz], frequency(); a sample that is not finite, or any on a tracker that is not valid(), is refused (last_status()) and nothing changes. */
    constexpr T step(T in) {
        if (!valid_ || !damp::isfinite(in)) {
            last_status_ = UpdateStatus::refused; // the resonator and f̂ hold: no NaN enters
            return frequency_;
        }
        last_status_ = UpdateStatus::ok;
        const auto turn = detail::ResonatorTurn<T>::of(frequency_, k_->Ts);

        // The errors, the resonator step and the FLL read one stored x (detail::correct_estimate).
        detail::correct_estimate(x_, [this, in, turn](ColVec<2, T>& x) {
            const T quad = x(0);     // quadrature qv′
            const T bandpass = x(1); // in-phase v′
            const T err = in - bandpass;
            turn.advance(x, err * k_->gains.gain); // the exact discrete resonator, as SOGI's

            // Amplitude-normalized FLL: ω̇ = −Γ·ω·(ε·qv′)/(v′²+qv′²). The ratio is
            // scale-free; skip only the exact-zero state (no signal yet, 0/0).
            const T amp_sq = (bandpass * bandpass) + (quad * quad);
            if (amp_sq > T{0}) {
                const T eps_f = err * quad;
                frequency_ -= k_->Ts * k_->gains.fll_gain * frequency_ * eps_f / amp_sq; // ω̇ over 2π
                frequency_ = into_band(frequency_);
            }
        });
        return frequency_;
    }

    /** @brief The locked frequency f̂ [Hz]. */
    [[nodiscard]] constexpr T frequency() const { return frequency_; }

    /** @brief In-phase (band-pass) output — the input filtered to the locked frequency. */
    [[nodiscard]] constexpr T in_phase() const { return x_(1); }

    /** @brief Quadrature output (90° lag). */
    [[nodiscard]] constexpr T quadrature() const { return x_(0); }

    /** @brief Estimated amplitude of the tracked tone. */
    [[nodiscard]] constexpr T amplitude() const { return damp::hypot(x_(0), x_(1)); }

    /** @brief Estimated phase of the tracked tone [rad]. */
    [[nodiscard]] constexpr T    phase() const { return damp::atan2(x_(0), x_(1)); }
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /** @brief What the last step did with its sample: taken, or refused (a tracker that is not valid(), a sample that is not finite), the resonator and f̂ held. */
    [[nodiscard]] constexpr UpdateStatus last_status() const { return last_status_; }

    /** @brief Clear the resonator, restart at the design's frequency, and forget the last status. */
    constexpr void reset() { reset(k_->gains.frequency); }

    /** @brief Clear the resonator, restart at @p frequency [Hz], clamped to the band, and forget the last status. */
    constexpr void reset(T frequency) {
        x_ = ColVec<2, T>{};
        last_status_ = UpdateStatus::ok;
        frequency_ = valid_ ? into_band(frequency) : frequency;
    }

private:
    /** @brief @p f [Hz] clamped into the band in force. */
    [[nodiscard]] constexpr T into_band(T f) const { return damp::clamp(f, k_->band.lower(0), k_->band.upper(0)); }

    /** @brief Install @p spec in the band @p lim, f̂ clamped into it: false, nothing changed, where the design would refuse them. */
    [[nodiscard]] constexpr bool take(const design::SOGIFLLSpec<T>& spec, const design::FrequencyLimits<T>& lim) {
        const auto set = detail::sogi_fll_set<Store::Set::checked>(spec, lim, k_->Ts);
        if (!valid_ || !set) {
            return false;
        }
        k_.set = *set;
        frequency_ = into_band(frequency_);
        return true;
    }

    [[no_unique_address]] Store                                 k_{};                           ///< The gains, the band and the period: members, or no storage on a `constexpr` design's Law<kRes, T>
    T                                                           frequency_{T{0}};               ///< [Hz] f̂
    ColVec<2, T>                                                x_{};                           ///< [quadrature qv′; in-phase v′]
    UpdateStatus                                                last_status_{UpdateStatus::ok}; ///< What the last step did with its sample
    [[no_unique_address]] detail::Validity<Store::Set::checked> valid_{false};                  ///< Built from a successful design; always true, in no storage, on a `constexpr` design's Law and ::Tunable
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<typename T>
SOGIFLL(const design::SOGIFLLResult<T>&) -> SOGIFLL<T>;

namespace detail {

/** @brief design::sogi_fll's deploys as SOGIFLL; ::Tunable's set_gains retunes both loops and set_limits moves the band. */
template<typename U>
struct law_family<design::SOGIFLLResult<U>> : gain_set_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = SOGIFLL<T, Gains>; ///< The runtime on a gain store
    /** @brief The design's set. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() { return sogi_fll_set<true>(Res.gains.template as<T>(), Res.limits.template as<T>(), static_cast<T>(Res.Ts)); }
};

} // namespace detail

} // namespace damp
