// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file differentiator.hpp
 * @brief Levant's robust exact differentiator: the derivative of a noisy or
 *        quantized signal without a linear low-pass filter chain.
 *
 * A first-order sliding-mode (super-twisting) differentiator. Fed a measured
 * signal f(t), it produces a denoised estimate of f and its derivative ḟ.
 * Pairs with the super-twisting controller (`controllers/stsmc.hpp`): both use
 * the same gain structure, and the differentiator supplies ḟ without finite
 * differencing a noisy or quantized measurement when forming the sliding variable.
 *
 * Uses:
 *  - Servo encoder velocity. An incremental encoder gives quantized
 *    position; finite-differencing it at low speed (a count or two per sample) is
 *    pure quantization noise. The differentiator recovers a smooth velocity.
 *  - Rate signals for an SMC/STA surface where plain differentiation
 *    would inject noise.
 *
 * Continuous law (Levant, 1998), z0 → f, z1 → ḟ:
 *
 *     ż0 = −λ0·L^½·|z0 − f|^½·sign(z0 − f) + z1
 *     ż1 = −λ1·L·sign(z0 − f)
 *
 * L bounds the signal's |second derivative| (so for position in, it is a bound on
 * the acceleration). The standard gains λ0 = 1.5, λ1 = 1.1 are the same pair as
 * the super-twisting algorithm and are the defaults. Convergence is finite-time
 * and exact in the absence of noise. With noise bounded by ε the derivative error
 * is of order √(L·ε): it follows the noise's magnitude, not its derivative, unlike
 * finite differencing of noisy measurements.
 *
 * @note Explicit-Euler discretization. Keep L·dt bounded (don't over-estimate L on
 *       a slow loop); if L is wildly too large for the step the discrete iteration
 *       can ring. All constexpr, allocation-free, float/double.
 *
 * @see "Robust exact differentiation via sliding mode technique" (Levant, 1998),
 *      Automatica, https://doi.org/10.1016/S0005-1098(98)00209-2
 * @see controllers/stsmc.hpp for the super-twisting controller it pairs with
 */


#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/law.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/update_status.hpp" // IWYU pragma: export
#include "damp/law.hpp"                      // IWYU pragma: export
#include "damp/math/math.hpp"                // damp::sqrt, damp::abs, damp::sgn

namespace damp {

namespace design {

/**
 * @struct ExactDifferentiatorSpec
 * @brief Sets an exact differentiator from a bound L on its signal's second derivative.
 *
 * Pass it to `design::exact_differentiator`. `ExactDifferentiator::gains()` and `set_gains()`
 * read and retune it at run time.
 */
template<typename T = double>
struct ExactDifferentiatorSpec {
    T                        second_derivative{};          ///< Upper bound L on |f̈|, > 0: an acceleration for a position signal
    damp::type_identity_t<T> lambda0{static_cast<T>(1.5)}; ///< Gain λ₀ on √|e|·sign(e), e the error of the signal's estimate, > 0 (default 1.5)
    damp::type_identity_t<T> lambda1{static_cast<T>(1.1)}; ///< Gain λ₁ on sign(e), > 0 (default 1.1)

    /** @brief The same spec in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr ExactDifferentiatorSpec<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/** @brief Design result for an exact differentiator: its spec, its period, and whether and why it failed. ExactDifferentiator runs it. */
template<typename T = double>
struct [[nodiscard]] ExactDifferentiatorResult {
    ExactDifferentiatorSpec<T> gains{}; ///< Second-derivative bound L and gains λ₀, λ₁
    T                          Ts{};    ///< Sample period [s]

    bool         success{false};                          ///< True when status == DesignStatus::ok
    DesignStatus status{DesignStatus::invalid_parameter}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    constexpr ExactDifferentiatorResult<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

} // namespace design

namespace detail {

/** @brief A ExactDifferentiator's gains and their products: the members it holds, or the constants of a `constexpr` design's Law<kRes, T>. */
template<typename T, Checked C = Checked::at_run_time>
struct DifferentiatorSet {
    static constexpr Checked checked = C; ///< Where its design is checked: where_declared for a `constexpr` design's Law, whose valid() is true

    design::ExactDifferentiatorSpec<T> gains{};      ///< L, λ₀, and λ₁
    T                                  value_gain{}; ///< λ₀·√L·Ts, on |e|^½·sign(e) in z0's step
    T                                  rate_step{};  ///< λ₁·L·Ts, z1's step against sign(e)
    T                                  Ts{};         ///< [s] The sample time
};

/** @brief The gain set of @p spec at the period @p Ts, or nullopt for an L, a λ, or a Ts that is not finite and positive, or a product of them that is not in this scalar. */
template<Checked C = Checked::at_run_time, typename T>
[[nodiscard]] constexpr damp::optional<DifferentiatorSet<T, C>> differentiator_set(const design::ExactDifferentiatorSpec<T>& spec, T Ts) {
    if (!damp::finite_positive(spec.second_derivative) || !damp::finite_positive(spec.lambda0) || !damp::finite_positive(spec.lambda1) || !damp::finite_positive(Ts)) {
        return damp::nullopt;
    }
    const T value_gain = spec.lambda0 * damp::sqrt(spec.second_derivative) * Ts;
    const T rate_step = spec.lambda1 * spec.second_derivative * Ts;
    if (!damp::finite_positive(value_gain) || !damp::finite_positive(rate_step)) {
        return damp::nullopt;
    }
    return DifferentiatorSet<T, C>{.gains = spec, .value_gain = value_gain, .rate_step = rate_step, .Ts = Ts};
}

} // namespace detail

namespace design {

/** @brief The differentiator's checks under the designs' own detail: design::exact_differentiator refuses a spec as the runtime's set_gains does. */
namespace detail {

using ::damp::detail::differentiator_set;

/** @brief The options design::exact_differentiator takes: none. */
using exact_differentiator_options = option_set<>;

} // namespace detail

/**
 * @brief Designs an exact differentiator, which estimates a signal's derivative without differencing
 *        its noise.
 *
 * Designs Levant's robust exact differentiator, a first-order sliding-mode observer of a signal and
 * its derivative. You give it an upper bound `L` on the signal's second derivative. If `L` is too
 * small, the estimate lags a fast signal. If it is too large, the estimate rings at the sample rate.
 * Deploy the result as `Law<kRes, T>` or `ExactDifferentiator diff{res.as<float>()}`.
 *
 * Its input must be continuous: an angle that wraps, as a PLL's or a single-turn encoder's does, gives a
 * spike in the derivative at each wrap. Give it an unwrapped position, such as an encoder's count or its
 * turns from an anchor.
 *
 * @code
 * constexpr double kTs = 1e-4;
 * constexpr auto   kRate = design::exact_differentiator({.second_derivative = 500.0}, kTs); // |acceleration| ≤ 500 rad/s²
 * static constinit Law<kRate, float> rate;
 * // each tick, the shaft's unwrapped angle [rad]: const float omega = rate.step(angle);
 * @endcode
 *
 * @param spec Bound L on the second derivative, and the gains λ₀ and λ₁.
 * @param Ts Sample period [s], finite and positive.
 * @param opts None: passing any option fails to compile.
 * @return Design result (@ref ExactDifferentiatorResult) holding the spec, Ts, and status.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: `second_derivative`, `lambda0`, or `lambda1` is not finite and positive,
 *   or a per-tick gain, λ₀·√L·Ts or λ₁·L·Ts, underflows to 0 or overflows in `T`.
 *
 * @par Algorithm
 * The tick is Levant's first-order differentiator, stepped by explicit Euler at `Ts`:
 * @f[
 *   \dot z_0 = -\lambda_0 L^{1/2} |z_0 - f|^{1/2} \operatorname{sign}(z_0 - f) + z_1,\qquad
 *   \dot z_1 = -\lambda_1 L \operatorname{sign}(z_0 - f).
 * @f]
 *
 * @see "Robust exact differentiation via sliding mode technique" (Levant, 1998), Automatica 34(3),
 *      https://doi.org/10.1016/S0005-1098(98)00209-2
 */
template<typename T, typename... Opts>
    requires damp::floating_point<T>
constexpr ExactDifferentiatorResult<T> exact_differentiator(const ExactDifferentiatorSpec<T>& spec, T Ts, const Opts&... opts) {
    detail::exact_differentiator_options::check<Opts...>();
    (static_cast<void>(opts), ...);
    if (!damp::finite_positive(Ts)) {
        return detail::refused<ExactDifferentiatorResult<T>>(DesignStatus::invalid_sample_time);
    }
    if (!detail::differentiator_set(spec, Ts)) {
        return detail::refused<ExactDifferentiatorResult<T>>(DesignStatus::invalid_parameter);
    }
    ExactDifferentiatorResult<T> out{.gains = spec, .Ts = Ts};
    return detail::set_status(out, DesignStatus::ok);
}

/** @brief Refuses a call without `Ts`. */
template<typename T = double, typename... Opts>
    requires(!detail::gives_sample_time<Opts...>)
constexpr auto exact_differentiator(const ExactDifferentiatorSpec<T>& spec, const Opts&... opts) {
    detail::refuse_without_ts<T, Opts...>();
    return exact_differentiator(spec, T{0}, opts...);
}

} // namespace design

/**
 * @ingroup filters
 * @brief Runs an exact differentiator, which estimates a signal's derivative without differencing its noise.
 *
 * Call `step(f)` once per sample. It returns the derivative estimate, and `value()` gives the signal
 * denoised. A sample that is not finite is refused (`last_status()`), and both estimates hold. Seed the
 * estimates with `reset(value0, derivative0)` when the signal does not start at 0.
 *
 * @code
 * constexpr double kTs = 1e-4;
 * // |acceleration| ≤ 3·10⁵ counts/s²
 * constexpr auto   kRate = design::exact_differentiator({.second_derivative = 3e5}, kTs);
 * static constinit Law<kRate, float> rate;
 * // each tick, from the encoder's count, which does not wrap:
 * // const float counts_per_s = rate.step(static_cast<float>(count));
 * @endcode
 *
 * Use it for a speed from an encoder's quantized position, or for the rate in a sliding variable
 * (`STSMCController`); `examples/estimation/encoder_velocity` runs it beside an `EncoderTracker`. Its input
 * must not wrap: a wrapped angle gives a spike at each wrap. Without noise the estimates reach the signal
 * and its derivative in finite time. With noise bounded by ε the derivative's error is of order √(L·ε): it
 * follows the noise's magnitude, not its derivative.
 *
 * `gains()` and `set_gains(spec)` read and retune it, between ticks, from the context that runs them
 * (docs/guide.md, "Who owns a law").
 *
 * @tparam T     Scalar type, float or double.
 * @tparam Gains Where the gains live: void, the default, for members, or the constants of a
 *               `constexpr` design's Law<kRes, T>.
 *
 * @see "Robust exact differentiation via sliding mode technique" (Levant, 1998), Automatica 34(3),
 *      https://doi.org/10.1016/S0005-1098(98)00209-2
 */
template<typename T = float, typename Gains = void>
class ExactDifferentiator {
    using Store = detail::gain_store_t<Gains, detail::DifferentiatorSet<T>>; ///< The gains' storage
    static constexpr bool kHeld = !Store::constant;                          ///< They are members: set_gains changes them

public:
    /** @brief Constructs a differentiator with no design to run: it is not valid() until it is assigned one. */
    constexpr ExactDifferentiator() = default;

    /** @brief Constructs the differentiator from a design in another scalar, converted with `as<T>()`. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr ExactDifferentiator(const design::ExactDifferentiatorResult<U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : ExactDifferentiator(damp::as<T>(result)) {}

    /** @brief Constructs the differentiator from its design. A failed one does not compile when constant-evaluated. */
    constexpr ExactDifferentiator(const design::ExactDifferentiatorResult<T>& design) // NOLINT(google-explicit-constructor): assign-from-design
        : valid_(detail::design_runs(design.success, design.status)) {
        if constexpr (kHeld) {
            const auto set = detail::differentiator_set<Store::Set::checked>(design.gains, design.Ts);
            valid_ = detail::design_runs(design.success, design.status, set.has_value()); // not one whose bound or period is 0 in this scalar
            if (set) {
                k_.set = *set;
            }
        }
    }

    /** @brief Returns L, λ₀, and λ₁ in force. */
    [[nodiscard]] constexpr design::ExactDifferentiatorSpec<T> gains() const { return k_->gains; }

    /** @brief Returns the period the design was made for [s]. */
    [[nodiscard]] constexpr T sample_time() const { return k_->Ts; }

    /**
     * @brief Retunes the differentiator, both estimates kept.
     * @return True when it is set. False, with nothing changed, on a differentiator that is not valid() or
     *         for a spec design::exact_differentiator would refuse.
     */
    [[nodiscard]] constexpr bool set_gains(const design::ExactDifferentiatorSpec<T>& spec)
        requires kHeld
    {
        const auto set = detail::differentiator_set<Store::Set::checked>(spec, k_->Ts);
        if (!valid_ || !set) {
            return false;
        }
        k_.set = *set;
        return true;
    }

    /**
     * @brief Installs another design, in any scalar: L, λ₀, and λ₁.
     *
     * Both estimates stay. It starts a runtime that is not valid(), as one built from the design.
     * @return True when it is installed. False, with nothing changed, for a failed design, one for another
     *         sample_time(), or one this scalar cannot hold.
     */
    template<typename U>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::ExactDifferentiatorResult<U>& result) {
        return detail::install_redesign(*this, damp::as<T>(result));
    }

    /**
     * @brief Advances the differentiator one sample and returns the derivative estimate.
     *
     * A sample that is not finite, or any on a differentiator that is not valid(), is refused
     * (last_status()) and both estimates hold.
     *
     * @param f Latest measurement of the signal, which must not wrap.
     */
    constexpr T step(T f) {
        if (!valid_ || !damp::isfinite(f)) {
            last_status_ = UpdateStatus::refused; // no NaN enters z0 or z1
            return z1_;
        }
        last_status_ = UpdateStatus::ok;
        detail::correct_estimate(z0_, [this, f](T& z0) { // the error and the step read one stored z0
            const T e = z0 - f;
            const T sign_e = static_cast<T>(damp::sgn(e));
            z0 += (k_->Ts * z1_) - (k_->value_gain * damp::sqrt(damp::abs(e)) * sign_e);
            z1_ -= k_->rate_step * sign_e;
        });
        return z1_;
    }

    /** @brief Returns the signal's estimate, denoised. */
    [[nodiscard]] constexpr T value() const { return z0_; }

    /** @brief Returns the derivative's estimate, as the last step() returned it. */
    [[nodiscard]] constexpr T derivative() const { return z1_; }

    /** @brief Returns false when it was built from a failed design, or default-constructed: every sample is then refused. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /** @brief Returns what the last step did with its sample: taken, or refused and both estimates held. */
    constexpr UpdateStatus last_status() const { return last_status_; }

    /** @brief Restarts both estimates from 0, and clears the last status. */
    constexpr void reset() { static_cast<void>(reset(T{0})); } // 0 is finite

    /**
     * @brief Restarts the estimates from a known value and derivative, and clears the last status.
     * @param value0      Estimate of the signal to start from, such as its first measurement.
     * @param derivative0 Estimate of its derivative to start from (default: 0).
     * @return True when it restarted. False, with nothing changed, for one that is not finite.
     */
    [[nodiscard]] constexpr bool reset(T value0, T derivative0 = T{0}) {
        if (!damp::isfinite(value0) || !damp::isfinite(derivative0)) {
            return false;
        }
        z0_ = value0;
        z1_ = derivative0;
        last_status_ = UpdateStatus::ok;
        return true;
    }

private:
    [[no_unique_address]] Store k_{};                           ///< L, λ₀, λ₁, the period, and their products: members, or no storage on a `constexpr` design's Law<kRes, T>
    T                           z0_{T{0}};                      ///< The signal's estimate
    T                           z1_{T{0}};                      ///< Its derivative's
    UpdateStatus                last_status_{UpdateStatus::ok}; ///< What the last step did with its sample

    /** @brief Built from a successful design; always true, in no storage, on a `constexpr` design's Law and ::Tunable. */
    [[no_unique_address]] detail::Validity<Store::Set::checked> valid_{false};
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<typename T>
ExactDifferentiator(const design::ExactDifferentiatorResult<T>&) -> ExactDifferentiator<T>;

namespace detail {

/** @brief design::exact_differentiator's deploys as ExactDifferentiator; ::Tunable's set_gains retunes it, its estimates kept. */
template<typename U>
struct law_family<design::ExactDifferentiatorResult<U>> : gain_set_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = ExactDifferentiator<T, Gains>; ///< The runtime on a gain store
    /** @brief The design's set. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() { return differentiator_set<Checked::where_declared>(damp::as<T>(Res.gains), static_cast<T>(Res.Ts)); }
};

} // namespace detail

} // namespace damp
