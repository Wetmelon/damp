// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file parameter_estimation.hpp
 * @brief Estimates a first-order plant's gain and time constant online, says when the plant has
 *        moved from its model, and gates new estimates before they are used.
 *
 * The identification here is grey-box: the model's structure is known physics, and its parameters
 * are not. `FirstOrderPlantEstimator` runs recursive least squares (`identification/rls.hpp`) on the
 * exact ZOH-discrete form of a first-order plant, then gives its gain K and time constant τ in
 * physical units, with `confidence()`, how far the data has shrunk the covariance. `model()` hands
 * them to `design::pid` as an `FOPDT`. A parameter that drifts slowly through known dynamics, such
 * as a load torque or a gyro bias, goes in the state of a Kalman filter instead.
 *
 * Two pieces turn an estimate into an action. `ParameterDriftMonitor` watches a model's residual
 * and says when the plant has moved away from it. `AdaptationGate` decides whether a new set of
 * estimates is safe to apply to what uses it, has settled, and is worth it: a PID's gains,
 * `PRController::set_frequency`, or a redesign. Gated updates are the default; continuous adaptation is the gate held open.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * // A speed axis, τ ω̇ + ω = K i, at 1 kHz, remembering 2 s
 * constexpr auto kEst = design::first_order_plant_estimator({.memory = 2.0, .p0 = 1e4}, kTs);
 * static constinit FirstOrderPlantEstimator estimator{kEst.as<float>()}; // FirstOrderPlantEstimator<float>
 * // each tick, with the current excited: estimator.update(speed, current);
 * // once estimator.valid() and estimator.confidence() clear your threshold:
 * //   K = estimator.steady_state_gain(); tau = estimator.time_constant();
 * //   for J ω̇ + b ω = torque: b = 1/K, J = τ/K (K > 0)
 * @endcode
 *
 * @note Compare with MATLAB®'s recursiveARX: this is its first-order ARX model,
 *       yₖ = a·yₖ₋₁ + b·uₖ₋₁, with K and τ extracted from a and b.
 * @see "System Identification: Theory for the User" (Ljung, 1999), ch. 11: recursive estimation
 * @see "Adaptive Control" (Åström and Wittenmark, 1995), ch. 2: real-time parameter estimation
 * @see `examples/estimation/fo_plant_inertia/`: a PRBS on an axis's torque, the estimator, and its J and b
 */

#include "damp/backend.hpp"
#include "damp/design/fopdt.hpp" // IWYU pragma: export
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/law.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/update_status.hpp" // IWYU pragma: export
#include "damp/identification/rls.hpp"       // IWYU pragma: export
#include "damp/law.hpp"                      // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {

namespace design {

/**
 * @struct FirstOrderPlantEstimatorSpec
 * @brief Specifies the RLS memory, prior covariance, and confidence scaling for a first-order
 *        plant estimator.
 *
 * Example: `design::first_order_plant_estimator({.memory = 2.0, .p0 = 1e4}, Ts)`.
 *
 * @tparam T Scalar type (deduced from memory when the type is named)
 */
template<typename T = double>
struct FirstOrderPlantEstimatorSpec {
    T                        memory{damp::numeric_limits<T>::max()}; ///< RLS memory time constant τ [s], > 0: each update weights the past by exp(−Ts/τ) (default max(): no forgetting)
    damp::type_identity_t<T> p0{static_cast<T>(100)};                ///< RLS initial covariance scale in P₀ = p₀·I, > 0 (large = weak prior; default 100)
    damp::type_identity_t<T> confidence_scale{static_cast<T>(1e-3)}; ///< Covariance trace at which confidence() equals 0.5, > 0 (default 1e-3)
};

/**
 * @brief Holds a first-order plant estimator's design: its RLS on y[k] = a·y[k−1] + b·u[k−1], its
 *        confidence scale, and whether and why it failed.
 */
template<typename T = double>
struct [[nodiscard]] FirstOrderPlantEstimatorResult {
    RLSResult<2, T> rls{};                                   ///< Two-parameter RLS design on θ = (a, b) at sample period Ts
    T               confidence_scale{static_cast<T>(1e-3)};  ///< Covariance trace at which confidence() equals 0.5
    bool            success{false};                          ///< True when status == DesignStatus::ok
    DesignStatus    status{DesignStatus::invalid_parameter}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief Returns true when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Returns the same design in another scalar; refused as its RLS's is (RLSResult::as). */
    template<typename U>
    constexpr FirstOrderPlantEstimatorResult<damp::remove_const_t<U>> as() const {
        static_assert(detail::member_count<FirstOrderPlantEstimatorResult> == 4, "FirstOrderPlantEstimatorResult: a member added here needs a line in as<U>()");
        using out_t = damp::remove_const_t<U>;
        FirstOrderPlantEstimatorResult<out_t> out{.rls = damp::as<out_t>(rls), .confidence_scale = static_cast<out_t>(confidence_scale)};
        return detail::set_status(out, (status == DesignStatus::ok) ? out.rls.status : status);
    }
};

namespace detail {

/** @brief The options design::first_order_plant_estimator takes: design::rls's, on θ = (a, b). */
using first_order_plant_estimator_options = rls_options;

} // namespace detail

/**
 * @brief Designs an online estimator of a first-order plant's gain K and time constant τ from (y, u)
 *        sampled every Ts.
 *
 * Designs an online grey-box estimator for a first-order plant @f$\tau \dot y + y = K u@f$. The
 * estimator runs recursive least squares on the exact ZOH-discrete form
 * @f$y_k = a\, y_{k-1} + b\, u_{k-1}@f$, then extracts @f$\tau = -T_s / \ln a@f$ and
 * @f$K = b / (1 - a)@f$ in physical units. It also reports whether the estimate is physically
 * plausible, `valid()`, and how far the data has shrunk its covariance, `confidence()`. Deploy the
 * result as `FirstOrderPlantEstimator estimator{res.as<float>()}` or `Law<kRes, float>`. Call
 * `estimator.update(y, u)` each tick, and read `steady_state_gain()` and `time_constant()` once
 * `valid()` is true and `confidence()` is above your threshold. `model()` gives both as the
 * `FOPDT` that `design::pid` tunes on. The estimate has no dead time, so `L` is 0: tune with
 * `design::SIMC` and a closed-loop time constant `.tau_c` you choose, and give the loop's delay as
 * an `InputDelay`. Left out, `.tau_c` is that delay and the hold's half period, Ts/2, which is very
 * fast where there is no delay. Where the plant has a dead time you know, of a whole number of samples, the fit
 * needs the input as the plant feels it: `estimator.update(y, line.step(u))`, with `line` a `Delay`
 * of that dead time, and the same `InputDelay` in the design. For a dead time you do not know, use a
 * biased relay test with `AMIGO`, or `design::fit_fopdt` on a recorded step.
 * `examples/estimation/fo_plant_inertia/` excites an axis with a `PRBS` and turns
 * @f$K@f$ and @f$\tau@f$ into its inertia and friction.
 *
 * The design is `design::rls<2>` on `θ = (a, b)`, with the config's memory and prior covariance,
 * and the covariance trace at which `confidence()` reads 0.5. The plant must be excited to be
 * identified. A constant input at steady state carries no information, so the covariance stays
 * large and `confidence()` stays low.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * // A speed axis, τ ω̇ + ω = K i, at 1 kHz, remembering 2 s
 * constexpr auto kEst = design::first_order_plant_estimator({.memory = 2.0, .p0 = 1e4}, kTs);
 * static constinit FirstOrderPlantEstimator estimator{kEst.as<float>()}; // FirstOrderPlantEstimator<float>
 *
 * // Each tick, with the current excited: the speed read and the current applied
 * void identify(float speed, float current) {
 *     estimator.update(speed, current);
 * }
 *
 * // Once the data has shrunk the covariance, a PI tuned on the plant it found
 * void retune(PIDController<float>& pid) {
 *     if (estimator.valid() && estimator.confidence() > 0.9f) {
 *         (void)pid.set_gains(design::pid(estimator.model(), kTs, design::SIMC{.tau_c = 0.05f}));
 *     }
 * }
 * @endcode
 *
 * @param spec RLS memory, prior covariance scale, and confidence scale.
 * @param Ts Sample period [s], finite and positive.
 * @param opts Trailing options, in any order, at most one of each kind, applied to θ = (a, b).
 * @return Design result (@ref FirstOrderPlantEstimatorResult) holding the two-parameter RLS design and confidence scale.
 *
 * @par Options
 * - `ParameterLimits`: the box on `θ = (a, b)`, as in `design::rls`. Use it to keep the discrete
 *   pole `a` inside (0, 1), for example.
 * - `InitialEstimate`: the estimate `θ = (a, b)` starts from, as in `design::rls`. From a nameplate
 *   τ₀ and K₀, give a = exp(−Ts/τ₀) and b = K₀·(1 − a).
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: `design::rls` refuses the tuning or an option (`memory` or `p0` is out of
 *   its domain, `ParameterLimits` is not a box, or an `InitialEstimate` entry is not finite), or
 *   `confidence_scale` is not finite and positive.
 *
 * @note Compare with MATLAB®'s recursiveARX: this is its first-order ARX model,
 *       yₖ = a·yₖ₋₁ + b·uₖ₋₁, with K and τ extracted from a and b.
 * @see "System Identification: Theory for the User" (Ljung, 1999), ch. 11: recursive estimation
 */
template<typename T, typename... Opts>
    requires damp::floating_point<T>
constexpr FirstOrderPlantEstimatorResult<T> first_order_plant_estimator(const FirstOrderPlantEstimatorSpec<T>& spec, T Ts, const Opts&... opts) {
    using Result = FirstOrderPlantEstimatorResult<T>;
    detail::first_order_plant_estimator_options::check<Opts...>();
    const auto rls = detail::rls_design<2>(RLSGains<T>{spec.memory, spec.p0}, Ts, opts...);
    if (!rls.success) {
        return detail::refused<Result>(rls.status);
    }
    if (!damp::finite_positive(spec.confidence_scale)) {
        return detail::refused<Result>(DesignStatus::invalid_parameter);
    }
    Result out{.rls = rls, .confidence_scale = spec.confidence_scale};
    return detail::set_status(out, DesignStatus::ok);
}

/** @brief Refuses a call without `Ts`. */
template<typename T = double, typename... Opts>
    requires(!detail::gives_sample_time<Opts...>)
constexpr auto first_order_plant_estimator(const FirstOrderPlantEstimatorSpec<T>& spec, const Opts&... opts) {
    detail::refuse_without_ts<T, Opts...>();
    return first_order_plant_estimator(spec, T{0}, opts...);
}

} // namespace design

namespace detail {

/** @brief A FirstOrderPlantEstimator's own tuning, beside its RLS's: the member it holds, or the constant of a `constexpr` design's Law<kRes, T>. */
template<typename T, Checked C = Checked::at_run_time>
struct PlantEstimatorGainSet {
    static constexpr Checked checked = C; ///< Where its design is checked: where_declared for a `constexpr` design's Law, whose valid() is true

    T confidence_scale{static_cast<T>(1e-3)}; ///< The covariance trace at which confidence() reads 0.5
};

} // namespace detail

/**
 * @brief Estimates a first-order plant's gain K and time constant τ online, from its output and input samples.
 *
 * The plant is @f$\tau \dot y + y = K u@f$: a speed loop, a thermal path, a hydraulic flow, or an RC
 * stage. Call `update(y, u)` every tick with the output measured and the input applied. Read
 * `steady_state_gain()` and `time_constant()` once `valid()` is true and `confidence()` is above your
 * threshold.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kEst = design::first_order_plant_estimator({.memory = 2.0, .p0 = 1e4}, kTs);
 * static constinit FirstOrderPlantEstimator estimator{kEst.as<float>()}; // FirstOrderPlantEstimator<float>
 * // each tick: estimator.update(y, u);
 * // if (estimator.valid() && estimator.confidence() > 0.9f):
 * // K = estimator.steady_state_gain(); tau = estimator.time_constant();
 * @endcode
 *
 * | Member | What it is |
 * | --- | --- |
 * | update(y, u) | one sample: the output measured and the input applied this tick |
 * | steady_state_gain(), time_constant(), parameters() | the plant's K and τ [s], and the pair {K, τ}; 0 when not valid() |
 * | model() | the plant as the `FOPDT{.K, .L = 0, .tau}` that `design::pid` tunes on |
 * | pole() | the discrete pole a of the regression, whether or not valid() |
 * | valid(), confidence() | whether the estimate is physically plausible; how far the data has shrunk the covariance, 0 to 1 |
 * | residual() | the last update's prediction error, for a `ParameterDriftMonitor` |
 * | gains(), set_gains(g), set_gains(res), parameter_limits(), set_limits(opts...) | those of its RLS on θ = (a, b) |
 * | last_status(), reset() | what the last update did; back to the design's θ₀ |
 *
 * The plant must be excited to be identified. A constant input at steady state carries no information,
 * so the covariance stays large and `confidence()` stays low. Drive the plant with a `PRBS` or a `Chirp`
 * while you commission it.
 *
 * A failed design does not compile when constant-evaluated. At run time `valid()` is false and every
 * update is refused. `gains()`, `set_gains()`, `parameter_limits()`, and `set_limits()` are those of its recursive
 * least squares, on θ = (a, b).
 *
 * @tparam T     Scalar type (float for embedded deployment)
 * @tparam Gains Where the gains live: void, the default, for members; `Law<kRes, T>` names the constants
 *               of a `constexpr` design here
 *
 * @par Algorithm
 * Recursive least squares (`RLS`) runs on the exact ZOH-discrete form
 * @f$y_k = a\, y_{k-1} + b\, u_{k-1}@f$, and the plant's parameters follow from it:
 * @f[
 *   \tau = -\frac{T_s}{\ln a}, \qquad K = \frac{b}{1 - a}.
 * @f]
 */
template<typename T = float, typename Gains = void>
    requires damp::is_floating_point_v<T>
class FirstOrderPlantEstimator {
    using Store = detail::gain_store_t<Gains, detail::PlantEstimatorGainSet<T>>; ///< The tuning's storage
    using Estimator = Store::template sub<0, RLS<2, T>>;                         ///< The RLS on θ = (a, b), on the same spelling
    static constexpr bool kHeld = !Store::constant;                              ///< The gains are members: set_gains and set_limits change them

public:
    /** @brief Constructs an estimator with no design to run: not valid() until it is assigned one. */
    constexpr FirstOrderPlantEstimator() = default;

    /** @brief Constructs the estimator from a design in another scalar, converted with `.as<T>()`. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr FirstOrderPlantEstimator(const design::FirstOrderPlantEstimatorResult<U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : FirstOrderPlantEstimator(damp::as<T>(result)) {}

    /** @brief Constructs the estimator from its design: a failed one does not compile when constant-evaluated. */
    constexpr FirstOrderPlantEstimator(const design::FirstOrderPlantEstimatorResult<T>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : rls_(result.success ? Estimator{result.rls} : Estimator{}),
          valid_(detail::design_runs(result.success, result.status, damp::finite_positive(result.confidence_scale))) {
        if constexpr (kHeld) {
            k_.set.confidence_scale = result.confidence_scale;
        }
    }

    /**
     * @brief Updates the estimate with one sample pair, the output measured and the input applied this tick.
     *
     * Refused (last_status()) on a failed design, for a y or a u that is not finite, or when the RLS refuses
     * the update. A pair that is not finite is dropped, and the next one starts the regression again.
     *
     * @param y Output measured this tick
     * @param u Input applied this tick
     */
    constexpr void update(T y, T u) {
        if (!valid_ || !damp::isfinite(y) || !damp::isfinite(u)) {
            has_prev_ = false;
            record(false);
            return;
        }
        bool accepted = true;
        if (has_prev_) {
            const ColVec<2, T> phi{y_prev_, u_prev_};
            rls_.update(phi, y);
            accepted = rls_.last_status() == UpdateStatus::ok;
        }
        u_prev_ = u;
        y_prev_ = y;
        has_prev_ = true;
        record(accepted);
    }

    /** @brief Returns the discrete pole a of yₖ = a·yₖ₋₁ + b·uₖ₋₁, as the RLS estimates it, whether or not valid(). */
    [[nodiscard]] constexpr T pole() const { return rls_.state().theta(0); }

    /**
     * @brief Returns the plant's steady-state gain K = b/(1 − a) [units of y per unit of u]; 0 when not valid().
     *
     * It is an estimate of the plant's, not a gain of the estimator (gains()). Check valid() and
     * confidence() before you use it.
     */
    [[nodiscard]] constexpr T steady_state_gain() const {
        if (!valid()) {
            return T{0};
        }
        const T a = rls_.state().theta(0);
        const T b = rls_.state().theta(1);
        return b / (T{1} - a);
    }

    /** @brief Returns the plant's time constant τ = −Ts/ln a [s]; 0 when not valid(). */
    [[nodiscard]] constexpr T time_constant() const {
        if (!valid()) {
            return T{0};
        }
        return -rls_.sample_time() / damp::log(rls_.state().theta(0));
    }

    /** @brief Returns the pair {K, τ}, steady_state_gain() and time_constant(); zeros when not valid(). */
    constexpr ColVec<2, T> parameters() const { return ColVec<2, T>{steady_state_gain(), time_constant()}; }

    /**
     * @brief Returns the plant as the model design::pid tunes on, `FOPDT{.K, .L = 0, .tau}`; K = 0 when not valid(), which design::pid refuses.
     *
     * The estimate has no dead time, so `L` is 0: give `design::SIMC` a `.tau_c`, which left out counts
     * only the loop's delay and the hold's half period, and the loop's delay as an `InputDelay`. Check confidence() before you tune on it.
     *
     * @code
     * if (estimator.valid() && estimator.confidence() > 0.9f) {
     *     const auto res = design::pid(estimator.model(), kTs, design::SIMC{.tau_c = 0.05f});
     * }
     * @endcode
     */
    [[nodiscard]] constexpr design::FOPDT<T> model() const { return {.K = steady_state_gain(), .L = T{0}, .tau = time_constant()}; }

    /**
     * @brief Returns true when the estimate is physically plausible: the design succeeded, an update has run, and the pole a is inside (0, 1).
     *
     * It does not say that the data excited the plant. Samples without information can leave it true after
     * the first update, so check confidence() before you trust K and τ.
     */
    [[nodiscard]] constexpr bool valid() const {
        constexpr T edge = static_cast<T>(1e-6);
        const T     a = rls_.state().theta(0);
        return valid_ && rls_.state().initialized && damp::isfinite(a) && a > edge && a < T{1} - edge;
    }

    /**
     * @brief Returns how far the data has shrunk the covariance, from 0 up to 1: scale/(scale + tr
     *        P).
     *
     * It stays near 0 until the plant is excited and rises as the data shrinks the covariance P. `scale` is
     * the design's `confidence_scale`, the trace at which it reads 0.5. It orders estimates and is not a
     * probability.
     */
    [[nodiscard]] constexpr T confidence() const {
        const auto state = rls_.state();
        if (!state.initialized) {
            return T{0};
        }
        const T trace = state.covariance.trace();
        return k_->confidence_scale / (k_->confidence_scale + trace);
    }

    /** @brief Returns the residual y − φᵀθ of the last update, which a ParameterDriftMonitor takes. */
    [[nodiscard]] constexpr T residual() const { return rls_.state().residual; }

    /** @brief Returns what the last update did with its pair: taken (the first one is only stored), or refused. */
    constexpr UpdateStatus last_status() const { return last_status_; }

    /** @brief Returns the RLS's memory τ and prior p₀ in force (design::RLSGains). */
    [[nodiscard]] constexpr design::RLSGains<T> gains() const { return rls_.gains(); }

    /**
     * @brief Retunes the RLS's memory τ and prior p₀, as RLS::set_gains: false, nothing changed, for one it refuses.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_gains(const design::RLSGains<T>& g)
        requires kHeld
    {
        return rls_.set_gains(g);
    }

    /**
     * @brief Installs another design, in any scalar: its RLS's, as `RLS::set_gains(res)`, and its confidence scale.
     *
     * The estimate, its covariance, the box, and the sample stored stay. It starts an estimator that has
     * no design, as one built from it.
     * @return false, nothing changed, for a failed design, one for another sample time, or one this
     *         scalar cannot hold.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename U>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::FirstOrderPlantEstimatorResult<U>& result) {
        const auto design = damp::as<T>(result);
        if (!design.success || !damp::finite_positive(design.confidence_scale) || !rls_.set_gains(design.rls)) {
            return false;
        }
        k_.set.confidence_scale = design.confidence_scale;
        valid_ = true;
        return true;
    }

    /** @brief Returns the limits that θ = (a, b) is projected into, as RLS::parameter_limits. */
    [[nodiscard]] constexpr design::ParameterLimits<2, T> parameter_limits() const { return rls_.parameter_limits(); }

    /**
     * @brief Changes the limits that θ = (a, b) is projected into, as RLS::set_limits: false, nothing changed, for limits that are not a box.
     *
     * @param opts The new limits, a `ParameterLimits`
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename... Opts>
        requires(kHeld && sizeof...(Opts) > 0)
    [[nodiscard]] constexpr bool set_limits(const Opts&... opts) {
        return rls_.set_limits(opts...);
    }

    /** @brief Restarts the RLS from the design's θ₀ and p₀·I, and drops the sample stored. */
    constexpr void reset() {
        rls_.reset();
        u_prev_ = T{0};
        y_prev_ = T{0};
        has_prev_ = false;
        last_status_ = UpdateStatus::ok;
    }

private:
    /** @brief Keep an update's outcome for last_status(). */
    constexpr void record(bool taken) { last_status_ = taken ? UpdateStatus::ok : UpdateStatus::refused; }

    [[no_unique_address]] Store k_{};             ///< The confidence scale: a member, or no storage on a `constexpr` design's Law<kRes, T>
    Estimator                   rls_{};           ///< The RLS on θ = (a, b)
    T                           u_prev_{};        ///< The last pair's input, uₖ₋₁ in the next regressor
    T                           y_prev_{};        ///< The last pair's output, yₖ₋₁ in the next regressor
    bool                        has_prev_{false}; ///< u_prev_ and y_prev_ hold a finite pair: false at the start, after reset(), and after a pair dropped

    /** @brief Built from a successful design; always true, in no storage, on a `constexpr` design's Law and ::Tunable. */
    [[no_unique_address]] detail::Validity<Store::Set::checked> valid_{false};

    UpdateStatus last_status_{UpdateStatus::ok}; ///< What the last update did
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<typename T>
FirstOrderPlantEstimator(const design::FirstOrderPlantEstimatorResult<T>&) -> FirstOrderPlantEstimator<T>;

namespace design {

/**
 * @struct ParameterDriftMonitorSpec
 * @brief Specifies the fast and slow averaging time constants and alarm threshold for a residual
 *        drift monitor.
 *
 * Passed to `design::parameter_drift_monitor` and stored in `ParameterDriftMonitorResult::gains`:
 * `design::parameter_drift_monitor({.fast_time = 0.2, .slow_time = 5.0, .threshold = 3.0}, Ts)`.
 * Each average weights a new residual by @f$1 - e^{-T_s/\tau}@f$, so the same @f$\tau@f$ is the same
 * memory at any sample rate.
 *
 * @tparam T Scalar type (deduced from fast_time when the type is named)
 */
template<typename T = double>
struct ParameterDriftMonitorSpec {
    T                        fast_time{};                  ///< Fast averaging time constant for recent residuals [s], finite and > 0; required: the design fails without it
    damp::type_identity_t<T> slow_time{};                  ///< Slow averaging time constant for the baseline [s], finite and > fast_time; required: the design fails without it
    damp::type_identity_t<T> threshold{static_cast<T>(3)}; ///< drift_score() above which drift is flagged, finite and > 0 (default 3)

    /** @brief Returns the same tuning in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr ParameterDriftMonitorSpec<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Holds a residual drift monitor's design: its tuning, the per-sample weights of its two
 *        averages at Ts, its warm-up sample count, and whether and why it failed.
 */
template<typename T = double>
struct [[nodiscard]] ParameterDriftMonitorResult {
    ParameterDriftMonitorSpec<T> gains{};                                 ///< Fast/slow time constants and detection threshold
    T                            fast_weight{};                           ///< Per-sample weight 1 − exp(−Ts/fast_time) for the recent average
    T                            slow_weight{};                           ///< Per-sample weight 1 − exp(−Ts/slow_time) for the baseline average
    size_t                       warmup{0};                               ///< Warm-up sample count (two slow time constants) before drift can be flagged
    T                            Ts{};                                    ///< Update sample period [s]
    bool                         success{false};                          ///< True when status == DesignStatus::ok
    DesignStatus                 status{DesignStatus::invalid_parameter}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief Returns true when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Returns the same design in another scalar. */
    template<typename U>
    constexpr ParameterDriftMonitorResult<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

} // namespace design

namespace detail {

/** @brief ⌈n⌉ samples of a count @p n, capped below half the size_t range (no out-of-range float→int cast); the cap for a count that is not finite. */
template<typename T>
[[nodiscard]] constexpr size_t capped_samples(T n) {
    constexpr size_t cap = damp::numeric_limits<size_t>::max() / 2;
    if (!damp::isfinite(n) || n >= static_cast<T>(cap)) { // the bits first: a comparison alone on a NaN or an Inf goes either way under fast-math
        return cap;
    }
    const auto whole = static_cast<size_t>(n);
    return (static_cast<T>(whole) < n) ? whole + 1 : whole;
}

/** @brief A drift monitor's per-sample weights and warm-up at its Ts. */
template<typename T>
struct DriftMonitorRates {
    T      fast{};    ///< 1 − exp(−Ts/fast_time)
    T      slow{};    ///< 1 − exp(−Ts/slow_time)
    size_t warmup{0}; ///< Two slow time constants of samples
};

/**
 * @brief The weights 1 − e^{−Ts/τ} of @p spec's two averages at @p Ts (one_minus_exp_neg_over_x,
 *        without the cancellation at small Ts/τ) and its warm-up: design::parameter_drift_monitor's
 *        and ParameterDriftMonitor::set_gains's one check
 *
 * nullopt for a Ts that is not finite and positive, a time constant or a threshold that is not
 * finite and positive, or a slow time constant not above the fast one (or weights that round
 * together at this Ts).
 */
template<typename T>
[[nodiscard]] constexpr damp::optional<DriftMonitorRates<T>> drift_monitor_rates(const design::ParameterDriftMonitorSpec<T>& spec, T Ts) {
    if (!damp::finite_positive(Ts) || !damp::finite_positive(spec.fast_time) || !damp::finite_positive(spec.slow_time) || !damp::finite_positive(spec.threshold)) {
        return damp::nullopt;
    }
    const T x_fast = Ts / spec.fast_time;
    const T x_slow = Ts / spec.slow_time;
    const T fast = x_fast * one_minus_exp_neg_over_x(x_fast);
    const T slow = x_slow * one_minus_exp_neg_over_x(x_slow);
    if (!damp::finite_positive(slow) || !damp::isfinite(fast) || !(slow < fast)) {
        return damp::nullopt; // τ_slow ≤ τ_fast, or weights that round together
    }
    return DriftMonitorRates<T>{.fast = fast, .slow = slow, .warmup = capped_samples(T{2} * spec.slow_time / Ts)};
}

} // namespace detail

namespace design {

namespace detail {

using ::damp::detail::drift_monitor_rates;

/** @brief The options design::parameter_drift_monitor takes: none. */
using parameter_drift_monitor_options = option_set<>;

} // namespace detail

/**
 * @brief Designs a drift monitor on a model's residual, which compares a fast average of it with a
 *        slow one, updated every Ts.
 *
 * Designs a monitor that detects when the plant has moved away from its model. The monitor tracks
 * the magnitude of a residual, such as `FirstOrderPlantEstimator::residual()` or a filter's
 * innovation, with two exponential averages. The fast one follows recent behavior and the slow one
 * is the baseline. Their ratio, `drift_score()`, is about 1 while the model explains the data, and
 * it rises when the plant changes faster than the estimator adapts. `drift_detected()` is true when
 * the score is above `threshold`, once the baseline has had two slow time constants to form. Deploy
 * the result as `ParameterDriftMonitor monitor{res.as<float>()}` or `Law<kRes, float>`, and call
 * `monitor.update(residual)` each tick.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kDrift = design::parameter_drift_monitor({.fast_time = 0.02, .slow_time = 0.5}, kTs);
 * static constinit ParameterDriftMonitor monitor{kDrift.as<float>()}; // a failed design does not compile
 * // each tick: monitor.update(estimator.residual()); if (monitor.drift_detected()) { ... }
 * @endcode
 *
 * @param spec Fast and slow averaging time constants [s], and the score above which drift is flagged.
 * @param Ts Update sample period [s], finite and positive.
 * @param opts None: passing any option fails to compile.
 * @return Design result (@ref ParameterDriftMonitorResult) holding the per-sample weights, warm-up count, and status.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: either time constant or `threshold` is not finite and positive,
 *   `slow_time` is not above `fast_time`, or `Ts` is so short that the two weights round together.
 *
 * @par Algorithm
 * Each update moves the two averages of the residual's magnitude toward it:
 * @f[
 *   f \leftarrow f + \alpha_f\,(|r| - f), \qquad s \leftarrow s + \alpha_s\,(|r| - s), \qquad
 *   \alpha = 1 - e^{-T_s/\tau}.
 * @f]
 * The score is @f$f / s@f$. The tick compares @f$f@f$ with the threshold times @f$s@f$, so it
 * divides by nothing.
 */
template<typename T, typename... Opts>
    requires damp::floating_point<T>
constexpr ParameterDriftMonitorResult<T> parameter_drift_monitor(const ParameterDriftMonitorSpec<T>& spec, T Ts, const Opts&... opts) {
    using Result = ParameterDriftMonitorResult<T>;
    detail::parameter_drift_monitor_options::check<Opts...>();
    (static_cast<void>(opts), ...);
    if (!damp::finite_positive(Ts)) {
        return detail::refused<Result>(DesignStatus::invalid_sample_time);
    }
    const auto rates = detail::drift_monitor_rates(spec, Ts);
    if (!rates) {
        return detail::refused<Result>(DesignStatus::invalid_parameter);
    }
    Result out{.gains = spec, .fast_weight = rates->fast, .slow_weight = rates->slow, .warmup = rates->warmup, .Ts = Ts};
    return detail::set_status(out, DesignStatus::ok);
}

/** @brief Refuses a call without `Ts`. */
template<typename T = double, typename... Opts>
    requires(!detail::gives_sample_time<Opts...>)
constexpr auto parameter_drift_monitor(const ParameterDriftMonitorSpec<T>& spec, const Opts&... opts) {
    detail::refuse_without_ts<T, Opts...>();
    return parameter_drift_monitor(spec, T{0}, opts...);
}

} // namespace design

namespace detail {

/** @brief A ParameterDriftMonitor's gains and their weights at T_s: the members it holds, or the constants of a `constexpr` design's Law<kRes, T>. */
template<typename T, Checked C = Checked::at_run_time>
struct DriftMonitorGainSet {
    static constexpr Checked checked = C; ///< Where its design is checked: where_declared for a `constexpr` design's Law, whose valid() is true

    design::ParameterDriftMonitorSpec<T> gains{}; ///< The time constants and the threshold
    DriftMonitorRates<T>                 rates{}; ///< Their per-sample weights and the warm-up
    T                                    Ts{};    ///< [s] The design's period, for set_gains
};

} // namespace detail

/**
 * @brief Detects when a plant has moved away from its model, by comparing a fast average of the model's residual with a slow one.
 *
 * Call `update(residual)` every tick, with `FirstOrderPlantEstimator::residual()` or a Kalman filter's
 * innovation. `drift_score()` is the ratio of the two averages, about 1 while the model explains the
 * data. `drift_detected()` is true when it is above the threshold, once the slow average has had two of
 * its time constants to form. Identify the plant again when it fires, or check the estimate with an
 * `AdaptationGate`.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kDrift = design::parameter_drift_monitor({.fast_time = 0.02, .slow_time = 0.5}, kTs);
 * static constinit ParameterDriftMonitor monitor{kDrift.as<float>()}; // ParameterDriftMonitor<float>
 * // each tick: monitor.update(estimator.residual()); if (monitor.drift_detected()) { ... }
 * @endcode
 *
 * A residual that is not finite is refused (`last_status()`), and the averages stay. A failed design
 * does not compile when constant-evaluated. At run time `valid()` is false and every update is refused.
 *
 * @tparam T     Scalar type (float for embedded deployment)
 * @tparam Gains Where the gains live: void, the default, for members; `Law<kRes, T>` names the constants
 *               of a `constexpr` design here
 */
template<typename T = float, typename Gains = void>
    requires damp::is_floating_point_v<T>
class ParameterDriftMonitor {
    using Store = detail::gain_store_t<Gains, detail::DriftMonitorGainSet<T>>; ///< The gains' storage
    static constexpr bool kHeld = !Store::constant;                            ///< The gains are members: set_gains changes them

public:
    /** @brief Constructs a monitor with no design to run: not valid() until it is assigned one. */
    constexpr ParameterDriftMonitor() = default;

    /** @brief Constructs the monitor from a design in another scalar, converted with `.as<T>()`. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr ParameterDriftMonitor(const design::ParameterDriftMonitorResult<U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : ParameterDriftMonitor(damp::as<T>(result)) {}

    /** @brief Constructs the monitor from its design: a failed one does not compile when constant-evaluated. */
    constexpr ParameterDriftMonitor(const design::ParameterDriftMonitorResult<T>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : valid_(detail::design_runs(result.success, result.status, detail::drift_monitor_rates(result.gains, result.Ts).has_value())) {
        if constexpr (kHeld) {
            k_.set.gains = result.gains;
            k_.set.rates = {.fast = result.fast_weight, .slow = result.slow_weight, .warmup = result.warmup};
            k_.set.Ts = result.Ts;
        }
    }

    /**
     * @brief Updates both averages with the magnitude of one residual.
     *
     * Refused (last_status()), nothing changed, for a residual that is not finite or on a monitor that is
     * not valid().
     *
     * @param residual Residual of this tick, of either sign
     */
    constexpr void update(T residual) {
        if (!valid_ || !damp::isfinite(residual)) {
            last_status_ = UpdateStatus::refused;
            return;
        }
        const T mag = damp::abs(residual);
        fast_ += k_->rates.fast * (mag - fast_);
        slow_ += k_->rates.slow * (mag - slow_);
        if (samples_ < k_->rates.warmup) {
            ++samples_;
        }
        last_status_ = UpdateStatus::ok;
    }

    /** @brief Returns the fast average over the slow one: about 1 while the model explains the data, 0 before a residual other than 0. */
    [[nodiscard]] constexpr T drift_score() const {
        // Scale-invariant guard: a zero baseline with any recent residual reads
        // as a very large ratio, never a division by zero.
        if (!(fast_ > T{0})) {
            return T{0};
        }
        return fast_ / damp::max(slow_, eps<T>() * fast_);
    }

    /** @brief Returns true when the score is above the threshold, once two slow time constants of samples have been taken. */
    [[nodiscard]] constexpr bool drift_detected() const {
        // drift_score() > threshold as a product, fast > threshold·max(slow, ε·fast): no division.
        return valid_ && samples_ >= k_->rates.warmup && (fast_ > T{0}) && (fast_ > k_->gains.threshold * damp::max(slow_, eps<T>() * fast_));
    }

    /** @brief Returns the time constants and the threshold it runs. */
    [[nodiscard]] constexpr design::ParameterDriftMonitorSpec<T> gains() const { return k_->gains; }

    /**
     * @brief Retunes the time constants and the threshold, the averages and the samples taken kept.
     * @return false, nothing changed, on a monitor that is not valid() or for a tuning
     *         design::parameter_drift_monitor would refuse.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_gains(const design::ParameterDriftMonitorSpec<T>& g)
        requires kHeld
    {
        const auto rates = detail::drift_monitor_rates(g, k_->Ts);
        if (!valid_ || !rates) {
            return false;
        }
        k_.set.gains = g;
        k_.set.rates = *rates;
        samples_ = (samples_ < k_->rates.warmup) ? samples_ : k_->rates.warmup;
        return true;
    }

    /**
     * @brief Installs another design, in any scalar: the time constants and the threshold.
     *
     * The averages and the samples taken stay. It starts a runtime that is not valid(), as one built from the design.
     * @return false, nothing changed, for a failed design, one for another sample_time(), or one this scalar cannot hold.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename U>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::ParameterDriftMonitorResult<U>& result) {
        return detail::install_redesign(*this, damp::as<T>(result));
    }

    /** @brief Returns the period between updates the design was made for [s]. */
    [[nodiscard]] constexpr T sample_time() const { return k_->Ts; }

    /** @brief Returns false when it was built from a failed design (or default-constructed). */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /** @brief Returns what the last update did with its residual: taken, or refused. */
    constexpr UpdateStatus last_status() const { return last_status_; }

    /** @brief Clears both averages, the warm-up, and the last status. */
    constexpr void reset() {
        fast_ = T{0};
        slow_ = T{0};
        samples_ = 0;
        last_status_ = UpdateStatus::ok;
    }

private:
    /** @brief The gains, their weights, and the design's period: members, or no storage on a `constexpr` design's Law<kRes, T>. */
    [[no_unique_address]] Store k_{};

    T            fast_{};                        ///< The recent average of |r|
    T            slow_{};                        ///< The baseline average of |r|
    size_t       samples_{0};                    ///< Samples taken, up to the warm-up
    UpdateStatus last_status_{UpdateStatus::ok}; ///< What the last update did

    /** @brief Built from a successful design; always true, in no storage, on a `constexpr` design's Law and ::Tunable. */
    [[no_unique_address]] detail::Validity<Store::Set::checked> valid_{false};
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<typename T>
ParameterDriftMonitor(const design::ParameterDriftMonitorResult<T>&) -> ParameterDriftMonitor<T>;

/**
 * @brief Sets what an AdaptationGate asks of a set of parameters before it allows it. A rule left out is off.
 *
 * `.max_step` and `.size` have one entry per parameter, a braced list or a ColVec, which gives the count and the scalar:
 * `AdaptationGateSpec{.max_step = {8.0, 40.0}, .min_confidence = 0.4}`. With neither of them, name the count,
 * `AdaptationGateSpec<2>{.min_confidence = 0.4}`. AdaptationGate says what each rule asks, and what a share is of.
 *
 * @tparam NP Number of parameters
 * @tparam T  Scalar type
 */
template<size_t NP, typename T = double>
struct AdaptationGateSpec {
    ColVec<NP, T> max_step = ColVec<NP, T>::constant(damp::numeric_limits<T>::max()); ///< Largest change of each parameter from the set in force, in its units; left out, unbounded
    ColVec<NP, T> size{};                                                             ///< Least size of each parameter that a share is of, in its units; left out, 0
    T             min_confidence{T{0}};                                               ///< Least confidence that a set needs, on the estimator's scale; 0 asks for none
    size_t        settled_count{0};                                                   ///< Evaluations in a row, this one included, that a set has stayed within `.settled_share` of itself; 0 asks for none
    T             settled_share{static_cast<T>(0.05)};                                ///< Share of each parameter that it stays within, 5 % left out; read with a `.settled_count`
    T             worthwhile_share{T{0}};                                             ///< Share that at least one parameter is off the set in force; 0 allows the same set again

    /** @brief Returns the settings in another scalar: no bound on a step stays none. */
    template<typename U>
    [[nodiscard]] constexpr AdaptationGateSpec<NP, U> as() const {
        static_assert(detail::member_count<AdaptationGateSpec> == 6, "AdaptationGateSpec: a member added here needs a line in as<U>()");
        AdaptationGateSpec<NP, U> out{
            .size = damp::as<U>(size),
            .min_confidence = static_cast<U>(min_confidence),
            .settled_count = settled_count,
            .settled_share = static_cast<U>(settled_share),
            .worthwhile_share = static_cast<U>(worthwhile_share),
        };
        for (size_t i = 0; i < NP; ++i) {
            out.max_step[i] = detail::bound_as<U>(max_step[i]); // a plain cast of double's max() to float would overflow
        }
        return out;
    }
};

// The count and the scalar from the first of the lists given, each braces or a ColVec. The settings after them convert.
/** @brief AdaptationGateSpec{.max_step = {a, b}, …}, or `.size` in its place. */
template<size_t NP, typename T, typename... Rest>
AdaptationGateSpec(const T (&)[NP], Rest...) -> AdaptationGateSpec<NP, detail::literal_scalar_t<T>>;
/** @brief AdaptationGateSpec{.max_step = {a, b}, .size = {c, d}, …}. */
template<size_t NP, typename T, typename S, typename... Rest>
AdaptationGateSpec(const T (&)[NP], const S (&)[NP], Rest...) -> AdaptationGateSpec<NP, detail::literal_scalar_t<T>>;
/** @brief AdaptationGateSpec{.max_step = v, …}, or `.size` in its place, from a ColVec. */
template<size_t NP, typename T, typename... Rest>
AdaptationGateSpec(ColVec<NP, T>, Rest...) -> AdaptationGateSpec<NP, T>;
/** @brief AdaptationGateSpec{.max_step = v, .size = {c, d}, …}. */
template<size_t NP, typename T, typename S, typename... Rest>
AdaptationGateSpec(ColVec<NP, T>, const S (&)[NP], Rest...) -> AdaptationGateSpec<NP, T>;

/**
 * @brief Decides whether a new set of parameter estimates goes to what uses it, from its confidence, its change, and whether it has settled.
 *
 * Put it between an estimator and what uses the estimates, such as a `design::adaptive` law's `set_plant`. Call
 * `evaluate()` once a period, and apply the set where it allows it. The set allowed is then the one in force, which the
 * next one is compared with. It allows a set when the estimator is valid and every rule given holds:
 *
 * | Rule | Setting | What it asks | Left out |
 * | --- | --- | --- | --- |
 * | confident | `.min_confidence` | the confidence is at least this, on the estimator's scale | 0, any |
 * | possible | `.max_step` | no parameter is further than this from the set in force, in its units | no bound |
 * | settled | `.settled_count` | every parameter has stayed within `.settled_share` of itself for so many evaluations in a row, this one included | 0, at once |
 * | | `.settled_share` | the share that it stays within | 0.05 |
 * | worthwhile | `.worthwhile_share` | at least one parameter is more than this share off the set in force | 0, the same set too |
 * | | `.size` | the least size of each parameter that a share is of, in its units | 0 |
 *
 * A share is of the larger of the parameter's own magnitude and its `.size`. Give a `.size` to a parameter that may come
 * near 0, such as a friction, as any noise is a large share of almost nothing. A `.size` larger than the parameter also
 * says that it matters little: a friction of 5 N·s/m with a size of 40 N·s/m has settled once it stays within 2 N·s/m,
 * and is worth a new design once it is 4 N·s/m off. A time is a count of periods: 0.2 s at 500 Hz is 100.
 *
 * Ask for a settled set where a parameter moves by a lot at once: on the way to its new value the confidence is often
 * high already, and each value between is wrong. Ask for a worthwhile one where applying a set costs a design.
 *
 * @code
 * // The mass and the friction of a cart of 2 kg, at 500 Hz: settled for 0.2 s, and 10 % off the ones in force
 * constexpr ColVec             kNominal{2.0, 5.0};
 * constexpr AdaptationGateSpec kWhen{.max_step = {8.0, 40.0}, .size = {2.0, 40.0}, .min_confidence = 0.4, .settled_count = 100, .worthwhile_share = 0.1};
 * static constinit AdaptationGate<2, float> gate{kWhen, kNominal}; // the law starts on the nominal set
 * // each period:
 * if (gate.evaluate(fit.valid(), fit.confidence(), fit.parameters()).allow_update) {
 *     if (!law.set_plant(gate.accepted_parameters())) { } // refused: the last design runs on
 * }
 * @endcode
 *
 * `evaluate()` returns a `Decision`: `.allow_update`, true to apply the set, and the `.confidence` it
 * was based on.
 *
 * Give the set that the law starts on as the second argument. Without it the first set has nothing to be compared with,
 * so it needs no more than its confidence and to have settled. A set allowed counts as the one in force also where the
 * law then refuses it, so that one near it is not tried again each period.
 *
 * A set with an entry that is not finite, one that the estimator does not vouch for, or one with a confidence that is
 * not finite is not allowed, and the count starts again after it. One whose confidence is too low counts on. A setting
 * that is not finite or is negative, or a set to start on that is not finite, allows no set.
 *
 * It has no design. One without settings, `AdaptationGate<2, float>{}`, allows every set of a valid estimator, which is
 * continuous adaptation.
 *
 * @tparam NP Number of parameters
 * @tparam T  Scalar type (float for embedded deployment)
 */
template<size_t NP, typename T = float>
    requires damp::is_floating_point_v<T>
class AdaptationGate {
public:
    /** @brief Holds the outcome of one evaluate(). */
    struct Decision {
        T    confidence{};   ///< The confidence the decision was based on
        bool allow_update{}; ///< true: apply the proposed parameters
    };

    /** @brief Constructs a gate with every rule off. */
    constexpr AdaptationGate() = default;

    /** @brief Constructs a gate from its settings, with no set in force: the first one is compared with none. */
    constexpr explicit AdaptationGate(const AdaptationGateSpec<NP, T>& spec) : spec_(spec), usable_(settings_usable(spec)) {}

    /** @brief Constructs a gate from its settings and the set in force at the start, such as the nominal one that the law is designed on. */
    constexpr AdaptationGate(const AdaptationGateSpec<NP, T>& spec, const ColVec<NP, T>& in_force) : AdaptationGate(spec) { usable_ = reset(in_force) && usable_; }

    /** @brief Constructs a gate from settings in another scalar, and the set in force at the start where there is one, converted with `.as<T>()`. */
    template<typename U, typename... V>
        requires(sizeof...(V) <= 1 && !(damp::is_same_v<U, T> && (damp::is_same_v<V, T> && ...)))
    constexpr explicit AdaptationGate(const AdaptationGateSpec<NP, U>& spec, const ColVec<NP, V>&... in_force) : AdaptationGate(damp::as<T>(spec), damp::as<T>(in_force)...) {}

    /**
     * @brief Decides on one set of parameters, and keeps it as the one in force when it allows it. Call it once a period.
     * @param estimator_valid Whether the estimator vouches for the set, such as its valid()
     * @param confidence      The estimator's confidence in it
     * @param proposed        The set
     * @return The decision: `allow_update` is true to apply the set
     */
    constexpr Decision evaluate(bool estimator_valid, T confidence, const ColVec<NP, T>& proposed) {
        Decision decision{confidence, false};
        if (!estimator_valid || !damp::isfinite(confidence) || !detail::entries_finite(proposed)) {
            count_ = 0;
            return decision;
        }
        if (count_ == 0 || off_by_share(proposed, settling_, spec_.settled_share)) {
            settling_ = proposed;
            count_ = 0;
        }
        if (count_ < damp::max(spec_.settled_count, size_t{1})) {
            ++count_;
        }

        const bool settled = count_ >= spec_.settled_count;
        const bool possible = !has_accepted_ || within_step(proposed);
        const bool worthwhile = !has_accepted_ || !(spec_.worthwhile_share > T{0}) || off_by_share(proposed, accepted_, spec_.worthwhile_share);
        if (usable_ && confidence >= spec_.min_confidence && settled && possible && worthwhile) {
            accepted_ = proposed;
            has_accepted_ = true;
            decision.allow_update = true;
        }
        return decision;
    }

    /** @brief Returns the set in force: the last one that the gate allowed, or the one it was given to start from; zeros without either. */
    [[nodiscard]] constexpr const ColVec<NP, T>& accepted_parameters() const { return accepted_; }
    /** @brief Returns true when a set is in force: one was allowed, or given to start from. */
    [[nodiscard]] constexpr bool has_accepted() const { return has_accepted_; }

    /** @brief Forgets the set in force, also one that the gate was given, and how long the estimate has settled. */
    constexpr void reset() {
        accepted_ = ColVec<NP, T>{};
        has_accepted_ = false;
        settling_ = ColVec<NP, T>{};
        count_ = 0;
    }

    /**
     * @brief Restarts with a set in force, such as the one that the law was just designed on by other means.
     * @return True when it restarted. False, with nothing changed, for an entry that is not finite.
     */
    [[nodiscard]] constexpr bool reset(const ColVec<NP, T>& in_force) {
        if (!detail::entries_finite(in_force)) {
            return false;
        }
        reset();
        accepted_ = in_force;
        has_accepted_ = true;
        return true;
    }

private:
    /** @brief Whether every setting is finite and none negative: on others the gate allows no set. */
    static constexpr bool settings_usable(const AdaptationGateSpec<NP, T>& s) {
        const auto usable = [](T x) { return damp::finite_non_negative(x); };
        return usable(s.min_confidence) && usable(s.settled_share) && usable(s.worthwhile_share) && mat::all_of(s.max_step, usable) && mat::all_of(s.size, usable);
    }

    /** @brief Whether no parameter of @p p is further than its `.max_step` from the set in force. */
    constexpr bool within_step(const ColVec<NP, T>& p) const {
        for (size_t i = 0; i < NP; ++i) {
            if (damp::abs(p[i] - accepted_[i]) > spec_.max_step[i]) {
                return false;
            }
        }
        return true;
    }

    /** @brief Whether a parameter of @p p is more than @p share of its size off @p from. */
    constexpr bool off_by_share(const ColVec<NP, T>& p, const ColVec<NP, T>& from, T share) const {
        for (size_t i = 0; i < NP; ++i) {
            if (damp::abs(p[i] - from[i]) > share * damp::max(damp::abs(from[i]), spec_.size[i])) {
                return true;
            }
        }
        return false;
    }

    AdaptationGateSpec<NP, T> spec_{};              ///< The settings
    ColVec<NP, T>             accepted_{};          ///< The set in force, which the next is compared with
    ColVec<NP, T>             settling_{};          ///< The set that the estimate has stayed near
    size_t                    count_{0};            ///< for so many evaluations in a row, up to `.settled_count`
    bool                      has_accepted_{false}; ///< A set is in force: allowed or given since construction or reset
    bool                      usable_{true};        ///< The settings, and the set that it started on, are finite, and no setting is negative
};

/** @brief Deduce the gate from its settings: AdaptationGate gate{AdaptationGateSpec{.max_step = {0.5F, 0.1F}}}. */
template<size_t NP, typename U>
AdaptationGate(const AdaptationGateSpec<NP, U>&) -> AdaptationGate<NP, U>;
/** @brief Deduce the gate from its settings, beside the set in force at the start. */
template<size_t NP, typename U, typename V>
AdaptationGate(const AdaptationGateSpec<NP, U>&, const ColVec<NP, V>&) -> AdaptationGate<NP, U>;

namespace detail {

/** @brief design::first_order_plant_estimator's deploys as FirstOrderPlantEstimator, its RLS (the part) as design::rls's own. */
template<typename U>
struct law_family<design::FirstOrderPlantEstimatorResult<U>> : gain_set_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = FirstOrderPlantEstimator<T, Gains>; ///< The runtime on a gain store
    /** @brief The design's set. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        using Set = PlantEstimatorGainSet<T, Checked::where_declared>;
        const T scale = static_cast<T>(Res.confidence_scale);
        return damp::finite_positive(scale) ? damp::optional<Set>{Set{.confidence_scale = scale}} : damp::nullopt;
    }
    /** @brief Returns the RLS's design. */
    template<size_t I>
        requires(I == 0)
    [[nodiscard]] static constexpr auto part(const design::FirstOrderPlantEstimatorResult<U>& result) { return result.rls; }
};

/** @brief design::parameter_drift_monitor's deploys as ParameterDriftMonitor; ::Tunable's set_gains retunes its times and threshold, its averages kept. */
template<typename U>
struct law_family<design::ParameterDriftMonitorResult<U>> : gain_set_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = ParameterDriftMonitor<T, Gains>; ///< The runtime on a gain store
    /** @brief The design's set. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        using Set = DriftMonitorGainSet<T, Checked::where_declared>;
        const auto gains = damp::as<T>(Res.gains);
        const T    Ts = static_cast<T>(Res.Ts);
        const auto rates = drift_monitor_rates(gains, Ts);
        return rates ? damp::optional<Set>{Set{.gains = gains, .rates = *rates, .Ts = Ts}} : damp::nullopt;
    }
};

} // namespace detail

} // namespace damp
