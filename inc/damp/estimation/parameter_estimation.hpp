// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file parameter_estimation.hpp
 * @brief Online grey-box parameter estimation: recover named physical
 *        parameters (gain, time constant, inertia, damping) from streaming
 *        input/output data, with plausibility and confidence gating.
 *
 * The library's system-identification stance is grey-box first: the model
 * structure is known physics with unknown parameters, and the estimator's job
 * is to report those parameters in physical units with an honest statement of
 * whether they can be trusted yet. This is the pattern the motor pack's calibrator
 * (R/L from a PRBS experiment, not yet public) already uses,
 * generalized: a linear-in-parameters recursive regression
 * (`estimation/rls.hpp`) on the ZOH-discretized model,
 * followed by an exact algebraic extraction back to the physical parameters.
 *
 * The two grey-box mechanisms, and where each lives:
 *
 * 1. Recursive regression + physical extraction (this header): for
 *    parameters that enter a linear-in-parameters regression — plant gains,
 *    time constants, inertia/damping, winding R/L. Excite (see
 *    `estimation/excitation.hpp`), stream (u, y), read parameters when
 *    valid() && confidence() clear your gate.
 * 2. Parameter-as-state augmentation: for slowly-varying offsets observed
 *    through known dynamics — load torque (the motor pack's mechanical
 *    estimator, not yet public),
 *    gyro bias (`estimation/eskf.hpp`), input disturbances
 *    (`controllers/mpc.hpp`). Augment the state, let the Kalman
 *    machinery estimate it; no new tooling needed.
 *
 * The adaptation-policy pieces (`ParameterDriftMonitor`, `AdaptationGate`)
 * close the loop from estimate to action: detect that the plant has moved,
 * and decide whether a proposed parameter update is safe to apply to whatever
 * consumes it (a retuned gain, `PRController::set_frequency`,
 * `Biquad::set_coefficients`, a controller re-synthesis). Gated updates are
 * the default posture; continuous adaptation is the gate held open.
 *
 * Everything here is fixed-size, allocation-free, and constexpr-capable.
 *
 * @note Compare with the MATLAB® Recursive Polynomial Model Estimator refit to
 *       physical parameterizations, and Simulink®'s inertia-estimation blocks.
 * @see estimation/rls.hpp for the regression engine,
 *      estimation/excitation.hpp for test signals, concepts.hpp for the
 *      ParameterEstimator concept this models
 * @see Ljung, "System Identification: Theory for the User," 2nd ed., 1999,
 *      ch. 11 (recursive estimation); Åström & Wittenmark, "Adaptive
 *      Control," 2nd ed., 1995, ch. 2 (real-time parameter estimation)
 *
 * @code
 * constexpr double kTs = 1e-3;
 * // First-order plant (e.g. velocity axis: tau*omega' + omega = K*tau_em), at 1 kHz, remembering 2 s:
 * constexpr auto kEst = design::first_order_plant_estimator({.memory = 2.0, .p0 = 1e4}, kTs);
 * static constinit FirstOrderPlantEstimator estimator{kEst.as<float>()}; // FirstOrderPlantEstimator<float>
 * // each tick: estimator.update(y, u);
 * // when estimator.valid() && estimator.confidence() is high enough:
 * //   K = estimator.gain(); tau = estimator.time_constant();
 * // Mechanics map (example only, not a separate type): for J*w' + b*w = tau,
 * //   b = 1/K,  J = tau/K  (require K > 0).
 * @endcode
 *
 * @see examples/estimation/fo_plant_inertia/ for the J/b recipe
 */

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/rls.hpp"             // IWYU pragma: export
#include "damp/estimation/sqrt_covariance.hpp" // UpdateStatus
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"

namespace damp {

namespace design {

/**
 * @struct FirstOrderPlantEstimatorConfig
 * @brief What design::first_order_plant_estimator takes: the RLS's memory and prior, and the
 *        covariance trace its confidence() reads against; Ts is passed beside it
 *
 * `design::first_order_plant_estimator({.memory = 2.0, .p0 = 1e4}, Ts)`.
 *
 * @tparam T Scalar type (deduced from memory when the type is named)
 */
template<typename T = double>
struct FirstOrderPlantEstimatorConfig {
    T                        memory{damp::numeric_limits<T>::max()}; ///< The RLS's memory τ [s]: each update weighs the past by e^{−Ts/τ} (> 0; left out: never forgets), as RlsGains::memory
    damp::type_identity_t<T> p0{static_cast<T>(100)};                ///< The RLS's prior covariance P₀ = p₀·I (> 0; large: a weak prior), as RlsGains::p0
    damp::type_identity_t<T> confidence_scale{static_cast<T>(1e-3)}; ///< Covariance trace at which confidence() reads 0.5 (> 0)
};

/**
 * @brief A first-order plant estimator's design: the RLS it runs on the regression
 *        y_k = a·y_{k−1} + b·u_{k−1}, its confidence scale, and whether and why it failed
 */
template<typename T = double>
struct [[nodiscard]] FirstOrderPlantEstimatorResult {
    RlsResult<2, T> rls{};                                   ///< The RLS on θ = (a, b), its Ts the plant's sample time
    T               confidence_scale{static_cast<T>(1e-3)};  ///< Covariance trace at which confidence() reads 0.5
    bool            success{false};                          ///< status == DesignStatus::ok
    DesignStatus    status{DesignStatus::invalid_parameter}; ///< ok, or why the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar; refused as its RLS's is (RlsResult::as). */
    template<typename U>
    [[nodiscard]] constexpr FirstOrderPlantEstimatorResult<damp::remove_const_t<U>> as() const {
        using out_t = damp::remove_const_t<U>;
        FirstOrderPlantEstimatorResult<out_t> out{.rls = rls.template as<out_t>(), .confidence_scale = static_cast<out_t>(confidence_scale)};
        return detail::set_status(out, (status == DesignStatus::ok) ? out.rls.status : status);
    }
};

namespace detail {

/** @brief The options design::first_order_plant_estimator takes: design::rls's, on θ = (a, b). */
using first_order_plant_estimator_options = rls_options;

} // namespace detail

/**
 * @brief An online estimator of a first-order plant's gain K and time constant τ from (y, u)
 *        sampled every Ts.
 *
 * Online grey-box identification of @f$ \tau \dot y + y = K u @f$: recursive least squares on the
 * exact ZOH-discrete form @f$ y_k = a\, y_{k-1} + b\, u_{k-1} @f$, then the algebraic extraction
 * τ = −Ts/ln a and K = b/(1 − a), in physical units, with a plausibility gate and a confidence.
 * The result runs on FirstOrderPlantEstimator, `FirstOrderPlantEstimator estimator{res.as<float>()}`:
 * estimator.update(y, u) each tick, and gain() and time_constant() once valid() and confidence()
 * clear your gate.
 *
 * The design is the RLS of design::rls on θ = (a, b), its memory and prior the config's, and the
 * covariance trace at which confidence() reads 0.5. The plant must be excited to identify: a
 * constant input at steady state carries no information, so the covariance stays large and
 * confidence() stays low.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * // First-order plant (e.g. velocity axis: tau*omega' + omega = K*tau_em), at 1 kHz, remembering 2 s:
 * constexpr auto kEst = design::first_order_plant_estimator({.memory = 2.0, .p0 = 1e4}, kTs);
 * static constinit FirstOrderPlantEstimator estimator{kEst.as<float>()}; // FirstOrderPlantEstimator<float>
 * // each tick: estimator.update(y, u);
 * @endcode
 *
 * @param config The tuning FirstOrderPlantEstimatorConfig{.memory, .p0, .confidence_scale}: the RLS's memory τ in seconds and prior p₀, and the confidence scale, > 0.
 * @param Ts The sample time, finite and positive [s]
 * @param opts The options, in any order, at most one of each kind, on θ = (a, b).
 * @return The design, a @ref FirstOrderPlantEstimatorResult, the RLS on θ = (a, b) and the confidence scale.
 *
 * @par Options
 * - `ParameterLimits`: on θ = (a, b), as design::rls's: one that keeps the pole a in (0, 1).
 * - `InitialEstimate`: on θ = (a, b), as design::rls's: from a nameplate τ₀ and K₀, a = e^{−Ts/τ₀}
 *   and b = K₀·(1 − a).
 *
 * @par Errors
 * - `invalid_sample_time`: a Ts that is not finite and positive.
 * - `invalid_parameter`: the RLS's, as design::rls refuses them (a memory or p₀ out of its domain,
 *   a ParameterLimits that is not a box, an InitialEstimate entry that is not finite), or a
 *   confidence scale that is not finite and positive.
 *
 * @note Compare with MATLAB®'s Recursive Polynomial Model Estimator refit to physical
 *       parameterizations, and Simulink®'s inertia-estimation blocks.
 * @see "System Identification: Theory for the User" (Ljung, 1999), ch. 11: recursive estimation
 */
template<typename T, typename... Opts>
    requires damp::floating_point<T>
[[nodiscard]] constexpr FirstOrderPlantEstimatorResult<T> first_order_plant_estimator(const FirstOrderPlantEstimatorConfig<T>& config, T Ts, const Opts&... opts) {
    using Result = FirstOrderPlantEstimatorResult<T>;
    detail::first_order_plant_estimator_options::check<Opts...>();
    const auto rls = detail::rls_design<2>(RlsGains<T>{config.memory, config.p0}, Ts, opts...);
    if (!rls.success) {
        return detail::refused<Result>(rls.status);
    }
    if (!damp::finite_positive(config.confidence_scale)) {
        return detail::refused<Result>(DesignStatus::invalid_parameter);
    }
    Result out{.rls = rls, .confidence_scale = config.confidence_scale};
    return detail::set_status(out, DesignStatus::ok);
}

} // namespace design

/**
 * @brief Online estimator for a first-order plant's gain and time constant, from
 *        design::first_order_plant_estimator
 *
 * Identifies @f$ \tau \dot y + y = K u @f$ from streaming (u, y) samples.
 * Internally: recursive least squares on the exact ZOH-discrete form
 * @f$ y_k = a\, y_{k-1} + b\, u_{k-1} @f$, then the algebraic extraction
 * @f[
 *   \tau = -T_s / \ln a, \qquad K = b / (1 - a)
 * @f]
 * (the motor calibrator's R/L math, generalized to any first-order physics:
 * velocity loops, thermal paths, hydraulic flow, RC stages).
 *
 * valid() is the physical-plausibility gate: the design must have succeeded, the RLS must have
 * data and the estimated pole must be strictly inside (0, 1) — a stable plant with a finite
 * time constant. confidence() maps the RLS covariance trace through
 * scale/(scale + trace): near 0 before excitation, toward 1 as persistent
 * excitation shrinks the covariance. It is a monotone gating heuristic, not a
 * probability.
 *
 * The plant must be excited to identify: a constant input at steady state
 * carries no information (the covariance stays large and confidence() stays
 * low — which is exactly the honest answer). Pair with a PRBS or chirp from
 * estimation/excitation.hpp during commissioning.
 *
 * A failed design does not compile when constant-evaluated; at run time valid() is false and
 * every update is refused. gains()/set_gains() and limits()/set_limits() are its RLS's, on
 * θ = (a, b).
 *
 * @see design::first_order_plant_estimator, ParameterEstimator (concepts.hpp)
 */
template<typename T = float>
    requires damp::is_floating_point_v<T>
class FirstOrderPlantEstimator {
public:
    /** @brief An estimator with no design to run: not valid() until it is assigned one. */
    constexpr FirstOrderPlantEstimator() = default;

    /** @brief From a design result in another scalar: converts it with .as\<T\>() and builds from that. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr FirstOrderPlantEstimator(const design::FirstOrderPlantEstimatorResult<U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : FirstOrderPlantEstimator(result.template as<T>()) {}

    /** @brief From its design. */
    constexpr FirstOrderPlantEstimator(const design::FirstOrderPlantEstimatorResult<T>& design) // NOLINT(google-explicit-constructor): assign-from-design
        : rls_(design.success ? RLS<2, T>{design.rls} : RLS<2, T>{}), confidence_scale_(design.confidence_scale), design_ok_(design.success) {
        if (!design.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(design.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
    }

    /**
     * @brief Feed one sample pair: the measurement and the input applied this tick
     *
     * @param y Output measured this tick
     * @param u Input applied this tick
     * @return false if the update was refused: a failed design, a y or u that is not finite (the
     *         pair is dropped, and the next one starts a new regression pair), or the RLS's
     *         refusal; last_status() says so
     */
    constexpr bool update(T y, T u) {
        if (!design_ok_ || !damp::isfinite(y) || !damp::isfinite(u)) {
            has_prev_ = false;
            return record(false);
        }
        bool accepted = true;
        if (has_prev_) {
            const ColVec<2, T> phi{y_prev_, u_prev_};
            accepted = rls_.update(phi, y);
        }
        u_prev_ = u;
        y_prev_ = y;
        has_prev_ = true;
        return record(accepted);
    }

    /** @brief Discrete pole estimate a (y_k = a·y_{k-1} + b·u_{k-1}); raw RLS theta, not PE-gated */
    [[nodiscard]] constexpr T pole() const { return rls_.state().theta(0); }

    /**
     * @brief Steady-state gain K = b / (1 − a) [output units per input unit]
     *
     * Returns 0 when @ref valid is false (avoids /0 or non-physical K from a
     * pole at 1 or a non-initialized RLS). Callers must still gate on
     * @ref valid and @ref confidence before deploying K.
     */
    [[nodiscard]] constexpr T gain() const {
        if (!valid()) {
            return T{0};
        }
        const T a = rls_.state().theta(0);
        const T b = rls_.state().theta(1);
        return b / (T{1} - a);
    }

    /**
     * @brief Time constant τ = −Ts / ln(a) [s]
     *
     * Returns 0 when @ref valid is false (avoids log of non-positive a).
     */
    [[nodiscard]] constexpr T time_constant() const {
        if (!valid()) {
            return T{0};
        }
        return -rls_.sample_time() / damp::log(rls_.state().theta(0));
    }

    /** @brief {K, τ} — the ParameterEstimator concept readout (physical units; zeros if !valid) */
    [[nodiscard]] constexpr ColVec<2, T> parameters() const { return ColVec<2, T>{gain(), time_constant()}; }

    /**
     * @brief Physical-plausibility gate: a successful design, an initialized RLS and a stable pole in (0, 1)
     *
     * This is not a PE certificate. Flat or non-exciting (u, y) can still leave
     * @c valid true with a weak prior after a lucky first sample — check
     * @ref confidence (and optionally an external PE monitor) before trusting K/τ.
     */
    [[nodiscard]] constexpr bool valid() const {
        constexpr T edge = static_cast<T>(1e-6);
        const T     a = rls_.state().theta(0);
        return design_ok_ && rls_.state().initialized && damp::isfinite(a) && a > edge && a < T{1} - edge;
    }

    /**
     * @brief Monotone excitation/convergence indicator in [0, 1): scale/(scale + covariance trace)
     *
     * Near 0 without PE (covariance stays large); rises only as the regressor
     * shrinks P. Heuristic gating score, not a calibrated probability.
     */
    [[nodiscard]] constexpr T confidence() const {
        if (!rls_.state().initialized) {
            return T{0};
        }
        const T trace = rls_.state().covariance(0, 0) + rls_.state().covariance(1, 1);
        return confidence_scale_ / (confidence_scale_ + trace);
    }

    /** @brief Latest one-step prediction residual (drives ParameterDriftMonitor) */
    [[nodiscard]] constexpr T residual() const { return rls_.state().residual; }

    /** @brief What the last update did: taken (or the first sample of a pair stored), or refused. */
    [[nodiscard]] constexpr UpdateStatus last_status() const { return last_status_; }

    /** @brief The RLS's memory τ and prior p₀ in force (design::RlsGains). */
    [[nodiscard]] constexpr design::RlsGains<T> gains() const { return rls_.gains(); }

    /**
     * @brief Retune the RLS's memory τ and prior p₀, as RLS::set_gains: false, nothing changed, for one it refuses.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_gains(const design::RlsGains<T>& g) { return rls_.set_gains(g); }

    /** @brief The box the RLS projects θ = (a, b) into (design::RlsLimits). */
    [[nodiscard]] constexpr design::RlsLimits<2, T> limits() const { return rls_.limits(); }

    /**
     * @brief Move the box on θ = (a, b), as RLS::set_limits: false, nothing changed, for one that is not a box.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_limits(const design::RlsLimits<2, T>& lim) { return rls_.set_limits(lim); }

    /** @brief Restart: the RLS from the design's θ₀ and p₀·I, and no sample stored. */
    constexpr void reset() {
        rls_.reset();
        u_prev_ = T{0};
        y_prev_ = T{0};
        has_prev_ = false;
        last_status_ = UpdateStatus::ok;
    }

private:
    /** @brief Keep an update's outcome for last_status(), and pass it on. */
    constexpr bool record(bool taken) {
        last_status_ = taken ? UpdateStatus::ok : UpdateStatus::refused;
        return taken;
    }

    RLS<2, T>    rls_{};
    T            confidence_scale_{static_cast<T>(1e-3)};
    T            u_prev_{};
    T            y_prev_{};
    bool         has_prev_{false};
    bool         design_ok_{false};              ///< Built from a successful design
    UpdateStatus last_status_{UpdateStatus::ok}; ///< What the last update did
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<typename T>
FirstOrderPlantEstimator(const design::FirstOrderPlantEstimatorResult<T>&) -> FirstOrderPlantEstimator<T>;

/**
 * @brief Residual-based drift detector: has the plant moved away from the model?
 *
 * Tracks the estimator's one-step prediction residual with two exponential
 * moving averages — a fast one (recent behaviour) and a slow one (the learned
 * baseline). drift_score() is their ratio: ≈1 while the model explains the
 * data, rising when the plant changes faster than the estimator has adapted.
 * drift_detected() fires when the score crosses the threshold after the
 * baseline has had time to form.
 *
 * Feed it the residual() of a parameter estimator (or a Kalman innovation)
 * every tick. Typical use: trigger a re-identification campaign or open an
 * AdaptationGate review when it fires.
 */
template<typename T = float>
    requires damp::is_floating_point_v<T>
class ParameterDriftMonitor {
public:
    constexpr ParameterDriftMonitor() = default;

    /**
     * Outside 0 < slow_alpha < fast_alpha ≤ 1, threshold > 0 the monitor is inert: update() returns
     * false and tracks nothing (and a constant-evaluated construction does not compile).
     *
     * @param fast_alpha  EWMA weight of the recent-residual tracker (e.g. 0.05)
     * @param slow_alpha  EWMA weight of the baseline tracker (e.g. 0.002; must be < fast_alpha)
     * @param threshold   drift_score() level that flags drift (e.g. 3)
     */
    constexpr ParameterDriftMonitor(T fast_alpha, T slow_alpha, T threshold)
        : fast_alpha_(fast_alpha), slow_alpha_(slow_alpha), threshold_(threshold), valid_(T{0} < slow_alpha && slow_alpha < fast_alpha && fast_alpha <= T{1} && damp::finite_positive(threshold)), warmup_(valid_ ? warmup_samples(slow_alpha) : 0) {
        if (!valid_ && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(); // constant-evaluated: an invalid configuration does not compile
        }
    }

    /** @brief Feed one residual sample; returns drift_detected() after the update (false when inert) */
    constexpr bool update(T residual) {
        if (!valid_) {
            return false;
        }
        const T mag = damp::abs(residual);
        fast_ += fast_alpha_ * (mag - fast_);
        slow_ += slow_alpha_ * (mag - slow_);
        if (samples_ < warmup_) {
            ++samples_;
        }
        return drift_detected();
    }

    /** @brief Recent-to-baseline residual ratio (≈1 = model still explains the data) */
    [[nodiscard]] constexpr T drift_score() const {
        // Scale-invariant guard: a zero baseline with any recent residual reads
        // as a very large ratio, never a division by zero.
        if (!(fast_ > T{0})) {
            return T{0};
        }
        return fast_ / damp::max(slow_, eps<T>() * fast_);
    }

    /**
     * @brief True once the baseline exists (≥ 2/slow_alpha samples) and the score crosses the threshold
     *
     * drift_score() > threshold as a product, fast > threshold·max(slow, ε·fast): no division in
     * the tick that update() runs it on.
     */
    [[nodiscard]] constexpr bool drift_detected() const {
        return valid_ && samples_ >= warmup_ && (fast_ > T{0}) && (fast_ > threshold_ * damp::max(slow_, eps<T>() * fast_));
    }

    constexpr void reset() {
        fast_ = T{0};
        slow_ = T{0};
        samples_ = 0;
    }

private:
    /** @brief ⌈2/slow_alpha⌉ samples, capped below half the size_t range (no out-of-range float→int cast). */
    [[nodiscard]] static constexpr size_t warmup_samples(T slow_alpha) {
        constexpr size_t cap = damp::numeric_limits<size_t>::max() / 2;
        const T          n = T{2} / slow_alpha;
        return (n < static_cast<T>(cap)) ? static_cast<size_t>(n) : cap;
    }

    T      fast_alpha_{static_cast<T>(0.05)};
    T      slow_alpha_{static_cast<T>(0.002)};
    T      threshold_{static_cast<T>(3)};
    bool   valid_{true};
    size_t warmup_{1000}; ///< 2/slow_alpha for the default slow_alpha
    T      fast_{};
    T      slow_{};
    size_t samples_{0};
};

/**
 * @brief Gated-adaptation policy: decide whether a parameter update is safe to apply
 *
 * The seam between estimation and action. A proposed parameter set is allowed
 * through only when the estimator vouches for it (valid), the confidence
 * clears the configured floor, and the step from the last accepted set is
 * within the per-parameter bound (no confident-but-wild jumps into the
 * consumer). Accepted sets are remembered as the next comparison baseline.
 *
 * Continuous adaptation is this gate with a zero confidence floor and
 * unbounded steps; gated (commissioning-style) adaptation is the default
 * posture per decisions.md O2.
 */
template<size_t NPARAM, typename T = float>
    requires damp::is_floating_point_v<T>
class AdaptationGate {
public:
    /** @brief Outcome of one evaluation */
    struct Decision {
        T    confidence{};   ///< The confidence the decision was based on
        bool allow_update{}; ///< true: apply the proposed parameters
    };

    constexpr AdaptationGate() = default;

    /**
     * @param min_confidence  Confidence floor an update must clear (0 = always)
     * @param max_step        Per-parameter |Δ| bound vs. the last accepted set
     *                        (numeric_limits max sentinel = unbounded)
     */
    constexpr AdaptationGate(T min_confidence, const ColVec<NPARAM, T>& max_step)
        : min_confidence_(min_confidence), max_step_(max_step) {}

    /** @brief Evaluate a proposed parameter set; remembers it as baseline when allowed */
    constexpr Decision evaluate(bool estimator_valid, T confidence, const ColVec<NPARAM, T>& proposed) {
        Decision decision{confidence, false};
        if (!estimator_valid || confidence < min_confidence_) {
            return decision;
        }
        if (has_accepted_) {
            for (size_t i = 0; i < NPARAM; ++i) {
                if (damp::abs(proposed(i) - accepted_(i)) > max_step_(i)) {
                    return decision;
                }
            }
        }
        accepted_ = proposed;
        has_accepted_ = true;
        decision.allow_update = true;
        return decision;
    }

    /** @brief Last parameter set that passed the gate */
    [[nodiscard]] constexpr const ColVec<NPARAM, T>& accepted_parameters() const { return accepted_; }
    [[nodiscard]] constexpr bool                     has_accepted() const { return has_accepted_; }

    constexpr void reset() {
        accepted_ = ColVec<NPARAM, T>{};
        has_accepted_ = false;
    }

private:
    static constexpr ColVec<NPARAM, T> unbounded_steps() {
        ColVec<NPARAM, T> v{};
        for (size_t i = 0; i < NPARAM; ++i) {
            v(i) = damp::numeric_limits<T>::max();
        }
        return v;
    }

    T                 min_confidence_{T{0}};
    ColVec<NPARAM, T> max_step_ = unbounded_steps();
    ColVec<NPARAM, T> accepted_{};
    bool              has_accepted_{false};
};

} // namespace damp
