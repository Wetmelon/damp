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
 * `Biquad::set_gains`, a controller re-synthesis). Gated updates are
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
 * //   K = estimator.steady_state_gain(); tau = estimator.time_constant();
 * // Mechanics map (example only, not a separate type): for J*w' + b*w = tau,
 * //   b = 1/K,  J = tau/K  (require K > 0).
 * @endcode
 *
 * @see examples/estimation/fo_plant_inertia/ for the J/b recipe
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/law_detail.hpp"
#include "damp/controllers/law.hpp" // IWYU pragma: export
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/estimation/rls.hpp"             // IWYU pragma: export
#include "damp/estimation/sqrt_covariance.hpp" // UpdateStatus
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"

namespace damp {

namespace design {

/**
 * @struct FirstOrderPlantEstimatorConfig
 * @brief Specifies the RLS memory, prior covariance, and confidence scaling for a first-order
 *        plant estimator; Ts is passed separately.
 *
 * Example: `design::first_order_plant_estimator({.memory = 2.0, .p0 = 1e4}, Ts)`.
 *
 * @tparam T Scalar type (deduced from memory when the type is named)
 */
template<typename T = double>
struct FirstOrderPlantEstimatorConfig {
    T                        memory{damp::numeric_limits<T>::max()}; ///< RLS memory time constant τ [s], > 0: each update weights the past by exp(−Ts/τ) (default max(): no forgetting)
    damp::type_identity_t<T> p0{static_cast<T>(100)};                ///< RLS initial covariance scale in P₀ = p₀·I, > 0 (large = weak prior; default 100)
    damp::type_identity_t<T> confidence_scale{static_cast<T>(1e-3)}; ///< Covariance trace at which confidence() equals 0.5, > 0 (default 1e-3)
};

/**
 * @brief Design result for a first-order plant estimator: its RLS on y[k] = a·y[k−1] + b·u[k−1], its
 *        confidence scale, and whether and why it failed.
 */
template<typename T = double>
struct [[nodiscard]] FirstOrderPlantEstimatorResult {
    RLSResult<2, T> rls{};                                   ///< Two-parameter RLS design on θ = (a, b) at sample period Ts
    T               confidence_scale{static_cast<T>(1e-3)};  ///< Covariance trace at which confidence() equals 0.5
    bool            success{false};                          ///< True when status == DesignStatus::ok
    DesignStatus    status{DesignStatus::invalid_parameter}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar; refused as its RLS's is (RLSResult::as). */
    template<typename U>
    [[nodiscard]] constexpr FirstOrderPlantEstimatorResult<damp::remove_const_t<U>> as() const {
        static_assert(detail::member_count<FirstOrderPlantEstimatorResult> == 4, "FirstOrderPlantEstimatorResult: a member added here needs a line in as<U>()");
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
 * `valid()` is true and `confidence()` is above your threshold.
 *
 * The design is `design::rls<2>` on `θ = (a, b)`, with the config's memory and prior covariance,
 * and the covariance trace at which `confidence()` reads 0.5. The plant must be excited to be
 * identified. A constant input at steady state carries no information, so the covariance stays
 * large and `confidence()` stays low.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * // First-order plant (e.g., velocity axis: tau*omega' + omega = K*tau_em), at 1 kHz, 2 s memory:
 * constexpr auto kEst = design::first_order_plant_estimator({.memory = 2.0, .p0 = 1e4}, kTs);
 * static constinit FirstOrderPlantEstimator estimator{kEst.as<float>()}; // FirstOrderPlantEstimator<float>
 * // each tick: estimator.update(y, u);
 * @endcode
 *
 * @param config RLS memory, prior covariance scale, and confidence scale.
 * @param Ts Sample period [s], finite and positive.
 * @param opts Trailing options, in any order, at most one of each kind, applied to θ = (a, b).
 * @return Design result (@ref FirstOrderPlantEstimatorResult) holding the two-parameter RLS design and confidence scale.
 *
 * @par Options
 * - `ParameterLimits`: the box on `θ = (a, b)`, as in `design::rls`. Use it to keep the discrete
 *   pole `a` inside (0, 1), for example.
 * - `InitialEstimate`: the estimate `θ = (a, b)` starts from, as in `design::rls`. From a nameplate
 *   τ₀ and K₀, give a = e^{−Ts/τ₀} and b = K₀·(1 − a).
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: `design::rls` refuses the tuning or an option (`memory` or `p0` is out of
 *   its domain, `ParameterLimits` is not a box, or an `InitialEstimate` entry is not finite), or
 *   `confidence_scale` is not finite and positive.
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
    const auto rls = detail::rls_design<2>(RLSGains<T>{config.memory, config.p0}, Ts, opts...);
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

namespace detail {

/** @brief A FirstOrderPlantEstimator's own tuning, beside its RLS's: the member it holds, or the constant of a `constexpr` design's Law<kRes, T>. */
template<typename T, bool Checked = false>
struct PlantEstimatorGainSet {
    static constexpr bool checked = Checked; ///< A `constexpr` design's, checked where its Law is declared

    T confidence_scale{static_cast<T>(1e-3)}; ///< The covariance trace at which confidence() reads 0.5
};

} // namespace detail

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
 * carries no information, so the covariance stays large and confidence() stays
 * low. Pair with a PRBS or chirp from estimation/excitation.hpp during
 * commissioning.
 *
 * A failed design does not compile when constant-evaluated; at run time valid() is false and
 * every update is refused. gains()/set_gains() and limits()/set_limits() are its RLS's, on
 * θ = (a, b).
 *
 * @see design::first_order_plant_estimator, ParameterEstimator (concepts.hpp)
 * @tparam Gains Where the gains live: void, the default, for members, or the constants of a `constexpr`
 *               design's Law<kRes, T> (detail::ConstantGainSet)
 */
template<typename T = float, typename Gains = void>
    requires damp::is_floating_point_v<T>
class FirstOrderPlantEstimator {
    using Store = detail::gain_store_t<Gains, detail::PlantEstimatorGainSet<T>>; ///< The tuning's storage
    using Estimator = Store::template sub<0, RLS<2, T>>;                         ///< The RLS on θ = (a, b), on the same spelling
    static constexpr bool kHeld = !Store::constant;                              ///< The gains are members: set_gains and set_limits change them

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
        : rls_(design.success ? Estimator{design.rls} : Estimator{}), design_ok_(detail::design_runs(design.success, design.status, damp::finite_positive(design.confidence_scale))) {
        if constexpr (kHeld) {
            k_.set.confidence_scale = design.confidence_scale;
        }
    }

    /**
     * @brief Feed one sample pair: the measurement and the input applied this tick
     *
     * @param y Output measured this tick
     * @param u Input applied this tick
     *
     * Refused (last_status()) on a failed design, a y or u that is not finite (the pair is dropped,
     * and the next one starts a new regression pair), or the RLS's refusal.
     */
    constexpr void update(T y, T u) {
        if (!design_ok_ || !damp::isfinite(y) || !damp::isfinite(u)) {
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

    /** @brief Discrete pole estimate a (y_k = a·y_{k-1} + b·u_{k-1}); raw RLS theta, not PE-gated */
    [[nodiscard]] constexpr T pole() const { return rls_.state().theta(0); }

    /**
     * @brief Steady-state gain K = b / (1 − a) of the plant [output units per input unit]: a
     *        parameter estimate, not a gain of the estimator's (that is gains())
     *
     * Returns 0 when @ref valid is false (avoids /0 or non-physical K from a
     * pole at 1 or a non-initialized RLS). Callers must still gate on
     * @ref valid and @ref confidence before deploying K.
     */
    [[nodiscard]] constexpr T steady_state_gain() const {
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
    [[nodiscard]] constexpr ColVec<2, T> parameters() const { return ColVec<2, T>{steady_state_gain(), time_constant()}; }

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
        return k_->confidence_scale / (k_->confidence_scale + trace);
    }

    /** @brief Latest one-step prediction residual (drives ParameterDriftMonitor) */
    [[nodiscard]] constexpr T residual() const { return rls_.state().residual; }

    /** @brief What the last update did: taken (or the first sample of a pair stored), or refused. */
    [[nodiscard]] constexpr UpdateStatus last_status() const { return last_status_; }

    /** @brief The RLS's memory τ and prior p₀ in force (design::RLSGains). */
    [[nodiscard]] constexpr design::RLSGains<T> gains() const { return rls_.gains(); }

    /**
     * @brief Retune the RLS's memory τ and prior p₀, as RLS::set_gains: false, nothing changed, for one it refuses.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_gains(const design::RLSGains<T>& g)
        requires kHeld
    {
        return rls_.set_gains(g);
    }

    /**
     * @brief Install another design, in any scalar: its RLS's, as RLS::set_gains(res), and its confidence scale
     *
     * The estimate, its covariance, the box and the sample stored stay. It starts an estimator that has
     * no design, as one built from it.
     * @return false, nothing changed, for a failed design, one for another sample time, or one this
     *         scalar cannot hold
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename U>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::FirstOrderPlantEstimatorResult<U>& result) {
        const auto design = result.template as<T>();
        if (!design.success || !damp::finite_positive(design.confidence_scale) || !rls_.set_gains(design.rls)) {
            return false;
        }
        k_.set.confidence_scale = design.confidence_scale;
        design_ok_ = true;
        return true;
    }

    /** @brief The box the RLS projects θ = (a, b) into (design::RLSLimits). */
    [[nodiscard]] constexpr design::RLSLimits<2, T> limits() const { return rls_.limits(); }

    /**
     * @brief Move the box on θ = (a, b), as RLS::set_limits: false, nothing changed, for one that is not a box.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_limits(const design::RLSLimits<2, T>& lim)
        requires kHeld
    {
        return rls_.set_limits(lim);
    }

    /** @brief Restart: the RLS from the design's θ₀ and p₀·I, and no sample stored. */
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

    [[no_unique_address]] Store                                 k_{};   ///< The confidence scale: a member, or no storage on a `constexpr` design's Law<kRes, T>
    Estimator                                                   rls_{}; ///< The RLS on θ = (a, b)
    T                                                           u_prev_{};
    T                                                           y_prev_{};
    bool                                                        has_prev_{false};
    [[no_unique_address]] detail::Validity<Store::Set::checked> design_ok_{false};              ///< Built from a successful design; always true, in no storage, on a `constexpr` design's Law and ::Tunable
    UpdateStatus                                                last_status_{UpdateStatus::ok}; ///< What the last update did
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
    T                        fast_time{};                  ///< Fast averaging time constant for recent residuals [s], finite and > 0
    damp::type_identity_t<T> slow_time{};                  ///< Slow averaging time constant for the baseline [s], finite and > fast_time
    damp::type_identity_t<T> threshold{static_cast<T>(3)}; ///< drift_score() above which drift is flagged, finite and > 0 (default 3)

    /** @brief The same tuning in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr ParameterDriftMonitorSpec<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Design result for a residual drift monitor: its tuning, the per-sample weights of its two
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

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr ParameterDriftMonitorResult<U> as() const {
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
[[nodiscard]] constexpr ParameterDriftMonitorResult<T> parameter_drift_monitor(const ParameterDriftMonitorSpec<T>& spec, T Ts, const Opts&... opts) {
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

} // namespace design

namespace detail {

/** @brief A ParameterDriftMonitor's gains and their weights at T_s: the members it holds, or the constants of a `constexpr` design's Law<kRes, T>. */
template<typename T, bool Checked = false>
struct DriftMonitorGainSet {
    static constexpr bool checked = Checked; ///< A `constexpr` design's, checked where its Law is declared: valid() is true

    design::ParameterDriftMonitorSpec<T> gains{}; ///< The time constants and the threshold
    DriftMonitorRates<T>                 rates{}; ///< Their per-sample weights and the warm-up
    T                                    Ts{};    ///< [s] The design's period, for set_gains
};

} // namespace detail

/**
 * @brief Residual-based drift detector, from design::parameter_drift_monitor: has the plant moved
 *        away from the model?
 *
 * Tracks the magnitude of an estimator's one-step prediction residual with two exponential moving
 * averages, a fast one (recent behavior) and a slow one (the learned baseline), each weighting a
 * new residual by @f$1 - e^{-T_s/\tau}@f$. drift_score() is their ratio: about 1 while the model
 * explains the data, rising when the plant changes faster than the estimator has adapted.
 * drift_detected() is true when the score passes the threshold after the baseline has had two
 * slow time constants to form.
 *
 * Feed it the residual() of a parameter estimator (or a Kalman innovation) every tick. Typical
 * use: trigger a re-identification campaign or open an AdaptationGate review when it fires.
 *
 * A failed design does not compile when constant-evaluated; at run time valid() is false and every
 * update is refused. A residual that is not finite is refused too (last_status()), the averages
 * left as they were.
 * @tparam Gains Where the gains live: void, the default, for members, or the constants of a `constexpr`
 *               design's Law<kRes, T> (detail::ConstantGainSet)
 */
template<typename T = float, typename Gains = void>
    requires damp::is_floating_point_v<T>
class ParameterDriftMonitor {
    using Store = detail::gain_store_t<Gains, detail::DriftMonitorGainSet<T>>; ///< The gains' storage
    static constexpr bool kHeld = !Store::constant;                            ///< The gains are members: set_gains changes them

public:
    /** @brief A monitor with no design to run: not valid() until it is assigned one. */
    constexpr ParameterDriftMonitor() = default;

    /** @brief From a design result in another scalar: converts it with .as\<T\>() and builds from that. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr ParameterDriftMonitor(const design::ParameterDriftMonitorResult<U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : ParameterDriftMonitor(result.template as<T>()) {}

    /** @brief From its design. */
    constexpr ParameterDriftMonitor(const design::ParameterDriftMonitorResult<T>& design) // NOLINT(google-explicit-constructor): assign-from-design
        : valid_(detail::design_runs(design.success, design.status, detail::drift_monitor_rates(design.gains, design.Ts).has_value())) {
        if constexpr (kHeld) {
            k_.set.gains = design.gains;
            k_.set.rates = {.fast = design.fast_weight, .slow = design.slow_weight, .warmup = design.warmup};
            k_.set.Ts = design.Ts;
        }
    }

    /** @brief Feed one residual sample: refused (last_status()), nothing changed, on a monitor that is not valid() or a residual that is not finite. drift_detected() reads the outcome. */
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
     * @brief True once the baseline exists (two slow time constants of samples) and the score
     *        passes the threshold
     *
     * drift_score() > threshold as a product, fast > threshold·max(slow, ε·fast): no division.
     */
    [[nodiscard]] constexpr bool drift_detected() const {
        return valid_ && samples_ >= k_->rates.warmup && (fast_ > T{0}) && (fast_ > k_->gains.threshold * damp::max(slow_, eps<T>() * fast_));
    }

    /** @brief The time constants and the threshold it runs. */
    [[nodiscard]] constexpr design::ParameterDriftMonitorSpec<T> gains() const { return k_->gains; }

    /**
     * @brief Retune the time constants and the threshold: the two weights and the warm-up recomputed
     *        at the design's Ts, the averages and the samples taken kept
     * @return false, nothing changed, on a monitor that is not valid() or for a tuning
     *         design::parameter_drift_monitor would refuse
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
     * @brief Install another design, in any scalar: the time constants and the threshold
     *
     * The averages and the samples taken stay. It starts a runtime that is not valid(), as one built from the design.
     * @return false, nothing changed, for a failed design, one for another sample_time(), or one this scalar cannot hold
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename U>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::ParameterDriftMonitorResult<U>& result) {
        return detail::install_redesign(*this, result.template as<T>());
    }

    /** @brief [s] The period between updates the design was made for. */
    [[nodiscard]] constexpr T sample_time() const { return k_->Ts; }

    /** @brief False when it was built from a failed design (or default-constructed). */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /** @brief What the last update did: taken, or refused (a monitor that is not valid(), a residual that is not finite). */
    [[nodiscard]] constexpr UpdateStatus last_status() const { return last_status_; }

    /** @brief Clear both averages and the warm-up, and forget the last status. */
    constexpr void reset() {
        fast_ = T{0};
        slow_ = T{0};
        samples_ = 0;
        last_status_ = UpdateStatus::ok;
    }

private:
    [[no_unique_address]] Store                                 k_{};                           ///< The gains, their weights and the design's period: members, or no storage on a `constexpr` design's Law<kRes, T>
    T                                                           fast_{};                        ///< The recent average of |r|
    T                                                           slow_{};                        ///< The baseline average of |r|
    size_t                                                      samples_{0};                    ///< Samples taken, up to the warm-up
    UpdateStatus                                                last_status_{UpdateStatus::ok}; ///< What the last update did
    [[no_unique_address]] detail::Validity<Store::Set::checked> valid_{false};                  ///< Built from a successful design; always true, in no storage, on a `constexpr` design's Law and ::Tunable
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<typename T>
ParameterDriftMonitor(const design::ParameterDriftMonitorResult<T>&) -> ParameterDriftMonitor<T>;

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
 * posture.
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

namespace detail {

/** @brief design::first_order_plant_estimator's deploys as FirstOrderPlantEstimator, its RLS (the part) as design::rls's own. */
template<typename U>
struct law_family<design::FirstOrderPlantEstimatorResult<U>> : gain_set_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = FirstOrderPlantEstimator<T, Gains>; ///< The runtime on a gain store
    /** @brief The design's set. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        using Set = PlantEstimatorGainSet<T, true>;
        const T scale = static_cast<T>(Res.confidence_scale);
        return damp::finite_positive(scale) ? damp::optional<Set>{Set{.confidence_scale = scale}} : damp::nullopt;
    }
    /** @brief The RLS's design. */
    template<size_t I>
        requires(I == 0)
    [[nodiscard]] static constexpr auto part(const design::FirstOrderPlantEstimatorResult<U>& res) { return res.rls; }
};

/** @brief design::parameter_drift_monitor's deploys as ParameterDriftMonitor; ::Tunable's set_gains retunes its times and threshold, its averages kept. */
template<typename U>
struct law_family<design::ParameterDriftMonitorResult<U>> : gain_set_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = ParameterDriftMonitor<T, Gains>; ///< The runtime on a gain store
    /** @brief The design's set. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        using Set = DriftMonitorGainSet<T, true>;
        const auto gains = Res.gains.template as<T>();
        const T    Ts = static_cast<T>(Res.Ts);
        const auto rates = drift_monitor_rates(gains, Ts);
        return rates ? damp::optional<Set>{Set{.gains = gains, .rates = *rates, .Ts = Ts}} : damp::nullopt;
    }
};

} // namespace detail

} // namespace damp
