// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file concepts.hpp
 * @brief Names the shapes Damp's code expects: Dynamics and Measurement for a model's f and h, and the tick every controller, estimator, and signal source follows.
 *
 * First-principles roles, by signal signature (reference r, measurement y,
 * command u, state x — reference-first argument order everywhere):
 *
 * | Role                     | Per-tick shape                    | Examples                          |
 * |--------------------------|-----------------------------------|-----------------------------------|
 * | SisoController           | `u = step(r, y)`, `back_calculate(u_sat, u_ff)` | PID, ADRC, SMC, lead-lag, PR      |
 * | SisoLaw                  | SisoController + `limits()` (and `set_limits()` but on a `constexpr` design's Law), `track(u, r, y)`, `last_command()`, `valid()` | PID, PR, lead-lag, SMC, STSMC, ADRC, Smith, SwitchedController (tests/test_contract.cpp) |
 * | FeedbackRuntime          | `update(m)`, `predict()`, `back_calculate(u)` | LQR, LQI, LQG, LQGI, MPC (lifecycle) |
 * | FeedbackLaw              | FeedbackRuntime + `control(y_ref)`, `step(y_ref, m)`, `track(u, y_ref, m)` | LQI, LQGI, LQR/LQG/MPC with TrackedOutputs, LQG/MPC with a disturbance model |
 * | StateEstimator           | `x̂ = step(y, u)`, `state()`       | FixedGainObserver (fixed gain), KalmanFilter (recursive), MHE, ESO |
 * | RecursiveEstimator       | `valid()`, `last_status()`, `predict(u)`, `covariance()`, `reset(x0, P0)` | KalmanFilter, ExtendedKalmanFilter, UnscentedKalmanFilter (tests/test_contract.cpp) |
 * | SignalSource             | `u = step()`, `done()`            | Chirp, PRBS, StepTrain, Ramp, MultiSine, SteppedSine, Impulse, Step |
 * | ParameterEstimator       | `parameters()`, `valid()`,        | FirstOrderPlantEstimator          |
 * |                          | `confidence()`                    |                                   |
 *
 * Naming convention the concepts encode: estimators say `predict` (time update)
 * and `update` (measurement update), an LQ or MPC law says `control` for its command, and `step`
 * combines one runtime's per-tick calls into one tick. Every estimator's ticks return one thing
 * each: `predict` and `update` return nothing, and what the last update did is `last_status()`;
 * `step` returns the estimate it holds (x̂, q̂, θ̂, …), by const reference, a scalar by value. A
 * query for the model's output is not a time update and is named for what it returns
 * (`RLS::output(φ)`). A ClassicalDOB's `step` returns its command u − d̂, as a law's does. `step(y, u)` is the fused
 * estimator tick (time update + measurement update + readout), so generic code
 * cannot silently skip the prediction step; the explicit `predict`/`update`
 * split remains available for multirate use. A SISO law (PID, PR, lead-lag, SMC, ADRC, …) has
 * no split: `step(r, y)` is its whole tick. Sources and experiments say `step`.
 *
 * Every LQ and MPC runtime (LQR, LQI, LQG, LQGI, MPC) has the same
 * verbs. `update(m)` takes the measurement at sample k (the state itself without
 * a filter). `control(…)` takes only the references and returns u_k.
 * `step(…, m)` is predict, then update, then control. The low-latency ISR order
 * is update → control → write → back_calculate → predict: the trailing predict
 * is the next tick's time update. For a measured-state LQR, predict is empty, so
 * `step(x)` equals update then control. `back_calculate(u_sat, u_ff)` records the
 * input the plant received; without it the next predict assumes the last command
 * went out unchanged.
 *
 * Deliberately outside the taxonomy (documented, pinned by the conformance
 * tests in tests/test_concepts.cpp):
 * - Experiments (RelayAutotuner): controllers
 *   with a lifecycle and a product; they get a concept when a generic
 *   controller-switch consumer exists.
 * - EKF/UKF/ESKF: predict(u) and one update per reading (update(h, y, R),
 *   update_innovation(ν, H, R)), with no fused step(y, u): one filter fuses
 *   readings of several sizes, so there is no single y. The EKF and UKF are
 *   RecursiveEstimators all the same; the ESKF's predict takes the error transition.
 *
 * Nonlinear models have one shape, written once: Dynamics ẋ = f(x, u) and
 * Measurement y = h(x, u). The same objects drive design::linearize, the
 * ExtendedKalmanFilter, the UnscentedKalmanFilter, and the sim::simulate* plants.
 * A model may carry its own Jacobians (AnalyticDynamics, AnalyticMeasurement);
 * without them the consumers take central differences.
 *
 * Conformance is enforced by static_asserts in tests/test_concepts.cpp: any
 * runtime API drift becomes a compile error there.
 */

#include "damp/backend.hpp"
#include "damp/matrix/matrix.hpp"

namespace damp {

/**
 * @brief Scalar output-feedback controller: u = step(r, y), fixed rate.
 *
 * One call is one complete tick. Sample time comes from the design result the
 * runtime was built from, never a constructor or step() argument; this is the
 * common denominator that dt-baked laws can satisfy, so it is the concept contract.
 *
 * A 3-arg variable-rate step(r, y, dt) overload stays *outside* the concept
 * and is allowed only where the sample time enters the law in closed form at runtime
 * (PIDController::step(r, y, dt): `I += Ki*e*dt` with I the integral term, the filtered
 * derivative's coefficients from one reciprocal 1/(dt + Tf)), so a measured dt is exact and
 * cheap. Fixed-rate controllers bake Ts at design time (PIDController's step(r, y) at
 * design::pid's Ts, Kalman F/Q, LQG, PR) and must NOT expose a runtime Ts: that would be a lie
 * unless the coeffs are re-discretized every tick. Multirate = several blocks each storing their own fixed Ts, not
 * one block driven at two rates.
 *
 * `back_calculate(u_sat, u_ff)` reports the input the plant received after a clamp
 * downstream, and @p u_ff what was added to this law's command before it. Every law
 * has it, a no-op where nothing winds up (P, PD, SMC), so a composite (Cascade,
 * SwitchedController, SmithPredictor) passes a clamp on to the law it holds.
 */
template<typename C, typename T>
concept SisoController = damp::is_floating_point_v<T> && requires(C c, T r, T y, T u_sat, T u_ff) {
    { c.step(r, y) } -> damp::convertible_to<T>;
    c.back_calculate(u_sat, u_ff);
    c.reset();
};

/**
 * @brief A law whose limits are read with limits(): every law's, a `constexpr` design's
 *        Law<kRes, T>'s too, whose limits are constants of the type
 */
template<typename C>
concept ReadsLimits = requires(const C& held) { held.limits(); };

/**
 * @brief A law whose run-time limits are read with limits() and set with set_limits(lim)
 *
 * set_limits refuses limits that are not a box (an end NaN or ±Inf, a lower end above its upper
 * one): it returns false and changes nothing. A public limit member can't refuse, which is why every
 * law holds its limits behind the pair. A `constexpr` design's Law<kRes, T> reads them
 * and has no set_limits: its limits are constants of the type, as its gains are.
 */
template<typename C>
concept HoldsLimits = ReadsLimits<C> && requires(C c, const C& held) {
    { c.set_limits(held.limits()) } -> damp::convertible_to<bool>;
};

/**
 * @brief A SISO law that hands over without a bump: track(u, r, y) in place of step(r, y) while
 *        another source drives the plant, u the input it applies
 *
 * No mode flag: the law tracks for as long as the caller calls track, and the next step(r, y) at
 * that r and y starts from u. A law with nothing to preload keeps its memory current.
 */
template<typename C, typename T>
concept SisoTracking = requires(C c, T u, T r, T y) { c.track(u, r, y); };

/** @brief A law that reports the command its last tick returned: last_command(). */
template<typename C, typename T>
concept ReportsCommand = requires(const C& c) {
    { c.last_command() } -> damp::convertible_to<T>;
};

/** @brief A law that says whether it runs: valid() is false when it was built from a design it refuses. */
template<typename C>
concept ReportsValidity = requires(const C& c) {
    { c.valid() } -> damp::convertible_to<bool>;
};

/**
 * @brief The whole SISO runtime contract: a SisoController that reads its limits, tracks, reports
 *        its command, and says whether it runs
 *
 * Every spelling meets it: the runtime and a `constexpr` design's ::Tunable hold their limits too
 * (HoldsLimits), and its Law reads them as constants of the type. tests/test_contract.cpp checks
 * every SISO runtime against it, and lists each gap a law still has. Two runtimes are outside it,
 * checked there on the parts they have: ExtremumSeekingController, an optimizer with no reference,
 * tracks with track(u), and RepetitiveController, an add-on clamped with the law it adds to, holds
 * no limits.
 */
template<typename C, typename T>
concept SisoLaw = SisoController<C, T> && ReadsLimits<C> && SisoTracking<C, T> && ReportsCommand<C, T> && ReportsValidity<C>;

/**
 * @brief An estimator that reports what its last measurement update did: last_status()
 *
 * An UpdateStatus: taken, or refused with the estimate unchanged. It is the one place an update's
 * outcome is read: every update returns nothing, and a step(y, u) that ran one leaves it there too.
 */
template<typename E>
concept ReportsUpdateStatus = requires(const E& e) { e.last_status(); };

/**
 * @brief An estimator restarted from an estimate and its covariance: reset(x0, P0), the covariance
 *        checked as at construction (valid() false until one that is a covariance)
 */
template<typename E, size_t NX, typename T>
concept ResetsEstimate = requires(E e, const ColVec<NX, T>& x0, const Matrix<NX, NX, T>& P0) { e.reset(x0, P0); };

/**
 * @brief The recursive filter contract: KalmanFilter's surface
 *
 * The filter says whether it runs (valid(): false for a failed design, or a model, noise, or P₀
 * that cannot run, and an invalid filter changes nothing), reports its last update
 * (last_status()), carries its estimate and covariance (state(), covariance()), takes the input
 * applied now in its time update (predict(u)), and restarts with reset(x0, P0), or forgets the held
 * input and status with reset(). Its measurement update returns nothing, and last_status() says
 * whether the reading was taken; its shape is the filter's own (update(y) and update(y, C, R) on KalmanFilter, update(h, y, R)
 * with a Measurement h on the EKF and UKF), so tests/test_contract.cpp checks it per filter.
 *
 * KalmanFilter, ExtendedKalmanFilter, and UnscentedKalmanFilter are on it. The error-state
 * filters share its valid(), last_status(), covariance, and reset(δx₀, P₀), with a predict that
 * takes the error transition F and the step's dt; tests/test_contract.cpp lists each estimator and its gaps.
 */
template<typename E, size_t NX, size_t NU, typename T>
concept RecursiveEstimator = ReportsValidity<E> && ReportsUpdateStatus<E> && ResetsEstimate<E, NX, T> && requires(E e, const E& ce, const ColVec<NU, T>& u) {
    { ce.state() } -> damp::convertible_to<ColVec<NX, T>>;
    { ce.covariance() } -> damp::convertible_to<Matrix<NX, NX, T>>;
    requires damp::is_same_v<decltype(e.predict(u)), void>;
    e.reset();
};

/**
 * @brief Shared lifecycle of an LQ or MPC runtime: measurement, time update, applied input.
 *
 * This is the state-management surface, not the full law. control() and step() take different
 * references per design (none for a regulator, y_ref for tracking / integral / MPC), so they are
 * FeedbackLaw. NM is the measurement: y with a filter, x without one.
 *
 * Discrete-time index: m is the reading at sample k. predict() uses the input the plant
 * held over [k−1, k). The low-latency order update → control → write → back_calculate →
 * predict is the same cycle with the time update at the end of the ISR.
 */
template<typename C, size_t NU, size_t NM, typename T>
concept FeedbackRuntime = requires(C c, const ColVec<NM, T>& m, const ColVec<NU, T>& u) {
    c.update(m);
    c.predict();
    c.back_calculate(u);
    c.reset();
};

/**
 * @brief An LQ or MPC law that holds outputs at y_ref: control(y_ref), step(y_ref, m), and track(u, y_ref, m) in
 *        place of step while another source drives the plant (u the input applied).
 *
 * LQI, LQGI, LQR/LQG/MPC with TrackedOutputs, and LQG/MPC with a disturbance model. A regulator
 * (LQR/LQG/MPC with no tracked outputs or disturbance model) is FeedbackRuntime only: control(),
 * step(m), track(u, m).
 */
template<typename C, size_t NU, size_t NR, size_t NM, typename T>
concept FeedbackLaw = FeedbackRuntime<C, NU, NM, T> && requires(C c, const ColVec<NU, T>& u, const ColVec<NR, T>& y_ref, const ColVec<NM, T>& m) {
    requires damp::is_same_v<decltype(c.control(y_ref)), damp::conditional_t<NU == 1, T, ColVec<NU, T>>>; // the command: a number with one input
    requires damp::is_same_v<decltype(c.step(y_ref, m)), damp::conditional_t<NU == 1, T, ColVec<NU, T>>>;
    c.track(u, y_ref, m);
};

/**
 * @brief State estimator: x̂ = step(y, u) — the fused per-tick form.
 *
 * step() runs the complete filter tick (time update with the applied input
 * u, measurement update with y) and returns the estimate, x̂ in the units the readings and inputs
 * are in; state() reads it back without advancing. About an operating point y, u, and x̂ are
 * absolute: the deviations an estimator works in are inside it.
 *
 * The estimate is a ColVec, by const reference where the estimator holds it as it reports it, and
 * by value where it stores a deviation (about an operating point, or from a disturbance anchor)
 * and forms the estimate on the call.
 */
template<typename E, size_t NX, size_t NU, size_t NY, typename T>
concept StateEstimator = requires(E e, const ColVec<NY, T>& y, const ColVec<NU, T>& u) {
    requires damp::is_same_v<decltype(e.step(y, u)), const ColVec<NX, T>&> || damp::is_same_v<decltype(e.step(y, u)), ColVec<NX, T>>;
    { e.state() } -> damp::convertible_to<ColVec<NX, T>>;
    e.reset();
};

/**
 * @brief Self-clocked signal source: u = step(), finished when done().
 *
 * The excitation generators' shape; also the natural fit for trajectory
 * playback and test stimuli.
 */
template<typename S, typename T>
concept SignalSource = damp::is_floating_point_v<T> && requires(S s) {
    { s.step() } -> damp::convertible_to<T>;
    { s.done() } -> damp::convertible_to<bool>;
    s.reset();
};

/**
 * @brief Online grey-box parameter estimator: physical parameters + gating.
 *
 * parameters() reports the identified physical quantities (gains, time
 * constants, inertias — physical units, not regression coefficients);
 * valid() is the physical-plausibility acceptance check; confidence() a
 * monotone excitation/convergence indicator in [0, 1] for adaptation gating.
 */
template<typename E, size_t NPARAM, typename T>
concept ParameterEstimator = damp::is_floating_point_v<T> && requires(E e) {
    { e.parameters() } -> damp::convertible_to<ColVec<NPARAM, T>>;
    { e.valid() } -> damp::convertible_to<bool>;
    { e.confidence() } -> damp::convertible_to<T>;
    e.reset();
};

/**
 * @brief Continuous-time nonlinear dynamics ẋ = f(x, u): a callable returning ẋ as a ColVec<NX, T>.
 *
 * A lambda, a function, or a struct with operator(). The same object is the model of
 * design::linearize (A and B at an operating point), of ExtendedKalmanFilter and
 * UnscentedKalmanFilter (each holds it, reads NX and NU from its call operator, and integrates
 * it over its sample time with one RK4 step) and the
 * plant of the continuous sim::simulate* functions. Time does not enter: a time-varying
 * model carries t as a state or captures it.
 *
 * A model may also provide its Jacobians through a member jacobian(x, u) returning
 * DynamicsJacobian {A = ∂f/∂x, B = ∂f/∂u} (AnalyticDynamics). Every consumer uses them when
 * present and central differences otherwise.
 *
 * @code
 * // Damped pendulum about the upright, θ from vertical: θ̈ = (g/l)·sin θ − c·θ̇ + b·u
 * struct Pendulum {
 *     double g_over_l = 9.81, c = 0.5, b = 1.0;
 *     ColVec<2> operator()(const ColVec<2>& x, const ColVec<1>& u) const {
 *         return {x[1], (g_over_l * damp::sin(x[0])) - (c * x[1]) + (b * u[0])};
 *     }
 *     DynamicsJacobian<2, 1> jacobian(const ColVec<2>& x, const ColVec<1>&) const { // optional
 *         return {.A = {{0.0, 1.0}, {g_over_l * damp::cos(x[0]), -c}}, .B = {{0.0}, {b}}};
 *     }
 * };
 * static_assert(AnalyticDynamics<Pendulum, 2, 1, double>);
 * @endcode
 */
template<typename F, size_t NX, size_t NU, typename T>
concept Dynamics = requires(const F& f, const ColVec<NX, T>& x, const ColVec<NU, T>& u) {
    { f(x, u) } -> damp::convertible_to<ColVec<NX, T>>;
};

/**
 * @brief Nonlinear measurement y = h(x, u): a callable returning y as a ColVec<NY, T>.
 *
 * The sensor model of design::linearize (C and D) and of the EKF and UKF measurement updates.
 * A model may provide its Jacobians through a member jacobian(x, u) returning
 * MeasurementJacobian {C = ∂h/∂x, D = ∂h/∂u} (AnalyticMeasurement); otherwise the consumers
 * take central differences.
 */
template<typename H, size_t NX, size_t NU, size_t NY, typename T>
concept Measurement = requires(const H& h, const ColVec<NX, T>& x, const ColVec<NU, T>& u) {
    { h(x, u) } -> damp::convertible_to<ColVec<NY, T>>;
};

/** @brief Analytic Jacobians of a Dynamics model at (x, u), returned by its jacobian(x, u). */
template<size_t NX, size_t NU, typename T = double>
struct DynamicsJacobian {
    Matrix<NX, NX, T> A{}; ///< ∂f/∂x
    Matrix<NX, NU, T> B{}; ///< ∂f/∂u
};

/** @brief Analytic Jacobians of a Measurement model at (x, u), returned by its jacobian(x, u). */
template<size_t NX, size_t NU, size_t NY, typename T = double>
struct MeasurementJacobian {
    Matrix<NY, NX, T> C{}; ///< ∂h/∂x
    Matrix<NY, NU, T> D{}; ///< ∂h/∂u
};

/**
 * @brief Dynamics that provide their own Jacobians: f.jacobian(x, u) → DynamicsJacobian.
 *
 * A model whose jacobian(x, u) returns anything else is a compile error in the consumers,
 * not a silent fall-back to central differences.
 */
template<typename F, size_t NX, size_t NU, typename T>
concept AnalyticDynamics = Dynamics<F, NX, NU, T> && requires(const F& f, const ColVec<NX, T>& x, const ColVec<NU, T>& u) {
    { f.jacobian(x, u) } -> damp::convertible_to<DynamicsJacobian<NX, NU, T>>;
};

namespace detail {

/** @brief A model that says it is discrete: a member sample_time(), the period of one step xₖ₊₁ = f(xₖ, uₖ). */
template<typename F>
concept declares_sample_time = requires(const F& f) { f.sample_time(); };

} // namespace detail

/**
 * @brief Discrete-time nonlinear dynamics xₖ₊₁ = f(xₖ, uₖ): a Dynamics whose member sample_time() gives
 *        the period of one step.
 *
 * The call is that of a Dynamics, and the member says which the model is. ExtendedKalmanFilter and
 * UnscentedKalmanFilter take such a model as it is, one evaluation per `predict`, with the period it gives
 * and a process noise that is a covariance per step. Its jacobian(x, u), if it has one, returns
 * DynamicsJacobian {A = ∂f/∂x, B = ∂f/∂u} of the step. design::linearize, design::trim, and the
 * sim::simulate* plants take a continuous model only, and refuse a discrete one at compile time. A lambda
 * gets the member from DiscreteModel: `DiscreteModel{f, kTs}`.
 */
template<typename F, size_t NX, size_t NU, typename T>
concept DiscreteDynamics = Dynamics<F, NX, NU, T> && requires(const F& f) {
    { f.sample_time() } -> damp::convertible_to<T>;
};

namespace detail {

/** @brief An R × C PatternMatrix of scalar T: what PatternMeasurement's jacobian(x, u) returns. */
template<typename M, size_t R, size_t C, typename T>
concept pattern_matrix_of = is_pattern_matrix<M> && damp::is_same_v<typename M::Scalar, T> && (M::NR == R) && (M::NC == C);

} // namespace detail

/**
 * @brief A Measurement whose jacobian(x, u) returns C = ∂h/∂x as an NY × NX PatternMatrix: zeros
 *        and ones known at compile time, the other entries computed at (x, u)
 *
 * The EKF's update then has no term for a zero and no multiply for a one. A consumer that needs
 * D = ∂h/∂u (design::linearize) takes it by central differences.
 */
template<typename H, size_t NX, size_t NU, size_t NY, typename T>
concept PatternMeasurement = Measurement<H, NX, NU, NY, T> && requires(const H& h, const ColVec<NX, T>& x, const ColVec<NU, T>& u) {
    requires detail::pattern_matrix_of<damp::remove_cvref_t<decltype(h.jacobian(x, u))>, NY, NX, T>;
};

/** @brief A Measurement that provides its own Jacobians: h.jacobian(x, u) → MeasurementJacobian. */
template<typename H, size_t NX, size_t NU, size_t NY, typename T>
concept AnalyticMeasurement = Measurement<H, NX, NU, NY, T> && requires(const H& h, const ColVec<NX, T>& x, const ColVec<NU, T>& u) {
    { h.jacobian(x, u) } -> damp::convertible_to<MeasurementJacobian<NX, NU, NY, T>>;
};

/**
 * @brief A Measurement that forms its own innovation: h.residual(y, y_hat) → the reading's y less the
 *        predicted y_hat, as a ColVec<NY, T>
 *
 * For a reading that wraps, a heading or a bearing, where y − ŷ near ±π is off by 2π. The
 * ExtendedKalmanFilter and UnscentedKalmanFilter updates take the innovation from it, and the UKF
 * takes the differences of its sigma points' images from it too. Without the member they subtract.
 *
 * @code
 * struct Bearing {
 *     constexpr ColVec<1, float> operator()(const ColVec<2, float>& x, const ColVec<1, float>&) const { return {damp::atan2(x[1], x[0])}; }
 *     constexpr ColVec<1, float> residual(const ColVec<1, float>& y, const ColVec<1, float>& y_hat) const { return {wrap_pi(y[0] - y_hat[0])}; }
 * };
 * @endcode
 */
template<typename H, size_t NY, typename T>
concept ResidualMeasurement = requires(const H& h, const ColVec<NY, T>& y) {
    { h.residual(y, y) } -> damp::convertible_to<ColVec<NY, T>>;
};

} // namespace damp
