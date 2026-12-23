// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file ekf.hpp
 * @brief Extended Kalman filter on a continuous nonlinear model
 *
 * The model is the continuous Dynamics ẋ = f(x, u) of model_concepts.hpp, a struct or a captureless
 * lambda: the same object design::linearize and the sim::simulate* plants take. The filter is
 * built from it, its sample time, and its process noise, a design::KalmanNoise whose density the
 * filter integrates over each step: `ExtendedKalmanFilter ekf{f, kTs, {.Q = Qc}}`. Each
 * reading comes with its Measurement y = h(x, u) and its R. The filter integrates f over its
 * sample time with one RK4 step and linearizes f and h with the jacobian(x, u) the model
 * provides, or by central differences when it has none. A discrete model xₖ₊₁ = f(xₖ, uₖ),
 * marked by its sample_time() (DiscreteDynamics, DiscreteModel), is stepped as it is:
 * `ExtendedKalmanFilter ekf{DiscreteModel{f, kTs}, {.Q = Qd}}`.
 *
 * @see "Optimal State Estimation" (Simon, 2006), §13.2.3
 */

#include "damp/backend.hpp"
#include "damp/estimation/detail/continuous_noise.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/innovation_gate.hpp" // IWYU pragma: export
#include "damp/estimation/kalman_filter.hpp"   // IWYU pragma: export
#include "damp/estimation/update_status.hpp"   // IWYU pragma: export
#include "damp/matrix/matrix.hpp"
#include "damp/systems/dynamics.hpp"
#include "damp/systems/model_concepts.hpp"

namespace damp {

/**
 * @brief Runs an extended Kalman filter, which estimates the state of a nonlinear model by linearizing it
 *        at the estimate.
 *
 * The filter holds the continuous model ẋ = f(x, u), its sample time, and its process noise. Each tick calls
 * `predict(u)` with the input the plant holds over the coming period, and `update(h, y, R)` for each reading,
 * with the function h(x, u) that predicts it. Readings can have any size, and arrive in any order and at any
 * rate. Where the nonlinearity is strong, UnscentedKalmanFilter takes the same model without a Jacobian. For
 * a linear model, use KalmanFilter.
 *
 * @code
 * // a damped pendulum, θ from the upright: θ̈ = (g/l)·sin θ − c·θ̇ + u
 * struct Pendulum {
 *     float g_over_l = 9.81F, c = 0.5F;
 *     constexpr ColVec<2, float> operator()(const ColVec<2, float>& x, const ColVec<1, float>& u) const {
 *         return {x[1], (g_over_l * damp::sin(x[0])) - (c * x[1]) + u[0]};
 *     }
 *     // optional
 *     constexpr DynamicsJacobian<2, 1, float> jacobian(const ColVec<2, float>& x, const ColVec<1, float>&) const {
 *         return {.A = {{0.0F, 1.0F}, {g_over_l * damp::cos(x[0]), -c}}, .B = {{0.0F}, {1.0F}}};
 *     }
 * };
 * // the encoder reads the angle
 * constexpr auto angle = [](const ColVec<2, float>& x, const ColVec<1, float>&) { return ColVec{x[0]}; };
 *
 * constexpr float  kTs = 0.01F;
 * constexpr Matrix kQc{{0.0F, 0.0F}, {0.0F, 0.1F}}; // a density on θ̈ [(rad/s²)²·s]
 * constexpr ColVec kX0{0.1F, 0.0F};                 // the estimate it starts from
 * constexpr Matrix kP0{{0.01F, 0.0F}, {0.0F, 0.1F}}; // and its covariance
 * static constinit ExtendedKalmanFilter ekf{Pendulum{}, kTs, {.Q = kQc}, kX0, kP0};
 *
 * // Each tick: the encoder's angle, a law on the estimate, then the prediction with its command
 * float tick(float theta) {
 *     ekf.update(angle, ColVec{theta}, 1e-6F); // the reading, what predicts it, and its variance
 *     const float u = (-20.0F * ekf.state()[0]) - (5.0F * ekf.state()[1]);
 *     ekf.predict(ColVec{u}); // to the next sample, with the input applied now
 *     return u;
 * }
 * @endcode
 *
 * @par Passing a model
 * The model f is a callable that takes the state, a `ColVec<NX, T>`, and the input, a `ColVec<NU, T>`, and
 * returns ẋ as a `ColVec<NX, T>`. It is a lambda without a capture, or a struct with a call operator, whose
 * members can hold the parameters. The filter reads NX, NU, and T from its signature. A function h that
 * predicts a reading takes the same two arguments and returns the reading as a `ColVec<NY, T>`. The u it
 * gets is that of the last `predict`.
 *
 * Either one can give its Jacobians in a member `jacobian(x, u)`. That of the model returns a
 * `DynamicsJacobian<NX, NU, T>` with A = ∂f/∂x and B = ∂f/∂u, and that of a reading a
 * `MeasurementJacobian<NX, NU, NY, T>` with C = ∂h/∂x and D = ∂h/∂u. The filter reads A and C. A reading's
 * can also return C alone as a PatternMatrix, whose zeros then cost nothing. Without the member, the filter
 * takes central differences, with a step of ∛ε·max(|xᵢ|, 1) on state i. A state much smaller than 1 is then
 * stepped by more than its own size, above all in float, where ∛ε is about 5·10⁻³. Scale such a state to
 * order 1, or give the Jacobian.
 *
 * A reading that wraps, a heading or a bearing, gives a member `residual(y, y_hat)` that returns y less ŷ
 * the short way round (ResidualMeasurement), and the update forms its innovation with it:
 * `ColVec{wrap_pi(y[0] - y_hat[0])}`. Without it, y − ŷ near ±π is off by 2π and pulls the estimate the
 * wrong way round.
 *
 * @par Process noise
 * The noise is a KalmanNoise whose Q is a density on ẋ, NX × NX, as `design::kalman` takes one on a
 * continuous plant, so the same Q means the same at any sample time. It has no R, as each reading brings its
 * own: the covariance of that reading as the firmware gets it.
 *
 * @par Discrete model
 * A model xₖ₊₁ = f(xₖ, uₖ) that is discrete to begin with, such as a strapdown update on delta angles or
 * a model identified in discrete time, says so with a member `sample_time()` (DiscreteDynamics), or is wrapped
 * as `DiscreteModel{f, kTs}`. The filter is then built without a sample time, as the model gives it, and
 * `predict` evaluates f once: @f$\hat x \leftarrow f(\hat x, u)@f$ and @f$P \leftarrow F P F^\top + Q_d@f$, with
 * @f$F = \partial f/\partial x@f$ from the model's jacobian(x, u) or central differences. Q is then a covariance
 * per step, as `design::kalman` takes one on a discrete plant, and `process_noise_covariance()` returns it.
 *
 * @par Innovation, gating, and timing
 * `nis()` reads the normalized innovation squared of the last reading, νᵀ S⁻¹ ν with S its innovation
 * covariance, and `log_likelihood()` its Gaussian log-likelihood. An update given an InnovationGate,
 * `update(h, y, R, {.max_nis = 11.34F})`, rejects a reading whose NIS passes it (`rejected`, nothing changed),
 * for a GNSS or an encoder glitch. `predict(u, dt)` steps over a dt of its own, for readings that arrive with
 * their time stamps, and `set_process_noise(Q)` replaces Q at run time. `step(h, y, R, u)` is `predict(u)` and
 * one update, for a filter with one reading, and takes the gate last: `step(h, y, R, u, {.max_nis = 11.34F})`.
 *
 * @par Restart
 * `reset()` returns the filter to the estimate x0 and the covariance P0 it was constructed with, as
 * MATLAB®'s `reset` and the Reset port of Simulink®'s Kalman Filter block do, and forgets the last input,
 * status, and NIS. `reset(x0)` restarts it from another estimate with that P0, `reset(x0, P0)` with another
 * covariance too, and `set_state(x)` moves the estimate alone. Each returns false, with nothing changed, for a
 * value that is not finite or a P0 that is not a covariance.
 *
 * @par Refusals
 * An update is refused, with the estimate and the covariance unchanged, for a gate whose threshold is not
 * finite and positive, a reading or an h that is not
 * finite, an R that is not positive semidefinite, or a singular innovation covariance. `last_status()` says
 * so, and the filter runs on. An R with a zero variance is a perfect measurement.
 *
 * `valid()` is false for a filter whose Ts is not finite and positive, or whose Q or P₀ is not positive
 * semidefinite and finite. None of these compiles when constant-evaluated. It also becomes false when a
 * `predict` gives a state or a Jacobian that is not finite. The estimate then stays as it was, `predict`
 * changes nothing, and every update is refused, until a `reset()` or a `reset(x0, P0)`.
 *
 * @par Cost
 * `predict` evaluates f 4 times and its Jacobian once, or f 2·NX more times without one. On a discrete model,
 * it evaluates f once. An update evaluates h
 * once and its Jacobian once, or h 2·NX more times. The counts are fixed, so the worst-case time is bounded.
 *
 * @par Algorithm
 * The filter estimates the state of
 * @f[
 *   \dot x = f(x, u) + w, \qquad y_k = h(x_k, u_k) + v_k ,
 * @f]
 * with w white of density @f$Q_c@f$ and @f$v_k@f$ of covariance R, and u held over each sample time. `predict`
 * moves the estimate by one classical RK4 step of f. The covariance takes the Jacobian of that step with
 * @f$A = \partial f/\partial x@f$ held at its start: with @f$M = A T_s@f$,
 * @f[
 *   \Phi = I + M + \tfrac{1}{2}M^2 + \tfrac{1}{6}M^3 + \tfrac{1}{24}M^4 , \qquad
 *   P \leftarrow \Phi\,\bigl(P + \tfrac{T_s}{2} Q_c\bigr)\,\Phi^\top + \tfrac{T_s}{2} Q_c .
 * @f]
 * This leaves out the change of A over the step, a term of order @f$T_s^2@f$. The noise is integrated by the
 * trapezoidal rule, which differs from the exact integral by about @f$(\|A\| T_s)^2/12@f$ of it. An update
 * linearizes h at the estimate, with @f$C = \partial h/\partial x@f$:
 * @f[
 *   K = P C^\top (C P C^\top + R)^{-1}, \qquad
 *   \hat x \leftarrow \hat x + K\,\bigl(y - h(\hat x, u)\bigr), \qquad
 *   P \leftarrow (I - K C) P .
 * @f]
 * As in KalmanFilter, the filter holds the triangular factor S of the covariance, @f$P = S S^\top@f$, so a
 * prior far wider than a reading's noise holds in float. `predict` updates it by Householder reflections and
 * an update by Carlson's triangular form, one row of the whitened reading at a time.
 *
 * @see "Optimal State Estimation" (Simon, 2006), §13.2.3 (discrete-time EKF) and §8.1
 *      (discrete-time and continuous-time white noise)
 * @see "Solving Ordinary Differential Equations II" (Hairer & Wanner, 1996), §IV.2 (RK4 stability function)
 * @see "Fast triangular formulation of the square root filter" (Carlson, 1973), AIAA Journal 11(9)
 *
 * @tparam Model The model ẋ = f(x, u), or xₖ₊₁ = f(xₖ, uₖ) with a sample_time(): a struct with a call
 *               operator, or a lambda's type.
 * @tparam T     Scalar type (default: the model's).
 */
template<typename Model, typename T = detail::model_shape<Model>::scalar>
    requires detail::shaped_model<Model> && Dynamics<Model, detail::model_shape<Model>::states, detail::model_shape<Model>::inputs, T>
struct ExtendedKalmanFilter {
    static constexpr size_t NX = detail::model_shape<Model>::states;        ///< States
    static constexpr size_t NU = detail::model_shape<Model>::inputs;        ///< Inputs
    static constexpr bool   discrete = detail::declares_sample_time<Model>; ///< Whether the model is a step xₖ₊₁ = f(xₖ, uₖ) (DiscreteDynamics)

    using Noise = design::KalmanNoise<NX, 0, T>; ///< The process noise, NX × NX: a density on ẋ, or a covariance per step on a discrete model; no measurement (each reading brings its R)

private:
    // ---- members ------------------------------------------------------------------------

    Model                    model_{};                       ///< Dynamics ẋ = f(x, u), or xₖ₊₁ = f(xₖ, uₖ)
    ColVec<NX, T>            x_{};                           ///< Estimate
    Matrix<NX, NX, T>        S_{};                           ///< Lower-triangular factor of the estimate covariance, P = S Sᵀ
    Matrix<NX, NX, T>        Qc_{};                          ///< Process-noise density on ẋ, or covariance per step on a discrete model
    Matrix<NX, NX, T>        Gamma_{};                       ///< Γ, Γ Γᵀ = Q_c·Ts/2, or Q_d on a discrete model, lower triangular, factored once
    T                        Ts_{};                          ///< Sample time [s]
    UpdateStatus             last_status_{UpdateStatus::ok}; ///< What the last measurement update did
    detail::InnovationFit<T> fit_{};                         ///< The NIS and the spread of the last reading taken or rejected
    ColVec<NU, T>            u_{};                           ///< The input the last predict held, for the readings' h
    bool                     model_valid_{false};            ///< A Ts finite and positive and a density that factors
    bool                     covariance_valid_{true};        ///< P₀ factored, at construction or the last reset(x0, P0), and every predict since carried
    ColVec<NX, T>            x0_{};                          ///< The estimate it was constructed with, which reset() returns to
    Matrix<NX, NX, T>        S0_{};                          ///< The factor of the covariance it was constructed with, S₀ S₀ᵀ = P₀, which reset() returns to
    bool                     start_valid_{true};             ///< P₀ factored at construction: what valid() returns to on reset()

public:
    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs a filter with no model, which is not `valid()` until it is assigned one. */
    constexpr ExtendedKalmanFilter() = default;

    /**
     * @brief Constructs the filter from its model, its sample time, its process noise, and the initial estimate.
     *
     * A Ts that is not finite and positive, or a Q or a P0 that is not positive semidefinite and finite, does
     * not compile when constant-evaluated. At run time `valid()` is false and the filter changes nothing.
     *
     * @param model The model ẋ = f(x, u), a callable.
     * @param Ts    Sample time that `predict` integrates over [s], > 0.
     * @param noise The process noise, a KalmanNoise with Q alone: a density on ẋ, NX × NX, positive semidefinite.
     * @param x0    Initial estimate (default: 0).
     * @param P0    Initial covariance, positive semidefinite (default: the identity).
     */
    constexpr ExtendedKalmanFilter(
        const Model&             model,
        T                        Ts,
        const Noise&             noise,
        const ColVec<NX, T>&     x0 = ColVec<NX, T>{},
        const Matrix<NX, NX, T>& P0 = Matrix<NX, NX, T>::identity()
    )
        requires(!discrete)
        : model_(model),
          x_(x0),
          Qc_(noise.Q),
          Ts_(damp::finite_positive(Ts) ? Ts : T{0}),
          model_valid_(detail::continuous_filter_usable(Ts, noise.Q)) {
        if (model_valid_) {
            Gamma_ = detail::half_step_noise_factor(noise.Q, Ts);
        }
        start_at(P0);
    }

    /**
     * @brief Constructs the filter from a discrete model, its process noise, and the initial estimate.
     *
     * The sample time is the model's `sample_time()`. One that is not finite and positive, or a Q or a P0 that is
     * not positive semidefinite and finite, does not compile when constant-evaluated. At run time `valid()` is
     * false and the filter changes nothing.
     *
     * @param model The model xₖ₊₁ = f(xₖ, uₖ), a callable with a member sample_time().
     * @param noise The process noise, a KalmanNoise with Q alone: a covariance per step, NX × NX, positive semidefinite.
     * @param x0    Initial estimate (default: 0).
     * @param P0    Initial covariance, positive semidefinite (default: the identity).
     */
    constexpr ExtendedKalmanFilter(
        const Model&             model,
        const Noise&             noise,
        const ColVec<NX, T>&     x0 = ColVec<NX, T>{},
        const Matrix<NX, NX, T>& P0 = Matrix<NX, NX, T>::identity()
    )
        requires discrete
        : model_(model),
          x_(x0),
          Qc_(noise.Q),
          Ts_(damp::finite_positive(static_cast<T>(model.sample_time())) ? static_cast<T>(model.sample_time()) : T{0}),
          model_valid_(detail::continuous_filter_usable(static_cast<T>(model.sample_time()), noise.Q)) {
        if (model_valid_) {
            Gamma_ = detail::process_noise_factor(Matrix<NX, NX, T>::identity(), noise.Q);
        }
        start_at(P0);
    }

    /**
     * @brief Refuses a sample time beside a discrete model, which gives its own.
     */
    template<typename... Rest>
        requires discrete
    constexpr ExtendedKalmanFilter(const Model& /*model*/, T /*Ts*/, const Noise& /*noise*/, const Rest&... /*rest*/) {
        static_assert(!discrete, "A discrete model gives its own sample time: ExtendedKalmanFilter ekf{DiscreteModel{f, kTs}, {.Q = Qd}}, without Ts.");
    }

    /** @brief Refuses a process noise that is not NX × NX in the model's scalar. */
    template<typename... Rest>
        requires(!discrete)
    constexpr ExtendedKalmanFilter(const Model& /*model*/, T /*Ts*/, const detail::MisfitNoise<NX, T>& /*noise*/, const Rest&... /*rest*/) {
        detail::refuse_misfit_noise<detail::MisfitNoise<NX, T>, NX, T>();
    }

    /** @brief Refuses a process noise that is not NX × NX in the model's scalar. */
    template<typename... Rest>
        requires discrete
    constexpr ExtendedKalmanFilter(const Model& /*model*/, const detail::MisfitNoise<NX, T>& /*noise*/, const Rest&... /*rest*/) {
        detail::refuse_misfit_noise<detail::MisfitNoise<NX, T>, NX, T>();
    }

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Propagates the estimate and its covariance over one sample time with the input `u`.
     *
     * A filter that is not valid() changes nothing. When f or its Jacobian gives a value that is not finite,
     * the estimate and the covariance stay as they were, and `valid()` is false until a `reset()` or a `reset(x0, P0)`.
     *
     * @param u The input the plant holds over the period. The updates that follow pass it to h.
     */
    constexpr void predict(const ColVec<NU, T>& u) {
        if (!valid()) {
            return;
        }
        propagate(u, Ts_, Gamma_);
    }

    /**
     * @brief Propagates the estimate and its covariance over a step of `dt` with the input `u`: for a model
     *        ticked by events, by time-stamped messages, or by a timer with jitter.
     *
     * The step is the one `predict(u)` takes over Ts, with dt in its place: the process noise added is
     * Q_c·dt, from the factor of Q_c taken once. A dt that is not finite and positive changes nothing, and
     * neither does a filter that is not valid(). A dt far above Ts can leave RK4's region of stability on a
     * stiff model: split it.
     *
     * @param u  The input the plant holds over the step. The updates that follow pass it to h.
     * @param dt The step [s], > 0.
     */
    constexpr void predict(const ColVec<NU, T>& u, T dt)
        requires(!discrete)
    {
        if (!valid() || !damp::finite_positive(dt)) {
            return;
        }
        propagate(u, dt, detail::noise_factor_over(Gamma_, dt, Ts_));
    }

    /**
     * @brief Corrects the estimate with a reading of any size, given the function that predicts it.
     *
     * A refused reading changes nothing, and `last_status()` says so. The filter keeps no innovation, as
     * readings differ in size: it is y − h(x̂, u) at the estimate before the update, or h's residual(y, ŷ),
     * which you can form with the same h. `nis()` and `log_likelihood()` read what the update made of it.
     *
     * @param h Callable h(x, u) that returns the predicted reading, with an optional `jacobian(x, u)` and an optional `residual(y, y_hat)`.
     * @param y The reading, NY entries.
     * @param R Covariance of the reading's noise, positive semidefinite. A row with no variance is a perfect measurement.
     */
    template<typename H, size_t NY>
        requires Measurement<H, NX, NU, NY, T>
    constexpr void update(const H& h, const ColVec<NY, T>& y, const damp::type_identity_t<Matrix<NY, NY, T>>& R) {
        correct(h, y, R, detail::NoGate{});
    }

    /**
     * @brief Corrects the estimate with a reading unless its NIS passes the gate's threshold.
     *
     * A reading the gate rejects changes nothing, `last_status()` is `rejected`, and `nis()` gives the NIS
     * that failed. The update forms the NIS before it applies any row of the reading.
     *
     * @param h    Callable h(x, u) that returns the predicted reading, as `update(h, y, R)` takes it.
     * @param y    The reading, NY entries.
     * @param R    Covariance of the reading's noise, positive semidefinite.
     * @param gate The largest NIS taken, a χ² quantile for NY degrees of freedom: `{.max_nis = 11.34F}` rejects 1 % of good readings of 3 entries.
     */
    template<typename H, size_t NY>
        requires Measurement<H, NX, NU, NY, T>
    constexpr void update(const H& h, const ColVec<NY, T>& y, const damp::type_identity_t<Matrix<NY, NY, T>>& R, const InnovationGate<T>& gate) {
        correct(h, y, R, gate);
    }

    /**
     * @brief Runs one tick with one reading: predicts with the input applied over the last period, then corrects.
     *
     * When the reading is refused the prediction stands, and `last_status()` says so. A filter with several
     * readings calls `predict` and an update for each.
     *
     * @param h The function that predicts the reading, as `update(h, y, R)` takes it.
     * @param y The reading taken now.
     * @param R Covariance of the reading's noise, positive semidefinite.
     * @param u The input applied over the period before the reading.
     * @return The estimate, as `state()` gives it.
     */
    template<typename H, size_t NY>
        requires Measurement<H, NX, NU, NY, T>
    constexpr const ColVec<NX, T>& step(const H& h, const ColVec<NY, T>& y, const damp::type_identity_t<Matrix<NY, NY, T>>& R, const ColVec<NU, T>& u) {
        predict(u);
        update(h, y, R);
        return state();
    }

    /**
     * @brief Runs one tick with one reading behind a gate: `predict(u)`, then the update unless the reading's NIS
     *        passes the gate's threshold.
     *
     * When the gate rejects the reading the prediction stands, and `last_status()` is `rejected`.
     *
     * @param h    The function that predicts the reading, as `update(h, y, R)` takes it.
     * @param y    The reading taken now.
     * @param R    Covariance of the reading's noise, positive semidefinite.
     * @param u    The input applied over the period before the reading.
     * @param gate The largest NIS taken, a χ² quantile for NY degrees of freedom, as `update(h, y, R, gate)` takes it.
     * @return The estimate, as `state()` gives it.
     */
    template<typename H, size_t NY>
        requires Measurement<H, NX, NU, NY, T>
    constexpr const ColVec<NX, T>& step(
        const H& h, const ColVec<NY, T>& y, const damp::type_identity_t<Matrix<NY, NY, T>>& R, const ColVec<NU, T>& u, const InnovationGate<T>& gate
    ) {
        predict(u);
        update(h, y, R, gate);
        return state();
    }

    /** @brief Runs one tick over a step of `dt`: `predict(u, dt)`, then the update with the reading. */
    template<typename H, size_t NY>
        requires Measurement<H, NX, NU, NY, T>
    constexpr const ColVec<NX, T>& step(const H& h, const ColVec<NY, T>& y, const damp::type_identity_t<Matrix<NY, NY, T>>& R, const ColVec<NU, T>& u, T dt) {
        predict(u, dt);
        update(h, y, R);
        return state();
    }

    /** @brief Runs one tick over a step of `dt` with the reading behind a gate: `predict(u, dt)`, then `update(h, y, R, gate)`. */
    template<typename H, size_t NY>
        requires Measurement<H, NX, NU, NY, T>
    constexpr const ColVec<NX, T>& step(
        const H& h, const ColVec<NY, T>& y, const damp::type_identity_t<Matrix<NY, NY, T>>& R, const ColVec<NU, T>& u, T dt, const InnovationGate<T>& gate
    ) {
        predict(u, dt);
        update(h, y, R, gate);
        return state();
    }

    // ---- state --------------------------------------------------------------------------

    /** @brief Returns the estimate of the state. */
    [[nodiscard]] constexpr const ColVec<NX, T>& state() const { return x_; }

    /**
     * @brief Overwrites the estimate, with the covariance and the last input kept.
     *
     * Use it between updates to clamp the estimate to a physical bound or to wrap an angle. With readings
     * taken one at a time, a clamp between them holds the bound for the next reading, which a clamp after one
     * update with all of them cannot.
     *
     * @param x_new The estimate.
     * @return True when it is in force. False, with nothing changed, for an entry that is not finite.
     */
    [[nodiscard]] constexpr bool set_state(const ColVec<NX, T>& x_new) {
        if (!detail::entries_finite(x_new)) {
            return false;
        }
        x_ = x_new;
        return true;
    }

    /**
     * @brief Restarts the filter from the estimate and the covariance it was constructed with, and forgets the
     *        last input, the last status, and the last reading's NIS.
     *
     * The filter holds that start, x₀ and the factor of P₀, NX + NX² scalars, so the restart factors nothing.
     * A filter whose P₀ did not factor is not `valid()` again after it. `reset(x0, P0)` restarts it elsewhere.
     */
    constexpr void reset() {
        x_ = x0_;
        S_ = Matrix<NX, NX, T>(S0_); // a temporary: a copy into a constinit member is not a constant expression
        covariance_valid_ = start_valid_;
        forget();
    }

    /**
     * @brief Restarts the filter from an estimate, with the covariance it was constructed with.
     *
     * What is forgotten and what is kept are as in `reset(x0, P0)`.
     *
     * @param x0 The estimate.
     * @return True when the filter restarted. False, with nothing changed, for an x0 with an entry that is not
     *         finite, and on a filter built with a P0 that is not a covariance: give it one, `reset(x0, P0)`.
     */
    [[nodiscard]] constexpr bool reset(const ColVec<NX, T>& x0) {
        if (!start_valid_ || !set_state(x0)) {
            return false;
        }
        S_ = Matrix<NX, NX, T>(S0_);
        covariance_valid_ = true;
        forget();
        return true;
    }

    /**
     * @brief Restarts the filter from an estimate and its covariance, with the model and the noise kept.
     *
     * The last input and the last status are forgotten, and the start that `reset()` returns to is kept. A filter
     * that was not `valid()` for the P0 it was built with, or after a `predict` it refused, is valid after it.
     *
     * @param x0 The estimate.
     * @param P0 Its covariance, positive semidefinite; it may be singular.
     * @return True when the filter restarted. False, with nothing changed, for an x0 with an entry that is not
     *         finite, and for a P0 that is not symmetric, positive semidefinite, and finite.
     */
    [[nodiscard]] constexpr bool reset(const ColVec<NX, T>& x0, const Matrix<NX, NX, T>& P0) {
        Matrix<NX, NX, T> S{};
        if (!detail::factor_covariance(P0, S) || !set_state(x0)) {
            return false;
        }
        S_ = S;
        covariance_valid_ = true;
        forget();
        return true;
    }

    // ---- covariance and status ----------------------------------------------------------

    /** @brief Returns whether the last update took its reading (`ok`), refused it (`refused`), or its gate rejected it (`rejected`), with the estimate and the covariance unchanged. */
    constexpr UpdateStatus last_status() const { return last_status_; }
    /** @brief Returns the normalized innovation squared νᵀ·S⁻¹·ν of the last reading taken or rejected, S = C·P·Cᵀ + R: 0 before any. */
    [[nodiscard]] constexpr T nis() const { return fit_.nis; }
    /** @brief Returns the Gaussian log-likelihood of the last reading taken or rejected, −½(NIS + log det S + NY·log 2π): 0 before any. */
    [[nodiscard]] constexpr T log_likelihood() const { return fit_.log_likelihood(); }

    /**
     * @brief Returns true when the filter runs: its sample time and its covariances are usable, and every
     *        `predict` since the last reset gave a finite state.
     */
    [[nodiscard]] constexpr bool valid() const { return model_valid_ && covariance_valid_; }
    /** @brief Returns the covariance P of the estimate's error, formed from its factor on each call. */
    constexpr Matrix<NX, NX, T> covariance() const { return detail::covariance_of_factor(S_); }
    /** @brief Returns the factor S of the covariance, P = S·Sᵀ, lower triangular. */
    [[nodiscard]] constexpr const Matrix<NX, NX, T>& covariance_factor() const { return S_; }

    // ---- model and noise ----------------------------------------------------------------

    /** @brief Returns the process-noise density on ẋ, as given. */
    [[nodiscard]] constexpr const Matrix<NX, NX, T>& process_noise_density() const
        requires(!discrete)
    {
        return Qc_;
    }
    /** @brief Returns the process-noise covariance per step of a discrete model, as given. */
    [[nodiscard]] constexpr const Matrix<NX, NX, T>& process_noise_covariance() const
        requires discrete
    {
        return Qc_;
    }
    /** @brief Returns the model ẋ = f(x, u), or xₖ₊₁ = f(xₖ, uₖ). */
    [[nodiscard]] constexpr const Model& model() const { return model_; }
    /** @brief Returns the sample time that `predict` steps over [s], or 0 when the one given was not finite and positive. */
    [[nodiscard]] constexpr T sample_time() const { return Ts_; }

    /**
     * @brief Replaces the process noise, for an adaptive Q or tuning on the device.
     *
     * Q is factored once, here. One that is not positive semidefinite and finite is refused: false, and
     * nothing changed. The estimate, the covariance, and `valid()` are kept.
     *
     * @param Q The noise as the constructor takes it, NX × NX, positive semidefinite: a density on ẋ, or a covariance per step on a discrete model.
     * @return true when the density was taken.
     */
    [[nodiscard]] constexpr bool set_process_noise(const Matrix<NX, NX, T>& Q) {
        bool taken = false;
        if constexpr (discrete) {
            taken = detail::process_noise_factor(Matrix<NX, NX, T>::identity(), Q, Gamma_);
        } else {
            taken = detail::half_step_noise_factor(Q, Ts_, Gamma_);
        }
        if (taken) {
            Qc_ = Q;
        }
        return taken;
    }

private:
    // ---- construction -------------------------------------------------------------------

    /**
     * @brief The constructor's start: S ← the factor of @p P0, and whether it factored (the identity when it does
     *        not, which does not compile when constant-evaluated), then the estimate and S held for reset().
     */
    constexpr void start_at(const Matrix<NX, NX, T>& P0) {
        Matrix<NX, NX, T> S{};
        covariance_valid_ = detail::start_factor(P0, S);
        S_ = Matrix<NX, NX, T>(S); // temporaries: a copy into a constinit member is not a constant expression
        x0_ = ColVec<NX, T>(x_);
        S0_ = Matrix<NX, NX, T>(S);
        start_valid_ = covariance_valid_;
    }

    /** @brief Forget the last input, the last status, and the last reading's NIS. */
    constexpr void forget() {
        u_ = ColVec<NU, T>{};
        last_status_ = UpdateStatus::ok;
        fit_ = detail::InnovationFit<T>{};
    }

    // ---- the tick helpers ---------------------------------------------------------------

    /** @brief The step of `predict` over @p dt, with Γ for it (Γ Γᵀ = Q_c·dt/2, or Q_d on a discrete model): the estimate by RK4 or the model's own step, the factor through Φ. */
    constexpr void propagate(const ColVec<NU, T>& u, T dt, const Matrix<NX, NX, T>& Gamma) {
        // One Jacobian, at the step's start: the truncated series I + M + M²/2 would leave out the same O(Ts²)
        // term as the whole one, and the stage-by-stage RK4 Jacobian would keep it at four evaluations per
        // tick. S ← the factor of [S, Γ], then of [Φ S, Γ], Γ Γᵀ = Q_c·dt/2: the trapezoidal rule, where a
        // matrix exponential per tick would cost more than the rest of the update for an error far inside any
        // density's uncertainty. A discrete model is its own step: Φ = ∂f/∂x, and S ← the factor of [Φ S, Γ],
        // Γ Γᵀ = Q_d.
        const Matrix<NX, NX, T> A = detail::dynamics_state_jacobian<NX, NU, T>(model_, x_, u, detail::default_jacobian_step<T>());
        const Matrix<NX, NX, T> Phi = [&] {
            if constexpr (discrete) {
                return A;
            } else {
                return detail::rk4_transition(A, dt);
            }
        }();
        const ColVec<NX, T> x_next = [&] {
            if constexpr (discrete) {
                return ColVec<NX, T>(model_(x_, u));
            } else {
                return detail::rk4_step<NX, NU, T>(model_, x_, u, dt);
            }
        }();
        const auto finite = [](T v) { return damp::isfinite(v); };
        if (!mat::all_of(Phi, finite) || !mat::all_of(x_next, finite)) {
            covariance_valid_ = false; // f or its Jacobian is not finite here: nothing to carry
            return;
        }
        x_ = x_next;
        u_ = u;
        if constexpr (!discrete) {
            detail::sqrt_add_noise(S_, Gamma);
        }
        detail::sqrt_time_update<detail::FactorShape::lower>(S_, Phi, Gamma);
    }

    /** @brief The update with the reading's residual and Carlson's rows, its fit kept, behind @p gate (detail::NoGate or an InnovationGate). */
    template<typename H, size_t NY, typename Gate>
    constexpr void correct(const H& h, const ColVec<NY, T>& y, const Matrix<NY, NY, T>& R, const Gate& gate) {
        if (!valid()) {
            last_status_ = UpdateStatus::refused;
            return;
        }
        if constexpr (ResidualMeasurement<H, NY, T>) {
            if (!detail::entries_finite(y)) { // here, as h's residual may give a finite innovation for a NaN
                last_status_ = UpdateStatus::refused;
                return;
            }
        }
        const auto noise = detail::reading_noise_factor(R); // an R that is not a covariance is refused below
        last_status_ = detail::correct_estimate(x_, [this, &h, y, &noise, &gate](ColVec<NX, T>& xhat) {
            const ColVec<NY, T> nu = detail::measurement_residual(h, y, ColVec<NY, T>(h(xhat, u_)));
            if constexpr (PatternMeasurement<H, NX, NU, NY, T>) {
                return detail::sqrt_measurement_update(S_, xhat, nu, h.jacobian(xhat, u_), noise, fit_, gate);
            } else {
                const Matrix<NY, NX, T> C = detail::measurement_state_jacobian<NX, NU, NY, T>(h, xhat, u_, detail::default_jacobian_step<T>());
                return detail::sqrt_measurement_update(S_, xhat, nu, C, noise, fit_, gate);
            }
        });
    }
};

/** @brief Deduce the filter from its model, a struct or a captureless lambda: `ExtendedKalmanFilter ekf{f, kTs, {.Q = Qc}}`. */
template<typename Model>
ExtendedKalmanFilter(
    const Model&,
    typename detail::model_shape<Model>::scalar,
    const damp::type_identity_t<design::KalmanNoise<detail::model_shape<Model>::states, 0, typename detail::model_shape<Model>::scalar>>&
) -> ExtendedKalmanFilter<Model>;

/** @brief Deduce the filter from its model, with the initial estimate: `ExtendedKalmanFilter ekf{f, kTs, {.Q = Qc}, x0}`. */
template<typename Model>
ExtendedKalmanFilter(
    const Model&,
    typename detail::model_shape<Model>::scalar,
    const damp::type_identity_t<design::KalmanNoise<detail::model_shape<Model>::states, 0, typename detail::model_shape<Model>::scalar>>&,
    const damp::type_identity_t<ColVec<detail::model_shape<Model>::states, typename detail::model_shape<Model>::scalar>>&
) -> ExtendedKalmanFilter<Model>;

/** @brief Deduce the filter from its model, with the initial estimate and covariance: `ExtendedKalmanFilter ekf{f, kTs, {.Q = Qc}, x0, P0}`. */
template<typename Model>
ExtendedKalmanFilter(
    const Model&,
    typename detail::model_shape<Model>::scalar,
    const damp::type_identity_t<design::KalmanNoise<detail::model_shape<Model>::states, 0, typename detail::model_shape<Model>::scalar>>&,
    const damp::type_identity_t<ColVec<detail::model_shape<Model>::states, typename detail::model_shape<Model>::scalar>>&,
    const damp::type_identity_t<Matrix<detail::model_shape<Model>::states, detail::model_shape<Model>::states, typename detail::model_shape<Model>::scalar>>&
) -> ExtendedKalmanFilter<Model>;

/** @brief Refuses a process noise that is not NX × NX in the model's scalar: deduced, for the constructor to say so. */
template<typename Model, typename... Rest>
ExtendedKalmanFilter(const Model&, typename detail::model_shape<Model>::scalar, const damp::type_identity_t<detail::MisfitNoise<detail::model_shape<Model>::states, typename detail::model_shape<Model>::scalar>>&, const Rest&...)
    -> ExtendedKalmanFilter<Model>;

/** @brief Refuses the same beside a discrete model. */
template<typename Model, typename... Rest>
    requires detail::declares_sample_time<Model>
ExtendedKalmanFilter(const Model&, const damp::type_identity_t<detail::MisfitNoise<detail::model_shape<Model>::states, typename detail::model_shape<Model>::scalar>>&, const Rest&...) -> ExtendedKalmanFilter<Model>;

/** @brief Deduce the filter from a discrete model, which gives its sample time: `ExtendedKalmanFilter ekf{DiscreteModel{f, kTs}, {.Q = Qd}}`. */
template<typename Model>
    requires detail::declares_sample_time<Model>
ExtendedKalmanFilter(const Model&, const damp::type_identity_t<design::KalmanNoise<detail::model_shape<Model>::states, 0, typename detail::model_shape<Model>::scalar>>&)
    -> ExtendedKalmanFilter<Model>;

/** @brief Deduce the filter from a discrete model, with the initial estimate: `ExtendedKalmanFilter ekf{DiscreteModel{f, kTs}, {.Q = Qd}, x0}`. */
template<typename Model>
    requires detail::declares_sample_time<Model>
ExtendedKalmanFilter(
    const Model&,
    const damp::type_identity_t<design::KalmanNoise<detail::model_shape<Model>::states, 0, typename detail::model_shape<Model>::scalar>>&,
    const damp::type_identity_t<ColVec<detail::model_shape<Model>::states, typename detail::model_shape<Model>::scalar>>&
) -> ExtendedKalmanFilter<Model>;

/** @brief Deduce the filter from a discrete model, with the initial estimate and covariance: `ExtendedKalmanFilter ekf{DiscreteModel{f, kTs}, {.Q = Qd}, x0, P0}`. */
template<typename Model>
    requires detail::declares_sample_time<Model>
ExtendedKalmanFilter(
    const Model&,
    const damp::type_identity_t<design::KalmanNoise<detail::model_shape<Model>::states, 0, typename detail::model_shape<Model>::scalar>>&,
    const damp::type_identity_t<ColVec<detail::model_shape<Model>::states, typename detail::model_shape<Model>::scalar>>&,
    const damp::type_identity_t<Matrix<detail::model_shape<Model>::states, detail::model_shape<Model>::states, typename detail::model_shape<Model>::scalar>>&
) -> ExtendedKalmanFilter<Model>;

} // namespace damp
