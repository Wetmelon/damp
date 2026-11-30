// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file ekf.hpp
 * @brief Extended Kalman filter on a continuous nonlinear model
 *
 * The model is the continuous Dynamics ẋ = f(x, u) of concepts.hpp, a struct or a captureless
 * lambda: the same object design::linearize and the sim::simulate* plants take. The filter is
 * built from it, its sample time and its process noise, a design::KalmanNoise whose density the
 * filter integrates over each step: `ExtendedKalmanFilter ekf{f, kTs, {.process = Qc}}`. Each
 * reading comes with its Measurement y = h(x, u) and its R. The filter integrates f over its
 * sample time with one RK4 step and linearizes f and h with the jacobian(x, u) the model
 * provides, or by central differences when it has none.
 *
 * @see "Optimal State Estimation" (Simon, 2006), §13.2.3
 */

#include "damp/backend.hpp"
#include "damp/concepts.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/kalman.hpp" // IWYU pragma: export
#include "damp/estimation/sqrt_covariance.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/dynamics.hpp"

namespace damp {

namespace detail {

/**
 * @brief Γ with Γ Γᵀ = (Ts/2)·Q_c, lower triangular: the factor of half a step's process noise,
 *        which the time update of a filter on a continuous model adds before and after the transition
 *
 * Zero when Q_c does not factor (refused under constant evaluation) or Ts is not finite and
 * positive: the filter is then not valid and never reads it.
 */
template<size_t NX, typename T>
[[nodiscard]] constexpr Matrix<NX, NX, T> half_step_noise_factor(const Matrix<NX, NX, T>& Qc, T Ts) {
    if (!damp::finite_positive(Ts)) {
        return {};
    }
    return process_noise_factor(Matrix<NX, NX, T>::identity(), Qc) * damp::sqrt(Ts * T{0.5});
}

/** @brief S ← the lower-triangular factor of S Sᵀ + Γ Γᵀ, for a lower-triangular S and Γ: [S, Γ] triangularized in place. */
template<size_t NX, typename T>
constexpr void sqrt_add_noise(Matrix<NX, NX, T>& S, const Matrix<NX, NX, T>& Gamma) {
    Matrix<NX, NX, T> E{Gamma}; // the reflections overwrite it
    triangularize<true>(S, E);
}

/**
 * @brief Whether a filter on a continuous model runs: a Ts finite and positive and a process-noise
 *        density that factors. Otherwise it does not compile when constant-evaluated, the error
 *        naming invalid_sample_time or bad_weights.
 */
template<size_t NX, typename T>
[[nodiscard]] constexpr bool continuous_filter_usable(T Ts, const Matrix<NX, NX, T>& Qc) {
    const bool sampled = damp::finite_positive(Ts);
    const bool factors = factorable_covariance(Qc);
    if (!(sampled && factors) && damp::is_constant_evaluated()) {
        refuse_failed_design(sampled ? design::DesignStatus::bad_weights : design::DesignStatus::invalid_sample_time);
    }
    return sampled && factors;
}

} // namespace detail

/**
 * @brief Extended Kalman filter: continuous nonlinear dynamics, sampled measurements
 *
 * Estimates the state of
 *
 *     ẋ    = f(x, u) + w(t),   w white, of density Q_c    (Dynamics)
 *     y[k] = h(x[k], u[k]) + v[k],   v ~ N(0, R)          (Measurement, per reading)
 *
 * with u held over each sample time Ts (zero-order hold). The filter holds its model, Ts and the
 * density; each tick is predict(u) with the input applied now and update(h, y, R) per reading,
 * in any order and at any rate per sensor, each reading of any size. The input h sees is the one
 * the last predict held, the input the plant holds when the reading is taken. Its surface is
 * KalmanFilter's: valid(), last_status(), predict, update returning whether the reading was
 * taken, reset(x0, P0).
 *
 * Mean. One classical RK4 step of f from x̂[k|k] over Ts, u held.
 *
 * Transition Jacobian. The covariance propagates with the RK4 stability function of
 * @f$ M = A\,T_s @f$, where @f$ A = \partial f/\partial x @f$ at @f$ (\hat x[k|k], u[k]) @f$:
 * @f[
 *   \Phi = I + M + \tfrac{1}{2}M^2 + \tfrac{1}{6}M^3 + \tfrac{1}{24}M^4 ,
 * @f]
 * the exact Jacobian ∂φ/∂x of the RK4 step with A held across it. On a nonlinear model it leaves
 * out the change of A across the step, a term of order @f$ T_s^2 @f$; the truncated series
 * @f$ I + M + M^2/2 @f$ leaves out the same term, and the stage-by-stage RK4 Jacobian keeps it at
 * four Jacobian evaluations per tick instead of one.
 *
 * Process noise. The noise is a design::KalmanNoise whose @c process is a power spectral density
 * @f$ Q_c @f$ on ẋ (G = I, NX × NX, positive semidefinite), the model being continuous, as
 * design::kalman reads it on a continuous plant: the same density means the same at any rate. The
 * noise has no @c measurement, since each reading brings its own R. The time update integrates
 * the density over the step by the trapezoidal rule, half of it before the transition and half
 * after:
 * @f[
 *   P[k+1|k] = \Phi\,\bigl(P[k|k] + \tfrac{T_s}{2} Q_c\bigr)\,\Phi^\top + \tfrac{T_s}{2} Q_c ,
 *   \qquad
 *   Q_d = \tfrac{T_s}{2}\bigl(\Phi Q_c \Phi^\top + Q_c\bigr) \approx \int_0^{T_s} e^{A\tau} Q_c\, e^{A^\top\tau}\, d\tau ,
 * @f]
 * a sum of two positive semidefinite terms, so a singular density (noise on some states only)
 * stays a covariance. It differs from the exact integral, which design::kalman takes once by Van
 * Loan's method, by @f$ \tfrac{T_s^3}{12}\bigl(A^2 Q_c + 2 A Q_c A^\top + Q_c A^{\top 2}\bigr) @f$
 * to leading order, about (‖A‖·Ts)²/12 of Q_d: a matrix exponential per tick would cost more than
 * the rest of the update for an error far inside any density's uncertainty. On a linear model the
 * filter is then the Kalman filter of the RK4-discretized plant with that Q_d.
 *
 * Each reading's R is the covariance of an additive measurement noise, the variance of the
 * reading as the firmware gets it, positive semidefinite: a row with no noise is a perfect
 * measurement, taken at the rounding of its own prior variance.
 *
 * Square-root form. The filter carries the lower-triangular factor S of the covariance,
 * P = S Sᵀ, as KalmanFilter does (estimation/sqrt_covariance.hpp): predict triangularizes
 * [S, (Ts/2)½ Q_c½] and then [Φ S, (Ts/2)½ Q_c½] by Householder reflections, and an update whitens
 * the reading with the factor of its R and applies Carlson's triangular update one whitened row at
 * a time. A prior much wider than a reading's noise, which a covariance stored as P cannot hold in
 * float, costs the factor nothing. covariance() forms P = S Sᵀ on request; covariance_factor() is
 * S. P₀ and Q_c are factored once, at construction (P₀ again in reset(x0, P0)), and may be
 * singular.
 *
 * Validity. valid() is false for a filter that cannot run: a Ts that is not finite and positive,
 * or a density or a P₀ that is not positive semidefinite and finite. None of these compiles where
 * the filter is constant-evaluated. At run time an invalid filter changes nothing: predict leaves
 * the estimate and the factor where they are and every update returns false (last_status()
 * refused). reset(x0, P0) with a P₀ that factors makes it valid again, unless Ts or the density is
 * what failed. A default-constructed filter is not valid.
 *
 * Central differences, for a model with no jacobian(x, u), step state i by
 * hᵢ = ∛eps·max(|x̂ᵢ|, 1), as linearize does. A state much smaller than one unit (a gap of a few
 * millimetres in metres) is stepped by more than its own size, the more so in float
 * (∛eps ≈ 4.9e-3). State it in units where it is of order one, or give the model an analytic
 * jacobian(x, u). The step does not follow P: a large P₀ would sample f far from x̂, and a
 * small P would put the step below the roundoff of f.
 *
 * Cost per tick, NX states: predict evaluates f 4 times (RK4) plus jacobian(x, u) once, or f
 * 2·NX more times by central differences, and triangularizes twice; an update evaluates h once
 * plus jacobian(x, u) once, or h 2·NX more times, and factors R once (Cholesky). The counts are
 * fixed, so the worst-case time is bounded.
 *
 * @code
 * // Damped pendulum, θ from the upright: θ̈ = (g/l)·sin θ − c·θ̇ + u
 * constexpr auto pendulum = [](const ColVec<2, float>& x, const ColVec<1, float>& u) {
 *     return ColVec{x[1], (9.81F * damp::sin(x[0])) - (0.5F * x[1]) + u[0]};
 * };
 * constexpr auto angle = [](const ColVec<2, float>& x, const ColVec<1, float>&) { return ColVec{x[0]}; };
 * static constinit ExtendedKalmanFilter ekf{pendulum, kTs, {.process = Qc}, x0, P0};
 * // each tick:
 * (void)ekf.update(angle, y, 1e-6F); // y[k], with the input the plant holds
 * u = law.step(ekf.state());
 * ekf.predict(u);                    // to k + 1 with the input applied now
 * @endcode
 *
 * A struct member names a model struct: `ExtendedKalmanFilter<Pendulum> ekf_{Pendulum{}, kTs, {.process = Qc}};`.
 *
 * @see "Optimal State Estimation" (Simon, 2006), §13.2.3 (discrete-time EKF) and §8.1
 *      (discrete-time and continuous-time white noise)
 * @see "Solving Ordinary Differential Equations II" (Hairer & Wanner, 1996), §IV.2 (RK4 stability function)
 * @see "Fast triangular formulation of the square root filter" (Carlson, 1973), AIAA Journal 11(9)
 *
 * @tparam Model Dynamics ẋ = f(x, u), a struct or a lambda whose call operator gives NX and NU
 * @tparam T     Scalar type (default: the model's)
 */
template<typename Model, typename T = detail::model_shape<Model>::scalar>
    requires detail::shaped_model<Model> && Dynamics<Model, detail::model_shape<Model>::states, detail::model_shape<Model>::inputs, T>
struct ExtendedKalmanFilter {
    static constexpr size_t NX = detail::model_shape<Model>::states; ///< States
    static constexpr size_t NU = detail::model_shape<Model>::inputs; ///< Inputs

    using Noise = design::KalmanNoise<NX, 0, T>; ///< The process noise: a density on ẋ, NX × NX; no measurement (each reading brings its R)

    /** @brief A filter with no model to run: not valid() until it is assigned one. */
    constexpr ExtendedKalmanFilter() = default;

    /**
     * @brief Filter from its process model, its sample time, its process noise and the initial estimate
     *
     * A Ts that is not finite and positive, or a density or a P₀ that is not positive
     * semidefinite and finite, does not compile when constant-evaluated; at run time valid() is
     * false and the filter changes nothing.
     *
     * @param model Continuous dynamics ẋ = f(x, u)
     * @param Ts    [s] Sample time predict integrates over (> 0)
     * @param noise The process noise: @c process, a density on ẋ (NX × NX, positive semidefinite)
     * @param x0    Initial estimate x̂₀ (zero by default)
     * @param P0    Initial covariance P₀, positive semidefinite (the identity by default)
     */
    constexpr ExtendedKalmanFilter(
        const Model&             model,
        T                        Ts,
        const Noise&             noise,
        const ColVec<NX, T>&     x0 = ColVec<NX, T>{},
        const Matrix<NX, NX, T>& P0 = Matrix<NX, NX, T>::identity()
    )
        : model_(model),
          x_(x0),
          Qc_(noise.process),
          Ts_(damp::finite_positive(Ts) ? Ts : T{0}),
          model_valid_(detail::continuous_filter_usable(Ts, noise.process)) {
        if (model_valid_) {
            Gamma_ = detail::half_step_noise_factor(noise.process, Ts);
        }
        start_covariance(P0);
    }

    /**
     * @brief Time update over one sample: x ← RK4 step of f, P ← Φ (P + Q_c Ts/2) Φᵀ + Q_c Ts/2 on its factor
     *
     *     A        = ∂f/∂x at (x[k|k], u)
     *     Φ        = I + M + M²/2 + M³/6 + M⁴/24,  M = A·Ts
     *     x[k+1|k] = RK4 step of f from x[k|k] over Ts, u held
     *     S        ← the triangular factor of [S, Γ], then of [Φ·S, Γ],  Γ Γᵀ = Q_c·Ts/2
     *
     * An invalid filter changes nothing.
     *
     * @param u Input held over the step; the next updates' h sees it too
     */
    constexpr void predict(const ColVec<NU, T>& u) {
        if (!valid()) {
            return;
        }
        const Matrix<NX, NX, T> A = detail::dynamics_state_jacobian<NX, NU, T>(model_, x_, u, detail::default_jacobian_step<T>());
        const Matrix<NX, NX, T> Phi = detail::rk4_transition(A, Ts_);
        x_ = detail::rk4_step<NX, NU, T>(model_, x_, u, Ts_);
        u_ = u;
        detail::sqrt_add_noise(S_, Gamma_);
        detail::sqrt_time_update<true>(S_, Phi, Gamma_);
    }

    /**
     * @brief Measurement update with one reading y = h(x, u) + v of any size, u the input of the
     *        last predict
     *
     *     C = ∂h/∂x at (x[k|k−1], u)
     *     R = L·Lᵀ                                  (Cholesky: R is symmetric positive semidefinite)
     *     ν̃ = L⁻¹·(y − h(x[k|k−1], u)),  C̃ = L⁻¹·C   (unit, uncorrelated noise)
     *     each row c̃ of C̃ in turn:  f = Sᵀ·c̃ᵀ,  α = 1 + fᵀf,  x ← x + S·f·ν̃/α,  S ← S·T   [Carlson]
     *
     * which is K = P·Cᵀ·(C·P·Cᵀ + R)⁻¹, x ← x + K·ν and P ← (I − K·C)·P, on the factor.
     *
     * @param h Measurement y = h(x, u) (Measurement), a struct or a lambda, with an optional
     *          analytic jacobian(x, u). A jacobian that returns C as a PatternMatrix
     *          (PatternMeasurement) has no term for its zeros and no multiply for its ones in C·S.
     * @param y Reading (NY rows)
     * @param R Covariance of the reading's noise, positive semidefinite: a zero-variance row is a perfect measurement
     * @return false if the filter is not valid(), R is not positive semidefinite, C·P·Cᵀ + R is singular or the reading is not finite: the estimate and the covariance are unchanged
     */
    template<typename H, size_t NY>
        requires Measurement<H, NX, NU, NY, T>
    [[nodiscard]] constexpr bool update(const H& h, const ColVec<NY, T>& y, const damp::type_identity_t<Matrix<NY, NY, T>>& R) {
        if (!valid()) {
            return record(false);
        }
        const ColVec<NY, T> nu = y - h(x_, u_);
        const auto          noise = detail::reading_noise_factor(R); // an R that is not a covariance is refused below
        if constexpr (PatternMeasurement<H, NX, NU, NY, T>) {
            return record(detail::sqrt_measurement_update(S_, x_, nu, h.jacobian(x_, u_), noise));
        } else {
            const Matrix<NY, NX, T> C = detail::measurement_state_jacobian<NX, NU, NY, T>(h, x_, u_, detail::default_jacobian_step<T>());
            return record(detail::sqrt_measurement_update(S_, x_, nu, C, noise));
        }
    }

    /** @brief The state estimate x̂. */
    [[nodiscard]] constexpr const ColVec<NX, T>& state() const { return x_; }
    /** @brief What the last measurement update did: taken, or refused (update returned false). */
    [[nodiscard]] constexpr UpdateStatus last_status() const { return last_status_; }
    /**
     * @brief True when the filter runs: a Ts finite and positive and a density that factors, with a
     *        P₀ that factors (the last reset(x0, P0)'s, if any). An invalid filter changes nothing.
     */
    [[nodiscard]] constexpr bool valid() const { return model_valid_ && covariance_valid_; }
    /** @brief The estimate covariance P = S Sᵀ, formed from the factor on each call: exactly symmetric, rounded to eps·‖P‖. */
    [[nodiscard]] constexpr Matrix<NX, NX, T> covariance() const { return detail::covariance_of_factor(S_); }
    /** @brief The factor S the filter carries, P = S Sᵀ: lower triangular with a non-negative diagonal. */
    [[nodiscard]] constexpr const Matrix<NX, NX, T>& covariance_factor() const { return S_; }
    /** @brief The process-noise density Q_c on ẋ, as given. */
    [[nodiscard]] constexpr const Matrix<NX, NX, T>& process_noise_density() const { return Qc_; }
    /** @brief The process model. */
    [[nodiscard]] constexpr const Model& model() const { return model_; }
    /** @brief Sample time [s] that predict integrates over; 0 when the one given is not finite and positive. */
    [[nodiscard]] constexpr T sample_time() const { return Ts_; }

    /**
     * @brief Overwrite the estimate between updates (a clamp to a physical bound, an angle wrap);
     *        P and the held input are kept
     *
     * With sequential scalar readings, clamping between the updates enforces the bound each
     * reading sees, which a clamp after one fused vector update cannot.
     */
    constexpr void set_state(const ColVec<NX, T>& x_new) { x_ = x_new; }

    /** @brief Forget the held input and the last status; the estimate and its covariance are left in place. */
    constexpr void reset() {
        u_ = ColVec<NU, T>{};
        last_status_ = UpdateStatus::ok;
    }

    /**
     * @brief Re-initialize the estimate and its covariance and forget the held input. The model, Ts and the density stay.
     *
     * @p P0 is factored here and may be singular. One that is not positive semidefinite or not
     * finite does not compile when constant-evaluated; at run time the covariance becomes the
     * identity and valid() is false until a reset with one that factors.
     */
    constexpr void reset(const ColVec<NX, T>& x0, const Matrix<NX, NX, T>& P0) {
        x_ = x0;
        start_covariance(P0);
        reset();
    }

private:
    /** @brief S ← the factor of @p P0, and whether it factored: the identity when it does not, which does not compile when constant-evaluated. */
    constexpr void start_covariance(const Matrix<NX, NX, T>& P0) {
        Matrix<NX, NX, T> S{};
        covariance_valid_ = detail::semidefinite_factor(P0, S);
        if (!covariance_valid_) {
            S = detail::covariance_factor_or_identity(P0); // the identity at run time; a refusal when constant-evaluated
        }
        S_ = Matrix<NX, NX, T>(S); // a temporary: a copy into a constinit member is not a constant expression
    }

    /** @brief Keep an update's outcome for last_status(), and pass it on. */
    constexpr bool record(bool taken) {
        last_status_ = taken ? UpdateStatus::ok : UpdateStatus::refused;
        return taken;
    }

    Model             model_{};                       ///< Continuous dynamics ẋ = f(x, u)
    ColVec<NX, T>     x_{};                           ///< Estimate
    Matrix<NX, NX, T> S_{};                           ///< Lower-triangular factor of the estimate covariance, P = S Sᵀ
    Matrix<NX, NX, T> Qc_{};                          ///< Process-noise density on ẋ
    Matrix<NX, NX, T> Gamma_{};                       ///< Γ, Γ Γᵀ = Q_c·Ts/2, lower triangular, factored once
    T                 Ts_{};                          ///< Sample time [s]
    UpdateStatus      last_status_{UpdateStatus::ok}; ///< What the last measurement update did
    ColVec<NU, T>     u_{};                           ///< The input the last predict held, for the readings' h
    bool              model_valid_{false};            ///< A Ts finite and positive and a density that factors
    bool              covariance_valid_{true};        ///< P₀, at construction or the last reset(x0, P0), factored
};

/** @brief Deduce the filter from its model, a struct or a captureless lambda: `ExtendedKalmanFilter ekf{f, kTs, {.process = Qc}}`. */
template<typename Model>
ExtendedKalmanFilter(const Model&, typename detail::model_shape<Model>::scalar, const damp::type_identity_t<design::KalmanNoise<detail::model_shape<Model>::states, 0, typename detail::model_shape<Model>::scalar>>&)
    -> ExtendedKalmanFilter<Model>;

/** @brief Deduce the filter from its model, with the initial estimate: `ExtendedKalmanFilter ekf{f, kTs, {.process = Qc}, x0}`. */
template<typename Model>
ExtendedKalmanFilter(
    const Model&,
    typename detail::model_shape<Model>::scalar,
    const damp::type_identity_t<design::KalmanNoise<detail::model_shape<Model>::states, 0, typename detail::model_shape<Model>::scalar>>&,
    const damp::type_identity_t<ColVec<detail::model_shape<Model>::states, typename detail::model_shape<Model>::scalar>>&
) -> ExtendedKalmanFilter<Model>;

/** @brief Deduce the filter from its model, with the initial estimate and covariance: `ExtendedKalmanFilter ekf{f, kTs, {.process = Qc}, x0, P0}`. */
template<typename Model>
ExtendedKalmanFilter(
    const Model&,
    typename detail::model_shape<Model>::scalar,
    const damp::type_identity_t<design::KalmanNoise<detail::model_shape<Model>::states, 0, typename detail::model_shape<Model>::scalar>>&,
    const damp::type_identity_t<ColVec<detail::model_shape<Model>::states, typename detail::model_shape<Model>::scalar>>&,
    const damp::type_identity_t<Matrix<detail::model_shape<Model>::states, detail::model_shape<Model>::states, typename detail::model_shape<Model>::scalar>>&
) -> ExtendedKalmanFilter<Model>;

} // namespace damp
