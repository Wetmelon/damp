// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file ukf.hpp
 * @brief Unscented (sigma-point) Kalman Filter for nonlinear systems
 *
 * The Unscented Kalman Filter (UKF) propagates a deterministic set of
 * sigma points through the exact nonlinear dynamics/measurement
 * functions and reconstructs the posterior mean and covariance from the
 * transformed points. Unlike the EKF (@ref ekf.hpp), it never forms a
 * Jacobian. The model is the continuous Dynamics ẋ = f(x, u) of concepts.hpp, a struct or a
 * captureless lambda (the same object design::linearize and the sim::simulate* plants take),
 * built with its sample time and its process noise, a design::KalmanNoise whose density the
 * filter integrates over each step: `UnscentedKalmanFilter ukf{f, kTs, {.process = Qc}}`. Each
 * reading comes with its Measurement y = h(x, u) and R; each sigma point is carried over the
 * sample time by one RK4 step of f. The unscented transform is accurate to at least
 * second order for any nonlinearity (third order for Gaussian priors),
 * which is why the UKF typically outperforms the EKF on strongly nonlinear
 * problems where first-order linearization is poor.
 *
 * The sigma points are the columns of \f$\pm\sqrt{(n+\lambda)P}\f$ offset
 * about the current mean, with the matrix square root taken via the lower
 * Cholesky factor. The scaling parameters follow the standard
 * \f$(\alpha,\beta,\kappa)\f$ parameterization of the scaled unscented
 * transform.
 *
 * @note Compare with MATLAB®'s unscentedKalmanFilter, whose state transition is discrete and
 *       whose ProcessNoise is a covariance per step; here the model is continuous and the noise
 *       a density.
 * @see "Unscented Filtering and Nonlinear Estimation" (Julier & Uhlmann, 2004)
 * @see "The Unscented Kalman Filter for Nonlinear Estimation" (Wan & van der Merwe, 2000)
 * @see "Optimal State Estimation" (Simon, 2006), §14.3
 */

#include "damp/backend.hpp"
#include "damp/concepts.hpp"
#include "damp/estimation/ekf.hpp"
#include "damp/estimation/kalman.hpp" // IWYU pragma: export
#include "damp/estimation/sqrt_covariance.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/dynamics.hpp"

namespace damp {

/**
 * @brief Tuning parameters for the scaled unscented transform
 *
 * @f$\lambda = \alpha^2 (n + \kappa) - n@f$ sets the spread of the sigma
 * points about the mean.
 *
 * - @p alpha — spread of the sigma points (typically small, e.g. 1e-3).
 * - @p beta  — prior-distribution knowledge; @p beta = 2 is optimal for
 *   Gaussians.
 * - @p kappa — secondary scaling, usually 0 or @f$3 - n@f$.
 */
template<typename T = float>
struct UnscentedParams {
    /**
     * @brief Spread of the sigma points. 1e-3 is a double-precision recipe; in float
     * it makes n+λ ~ 1e-6 n and a center weight ~ 1/α².
     */
    T alpha{damp::is_same_v<T, float> ? T{0.5} : static_cast<T>(1e-3)};
    T beta{static_cast<T>(2)};  ///< Prior-distribution knowledge (2 for a Gaussian)
    T kappa{static_cast<T>(0)}; ///< Secondary scaling
};

/**
 * @brief Unscented (sigma-point) Kalman Filter: continuous nonlinear dynamics, sampled measurements
 *
 * Estimates the state of a system of the form
 *
 *     ẋ    = f(x, u) + w(t),   w white, of density Q_c    (Dynamics)
 *     y[k] = h(x[k], u[k]) + v[k],   v ~ N(0, R)          (Measurement, per reading)
 *
 * with u held over each sample time Ts (zero-order hold), as in the @ref ExtendedKalmanFilter.
 * The filter holds its model, Ts and the density; each tick is predict(u) and update(h, y, R) per
 * reading, each reading of any size. The input h sees is the one the last predict held. Each
 * step draws @f$2n+1@f$ sigma points, carries each through one RK4 step of f, and recovers the
 * mean and covariance by the weighted unscented transform. Its surface is KalmanFilter's:
 * valid(), last_status(), predict, update returning whether the reading was taken, reset(x0, P0).
 *
 * Process noise. The noise is a design::KalmanNoise whose @c process is a power spectral density
 * @f$ Q_c @f$ on ẋ (G = I), as the ExtendedKalmanFilter reads it, integrated over the step by the
 * trapezoidal rule the same way: half before the sigma points are drawn, half after they are
 * carried,
 * @f[
 *   P[k+1|k] = \mathrm{UT}_\phi\bigl(\hat x,\; P[k|k] + \tfrac{T_s}{2} Q_c\bigr) + \tfrac{T_s}{2} Q_c ,
 * @f]
 * with @f$ \mathrm{UT}_\phi @f$ the unscented transform through the RK4 step φ. On a linear model
 * the transform is exact, and the filter is the ExtendedKalmanFilter, with the same
 * @f$ Q_d = \tfrac{T_s}{2}(\Phi Q_c \Phi^\top + Q_c) @f$; on a nonlinear one the half drawn before
 * the step is carried through f with the rest of the spread. Each reading's R is the covariance of
 * an additive measurement noise.
 *
 * Validity. valid() is false for a filter that cannot run: a Ts that is not finite and positive,
 * or a density or a P₀ that is not positive semidefinite and finite (none of these compiles where
 * the filter is constant-evaluated), and also once the covariance it carries in rounding stops
 * being positive semidefinite, so that no sigma points can be drawn. At run time an invalid filter
 * changes nothing: predict leaves the estimate and P where they are and every update returns
 * false. reset(x0, P0) with a P₀ that factors makes it valid again, unless Ts or the density is
 * what failed.
 *
 * Cost per tick, NX states: predict evaluates f 4·(2·NX + 1) times (one RK4 step per sigma
 * point), an update evaluates h 2·NX + 1 times and factors Pyy once (Cholesky). The counts are fixed, so the worst-case time is
 * bounded.
 *
 * @par Example
 * @code
 * // Pendulum: state [θ, ω], measure sin θ (nonlinear).
 * constexpr auto pendulum = [](const ColVec<2, float>& x, const ColVec<1, float>& u) {
 *     return ColVec{x[1], (-9.81F * damp::sin(x[0])) + u[0]};
 * };
 * constexpr auto sin_theta = [](const ColVec<2, float>& x, const ColVec<1, float>&) { return ColVec{damp::sin(x[0])}; };
 * static constinit UnscentedKalmanFilter ukf{pendulum, kTs, {.process = Qc}, x0, P0};
 * (void)ukf.update(sin_theta, y_meas, 1e-4F);
 * ukf.predict(u);
 * @endcode
 *
 * @see "The Unscented Kalman Filter for Nonlinear Estimation" (Wan & van der Merwe, 2000)
 * @see "Optimal State Estimation" (Simon, 2006), §14.3 and §8.1 (continuous-time white noise)
 *
 * @tparam Model Dynamics ẋ = f(x, u), a struct or a lambda whose call operator gives NX and NU
 * @tparam T     Scalar type (default: the model's)
 */
template<typename Model, typename T = detail::model_shape<Model>::scalar>
    requires detail::shaped_model<Model> && Dynamics<Model, detail::model_shape<Model>::states, detail::model_shape<Model>::inputs, T>
struct UnscentedKalmanFilter {
    static constexpr size_t NX = detail::model_shape<Model>::states; ///< States
    static constexpr size_t NU = detail::model_shape<Model>::inputs; ///< Inputs
    static constexpr size_t NSP = (2 * NX) + 1;                      ///< Number of sigma points (not NSIG, a signal.h macro)

    using Noise = design::KalmanNoise<NX, 0, T>; ///< The process noise: a density on ẋ, NX × NX; no measurement (each reading brings its R)

    /** @brief A filter with no model to run: not valid() until it is assigned one. */
    constexpr UnscentedKalmanFilter() { compute_weights(); }

    /**
     * @brief Filter from its process model, its sample time, its process noise, the initial
     *        estimate and the unscented transform's tuning
     *
     * A Ts that is not finite and positive, or a density or a P₀ that is not positive
     * semidefinite and finite, does not compile when constant-evaluated; at run time valid() is
     * false and the filter changes nothing.
     *
     * @param model     Continuous dynamics ẋ = f(x, u)
     * @param Ts        [s] Sample time predict integrates over (> 0)
     * @param noise     The process noise: @c process, a density on ẋ (NX × NX, positive semidefinite)
     * @param x0        Initial estimate x̂₀ (zero by default)
     * @param P0        Initial covariance P₀, positive semidefinite (the identity by default)
     * @param unscented The scaled unscented transform's α, β, κ
     */
    constexpr UnscentedKalmanFilter(
        const Model&              model,
        T                         Ts,
        const Noise&              noise,
        const ColVec<NX, T>&      x0 = ColVec<NX, T>{},
        const Matrix<NX, NX, T>&  P0 = Matrix<NX, NX, T>::identity(),
        const UnscentedParams<T>& unscented = UnscentedParams<T>{}
    )
        : model_(model),
          x_(x0),
          P_(P0),
          Qc_(noise.process),
          Ts_(damp::finite_positive(Ts) ? Ts : T{0}),
          p_(unscented),
          model_valid_(detail::continuous_filter_usable(Ts, noise.process)),
          covariance_valid_(starts_from(P0)) {
        if (model_valid_) {
            Q_half_ = noise.process * (Ts * T{0.5});
        }
        compute_weights();
    }

    /**
     * @brief Predict step: propagate the state and covariance through the dynamics over Ts
     *
     *     {X_i}     = sigma points of (x, P + Q_c·Ts/2)
     *     X_i[k+1]  = RK4 step of f from X_i over Ts, u held
     *     x[k+1|k]  = Σ Wm_i X_i[k+1]
     *     P[k+1|k]  = Σ Wc_i (X_i − x)(X_i − x)ᵀ + Q_c·Ts/2
     *
     * An invalid filter changes nothing. A covariance that is no longer positive semidefinite
     * draws no sigma points: the estimate and P stay as they are, and valid() is false from then
     * on, until a reset(x0, P0).
     *
     * @param u Input held over the step; the next updates' h sees it too
     */
    constexpr void predict(const ColVec<NU, T>& u) {
        if (!valid()) {
            return;
        }
        const auto sigma_opt = sigma_points(Matrix<NX, NX, T>(P_ + Q_half_));
        if (!sigma_opt) {
            covariance_valid_ = false;
            return;
        }
        u_ = u;
        const auto& sig = sigma_opt.value();

        damp::array<ColVec<NX, T>, NSP> Xp{};
        for (size_t i = 0; i < NSP; ++i) {
            Xp[i] = detail::rk4_step<NX, NU, T>(model_, sig[i], u, Ts_);
        }

        x_ = weighted_mean<NX>(Xp);
        Matrix<NX, NX, T> P_new = Q_half_;
        for (size_t i = 0; i < NSP; ++i) {
            const ColVec<NX, T> dx = Xp[i] - x_;
            P_new = P_new + (dx * dx.t()) * Wc[i];
        }
        // Re-symmetrize: outer-product accumulation can break P = Pᵀ under float
        P_ = static_cast<T>(0.5) * (P_new + P_new.transpose());
    }

    /**
     * @brief Measurement update with one reading y = h(x, u) + v of any size, u the input of the
     *        last predict
     *
     *     {X_i}  = sigma points of (x, P)
     *     Y_i    = h(X_i, u)
     *     ŷ      = Σ Wm_i Y_i
     *     Pyy    = Σ Wc_i (Y_i − ŷ)(Y_i − ŷ)ᵀ + R   (Cholesky: Pyy is symmetric positive definite)
     *     Pxy    = Σ Wc_i (X_i − x)(Y_i − ŷ)ᵀ
     *     K      = Pxy Pyy⁻¹
     *     x[k|k] = x + K (y − ŷ)
     *     P[k|k] = P − K Pyy Kᵀ
     *
     * @param h Measurement y = h(x, u) (Measurement), a struct or a lambda
     * @param y Reading (NY rows)
     * @param R Covariance of the reading's noise
     * @return false if the filter is not valid(), P is not positive semidefinite (valid() is then
     *         false too) or Pyy not positive definite: the estimate and P are unchanged
     */
    template<typename H, size_t NY>
        requires Measurement<H, NX, NU, NY, T>
    [[nodiscard]] constexpr bool update(const H& h, const ColVec<NY, T>& y, const damp::type_identity_t<Matrix<NY, NY, T>>& R) {
        if (!valid()) {
            return record(false);
        }
        const auto m = measurement_moments<NY>(h, R);
        if (!m) {
            covariance_valid_ = false;
            return record(false);
        }
        // K = Pxy Pyy⁻¹ → solve Pyy Kᵀ = Pxyᵀ by Cholesky (fail closed if Pyy is not positive definite)
        const auto Kt_opt = mat::cholesky_solve(m->Pyy, Matrix<NY, NX, T>(m->Pxy.transpose()));
        if (!Kt_opt) {
            return record(false);
        }
        const Matrix<NX, NY, T> K = Kt_opt.value().transpose();
        x_ = x_ + (K * ColVec<NY, T>(y - m->y_pred));
        // P − K Pxyᵀ − Pxy Kᵀ + K Pyy Kᵀ: equal to P − K Pyy Kᵀ when K = Pxy Pyy⁻¹,
        // but (like the Joseph form) only second-order sensitive to rounding in K.
        const Matrix<NX, NX, T> P_post = P_ - (K * m->Pxy.t()) - (m->Pxy * K.t()) + quadratic_form(K, m->Pyy);
        P_ = static_cast<T>(0.5) * (P_post + P_post.transpose());
        return record(true);
    }

    /** @brief The state estimate x̂. */
    [[nodiscard]] constexpr const ColVec<NX, T>& state() const { return x_; }
    /** @brief What the last measurement update did: taken, or refused (update returned false). */
    [[nodiscard]] constexpr UpdateStatus last_status() const { return last_status_; }
    /**
     * @brief True when the filter runs: a Ts finite and positive and a density that factors, with a
     *        covariance that is positive semidefinite (P₀, or the last reset(x0, P0)'s, and every P
     *        since). An invalid filter changes nothing.
     */
    [[nodiscard]] constexpr bool valid() const { return model_valid_ && covariance_valid_; }
    /** @brief The estimate covariance P. */
    [[nodiscard]] constexpr const Matrix<NX, NX, T>& covariance() const { return P_; }
    /** @brief The process-noise density Q_c on ẋ, as given. */
    [[nodiscard]] constexpr const Matrix<NX, NX, T>& process_noise_density() const { return Qc_; }
    /** @brief The process model. */
    [[nodiscard]] constexpr const Model& model() const { return model_; }
    /** @brief The unscented transform's tuning. */
    [[nodiscard]] constexpr const UnscentedParams<T>& params() const { return p_; }
    /** @brief Sample time [s] that predict integrates over; 0 when the one given is not finite and positive. */
    [[nodiscard]] constexpr T sample_time() const { return Ts_; }

    /** @brief Overwrite the estimate between updates (a clamp, an angle wrap); P and the held input are kept. */
    constexpr void set_state(const ColVec<NX, T>& x_new) { x_ = x_new; }

    /** @brief Forget the held input and the last status; the estimate and its covariance are left in place. */
    constexpr void reset() {
        u_ = ColVec<NU, T>{};
        last_status_ = UpdateStatus::ok;
    }

    /**
     * @brief Re-initialize the estimate and its covariance and forget the held input. The model,
     *        Ts, the density and the weights stay.
     *
     * A @p P0 that is not positive semidefinite or not finite does not compile when
     * constant-evaluated; at run time valid() is false until a reset with one that is.
     */
    constexpr void reset(const ColVec<NX, T>& x0, const Matrix<NX, NX, T>& P0) {
        x_ = x0;
        P_ = P0;
        covariance_valid_ = starts_from(P0);
        reset();
    }

private:
    /** @brief Predicted measurement ŷ, innovation covariance Pyy and cross covariance Pxy of one update. */
    template<size_t NY>
    struct MeasurementMoments {
        ColVec<NY, T>     y_pred{}; ///< ŷ = Σ Wm_i Y_i
        Matrix<NY, NY, T> Pyy{};    ///< Σ Wc_i (Y_i − ŷ)(Y_i − ŷ)ᵀ + R, symmetrized
        Matrix<NX, NY, T> Pxy{};    ///< Σ Wc_i (X_i − x)(Y_i − ŷ)ᵀ
    };

    /** @brief Whether a filter starts from @p P0: positive semidefinite and finite; otherwise it does not compile when constant-evaluated. */
    [[nodiscard]] static constexpr bool starts_from(const Matrix<NX, NX, T>& P0) {
        const bool factors = detail::factorable_covariance(P0);
        if (!factors && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(design::DesignStatus::bad_weights); // constinit / constexpr: a P₀ that is not a covariance does not compile
        }
        return factors;
    }

    /** @brief Keep an update's outcome for last_status(), and pass it on. */
    constexpr bool record(bool taken) {
        last_status_ = taken ? UpdateStatus::ok : UpdateStatus::refused;
        return taken;
    }

    /** @brief Draw the sigma points, carry them through h, and form ŷ, Pyy, Pxy; nullopt if P is not positive semidefinite. */
    template<size_t NY, typename H>
    [[nodiscard]] constexpr damp::optional<MeasurementMoments<NY>> measurement_moments(const H& h, const Matrix<NY, NY, T>& R) const {
        const auto sigma_opt = sigma_points(P_);
        if (!sigma_opt) {
            return damp::nullopt;
        }
        const auto& sig = sigma_opt.value();

        damp::array<ColVec<NY, T>, NSP> Yp{};
        for (size_t i = 0; i < NSP; ++i) {
            Yp[i] = h(sig[i], u_);
        }

        MeasurementMoments<NY> m{};
        m.y_pred = weighted_mean<NY>(Yp);
        m.Pyy = R;
        m.Pxy = Matrix<NX, NY, T>::zeros();
        for (size_t i = 0; i < NSP; ++i) {
            const ColVec<NY, T> dy = Yp[i] - m.y_pred;
            const ColVec<NX, T> dx = sig[i] - x_;
            m.Pyy = m.Pyy + (dy * dy.t()) * Wc[i];
            m.Pxy = m.Pxy + (dx * dy.t()) * Wc[i];
        }

        // Re-symmetrize Pyy before the factorization (sigma-point sum can skew off-diagonals).
        m.Pyy = static_cast<T>(0.5) * (m.Pyy + m.Pyy.transpose());
        return m;
    }

    /** @brief Compute the scaled-unscented-transform mean/covariance weights. */
    constexpr void compute_weights() {
        const T n = static_cast<T>(NX);
        // A non-finite α, β or κ has no transform to scale: the plain unscented transform, λ = 0
        // and no prior term in Wc[0].
        const bool tuned = damp::isfinite(p_.alpha) && damp::isfinite(p_.beta) && damp::isfinite(p_.kappa);
        lambda = tuned ? ((p_.alpha * p_.alpha * (n + p_.kappa)) - n) : T{0};
        // n + λ = α²(n + κ) must be positive (α = 0 or κ ≤ −n divides by zero):
        // fall back to the plain unscented transform, λ = 0.
        if (!damp::finite_positive(n + lambda)) {
            lambda = T{0};
        }
        const T denom = n + lambda;
        Wm[0] = lambda / denom;
        Wc[0] = (lambda / denom) + (tuned ? (static_cast<T>(1) - (p_.alpha * p_.alpha) + p_.beta) : T{0});
        const T w = static_cast<T>(1) / (static_cast<T>(2) * denom);
        for (size_t i = 1; i < NSP; ++i) {
            Wm[i] = w;
            Wc[i] = w;
        }
    }

    /**
     * @brief L Lᵀ = S for a symmetric positive-semidefinite S.
     *
     * The Cholesky recursion, with a pivot within roundoff of zero (mat::cholesky's floor, either
     * sign) zeroing its column: a direction P does not spread in gets no sigma-point spread. An
     * entry below a zeroed pivot must then be within the bound |Sᵢⱼ|² ≤ Sᵢᵢ Sⱼⱼ of a
     * semidefinite matrix. nullopt on a clearly negative pivot, a violated bound or a non-finite
     * entry.
     */
    [[nodiscard]] static constexpr damp::optional<Matrix<NX, NX, T>> semidefinite_factor(const Matrix<NX, NX, T>& S) {
        Matrix<NX, NX, T>  L{};
        damp::array<T, NX> floor{};
        for (size_t j = 0; j < NX; ++j) {
            T pivot = S(j, j);
            T mag = damp::abs(S(j, j));
            for (size_t k = 0; k < j; ++k) {
                pivot -= L(j, k) * L(j, k);
                mag += L(j, k) * L(j, k);
            }
            floor[j] = T{16} * static_cast<T>(j + 1) * eps<T>() * mag;
            if (!damp::isfinite(pivot) || pivot < -floor[j]) {
                return damp::nullopt;
            }
            L(j, j) = (pivot > floor[j]) ? damp::sqrt(pivot) : T{0};
            for (size_t i = j + 1; i < NX; ++i) {
                T sum = S(i, j);
                for (size_t k = 0; k < j; ++k) {
                    sum -= L(i, k) * L(j, k);
                }
                if (L(j, j) > T{0}) {
                    L(i, j) = sum / L(j, j);
                } else if (sum * sum > T{4} * floor[j] * damp::abs(S(i, i))) {
                    return damp::nullopt; // not semidefinite
                }
            }
        }
        return L;
    }

    /** @brief Draw the 2n+1 sigma points from (x, @p P); nullopt if P is not positive semidefinite. */
    [[nodiscard]] constexpr damp::optional<damp::array<ColVec<NX, T>, NSP>> sigma_points(const Matrix<NX, NX, T>& P) const {
        const auto L_opt = semidefinite_factor(P * (static_cast<T>(NX) + lambda));
        if (!L_opt) {
            return damp::nullopt;
        }
        const Matrix<NX, NX, T> L = L_opt.value();

        damp::array<ColVec<NX, T>, NSP> sig{};
        sig[0] = x_;
        for (size_t j = 0; j < NX; ++j) {
            const ColVec<NX, T> dcol = L.col(j).to_vector();
            sig[j + 1] = x_ + dcol;
            sig[j + 1 + NX] = x_ - dcol;
        }
        return sig;
    }

    /** @brief Weighted (mean-weight) combination of a sigma-point set. */
    template<size_t N>
    [[nodiscard]] constexpr ColVec<N, T> weighted_mean(const damp::array<ColVec<N, T>, NSP>& pts) const {
        ColVec<N, T> m{};
        for (size_t i = 0; i < NSP; ++i) {
            m = m + pts[i] * Wm[i];
        }
        return m;
    }

    Model              model_{};                       ///< Continuous dynamics ẋ = f(x, u)
    ColVec<NX, T>      x_{};                           ///< Estimate
    Matrix<NX, NX, T>  P_{};                           ///< Estimate covariance
    Matrix<NX, NX, T>  Qc_{};                          ///< Process-noise density on ẋ
    Matrix<NX, NX, T>  Q_half_{};                      ///< Q_c·Ts/2: the noise added before and after each step
    T                  Ts_{};                          ///< Sample time [s]
    UnscentedParams<T> p_{};                           ///< Unscented transform tuning
    ColVec<NU, T>      u_{};                           ///< The input the last predict held, for the readings' h
    UpdateStatus       last_status_{UpdateStatus::ok}; ///< What the last measurement update did
    bool               model_valid_{false};            ///< A Ts finite and positive and a density that factors
    bool               covariance_valid_{true};        ///< P positive semidefinite: P₀, and every P since

    T                   lambda{}; ///< λ = α²(n + κ) − n
    damp::array<T, NSP> Wm{};     ///< Mean weights
    damp::array<T, NSP> Wc{};     ///< Covariance weights
};

/** @brief Deduce the filter from its model, a struct or a captureless lambda: `UnscentedKalmanFilter ukf{f, kTs, {.process = Qc}}`. */
template<typename Model>
UnscentedKalmanFilter(const Model&, typename detail::model_shape<Model>::scalar, const damp::type_identity_t<design::KalmanNoise<detail::model_shape<Model>::states, 0, typename detail::model_shape<Model>::scalar>>&)
    -> UnscentedKalmanFilter<Model>;

/** @brief Deduce the filter from its model, with the initial estimate: `UnscentedKalmanFilter ukf{f, kTs, {.process = Qc}, x0}`. */
template<typename Model>
UnscentedKalmanFilter(
    const Model&,
    typename detail::model_shape<Model>::scalar,
    const damp::type_identity_t<design::KalmanNoise<detail::model_shape<Model>::states, 0, typename detail::model_shape<Model>::scalar>>&,
    const damp::type_identity_t<ColVec<detail::model_shape<Model>::states, typename detail::model_shape<Model>::scalar>>&
) -> UnscentedKalmanFilter<Model>;

/** @brief Deduce the filter from its model, with the initial estimate and covariance: `UnscentedKalmanFilter ukf{f, kTs, {.process = Qc}, x0, P0}`. */
template<typename Model>
UnscentedKalmanFilter(
    const Model&,
    typename detail::model_shape<Model>::scalar,
    const damp::type_identity_t<design::KalmanNoise<detail::model_shape<Model>::states, 0, typename detail::model_shape<Model>::scalar>>&,
    const damp::type_identity_t<ColVec<detail::model_shape<Model>::states, typename detail::model_shape<Model>::scalar>>&,
    const damp::type_identity_t<Matrix<detail::model_shape<Model>::states, detail::model_shape<Model>::states, typename detail::model_shape<Model>::scalar>>&
) -> UnscentedKalmanFilter<Model>;

/** @brief Deduce the filter from its model, with the initial estimate, covariance and transform tuning. */
template<typename Model>
UnscentedKalmanFilter(
    const Model&,
    typename detail::model_shape<Model>::scalar,
    const damp::type_identity_t<design::KalmanNoise<detail::model_shape<Model>::states, 0, typename detail::model_shape<Model>::scalar>>&,
    const damp::type_identity_t<ColVec<detail::model_shape<Model>::states, typename detail::model_shape<Model>::scalar>>&,
    const damp::type_identity_t<Matrix<detail::model_shape<Model>::states, detail::model_shape<Model>::states, typename detail::model_shape<Model>::scalar>>&,
    const damp::type_identity_t<UnscentedParams<typename detail::model_shape<Model>::scalar>>&
) -> UnscentedKalmanFilter<Model>;

} // namespace damp
