// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file ukf.hpp
 * @brief Unscented (sigma-point) Kalman Filter for nonlinear systems, on the factor of its covariance
 *
 * The Unscented Kalman Filter (UKF) propagates a deterministic set of
 * sigma points through the exact nonlinear dynamics/measurement
 * functions and reconstructs the posterior mean and covariance from the
 * transformed points. Unlike the EKF (@ref ekf.hpp), it never forms a
 * Jacobian. The model is the continuous Dynamics ẋ = f(x, u) of concepts.hpp, a struct or a
 * captureless lambda (the same object design::linearize and the sim::simulate* plants take),
 * built with its sample time and its process noise, a design::KalmanNoise whose density the
 * filter integrates over each step: `UnscentedKalmanFilter ukf{f, kTs, {.Q = Qc}}`. Each
 * reading comes with its Measurement y = h(x, u) and R; each sigma point is carried over the
 * sample time by one RK4 step of f. The unscented transform is accurate to at least
 * second order for any nonlinearity (third order for Gaussian priors),
 * which is why the UKF typically outperforms the EKF on strongly nonlinear
 * problems where first-order linearization is poor.
 *
 * The sigma points are @f$ \hat x @f$ and @f$ \hat x \pm \gamma s_j @f$, @f$ s_j @f$ the columns
 * of the lower-triangular factor S of the covariance, P = S Sᵀ, which the filter carries as
 * ExtendedKalmanFilter and KalmanFilter do (estimation/sqrt_covariance.hpp): it never forms P.
 * The scaling parameters follow the standard @f$(\alpha,\beta,\kappa)@f$ parameterization of the
 * scaled unscented transform.
 *
 * @note Compare with MATLAB®'s unscentedKalmanFilter, whose state transition is discrete and
 *       whose ProcessNoise is a covariance per step; here the model is continuous and the noise
 *       a density.
 * @see "Unscented Filtering and Nonlinear Estimation" (Julier & Uhlmann, 2004)
 * @see "The Unscented Kalman Filter for Nonlinear Estimation" (Wan & van der Merwe, 2000)
 * @see "The square-root unscented Kalman filter for state and parameter-estimation" (van der Merwe
 *      & Wan, 2001), ICASSP, https://doi.org/10.1109/ICASSP.2001.940586
 * @see "Optimal State Estimation" (Simon, 2006), §14.3
 */

#include "damp/backend.hpp"
#include "damp/concepts.hpp"
#include "damp/estimation/detail/continuous_noise.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/kalman_filter.hpp" // IWYU pragma: export
#include "damp/estimation/sqrt_covariance.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/dynamics.hpp"

namespace damp {

/**
 * @brief Tuning parameters for the scaled unscented transform
 *
 * @f$\lambda = \alpha^2 (n + \kappa) - n@f$ sets the spread of the sigma
 * points about the mean.
 *
 * - @p alpha — spread of the sigma points: 1e-3 is the double-precision recipe, and the float
 *   default is 0.5 (UnscentedParams::alpha says why).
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
 * valid(), last_status(), predict, an update that returns nothing and leaves in last_status()
 * whether the reading was taken, reset(x0, P0). It keeps no innovation(), as KalmanFilter does for
 * its model's own reading: no reading size is the filter's own, each update bringing its h and its
 * size.
 *
 * Process noise. The noise is a design::KalmanNoise whose @c Q is a power spectral density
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
 * an additive measurement noise, positive semidefinite: a row with no noise is a perfect
 * measurement, taken at the rounding of its own prior variance.
 *
 * Square-root form. The sigma points are drawn from the factor S, and their images g (φ for
 * predict, h for an update) enter as differences:
 * @f[
 *   d_j = \frac{g(\hat x + \gamma s_j) - g(\hat x - \gamma s_j)}{2\gamma}, \qquad
 *   e_j = \frac{g(\hat x + \gamma s_j) + g(\hat x - \gamma s_j) - 2\,g(\hat x)}{2\gamma},
 * @f]
 * @f$ \gamma = \sqrt{n + \lambda} @f$. With the transform's weights @f$ W_i = 1/(2\gamma^2) @f$
 * (i ≥ 1), @f$ W^m_0 = \lambda/\gamma^2 @f$ and @f$ W^c_0 = W^m_0 + 1 - \alpha^2 + \beta @f$, the
 * mean is @f$ \bar g = g(\hat x) + m @f$ with @f$ m = \gamma^{-1}\sum_j e_j @f$, and the same
 * weighted sum the covariance form takes about @f$ \bar g @f$ is, taken about @f$ g(\hat x) @f$,
 * @f[
 *   \sum_i W^c_i (g_i - \bar g)(g_i - \bar g)^\top = D D^\top + E E^\top + (\beta - \alpha^2)\, m m^\top ,
 *   \qquad
 *   \sum_i W^c_i (X_i - \hat x)(g_i - \bar g)^\top = S D^\top ,
 * @f]
 * an exact rearrangement in which no weight is negative for β ≥ α² (β = 2 and α ≤ 1, the
 * defaults among them). The covariance form's @f$ W^c_0 = 4 - \alpha^2 - \alpha^{-2} @f$ (β = 2,
 * κ = 0) is negative for any α below about 0.52: −0.25 at the float default α = 0.5, about −10⁶
 * at the double one, 10⁻³, where its zeroth term cancels most of the others. Here nothing cancels
 * and nothing is taken out:
 * - predict triangularizes [D, E, √(β − α²)·m, Γ] by Householder reflections (detail::triangularize),
 *   Γ Γᵀ = Q_c·Ts/2, after adding Γ to S before the points are drawn (detail::sqrt_add_noise);
 * - an update reads the reading on the factor as C S = D, the statistically linearized
 *   @f$ \tilde C = P_{xy}^\top P^{-1} @f$ (formed through S, never inverted), with the noise
 *   @f$ \tilde R = R + E E^\top + (\beta - \alpha^2)\, m m^\top @f$, whose factor is the
 *   triangularization of [L, E, √(β − α²)·m], L that of R; Carlson's update with (D, R̃) is the
 *   UKF's @f$ K = P_{xy} P_{yy}^{-1} @f$, @f$ P^+ = P - K P_{yy} K^\top @f$, on the factor
 *   (detail::sqrt_measurement_update_on_factor), with no downdate.
 *
 * van der Merwe and Wan's square-root UKF takes the same sums about @f$ \bar g @f$ and so needs a
 * Cholesky downdate wherever @f$ W^c_0 < 0 @f$, and a downdate by K S_y in every measurement
 * update; a downdate fails in rounding once the result is near singular, which a prior far wider
 * than a reading's noise reaches in float. For β < α² the term is taken about @f$ \bar g @f$
 * instead, whose weight @f$ W^c_0 @f$ is then the one that may be negative: only then (κ < 0 as
 * well) is m taken out by a rank-one downdate (detail::cholesky_downdate), and a downdate that
 * fails stops the filter (predict) or refuses the reading (update).
 *
 * Validity. valid() is false for a filter that cannot run: a Ts that is not finite and positive,
 * or a density or a P₀ that is not positive semidefinite and finite (none of these compiles where
 * the filter is constant-evaluated), and also once a predict's sigma points come back from f not
 * finite (or its downdate fails): the estimate and the factor are then left as they were. At run
 * time an invalid filter changes nothing: predict leaves the estimate and the factor where they
 * are and every update is refused (last_status()). reset(x0, P0) with a P₀ that factors makes it valid again,
 * unless Ts or the density is what failed. An update whose h is not finite at a sigma point, or
 * whose reading is not finite, is refused and the filter runs on.
 *
 * Cost per tick, NX states: predict evaluates f 4·(2·NX + 1) times (one RK4 step per sigma
 * point) and triangularizes twice, the second an NX × (3·NX + 1) pre-array; an update evaluates h
 * 2·NX + 1 times, factors R once (Cholesky), triangularizes an NY × (NY + NX + 1) pre-array and
 * applies Carlson's update. The counts are fixed, so the worst-case time is bounded.
 *
 * @par Example
 * @code
 * // Pendulum: state [θ, ω], measure sin θ (nonlinear).
 * constexpr auto pendulum = [](const ColVec<2, float>& x, const ColVec<1, float>& u) {
 *     return ColVec{x[1], (-9.81F * damp::sin(x[0])) + u[0]};
 * };
 * constexpr auto sin_theta = [](const ColVec<2, float>& x, const ColVec<1, float>&) { return ColVec{damp::sin(x[0])}; };
 * static constinit UnscentedKalmanFilter ukf{pendulum, kTs, {.Q = Qc}, x0, P0};
 * ukf.update(sin_theta, y_meas, 1e-4F);
 * ukf.predict(u);
 * @endcode
 *
 * @see "The Unscented Kalman Filter for Nonlinear Estimation" (Wan & van der Merwe, 2000)
 * @see "The square-root unscented Kalman filter for state and parameter-estimation" (van der Merwe
 *      & Wan, 2001), ICASSP
 * @see "The scaled unscented transformation" (Julier, 2002), ACC (the weights)
 * @see "New developments in state estimation for nonlinear systems" (Nørgaard, Poulsen & Ravn,
 *      2000), Automatica 36(11) (the first and second differences on the factor's columns)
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
     * @param noise     The process noise: @c Q, a density on ẋ (NX × NX, positive semidefinite)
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
          Qc_(noise.Q),
          Ts_(damp::finite_positive(Ts) ? Ts : T{0}),
          p_(unscented),
          model_valid_(detail::continuous_filter_usable(Ts, noise.Q)) {
        if (model_valid_) {
            Gamma_ = detail::half_step_noise_factor(noise.Q, Ts);
        }
        start_covariance(P0);
        compute_weights();
    }

    /**
     * @brief Predict step: propagate the state and the factor through the dynamics over Ts
     *
     *     S̃        = the factor of P + Q_c·Ts/2           (S triangularized with Γ)
     *     X        = x̂, x̂ ± γ s̃_j                        (sigma points of S̃)
     *     φ(X)     = RK4 step of f from each over Ts, u held
     *     x[k+1|k] = φ(x̂) + m,  m = Σ e_j/γ
     *     S        ← the factor of [D, E, √(β − α²)·m, Γ]  (Householder)
     *
     * with d_j, e_j the first and second differences of φ along s̃_j (see the class). An invalid
     * filter changes nothing. Sigma points that come back from f not finite leave the estimate and
     * the factor as they were, and valid() is false from then on, until a reset(x0, P0).
     *
     * @param u Input held over the step; the next updates' h sees it too
     */
    constexpr void predict(const ColVec<NU, T>& u) {
        if (!valid()) {
            return;
        }
        Matrix<NX, NX, T> drawn = S_;
        detail::sqrt_add_noise(drawn, Gamma_); // P + Q_c·Ts/2: the half carried through the step
        const auto step = [&](const ColVec<NX, T>& x) { return detail::rk4_step<NX, NU, T>(model_, x, u, Ts_); };
        Images<NX> images{detail::unfilled};
        if (!spread(step, x_, drawn, images)) {
            covariance_valid_ = false; // f is not finite at a sigma point: nothing to carry
            return;
        }
        Matrix<NX, NX, T>           S = images.first;
        Matrix<NX, (2 * NX) + 1, T> E{detail::unfilled}; // [E, √w·m, Γ]: every column written, column NX by center_term
        for (size_t i = 0; i < NX; ++i) {
            for (size_t j = 0; j < NX; ++j) {
                E(i, j) = images.second(i, j);
                E(i, NX + 1 + j) = Gamma_(i, j); // the half added after the step
            }
        }
        if (!center_term(S, E, images.offset)) {
            covariance_valid_ = false; // its downdate failed: the transform's weights give no covariance
            return;
        }
        x_ = images.center + images.offset;
        S_ = S;
        u_ = u;
    }

    /**
     * @brief Measurement update with one reading y = h(x, u) + v of any size, u the input of the
     *        last predict
     *
     *     X  = x̂, x̂ ± γ s_j               (sigma points of S)
     *     ŷ  = h(x̂, u) + m,  m = Σ e_j/γ
     *     C S = D                           (the reading on the factor)
     *     R̃  = R + E Eᵀ + (β − α²)·m mᵀ    (factored by triangularizing [L, E, √(β − α²)·m])
     *     ν  = y − ŷ, then Carlson's update with (C S, R̃)
     *
     * which is K = Pxy Pyy⁻¹, x ← x + K ν and P ← P − K Pyy Kᵀ, on the factor.
     *
     * @param h Measurement y = h(x, u) (Measurement), a struct or a lambda
     * @param y Reading (NY rows)
     * @param R Covariance of the reading's noise, positive semidefinite: a zero-variance row is a perfect measurement
     *
     * Refused (last_status()), the estimate and the covariance unchanged, if the filter is not
     * valid(), R is not positive semidefinite, h is not finite at a sigma point, Pyy is singular or
     * the reading is not finite.
     */
    template<typename H, size_t NY>
        requires Measurement<H, NX, NU, NY, T>
    constexpr void update(const H& h, const ColVec<NY, T>& y, const damp::type_identity_t<Matrix<NY, NY, T>>& R) {
        if (!valid()) {
            record(false);
            return;
        }
        const auto noise = detail::reading_noise_factor(R);
        if (!noise.valid) {
            record(false); // R is not a covariance
            return;
        }
        record(detail::correct_estimate(x_, [this, &h, y, &noise](ColVec<NX, T>& xhat) {
            Images<NY> images{detail::unfilled};
            if (!spread([this, &h](const ColVec<NX, T>& x) { return h(x, u_); }, xhat, S_, images)) {
                return false; // h is not finite at a sigma point
            }
            Matrix<NY, NY, T>     L = noise.L;
            Matrix<NY, NX + 1, T> E{detail::unfilled}; // [E, √w·m]: every column written, column NX by center_term
            for (size_t i = 0; i < NY; ++i) {
                for (size_t j = 0; j < NX; ++j) {
                    E(i, j) = images.second(i, j);
                }
            }
            if (!center_term(L, E, images.offset)) {
                return false; // Pyy is not a covariance: the transform's weights give none
            }
            const ColVec<NY, T> nu = y - (images.center + images.offset);
            // L is this update's factor of R̃, so its pivots' reciprocals are taken here, once.
            return detail::sqrt_measurement_update_on_factor(S_, xhat, nu, images.first, L, detail::reading_noise_scale(L), detail::GivenRowReach<NY, T>{images.reach});
        }));
    }

    /** @brief The state estimate x̂. */
    [[nodiscard]] constexpr const ColVec<NX, T>& state() const { return x_; }
    /** @brief What the last measurement update did: taken, or refused (the estimate and the covariance unchanged). */
    [[nodiscard]] constexpr UpdateStatus last_status() const { return last_status_; }
    /**
     * @brief True when the filter runs: a Ts finite and positive and a density that factors, with a
     *        P₀ that factors (the last reset(x0, P0)'s, if any) and every predict since carried. An
     *        invalid filter changes nothing.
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
    /** @brief The unscented transform's tuning. */
    [[nodiscard]] constexpr const UnscentedParams<T>& params() const { return p_; }
    /** @brief Sample time [s] that predict integrates over; 0 when the one given is not finite and positive. */
    [[nodiscard]] constexpr T sample_time() const { return Ts_; }

    /** @brief Overwrite the estimate between updates (a clamp, an angle wrap); the factor and the held input are kept. */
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
    /** @brief The sigma points' images through g, as the first and second differences both updates read. */
    template<size_t N>
    struct Images {
        ColVec<N, T>     center{}; ///< g(x̂), the centre point's image
        ColVec<N, T>     offset{}; ///< m = ḡ − g(x̂): the transform's mean less the centre's image
        Matrix<N, NX, T> first{};  ///< D: (g(x̂ + γs_j) − g(x̂ − γs_j))/(2γ) in column j
        Matrix<N, NX, T> second{}; ///< E: (g(x̂ + γs_j) + g(x̂ − γs_j) − 2g(x̂))/(2γ), less m/γ when taken about the mean
        ColVec<N, T>     reach{};  ///< The size of the terms each row of D is a difference of

        constexpr Images() = default;
        /** @brief What spread() writes whole, unfilled; reach, which it sums into, zero. */
        constexpr explicit Images(const detail::Unfilled& tag) : center{tag}, offset{tag}, first{tag}, second{tag} {}
    };

    /** @brief S ← the factor of @p P0, and whether it factored: the identity when it does not, which does not compile when constant-evaluated. */
    constexpr void start_covariance(const Matrix<NX, NX, T>& P0) {
        Matrix<NX, NX, T> S{};
        covariance_valid_ = detail::start_factor(P0, S);
        S_ = Matrix<NX, NX, T>(S); // a temporary: a copy into a constinit member is not a constant expression
    }

    /** @brief Keep an update's outcome for last_status(). */
    constexpr void record(bool taken) { last_status_ = taken ? UpdateStatus::ok : UpdateStatus::refused; }

    /**
     * @brief The images of the 2n+1 sigma points about @p xhat with factor @p S through @p image,
     *        as differences, into @p out (its reach zero on entry): false if one is not finite, @p out then
     *        not to be used
     *
     * Written into the caller's Images, not returned in an optional, which would copy it out. The
     * divisions by γ are multiplications by the reciprocals compute_weights() took.
     */
    template<size_t N, typename Image>
    [[nodiscard]] constexpr bool spread(const Image& image, const ColVec<NX, T>& xhat, const Matrix<NX, NX, T>& S, Images<N>& out) const {
        out.center = image(xhat);
        const T      half = half_inv_gamma_;
        ColVec<N, T> sum{};
        for (size_t j = 0; j < NX; ++j) {
            ColVec<NX, T> along{detail::unfilled}; // every entry written
            for (size_t i = 0; i < NX; ++i) {
                along[i] = gamma_ * S(i, j);
            }
            const ColVec<N, T> plus = image(ColVec<NX, T>(xhat + along));
            const ColVec<N, T> minus = image(ColVec<NX, T>(xhat - along));
            for (size_t r = 0; r < N; ++r) {
                out.first(r, j) = (plus[r] - minus[r]) * half;
                const T e = ((plus[r] + minus[r]) - (T{2} * out.center[r])) * half;
                out.second(r, j) = e;
                sum[r] += e;
                const T terms = (damp::abs(plus[r]) + damp::abs(minus[r])) * half;
                out.reach[r] += terms * terms;
            }
        }
        out.offset = sum * inv_gamma_;
        const auto finite = [](T v) { return damp::isfinite(v); };
        if (!mat::all_of(out.center, finite) || !mat::all_of(out.first, finite) || !mat::all_of(out.second, finite) || !mat::all_of(out.offset, finite)
            || !mat::all_of(out.reach, finite)) {
            return false;
        }
        for (size_t r = 0; r < N; ++r) {
            out.reach[r] = damp::sqrt(out.reach[r]);
        }
        if (about_mean_) {
            for (size_t r = 0; r < N; ++r) {
                const T shift = out.offset[r] * inv_gamma_;
                for (size_t j = 0; j < NX; ++j) {
                    out.second(r, j) -= shift;
                }
            }
        }
        return true;
    }

    /**
     * @brief W ← the factor of W Wᵀ + E Eᵀ + w·m mᵀ, the centre's term in column NX of @p E (its
     *        weight w = center_weight_): appended when w ≥ 0, taken out by a downdate otherwise
     *
     * @return false if a downdate leaves no covariance: W is then not to be used
     */
    template<size_t N, size_t M>
    [[nodiscard]] constexpr bool center_term(Matrix<N, N, T>& W, Matrix<N, M, T>& E, const ColVec<N, T>& m) const {
        const T root = center_root_;
        const T added = (center_weight_ >= T{0}) ? root : T{0};
        for (size_t i = 0; i < N; ++i) {
            E(i, NX) = added * m[i];
        }
        detail::triangularize<false>(W, E);
        return (center_weight_ >= T{0}) || detail::cholesky_downdate(W, ColVec<N, T>(m * root));
    }

    /**
     * @brief The scaled transform's constants: γ = √(n + λ) and the centre's term, about g(x̂) with
     *        the weight β − α² when it is ≥ 0, else about the mean with the weight W₀ᶜ; and what a
     *        tick reads of them, 1/γ, 1/(2γ) and √|w|, taken here once
     *
     * A non-finite α, β or κ (or one whose λ or prior term is not finite) has no transform to
     * scale: the plain unscented transform, λ = 0 and no prior term. An n + λ = α²(n + κ) that is
     * not positive (α = 0, κ ≤ −n) falls back to λ = 0 as well.
     */
    constexpr void compute_weights() {
        const T    n = static_cast<T>(NX);
        T          lambda = (p_.alpha * p_.alpha * (n + p_.kappa)) - n;
        T          prior = (T{1} - (p_.alpha * p_.alpha)) + p_.beta; // W₀ᶜ − W₀ᵐ
        const bool tuned = damp::isfinite(p_.alpha) && damp::isfinite(p_.beta) && damp::isfinite(p_.kappa) && damp::isfinite(lambda) && damp::isfinite(prior);
        if (!tuned) {
            lambda = T{0};
            prior = T{0};
        }
        if (!damp::finite_positive(n + lambda)) {
            lambda = T{0};
        }
        const T denom = n + lambda;
        gamma_ = damp::sqrt(denom);
        inv_gamma_ = T{1} / gamma_;
        half_inv_gamma_ = T{1} / (T{2} * gamma_);
        about_mean_ = !((prior - T{1}) >= T{0});
        center_weight_ = about_mean_ ? ((lambda / denom) + prior) : (prior - T{1});
        center_root_ = damp::sqrt(damp::abs(center_weight_));
    }

    Model              model_{};                       ///< Continuous dynamics ẋ = f(x, u)
    ColVec<NX, T>      x_{};                           ///< Estimate
    Matrix<NX, NX, T>  S_{};                           ///< Lower-triangular factor of the estimate covariance, P = S Sᵀ
    Matrix<NX, NX, T>  Qc_{};                          ///< Process-noise density on ẋ
    Matrix<NX, NX, T>  Gamma_{};                       ///< Γ, Γ Γᵀ = Q_c·Ts/2, lower triangular, factored once
    T                  Ts_{};                          ///< Sample time [s]
    UnscentedParams<T> p_{};                           ///< Unscented transform tuning
    ColVec<NU, T>      u_{};                           ///< The input the last predict held, for the readings' h
    UpdateStatus       last_status_{UpdateStatus::ok}; ///< What the last measurement update did
    bool               model_valid_{false};            ///< A Ts finite and positive and a density that factors
    bool               covariance_valid_{true};        ///< P₀ factored, and every predict since carried

    T    gamma_{T{1}};            ///< γ = √(n + λ): the sigma points' spread along each column of S
    T    inv_gamma_{T{1}};        ///< 1/γ
    T    half_inv_gamma_{T{0.5}}; ///< 1/(2γ), the differences' scale
    T    center_weight_{T{0}};    ///< The weight of the centre's term m mᵀ: β − α², or W₀ᶜ about the mean
    T    center_root_{T{0}};      ///< √|center_weight_|
    bool about_mean_{true};       ///< The second differences taken about the mean (β < α² or no prior term)
};

/** @brief Deduce the filter from its model, a struct or a captureless lambda: `UnscentedKalmanFilter ukf{f, kTs, {.Q = Qc}}`. */
template<typename Model>
UnscentedKalmanFilter(const Model&, typename detail::model_shape<Model>::scalar, const damp::type_identity_t<design::KalmanNoise<detail::model_shape<Model>::states, 0, typename detail::model_shape<Model>::scalar>>&)
    -> UnscentedKalmanFilter<Model>;

/** @brief Deduce the filter from its model, with the initial estimate: `UnscentedKalmanFilter ukf{f, kTs, {.Q = Qc}, x0}`. */
template<typename Model>
UnscentedKalmanFilter(
    const Model&,
    typename detail::model_shape<Model>::scalar,
    const damp::type_identity_t<design::KalmanNoise<detail::model_shape<Model>::states, 0, typename detail::model_shape<Model>::scalar>>&,
    const damp::type_identity_t<ColVec<detail::model_shape<Model>::states, typename detail::model_shape<Model>::scalar>>&
) -> UnscentedKalmanFilter<Model>;

/** @brief Deduce the filter from its model, with the initial estimate and covariance: `UnscentedKalmanFilter ukf{f, kTs, {.Q = Qc}, x0, P0}`. */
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
