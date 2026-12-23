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
 * Jacobian. The model is the continuous Dynamics ẋ = f(x, u) of model_concepts.hpp, a struct or a
 * captureless lambda (the same object design::linearize and the sim::simulate* plants take),
 * built with its sample time and its process noise, a design::KalmanNoise whose density the
 * filter integrates over each step: `UnscentedKalmanFilter ukf{f, kTs, {.Q = Qc}}`. Each
 * reading comes with its Measurement y = h(x, u) and R; each sigma point is carried over the
 * sample time by one RK4 step of f. A discrete model xₖ₊₁ = f(xₖ, uₖ), marked by its
 * sample_time() (DiscreteDynamics, DiscreteModel), carries each point by one evaluation:
 * `UnscentedKalmanFilter ukf{DiscreteModel{f, kTs}, {.Q = Qd}}`. The unscented transform is accurate to at least
 * second order for any nonlinearity (third order for Gaussian priors),
 * which is why the UKF typically outperforms the EKF on strongly nonlinear
 * problems where first-order linearization is poor.
 *
 * The sigma points are @f$ \hat x @f$ and @f$ \hat x \pm \gamma s_j @f$, @f$ s_j @f$ the columns
 * of the lower-triangular factor S of the covariance, P = S Sᵀ, which the filter carries as
 * ExtendedKalmanFilter and KalmanFilter do (estimation/detail/sqrt_covariance.hpp): it never forms P.
 * The scaling parameters follow the standard @f$(\alpha,\beta,\kappa)@f$ parameterization of the
 * scaled unscented transform.
 *
 * @note Compare with MATLAB®'s unscentedKalmanFilter, whose state transition is discrete and
 *       whose ProcessNoise is a covariance per step, as here on a discrete model; on a continuous
 *       one the noise is a density.
 * @see "Unscented Filtering and Nonlinear Estimation" (Julier & Uhlmann, 2004)
 * @see "The Unscented Kalman Filter for Nonlinear Estimation" (Wan & van der Merwe, 2000)
 * @see "The square-root unscented Kalman filter for state and parameter-estimation" (van der Merwe
 *      & Wan, 2001), ICASSP, https://doi.org/10.1109/ICASSP.2001.940586
 * @see "Optimal State Estimation" (Simon, 2006), §14.3
 */

#include "damp/backend.hpp"
#include "damp/estimation/detail/continuous_noise.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/innovation_gate.hpp" // IWYU pragma: export
#include "damp/estimation/kalman_filter.hpp"   // IWYU pragma: export
#include "damp/estimation/update_status.hpp"   // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/dynamics.hpp"
#include "damp/systems/model_concepts.hpp"

namespace damp {

/**
 * @brief Sets where an UnscentedKalmanFilter's sigma points lie, and how they are weighted.
 *
 * The points lie at @f$\sqrt{n + \lambda}@f$ times the columns of the covariance's factor, with n the
 * states and @f$\lambda = \alpha^2 (n + \kappa) - n@f$.
 */
template<typename T = float>
struct UnscentedSpec {
    /**
     * @brief Spread α of the sigma points, 0.5 by default in float and 10⁻³ in double. In float 10⁻³ would
     * leave n + λ near 10⁻⁶·n, and lose the points' differences to rounding.
     */
    T alpha{damp::is_same_v<T, float> ? T{0.5} : static_cast<T>(1e-3)};
    T beta{static_cast<T>(2)};  ///< Weight β of what is known of the prior's distribution (default 2, for a Gaussian)
    T kappa{static_cast<T>(0)}; ///< Second spread κ, usually 0 or 3 − n (default 0)
};

/**
 * @brief Runs an unscented Kalman filter, which estimates the state of a nonlinear model from sigma points,
 *        without a Jacobian.
 *
 * The filter holds the continuous model ẋ = f(x, u), its sample time and its process noise. Each tick calls
 * `predict(u)` with the input the plant holds over the coming period, and `update(h, y, R)` for each reading,
 * with the function h(x, u) that predicts it. Readings can have any size, and arrive in any order and at any
 * rate. The filter carries 2·NX + 1 points through f and h in place of a linearization, so it is accurate to
 * the second order of any nonlinearity (the third for a Gaussian), where ExtendedKalmanFilter is accurate to
 * the first. It costs more: f is evaluated 2·NX + 1 times as often as in that filter with a Jacobian.
 *
 * @code
 * // a pendulum, θ from the bottom: θ̈ = −(g/l)·sin θ + u
 * constexpr auto pendulum = [](const ColVec<2, float>& x, const ColVec<1, float>& u) {
 *     return ColVec{x[1], (-9.81F * damp::sin(x[0])) + u[0]};
 * };
 * // the sensor reads sin θ
 * constexpr auto sin_theta = [](const ColVec<2, float>& x, const ColVec<1, float>&) { return ColVec{damp::sin(x[0])}; };
 *
 * constexpr float  kTs = 0.01F;
 * constexpr Matrix kQc{{0.0F, 0.0F}, {0.0F, 0.1F}}; // a density on θ̈ [(rad/s²)²·s]
 * constexpr ColVec kX0{0.5F, 0.0F};                 // the estimate it starts from
 * constexpr Matrix kP0{{0.1F, 0.0F}, {0.0F, 0.1F}};  // and its covariance
 * static constinit UnscentedKalmanFilter ukf{pendulum, kTs, {.Q = kQc}, kX0, kP0};
 *
 * // Each tick: the sensor's sin θ, a law on the estimate, then the prediction with its command
 * float tick(float sin_read) {
 *     ukf.update(sin_theta, ColVec{sin_read}, 1e-4F); // the reading, what predicts it, and its variance
 *     const float u = -(2.0F * ukf.state()[1]);         // a damping law on the speed
 *     ukf.predict(ColVec{u});                           // to the next sample, with the input applied now
 *     return u;
 * }
 * @endcode
 *
 * @par Passing a model
 * The model f is a callable that takes the state, a `ColVec<NX, T>`, and the input, a `ColVec<NU, T>`, and
 * returns ẋ as a `ColVec<NX, T>`. It is a lambda without a capture, or a struct with a call operator, whose
 * members can hold the parameters. The filter reads NX, NU, and T from its signature. A function h that
 * predicts a reading takes the same two arguments and returns the reading as a `ColVec<NY, T>`. The u it
 * gets is that of the last `predict`. The same objects work on ExtendedKalmanFilter, and their Jacobians, if
 * they have any, are not used here.
 *
 * A reading that wraps, a heading or a bearing, gives a member `residual(y, y_hat)` that returns y less ŷ
 * the short way round (ResidualMeasurement): the update forms its innovation with it, and the differences of
 * its sigma points' images too, which straddle the cut near ±π.
 *
 * @par Process noise
 * The noise is a KalmanNoise whose Q is a density on ẋ, NX × NX, as `design::kalman` takes one on a
 * continuous plant, so the same Q means the same at any sample time. It has no R, as each reading brings its
 * own: the covariance of that reading as the firmware gets it.
 *
 * @par Discrete model
 * A model xₖ₊₁ = f(xₖ, uₖ) that is discrete to begin with says so with a member `sample_time()`
 * (DiscreteDynamics), or is wrapped as `DiscreteModel{f, kTs}`. The filter is then built without a sample time,
 * as the model gives it, and `predict` carries each sigma point by one evaluation of f:
 * @f$P \leftarrow \mathrm{UT}_f(\hat x, P) + Q_d@f$. Q is then a covariance per step, as `design::kalman`
 * takes one on a discrete plant, and `process_noise_covariance()` returns it.
 *
 * @par Sigma points
 * The constructor's last argument, an `UnscentedSpec`, sets where the points lie and how they are weighted.
 * `alpha` is their spread about the estimate, 0.5 by default in float and 10⁻³ in double. Such a small spread
 * loses its differences to rounding in float. `beta` is 2 by default, which suits a Gaussian, and `kappa`, a
 * second spread, is 0. If one of them is not finite, or α²·(NX + κ) is not positive, the points lie at √NX times
 * the columns of the covariance's factor.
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
 * finite and positive, a reading that is not finite, an
 * h that is not finite at a sigma point, an R that is not positive semidefinite, or a singular innovation
 * covariance. `last_status()` says so, and the filter runs on. An R with a zero variance is a perfect
 * measurement.
 *
 * `valid()` is false for a filter whose Ts is not finite and positive, or whose Q or P₀ is not positive
 * semidefinite and finite. None of these compiles when constant-evaluated. It also becomes false when f is not
 * finite at a sigma point in `predict`. The estimate then stays as it was, `predict` changes nothing and every
 * update is refused, until a `reset()` or a `reset(x0, P0)`.
 *
 * @par Cost
 * `predict` evaluates f 4·(2·NX + 1) times, one RK4 step per sigma point, or 2·NX + 1 times on a discrete
 * model, and an update evaluates h 2·NX + 1
 * times. The counts are fixed, so the worst-case time is bounded.
 *
 * @par Algorithm
 * The filter estimates the state of
 * @f[
 *   \dot x = f(x, u) + w, \qquad y_k = h(x_k, u_k) + v_k ,
 * @f]
 * with w white of density @f$Q_c@f$ and @f$v_k@f$ of covariance R, and u held over each sample time. With φ one
 * RK4 step of f, and @f$\mathrm{UT}@f$ the unscented transform, `predict` computes
 * @f[
 *   P \leftarrow \mathrm{UT}_\phi\bigl(\hat x,\; P + \tfrac{T_s}{2} Q_c\bigr) + \tfrac{T_s}{2} Q_c .
 * @f]
 * On a linear model this is the ExtendedKalmanFilter's `predict`.
 *
 * The filter holds the triangular factor S of the covariance, @f$P = S S^\top@f$, and draws the points
 * @f$\hat x@f$ and @f$\hat x \pm \gamma s_j@f$ from its columns @f$s_j@f$. Here n is NX,
 * @f$\lambda = \alpha^2 (n + \kappa) - n@f$ and @f$\gamma = \sqrt{n + \lambda}@f$. The images under g, which is φ
 * in `predict` and h in an update, enter as differences:
 * @f[
 *   d_j = \frac{g(\hat x + \gamma s_j) - g(\hat x - \gamma s_j)}{2\gamma}, \qquad
 *   e_j = \frac{g(\hat x + \gamma s_j) + g(\hat x - \gamma s_j) - 2\,g(\hat x)}{2\gamma} .
 * @f]
 * The transform's mean is @f$g(\hat x) + m@f$ with @f$m = \gamma^{-1}\sum_j e_j@f$. With D and E the matrices of
 * the columns @f$d_j@f$ and @f$e_j@f$, its covariances are
 * @f[
 *   \operatorname{cov}(g) = D D^\top + E E^\top + (\beta - \alpha^2)\, m m^\top, \qquad
 *   \operatorname{cov}(x, g) = S D^\top .
 * @f]
 * This is the scaled transform rearranged, and no weight in it is negative for β ≥ α². In the usual form, with β
 * = 2 and κ = 0, the center's weight @f$4 - \alpha^2 - \alpha^{-2}@f$ is negative for α below about 0.52, and is
 * about −10⁶ at α = 10⁻³, where it cancels most of the other terms.
 *
 * - `predict` triangularizes @f$[D,\ E,\ \sqrt{\beta - \alpha^2}\,m,\ \Gamma]@f$ by Householder reflections, with
 *   @f$\Gamma \Gamma^\top = \tfrac{T_s}{2} Q_c@f$.
 * - An update takes D as the reading's matrix on the factor, with the noise
 *   @f$R + E E^\top + (\beta - \alpha^2)\, m m^\top@f$, and applies Carlson's triangular update. This is the
 *   usual @f$K = P_{xy} P_{yy}^{-1}@f$ and @f$P \leftarrow P - K P_{yy} K^\top@f$ on the factor.
 *
 * The square-root filter of van der Merwe and Wan needs a Cholesky downdate in every update, which fails in
 * rounding when the result is near singular. Here a downdate is needed only for β < α² with κ < 0. One that
 * fails refuses the reading, or in `predict` makes `valid()` false.
 *
 * @see "The Unscented Kalman Filter for Nonlinear Estimation" (Wan & van der Merwe, 2000)
 * @see "The square-root unscented Kalman filter for state and parameter-estimation" (van der Merwe
 *      & Wan, 2001), ICASSP
 * @see "The scaled unscented transformation" (Julier, 2002), ACC (the weights)
 * @see "New developments in state estimation for nonlinear systems" (Nørgaard, Poulsen & Ravn,
 *      2000), Automatica 36(11) (the first and second differences on the factor's columns)
 * @see "Optimal State Estimation" (Simon, 2006), §14.3 and §8.1 (continuous-time white noise)
 *
 * @note Compare with MATLAB®'s unscentedKalmanFilter, whose state transition is discrete and whose
 *       ProcessNoise is a covariance per step. Here the model is continuous and the noise a density.
 *
 * @tparam Model The model ẋ = f(x, u), or xₖ₊₁ = f(xₖ, uₖ) with a sample_time(): a struct with a call
 *               operator, or a lambda's type.
 * @tparam T     Scalar type (default: the model's).
 */
template<typename Model, typename T = detail::model_shape<Model>::scalar>
    requires detail::shaped_model<Model> && Dynamics<Model, detail::model_shape<Model>::states, detail::model_shape<Model>::inputs, T>
struct UnscentedKalmanFilter {
    static constexpr size_t NX = detail::model_shape<Model>::states;        ///< States
    static constexpr size_t NU = detail::model_shape<Model>::inputs;        ///< Inputs
    static constexpr size_t NSP = (2 * NX) + 1;                             ///< Number of sigma points (not NSIG, a signal.h macro)
    static constexpr bool   discrete = detail::declares_sample_time<Model>; ///< Whether the model is a step xₖ₊₁ = f(xₖ, uₖ) (DiscreteDynamics)

    using Noise = design::KalmanNoise<NX, 0, T>; ///< The process noise, NX × NX: a density on ẋ, or a covariance per step on a discrete model; no measurement (each reading brings its R)

    /** @brief Holds the sigma points' spread and the centre's weight that `predict` and `update` use, from the params(). */
    struct [[nodiscard]] Weights {
        T    gamma{T{1}};      ///< γ = √(n + λ): the points lie at x̂ ± γ·sⱼ, sⱼ the covariance factor's columns
        T    center{T{0}};     ///< The weight of the centre's second-difference term: β − α², or W₀ᶜ when about_mean
        bool about_mean{true}; ///< Whether the second differences are taken about the transform's mean, not the centre's image
    };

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

    /** @brief No residual: spread() takes the images' differences by subtraction. */
    struct Subtract {
        constexpr Subtract() = default;
        /** @brief Built as ResidualOf is, from the reading's function, which it does not read. */
        template<typename H>
        constexpr explicit Subtract(const H& /*h*/) {}
    };

    /** @brief The differences of the images of a reading's sigma points: h's residual(a, b) where it has one (ResidualMeasurement), else Subtract. */
    template<typename H>
    struct ResidualOf {
        const H& h; ///< The reading's function

        template<size_t N>
        [[nodiscard]] constexpr ColVec<N, T> operator()(const ColVec<N, T>& a, const ColVec<N, T>& b) const {
            return h.residual(a, b);
        }
    };

    // ---- members ------------------------------------------------------------------------

    Model                    model_{};                       ///< Dynamics ẋ = f(x, u), or xₖ₊₁ = f(xₖ, uₖ)
    ColVec<NX, T>            x_{};                           ///< Estimate
    Matrix<NX, NX, T>        S_{};                           ///< Lower-triangular factor of the estimate covariance, P = S Sᵀ
    Matrix<NX, NX, T>        Qc_{};                          ///< Process-noise density on ẋ, or covariance per step on a discrete model
    Matrix<NX, NX, T>        Gamma_{};                       ///< Γ, Γ Γᵀ = Q_c·Ts/2, or Q_d on a discrete model, lower triangular, factored once
    T                        Ts_{};                          ///< Sample time [s]
    UnscentedSpec<T>         p_{};                           ///< Unscented transform tuning
    ColVec<NU, T>            u_{};                           ///< The input the last predict held, for the readings' h
    UpdateStatus             last_status_{UpdateStatus::ok}; ///< What the last measurement update did
    detail::InnovationFit<T> fit_{};                         ///< The NIS and the spread of the last reading taken or rejected
    bool                     model_valid_{false};            ///< A Ts finite and positive and a density that factors
    bool                     covariance_valid_{true};        ///< P₀ factored, and every predict since carried
    ColVec<NX, T>            x0_{};                          ///< The estimate it was constructed with, which reset() returns to
    Matrix<NX, NX, T>        S0_{};                          ///< The factor of the covariance it was constructed with, S₀ S₀ᵀ = P₀, which reset() returns to
    bool                     start_valid_{true};             ///< P₀ factored at construction: what valid() returns to on reset()

    // the scaled transform's constants, which compute_weights() takes from p_
    T    gamma_{T{1}};            ///< γ = √(n + λ): the sigma points' spread along each column of S
    T    inv_gamma_{T{1}};        ///< 1/γ
    T    half_inv_gamma_{T{0.5}}; ///< 1/(2γ), the differences' scale
    T    center_weight_{T{0}};    ///< The weight of the centre's term m mᵀ: β − α², or W₀ᶜ about the mean
    T    center_root_{T{0}};      ///< √|center_weight_|
    bool about_mean_{true};       ///< The second differences taken about the mean (β < α² or no prior term)

public:
    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs a filter with no model, which is not `valid()` until it is assigned one. */
    constexpr UnscentedKalmanFilter() { compute_weights(); }

    /**
     * @brief Constructs the filter from its model, its sample time, its process noise, and the initial estimate.
     *
     * A Ts that is not finite and positive, or a Q or a P0 that is not positive semidefinite and finite, does
     * not compile when constant-evaluated. At run time `valid()` is false and the filter changes nothing.
     *
     * @param model     The model ẋ = f(x, u), a callable.
     * @param Ts        Sample time that `predict` integrates over [s], > 0.
     * @param noise     The process noise, a KalmanNoise with Q alone: a density on ẋ, NX × NX, positive semidefinite.
     * @param x0        Initial estimate (default: 0).
     * @param P0        Initial covariance, positive semidefinite (default: the identity).
     * @param unscented Spread and weights of the sigma points, α, β, and κ (see Sigma points).
     */
    constexpr UnscentedKalmanFilter(
        const Model&             model,
        T                        Ts,
        const Noise&             noise,
        const ColVec<NX, T>&     x0 = ColVec<NX, T>{},
        const Matrix<NX, NX, T>& P0 = Matrix<NX, NX, T>::identity(),
        const UnscentedSpec<T>&  unscented = UnscentedSpec<T>{}
    )
        requires(!discrete)
        : model_(model),
          x_(x0),
          Qc_(noise.Q),
          Ts_(damp::finite_positive(Ts) ? Ts : T{0}),
          p_(unscented),
          model_valid_(detail::continuous_filter_usable(Ts, noise.Q)) {
        if (model_valid_) {
            Gamma_ = detail::half_step_noise_factor(noise.Q, Ts);
        }
        start_at(P0);
        compute_weights();
    }

    /**
     * @brief Constructs the filter from a discrete model, its process noise, and the initial estimate.
     *
     * The sample time is the model's `sample_time()`. One that is not finite and positive, or a Q or a P0 that is
     * not positive semidefinite and finite, does not compile when constant-evaluated. At run time `valid()` is
     * false and the filter changes nothing.
     *
     * @param model     The model xₖ₊₁ = f(xₖ, uₖ), a callable with a member sample_time().
     * @param noise     The process noise, a KalmanNoise with Q alone: a covariance per step, NX × NX, positive semidefinite.
     * @param x0        Initial estimate (default: 0).
     * @param P0        Initial covariance, positive semidefinite (default: the identity).
     * @param unscented Spread and weights of the sigma points, α, β, and κ (see Sigma points).
     */
    constexpr UnscentedKalmanFilter(
        const Model&             model,
        const Noise&             noise,
        const ColVec<NX, T>&     x0 = ColVec<NX, T>{},
        const Matrix<NX, NX, T>& P0 = Matrix<NX, NX, T>::identity(),
        const UnscentedSpec<T>&  unscented = UnscentedSpec<T>{}
    )
        requires discrete
        : model_(model),
          x_(x0),
          Qc_(noise.Q),
          Ts_(damp::finite_positive(static_cast<T>(model.sample_time())) ? static_cast<T>(model.sample_time()) : T{0}),
          p_(unscented),
          model_valid_(detail::continuous_filter_usable(static_cast<T>(model.sample_time()), noise.Q)) {
        if (model_valid_) {
            Gamma_ = detail::process_noise_factor(Matrix<NX, NX, T>::identity(), noise.Q);
        }
        start_at(P0);
        compute_weights();
    }

    /**
     * @brief Refuses a sample time beside a discrete model, which gives its own.
     */
    template<typename... Rest>
        requires discrete
    constexpr UnscentedKalmanFilter(const Model& /*model*/, T /*Ts*/, const Noise& /*noise*/, const Rest&... /*rest*/) {
        static_assert(!discrete, "A discrete model gives its own sample time: UnscentedKalmanFilter ukf{DiscreteModel{f, kTs}, {.Q = Qd}}, without Ts.");
    }

    /** @brief Refuses a process noise that is not NX × NX in the model's scalar. */
    template<typename... Rest>
        requires(!discrete)
    constexpr UnscentedKalmanFilter(const Model& /*model*/, T /*Ts*/, const detail::MisfitNoise<NX, T>& /*noise*/, const Rest&... /*rest*/) {
        detail::refuse_misfit_noise<detail::MisfitNoise<NX, T>, NX, T>();
    }

    /** @brief Refuses a process noise that is not NX × NX in the model's scalar. */
    template<typename... Rest>
        requires discrete
    constexpr UnscentedKalmanFilter(const Model& /*model*/, const detail::MisfitNoise<NX, T>& /*noise*/, const Rest&... /*rest*/) {
        detail::refuse_misfit_noise<detail::MisfitNoise<NX, T>, NX, T>();
    }

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Propagates the estimate and its covariance over one sample time with the input `u`.
     *
     * A filter that is not valid() changes nothing. When f gives a value that is not finite at a sigma point,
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
     * A refused reading changes nothing, and `last_status()` says so. `nis()` and `log_likelihood()` read what
     * the update made of it.
     *
     * @param h Callable h(x, u) that returns the predicted reading, with an optional `residual(y, y_hat)` for a reading that wraps.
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
     * @brief Overwrites the estimate, to clamp it or to wrap an angle between updates, with the covariance and the last input kept.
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
     * @brief Restarts the filter from an estimate and its covariance, with the model, the noise, and the sigma
     *        points' parameters kept.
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
    /** @brief Returns the normalized innovation squared νᵀ·S⁻¹·ν of the last reading taken or rejected, S = P_yy + R: 0 before any. */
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
    /** @brief Returns the spread and the weights of the sigma points, as given. */
    [[nodiscard]] constexpr const UnscentedSpec<T>& params() const { return p_; }
    /** @brief Returns the sample time that `predict` integrates over [s], or 0 when the one given was not finite and positive. */
    [[nodiscard]] constexpr T sample_time() const { return Ts_; }

    /** @brief Returns the sigma points' spread and the centre's weight, as the filter took them from its params(). */
    constexpr Weights weights() const { return {.gamma = gamma_, .center = center_weight_, .about_mean = about_mean_}; }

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

    /**
     * @brief The scaled transform's constants: γ = √(n + λ) and the centre's term, about g(x̂) with
     *        the weight β − α² when it is ≥ 0, else about the mean with the weight W₀ᶜ; and what a
     *        tick reads of them, 1/γ, 1/(2γ), and √|w|, taken here once
     *
     * A non-finite α, β, or κ (or one whose λ or prior term is not finite) has no transform to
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

    // ---- the tick helpers ---------------------------------------------------------------

    /** @brief The step of `predict` over @p dt, with Γ for it (Γ Γᵀ = Q_c·dt/2, or Q_d on a discrete model): each sigma point by RK4 or the model's own step, the factor from their images. */
    constexpr void propagate(const ColVec<NU, T>& u, T dt, const Matrix<NX, NX, T>& Gamma) {
        Matrix<NX, NX, T> drawn = S_;
        if constexpr (!discrete) {
            detail::sqrt_add_noise(drawn, Gamma); // P + Q_c·dt/2: the half carried through the step
        }
        const auto step = [&](const ColVec<NX, T>& x) {
            if constexpr (discrete) {
                return ColVec<NX, T>(model_(x, u)); // the model is its own step, and Q_d all comes after it
            } else {
                return detail::rk4_step<NX, NU, T>(model_, x, u, dt);
            }
        };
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
                E(i, NX + 1 + j) = Gamma(i, j); // the half added after the step, or all of Q_d on a discrete model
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

    /** @brief The update on the sigma points' images, with h's residual where it has one, its fit kept, behind @p gate (detail::NoGate or an InnovationGate). */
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
        const auto noise = detail::reading_noise_factor(R);
        if (!noise.valid) {
            last_status_ = UpdateStatus::refused; // R is not a covariance
            return;
        }
        using Difference = damp::conditional_t<ResidualMeasurement<H, NY, T>, ResidualOf<H>, Subtract>; // h's residual where it has one
        last_status_ = detail::correct_estimate(x_, [this, &h, y, &noise, &gate](ColVec<NX, T>& xhat) {
            Images<NY> images{detail::unfilled};
            if (!spread([this, &h](const ColVec<NX, T>& x) { return ColVec<NY, T>(h(x, u_)); }, xhat, S_, images, Difference{h})) {
                return UpdateStatus::refused; // h is not finite at a sigma point
            }
            Matrix<NY, NY, T>     L = noise.L;
            Matrix<NY, NX + 1, T> E{detail::unfilled}; // [E, √w·m]: every column written, column NX by center_term
            for (size_t i = 0; i < NY; ++i) {
                for (size_t j = 0; j < NX; ++j) {
                    E(i, j) = images.second(i, j);
                }
            }
            if (!center_term(L, E, images.offset)) {
                return UpdateStatus::refused; // Pyy is not a covariance: the transform's weights give none
            }
            ColVec<NY, T> nu{detail::unfilled};
            if constexpr (ResidualMeasurement<H, NY, T>) {
                nu = h.residual(y, images.center) - images.offset; // y less the transform's mean, never formed where it wraps
            } else {
                nu = y - (images.center + images.offset);
            }
            // L is this update's factor of R̃, so its pivots' reciprocals are taken here, once.
            return detail::sqrt_measurement_update_on_factor(
                S_, xhat, nu, images.first, L, detail::reading_noise_scale(L), detail::GivenRowReach<NY, T>{images.reach}, fit_, gate
            );
        });
    }

    // ---- the sigma points ---------------------------------------------------------------

    /**
     * @brief The images of the 2n+1 sigma points about @p xhat with factor @p S through @p image,
     *        as differences, into @p out (its reach zero on entry): false if one is not finite, @p out then
     *        not to be used
     *
     * Written into the caller's Images, not returned in an optional, which would copy it out. The
     * divisions by γ are multiplications by the reciprocals compute_weights() took. A reading with a
     * residual (ResidualMeasurement) passes it as @p less: the differences are then taken from each
     * image's residual against the centre's, so images that straddle a wrap are differenced the short way.
     */
    template<size_t N, typename Image, typename Difference = Subtract>
    [[nodiscard]] constexpr bool spread(const Image& image, const ColVec<NX, T>& xhat, const Matrix<NX, NX, T>& S, Images<N>& out, const Difference& less = {}) const {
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
            ColVec<N, T>       up{detail::unfilled}; // g(x̂ + γs_j) − g(x̂) and g(x̂ − γs_j) − g(x̂) through the reading's residual
            ColVec<N, T>       down{detail::unfilled};
            if constexpr (!damp::is_same_v<Difference, Subtract>) {
                up = less(plus, out.center);
                down = less(minus, out.center);
            }
            for (size_t r = 0; r < N; ++r) {
                T e{};
                if constexpr (damp::is_same_v<Difference, Subtract>) {
                    out.first(r, j) = (plus[r] - minus[r]) * half;
                    e = ((plus[r] + minus[r]) - (T{2} * out.center[r])) * half;
                } else {
                    out.first(r, j) = (up[r] - down[r]) * half; // never across the cut where the images straddle it
                    e = (up[r] + down[r]) * half;
                }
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
        detail::triangularize<detail::FactorShape::dense>(W, E);
        return (center_weight_ >= T{0}) || detail::cholesky_downdate(W, ColVec<N, T>(m * root));
    }
};

/** @brief Deduce the filter from its model, a struct or a captureless lambda: `UnscentedKalmanFilter ukf{f, kTs, {.Q = Qc}}`. */
template<typename Model>
UnscentedKalmanFilter(
    const Model&,
    typename detail::model_shape<Model>::scalar,
    const damp::type_identity_t<design::KalmanNoise<detail::model_shape<Model>::states, 0, typename detail::model_shape<Model>::scalar>>&
) -> UnscentedKalmanFilter<Model>;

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

/** @brief Deduce the filter from its model, with the initial estimate, covariance, and transform tuning. */
template<typename Model>
UnscentedKalmanFilter(
    const Model&,
    typename detail::model_shape<Model>::scalar,
    const damp::type_identity_t<design::KalmanNoise<detail::model_shape<Model>::states, 0, typename detail::model_shape<Model>::scalar>>&,
    const damp::type_identity_t<ColVec<detail::model_shape<Model>::states, typename detail::model_shape<Model>::scalar>>&,
    const damp::type_identity_t<Matrix<detail::model_shape<Model>::states, detail::model_shape<Model>::states, typename detail::model_shape<Model>::scalar>>&,
    const damp::type_identity_t<UnscentedSpec<typename detail::model_shape<Model>::scalar>>&
) -> UnscentedKalmanFilter<Model>;

/** @brief Refuses a process noise that is not NX × NX in the model's scalar: deduced, for the constructor to say so. */
template<typename Model, typename... Rest>
UnscentedKalmanFilter(const Model&, typename detail::model_shape<Model>::scalar, const damp::type_identity_t<detail::MisfitNoise<detail::model_shape<Model>::states, typename detail::model_shape<Model>::scalar>>&, const Rest&...)
    -> UnscentedKalmanFilter<Model>;

/** @brief Refuses the same beside a discrete model. */
template<typename Model, typename... Rest>
    requires detail::declares_sample_time<Model>
UnscentedKalmanFilter(const Model&, const damp::type_identity_t<detail::MisfitNoise<detail::model_shape<Model>::states, typename detail::model_shape<Model>::scalar>>&, const Rest&...) -> UnscentedKalmanFilter<Model>;

/** @brief Deduce the filter from a discrete model, which gives its sample time: `UnscentedKalmanFilter ukf{DiscreteModel{f, kTs}, {.Q = Qd}}`. */
template<typename Model>
    requires detail::declares_sample_time<Model>
UnscentedKalmanFilter(const Model&, const damp::type_identity_t<design::KalmanNoise<detail::model_shape<Model>::states, 0, typename detail::model_shape<Model>::scalar>>&)
    -> UnscentedKalmanFilter<Model>;

/** @brief Deduce the filter from a discrete model, with the initial estimate: `UnscentedKalmanFilter ukf{DiscreteModel{f, kTs}, {.Q = Qd}, x0}`. */
template<typename Model>
    requires detail::declares_sample_time<Model>
UnscentedKalmanFilter(
    const Model&,
    const damp::type_identity_t<design::KalmanNoise<detail::model_shape<Model>::states, 0, typename detail::model_shape<Model>::scalar>>&,
    const damp::type_identity_t<ColVec<detail::model_shape<Model>::states, typename detail::model_shape<Model>::scalar>>&
) -> UnscentedKalmanFilter<Model>;

/** @brief Deduce the filter from a discrete model, with the initial estimate and covariance: `UnscentedKalmanFilter ukf{DiscreteModel{f, kTs}, {.Q = Qd}, x0, P0}`. */
template<typename Model>
    requires detail::declares_sample_time<Model>
UnscentedKalmanFilter(
    const Model&,
    const damp::type_identity_t<design::KalmanNoise<detail::model_shape<Model>::states, 0, typename detail::model_shape<Model>::scalar>>&,
    const damp::type_identity_t<ColVec<detail::model_shape<Model>::states, typename detail::model_shape<Model>::scalar>>&,
    const damp::type_identity_t<Matrix<detail::model_shape<Model>::states, detail::model_shape<Model>::states, typename detail::model_shape<Model>::scalar>>&
) -> UnscentedKalmanFilter<Model>;

/** @brief Deduce the filter from a discrete model, with the initial estimate, covariance, and transform tuning. */
template<typename Model>
    requires detail::declares_sample_time<Model>
UnscentedKalmanFilter(
    const Model&,
    const damp::type_identity_t<design::KalmanNoise<detail::model_shape<Model>::states, 0, typename detail::model_shape<Model>::scalar>>&,
    const damp::type_identity_t<ColVec<detail::model_shape<Model>::states, typename detail::model_shape<Model>::scalar>>&,
    const damp::type_identity_t<Matrix<detail::model_shape<Model>::states, detail::model_shape<Model>::states, typename detail::model_shape<Model>::scalar>>&,
    const damp::type_identity_t<UnscentedSpec<typename detail::model_shape<Model>::scalar>>&
) -> UnscentedKalmanFilter<Model>;

} // namespace damp
