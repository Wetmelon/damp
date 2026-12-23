// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file kalman.hpp
 * @brief Steady-state Kalman filter design (design::kalman). Its result (ObserverResult) and the
 *        recursive KalmanFilter are in kalman_filter.hpp, which this header exports
 *
 * design::kalman, design::observer's front end for a noise spec, solves the filter DARE for the
 * steady-state covariance P∞ and gains: the innovation gain M (MATLAB®'s Mx) and the predictor
 * gain L = A M (MATLAB®'s L). For a fixed (steady-state) gain, run the design on
 * FixedGainObserver (fixed_gain_observer.hpp), the fixed-gain observer the LQ and MPC laws hold:
 * `FixedGainObserver obs{design::kalman(sys, noise)}`. KalmanFilter propagates its covariance each
 * tick, for a reading whose R or C changes at run time, or one that arrives at no fixed rate.
 * A gain placed at error poles or given is design::observer's (observer.hpp), on the same model
 * and in the same result template, ObserverResult.
 *
 * @code
 * using namespace damp;
 * constexpr double     kTs = 0.01;
 * // position read
 * constexpr StateSpace kCart{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
 * constexpr auto       kCartD = *discretize(kCart, kTs);
 * constexpr Matrix     kQd{{1e-8, 0.0}, {0.0, 1e-6}}; // the covariance a step adds
 * constexpr double     kSigma2 = 1e-4;                // each reading's variance [m²]
 * // discrete plant: Q a per-step covariance, R each reading's variance
 * constexpr auto kRes = design::kalman(kCartD, design::KalmanNoise{.Q = kQd, .R = kSigma2});
 * // continuous plant: Q a density, integrated over the period (Van Loan), R the same per-reading variance
 * constexpr auto kResC = design::kalman(
 *     kCart, kTs, design::KalmanNoise{.Q = Matrix{{0.0, 0.0}, {0.0, 1e-4}}, .R = kSigma2});
 *
 * // a filter on [x; d]: the disturbance model carries d's random walk, the noise is unchanged, and d̂ stays within ±2
 * constexpr auto kResD = design::kalman(
 *     kCartD,
 *     design::KalmanNoise{.Q = kQd, .R = kSigma2},
 *     design::InputDisturbance{.walk = Matrix{{1e-6}}},
 *     design::DisturbanceLimits{.lower = {-2.0}, .upper = {2.0}});
 *
 * // the fixed gain M (fixed_gain_observer.hpp); a failed design does not compile
 * static constinit FixedGainObserver obs{kRes.as<float>()};
 * static constinit KalmanFilter      filt{kRes.as<float>()}; // the recursive filter, P∞ its initial P
 * static constinit Law<kResD, float> load;                   // [x; d] on the design's constants
 *
 * // Each tick, with the position read and the force applied over the last period
 * float tick(float position, float u_last) {
 *     const ColVec y{position};
 *     const ColVec u{u_last};
 *     obs.predict(u);
 *     obs.update(y, {.max_nis = 6.63F}); // a reading past 1 % of good ones is rejected: obs.last_status()
 *     filt.predict(u);
 *     filt.update(y);
 *     load.predict(u);
 *     load.update(y);
 *     return load.disturbance_estimate(); // within ±2
 * }
 * @endcode
 */

#include "damp/backend.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/options.hpp"
#include "damp/design/plant_model.hpp"
#include "damp/design/riccati.hpp"
#include "damp/estimation/detail/kalman_design.hpp"
#include "damp/estimation/kalman_filter.hpp" // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"

namespace damp {

namespace design {

/**
 * @brief Computes the covariance that a continuous process noise adds to a sampled model over one period.
 *
 * Converts a process-noise density on a continuous plant to the covariance per step of its sampled model,
 * by Van Loan's method. `design::kalman`, `design::observer`, and `design::mhe` do this themselves on a
 * continuous plant. Use this function to give a design on a discrete plant its Q.
 *
 * Take the model from `discretize` at the same Ts:
 *
 * @code
 * // A double integrator: x = [position, speed], noise on the acceleration
 * constexpr double     kTs = 0.01;
 * constexpr StateSpace plant{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
 * constexpr Matrix     G{{0.0}, {1.0}};
 * constexpr Matrix     Qc{{0.5}}; // the acceleration's density [(m/s²)²·s]
 * constexpr auto       kPlantD = discretize(plant, kTs);                            // optional: the model
 * constexpr auto       kQd = design::discretize_process_noise(plant.A, G, Qc, kTs); // optional: its Q per step, 2 × 2
 * static_assert(kPlantD.has_value() && kQd.has_value());
 * @endcode
 *
 * The result is a full NX × NX covariance on the states, so the discrete model has G = I.
 *
 * @par Algorithm
 * For @f$ \dot x = A x + G w @f$ with white @f$ w @f$ of intensity (power spectral density)
 * @f$ Q_c @f$, the noise a sampled model accumulates over one period has covariance
 * @f[
 *   Q_d = \int_0^{T_s} e^{A\tau} G Q_c G^\top e^{A^\top \tau}\, d\tau .
 * @f]
 * One matrix exponential gives it exactly (Van Loan, 1978):
 * @f[
 *   \exp\!\left( \begin{bmatrix} -A & G Q_c G^\top \\ 0 & A^\top \end{bmatrix} T_s \right)
 *     = \begin{bmatrix} M_{11} & M_{12} \\ 0 & M_{22} \end{bmatrix}, \quad
 *   Q_d = M_{22}^\top M_{12}.
 * @f]
 * For a short period @f$ Q_d \approx G Q_c G^\top T_s @f$; the exact form keeps the
 * correlation the dynamics build between states within a sample (a double integrator's
 * position picks up @f$ T_s^3/3 @f$ of the velocity noise). It is computed without that
 * exponential, whose product cancels on a fast stable mode: by the integral's own series over a
 * fraction of the period, then doubled up to @f$ T_s @f$.
 *
 * @note Compare with MATLAB®'s kalmd(sys, Qn, Rn, Ts), which does this step inside.
 * @see "Computing Integrals Involving the Matrix Exponential" (Van Loan, 1978),
 *      IEEE TAC 23(3), https://doi.org/10.1109/TAC.1978.1101743
 * @see "Optimal State Estimation" (Simon, 2006), §8.1
 * @see design::discretize_lqr_cost, the same construction for an LQR cost integral
 *
 * @param A  State matrix of the continuous plant (NX × NX).
 * @param G  Input matrix of the process noise (NX × NW).
 * @param Qc Density of the process noise on the inputs of G, (units of w)²·s, NW × NW, positive semidefinite.
 * @param Ts Sample period [s], finite and positive.
 * @return The covariance per step (NX × NX, symmetric), or `damp::nullopt` when an entry or the result is not
 *         finite, or when `Ts` is not finite and positive.
 */
template<size_t NX, size_t NW, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<NX, NX, T>> discretize_process_noise(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NW, T>& G,
    const Matrix<NW, NW, T>& Qc,
    T                        Ts
) {
    if (!damp::finite_positive(Ts)) {
        return damp::nullopt; // a negative period integrates to a negative covariance
    }
    //! Q_d = ∫₀^Ts e^{Aτ} G Q_c Gᵀ e^{Aᵀτ} dτ: the Van Loan integral with F = Aᵀ
    const Matrix<NX, NX, T> W = G * Qc * G.t();
    return detail::van_loan_integral(Matrix<NX, NX, T>(A.t()), W, Ts);
}

/**
 * @brief Designs the steady-state Kalman filter on a discrete plant, its gain from the filter DARE
 *        for the process noise Q and the measurement noise R.
 *
 * Designs a steady-state Kalman filter, which estimates a plant's states from noisy readings with a constant
 * gain. Its innovation gain M minimizes the steady-state error covariance, for process noise of covariance Q
 * and measurement noise of covariance R. `design::kalman` is
 * `design::observer` with a KalmanNoise, under the name you would search for: the same design and the
 * same result, the Kalman kind of ObserverResult (KalmanResult). Run the result on FixedGainObserver,
 * which holds M and updates no covariance (`FixedGainObserver obs{res}`), or on KalmanFilter, which
 * starts from P∞ and propagates P each tick (`KalmanFilter filt{res}`).
 *
 * This form takes a discrete plant (Ts > 0), with Q the covariance added per step. There is no
 * continuous-time (Kalman–Bucy) design. For a continuous plant with a noise density, pass the sample
 * time as well: `kalman(sys, Ts, noise)` discretizes both.
 *
 * The noise is the argument after the plant, a KalmanNoise spelled and sized to the plant. Bare braces
 * and a noise of another size do not compile, and neither does a gain spec (a KalmanNoise,
 * ObserverPoles, or an ObserverGain) among the trailing options. To place the error poles or give the
 * gain, use `design::observer`, which does it on the same model.
 *
 * The plant is a StateSpace or a linearization, the result of `design::linearize`, which carries its
 * operating point. A design about a point, the linearization's or an OperatingPoint option's, keeps it
 * as the result's `operating_point`. Its runtime takes absolute readings and inputs and reports an
 * absolute estimate. A linearization that failed is refused with its own status.
 *
 * @code
 * // A cart sampled at kTs: x = [position, speed], u = force per unit mass, y = position
 * constexpr double     kTs = 0.01;
 * constexpr StateSpace kCart{
 *     .A = Matrix{{1.0, kTs}, {0.0, 1.0}}, .B = Matrix{{0.5 * kTs * kTs}, {kTs}}, .C = Matrix{{1.0, 0.0}}, .Ts = kTs};
 * // Q: the covariance the model's error adds per step; R: each position reading's variance [m²]
 * constexpr auto kRes = design::kalman(kCart, design::KalmanNoise{.Q = diag(1e-8, 1e-4), .R = 1e-6});
 * static constinit FixedGainObserver obs{kRes.as<float>()}; // the fixed gain M; a failed design does not compile
 * static constinit KalmanFilter      filt{kRes.as<float>()}; // or the recursive filter, from P∞
 *
 * // Each tick: the reading y, and the force u applied over the last period
 * ColVec<2, float> tick(float y, float u) {
 *     return obs.step(ColVec{y}, ColVec{u}); // predict with u, then correct with y: [position, speed]
 * }
 * @endcode
 *
 * @param sys The discrete plant, a StateSpace or a linearization that carries its operating point, with the noise entering through G and H.
 * @param noise The noise, a KalmanNoise sized to the plant: Q the process covariance per step, R the covariance of each sample's readings.
 * @param opts The options, in any order, at most one of each kind.
 * @return The design, an @ref ObserverResult of the Kalman kind (KalmanResult), on the plant and a disturbance model's d: the gains L and M, the error poles e, the covariance P, and the status.
 *
 * @par Options
 * - `InputDisturbance`, `OutputDisturbance`, `PlantDisturbance`, `CustomDisturbance`: the filter
 *   estimates [x; d], with ND integrating disturbances after the plant's state. The plant's process
 *   noise enters through G as without one, and the model's `walk` is the covariance of d's random walk
 *   per step, so G is blkdiag(G, I) on [x; d]. The readings must detect d, so ND ≤ NY, else it does not
 *   compile.
 * - `MeasuredDisturbance`: the known d is an input after u, and the model's D is [D, 0]. M, L, and P are
 *   those of the design without it, as d is not noise. Predict with [u; d].
 * - `OperatingPoint`: the result carries the point as `operating_point`, on the filter's model before
 *   the disturbance: the plant's x, each input delay state at the point's u, and each late reading's at
 *   its y. The runtime forms u − u_op and y − y_op itself, and its estimate is absolute
 *   (FixedGainObserver, KalmanFilter).
 * - `DisturbanceLimits`: the result holds the box as `limits.disturbance`, and both runtimes clamp d̂ into
 *   it, FixedGainObserver and the recursive KalmanFilter. M, L, and P are those of the design without it.
 * - `InitialEstimate`: x̂₀ of both runtimes, as their `reset(x0)` takes it: one entry per state of the
 *   model before the disturbance (the plant's, an InputDelay's delay states, and an OutputDelay's late
 *   readings), or one per state with d̂₀ last. The result holds it less the point, `x0`.
 * - `InitialCovariance`: P₀ of the recursive KalmanFilter, the result's `P0`, in place of P. The
 *   fixed-gain observer has no covariance and ignores it.
 *
 * @par Errors
 * - `invalid_sample_time`: the plant is not discrete (Ts ≤ 0). There is no continuous-time design.
 * - `non_finite_model`: an entry of A, B, C, D, G, or H is not finite. With a disturbance model, also
 *   a B_d or C_d that is not finite, and with a MeasuredDisturbance, a B_d that is not finite.
 * - `bad_weights`: an entry of Q or R is not finite; Q or R is not symmetric and positive
 *   semidefinite; or the process noise leaves a mode on the unit circle unexcited (GQGᵀ does not reach
 *   it, such as a constant bias with no noise on it), which has no stabilizing filter. With a
 *   disturbance model, also a `walk` that is not positive definite.
 * - `not_detectable`: (A, C) is not detectable, so no gain stabilizes the filter; or the readings do not
 *   detect the disturbance model's d. The rank of `[A − I, B_d; C, C_d]`, on the filter's model before d,
 *   is then below that model's states plus ND.
 * - `singular`: the innovation covariance S = C·P·Cᵀ + H·R·Hᵀ, which the gain inverts, is singular, or
 *   its Cholesky factor's inverse, which the runtimes whiten each reading with for the NIS, is not
 *   finite. A singular R alone is accepted: a reading, or a combination of readings, with no noise of its own.
 * - `not_converged`: the DARE does not converge.
 * - `invalid_parameter`: the operating point has an entry that is not finite, or the DisturbanceLimits is
 *   not a box (an end is NaN or ±Inf, or the lower end is above the upper one). An InitialEstimate
 *   entry that is not finite, or an InitialCovariance that is not positive semidefinite and finite.
 * - `not_at_rest`: the plant is a linearization whose point is not an equilibrium of its model
 *   (`LinearizationResult::drift`). The filter would predict no motion at x_op under u_op, where the
 *   model moves.
 * - `output_offset`: the plant is a linearization without an OperatingPoint, and its output at the
 *   origin, h(0, 0), is not 0. The filter, about no point, would take that offset for a deviation.
 *
 * @par Algorithm
 * The filter is designed for the discrete model
 * @f[
 *   x_{k+1} = A x_k + B u_k + G w_k, \qquad y_k = C x_k + D u_k + H v_k,
 * @f]
 * with @f$w \sim \mathcal{N}(0, Q)@f$ and @f$v \sim \mathcal{N}(0, R)@f$, where Q is `noise.Q` and R is
 * `noise.R`. The gain minimizes the steady-state error covariance
 * @f$P = E[(x - \hat x)(x - \hat x)^\top]@f$, the solution of the filter DARE
 * @f[
 *   P = A P A^\top + G Q G^\top - A P C^\top (C P C^\top + H R H^\top)^{-1} C P A^\top .
 * @f]
 * The innovation gain is then @f$M = P C^\top (C P C^\top + H R H^\top)^{-1}@f$ (MATLAB®'s Mx, the
 * current-form gain), and the predictor gain is L = A·M (MATLAB®'s L).
 *
 * The solve is the control-form `dare` on the dual, P = dare(Aᵀ, Cᵀ, GQGᵀ, HRHᵀ). Use `dare` with that
 * dual only when you need P alone, and this design when you need the estimator's gains.
 *
 * With a disturbance model the same DARE runs on the model on [x; d],
 * @f[
 *   x_{k+1} = A x_k + B u_k + B_d d_k, \qquad d_{k+1} = d_k + w_{d,k}, \qquad
 *   y_k = C x_k + C_d d_k + D u_k ,
 * @f]
 * with the process noise @f$\operatorname{blkdiag}(Q, \text{walk})@f$ through
 * @f$\operatorname{blkdiag}(G, I)@f$.
 *
 * @note Compare with MATLAB®'s kalman(sys, Q, R), whose outputs are [kest, L, P, Mx], and
 *       dlqe(A, G, C, Q, R), whose outputs are [M, P]; the latter is matlab::dlqe in matlab.hpp.
 *
 * @see dare — control-form DARE solver; filter form via dual (Aᵀ, Cᵀ, …)
 * @see design::state_feedback with a KalmanNoise — pairs this M with LQR’s K
 * @see "Optimal State Estimation" (Simon, 2006), §5.3–5.4
 * @see "Disturbance Models for Offset-Free Model-Predictive Control" (Pannocchia & Rawlings,
 *      2003), AIChE Journal 49(2)
 * @see "Disturbance modeling for offset-free linear model predictive control" (Muske &
 *      Badgwell, 2002), Journal of Process Control 12(5)
 */
template<PlantModel P, typename Noise = detail::Unspelled, typename... Opts>
    requires(!damp::is_arithmetic_v<Noise>)
[[nodiscard]] constexpr auto kalman(const P& sys, const Noise& noise = Noise{}, const Opts&... opts) {
    return detail::filter_about<Opts...>(sys, detail::kalman_spec_of<detail::Domain::plant>(detail::plant_of(sys), detail::plant_scalar_t<P>{0}, noise, opts...), opts...);
}

/**
 * @brief Designs the steady-state Kalman filter for a continuous plant sampled at Ts, discretizing
 *        the process-noise density with the plant (ZOH, Van Loan) and taking each reading's noise
 *        as a variance.
 *
 * This is the continuous-discrete (sampled-data) Kalman design. It discretizes the plant by ZOH at Ts,
 * and the process-noise density over one period by `discretize_process_noise` (Van Loan), then designs
 * the discrete filter as `kalman(sys, noise)` does. The result holds the discrete model and its noise:
 * `sys` is sampled at Ts with G = I, as Q_d is a full NX × NX covariance on the states, `Q` is Q_d, and
 * `R` is `noise.R`. It deploys as any other KalmanResult.
 *
 * On this form the two fields of the noise are not the same kind of number, and KalmanNoise gives the
 * reasons. `noise.Q` is a density, since the plant integrates the process noise between readings. The
 * same number means the same at any rate: never multiply it by Ts. `noise.R` is the covariance of each
 * sample's readings, since a reading is taken at an instant, with the variance its sensor gives it at
 * any rate. The design uses it as it is. Log the sensor at rest and take the variance, or give the
 * datasheet's noise density to `reading_variance` (σ² = ASD²·B, with B the noise bandwidth of the
 * configured sensor filter). MATLAB®'s kalmd uses R/Ts instead, which assumes an integrate-and-dump
 * sampler, a reading averaged over one period.
 *
 * The options are those of `kalman(sys, noise, opts…)` and mean the same, and this form also takes the
 * delays. Its errors past the discretization are the discrete form's.
 *
 * @code
 * // A heater: ẋ = −0.1·x + 0.05·u [K/s], x its temperature and u its power [W], read by a thermocouple
 * constexpr double     kTs = 0.01;
 * constexpr StateSpace kHeater{.A = Matrix{{-0.1}}, .B = Matrix{{0.05}}, .C = Matrix{{1.0}}};
 * // Q: a density [K²/s], integrated over each period; R: the reading's variance, 0.2 K RMS [K²]
 * constexpr design::KalmanNoise kNoise{.Q = 1e-3, .R = 0.04};
 * constexpr auto kNow = design::kalman(kHeater, kTs, kNoise);
 * constexpr auto kDriven = design::kalman(kHeater, kTs, kNoise, design::InputDelay<3>{0.022}); // the power 22 ms late
 * constexpr auto kLate = design::kalman(kHeater, kTs, kNoise, design::OutputDelay<2>{0.015});  // the reading 15 ms late
 * @endcode
 *
 * @param sys The continuous plant, a StateSpace or a linearization that carries its operating point, with the noise entering through G and H.
 * @param Ts The filter's sample period [s], finite and positive.
 * @param noise The noise, a KalmanNoise sized to the plant: Q the process-noise density, never multiplied by Ts; R the covariance of each sample's readings, a variance and not a density.
 * @param opts The options, in any order, at most one of each kind.
 * @return The design, an @ref ObserverResult of the Kalman kind (KalmanResult), on the discretized plant, its delay states, and d (G = I; with an InputDelay alone, [I; 0]): L, M, e, P, and the status.
 *
 * @par Options
 * - `InputDisturbance`, `OutputDisturbance`, `PlantDisturbance`, `CustomDisturbance`: the process noise
 *   is one period of ẋ = Ax + Bu + B_d d + Gw, ḋ = w_d, with the density `noise.Q` on w and the model's
 *   `walk`, a density too, on w_d. The discretization (Van Loan) includes the cross terms, as the walk of
 *   d moves x within the period. G is then I on [x; d].
 * - `InputDelay`: the filter is on the model `discretize(sys, Ts, delay)`: the plant, then the delay
 *   states v(k−1) … v(k−N) of the inputs still on their way. The process noise acts on the plant and not
 *   through the delay, so Q_d is the plant's over the period, the delay states take none, and G is
 *   [I; 0]. The filter carries the delay states exactly: predict shifts the applied input in, their
 *   covariance is zero, and no reading moves them. An InputDisturbance is the exception: d adds to u on
 *   its way through them, so the readings correct them.
 * - `OutputDelay`: the filter is on the model `discretize(sys, Ts, OutputDelay)`, or
 *   `discretize(sys, Ts, InputDelay, OutputDelay)` with both: the plant, the input's delay states, then
 *   M delay states per output, which hold the readings already taken. The noise is exact on that model
 *   (Van Loan), with G = I. A reading taken s seconds into the period holds the process noise up to
 *   then, @f$C Q(s) C^\top@f$, and its covariance with the state at the period's end is
 *   @f$e^{A (T_s - s)} Q(s) C^\top@f$. A
 *   reading taken at a sample holds none. The measurement noise is on the reading as it arrives. An
 *   InputDisturbance adds to u, which the model carries into the late readings. The d of another
 *   disturbance model is a state of the plant held over the period, so each reading holds d as it was
 *   when the reading was taken: what the plant moved under it until then, C_d·d, and in the noise its
 *   walk up to then. The model, d last, is the delayed discretization of `[A, B_d; 0, 0]`, read through
 *   `[C, C_d]`.
 *
 * @par Errors
 * - `invalid_sample_time`: the plant is already discrete, or Ts is not finite and positive.
 * - `invalid_parameter`: `discretize` refuses the delay: it is negative, not finite, or longer than N
 *   samples.
 * - `non_finite_model`: an entry of A, B, C, D, G, or H is not finite.
 * - `bad_weights`: an entry of the noise is not finite.
 * - `not_converged`: the model overflows within one period.
 *
 * @note Compare with MATLAB®'s kalmd(sys, Qn, Rn, Ts), which passes Rn/Ts as the
 *       measurement variance; matlab::kalmd keeps that convention and forwards here.
 * @see "Stochastic Processes and Filtering Theory" (Jazwinski, 1970), ch. 7 (the continuous-discrete
 *      filter)
 * @see "Optimal State Estimation" (Simon, 2006), §8.1 (continuous and discrete white noise)
 */
template<PlantModel P, typename Noise = detail::Unspelled, typename... Opts>
[[nodiscard]] constexpr auto kalman(const P& sys, damp::type_identity_t<detail::plant_scalar_t<P>> Ts, const Noise& noise = Noise{}, const Opts&... opts) {
    return detail::filter_about<Opts...>(sys, detail::kalman_spec_of<detail::Domain::sampled>(detail::plant_of(sys), Ts, noise, opts...), opts...);
}

} // namespace design


} // namespace damp
