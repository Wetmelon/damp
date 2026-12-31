// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file mhe.hpp
 * @brief Estimates a plant's state over a sliding window of readings, under constraints: moving
 *        horizon estimation, `design::mhe` + `damp::MHE`.
 *
 * The estimation counterpart of MPC: instead of the Kalman filter's recursive
 * update, each tick solves a weighted least-squares problem over the last
 * NH + 1 window states @f$ z = [x_0; \dots; x_{NH}] @f$,
 * @f[
 *   J = \lVert x_0 - \bar x \rVert^2_{P^{-1}}
 *     + \sum_{k=0}^{NH-1} \lVert x_{k+1} - A x_k - B u_k \rVert^2_{Q^{-1}}
 *     + \sum_{k=0}^{NH} \lVert y_k - C x_k \rVert^2_{R^{-1}}
 *     + \rho_\varepsilon \varepsilon^2,
 * @f]
 * subject to the limits a StateLimits sets on the states it lists, at every window state. The
 * dynamics residuals are the process noises, the measurement residuals the sensor noises, and
 * the arrival term anchors the window start to the prior mean @f$ \bar x @f$ with the
 * covariance P of that prior as its weight. P is the steady-state Kalman covariance
 * @f$ P_\infty @f$ by default, so on a linear, unconstrained problem the window endpoint reproduces
 * the steady-state Kalman filter estimate; with a RecursiveArrival it is propagated each tick.
 *
 * Relative to a Kalman filter, MHE can enforce state constraints on the
 * estimate (e.g. non-negative level, pressure, or state of charge via
 * a lower bound of 0). Use MHE when those constraints matter; keep the Kalman filter
 * when they do not.
 *
 * The limits are soft by default, as design::mpc's are: one slack @f$ \varepsilon \ge 0 @f$ relaxes
 * every soft row, @f$ x_i \le x_{\max,i} + V_i \varepsilon @f$ with @f$ V_i @f$ the end's softness
 * (StateLimits::softness), at the cost @f$ \rho_\varepsilon \varepsilon^2 @f$, with
 * @f$ \rho_\varepsilon = 10^5 @f$ (SlackWeight's default). A violation v therefore costs
 * @f$ \rho_\varepsilon (v / V_i)^2 @f$. The residuals of J are in standard deviations of their noise,
 * so a violation of @f$ V_i / 100 @f$, in the state's units, costs about as much as one reading 3σ off.
 * Such a limit holds against noise but gives way to a run of readings that disagree with it (a sensor
 * offset, a limit set wrong). A softness of 0 makes a row hard, and the estimate then never leaves it.
 * A larger one lets it go more readily.
 *
 * The QP is fixed-size and allocation-free. Its Hessian and constraint rows are constant, and only the
 * gradient and the bounds change with the data. The warm-started active-set solver solves it: at steady state the
 * active set barely changes between ticks, so a solve takes a few iterations. The QP carries rows for
 * the listed states, and for d̂ with a disturbance model (skipped until a limit bounds it). With neither
 * it has none, and the solve is the unconstrained minimum. The arrival mean is the a-priori prediction of
 * the window start, advanced each tick by one Kalman step over the sample leaving the window,
 * @f$ \bar x \leftarrow A\bigl(\bar x + M(y_0 - C\bar x)\bigr) + B u_0 @f$ with the innovation gain M
 * (the filtering prior of Rao et al.). The previous solve's smoothed estimate in its place would count
 * the measurements still inside the window twice.
 *
 * The noise enters through the plant's G and H, as in design::kalman: the window weights
 * @f$ G Q G^\top @f$ and @f$ H R H^\top @f$. A discrete plant takes Q per step,
 * design::mhe<NH>(sys, noise, …); a continuous one, design::mhe<NH>(plant, Ts, noise, …), takes
 * it as a density, discretized exactly over the period (Van Loan), as design::kalman's sampled
 * form does. R is the variance of one reading on either. The sampled form takes design::kalman's
 * delays, InputDelay<N>{θ} and OutputDelay<M>{θ}, and either form its MeasuredDisturbance{.Bd}: the
 * window is on the model design::kalman's filter is on (see design::mhe(plant, Ts, noise, opts…)).
 *
 * Offset-free, with design::kalman's disturbance model among the options (InputDisturbance,
 * OutputDisturbance, PlantDisturbance, or CustomDisturbance): each window state is [x; d], the
 * dynamics @f$ x_{k+1} = A x_k + B u_k + B_d d_k @f$, @f$ d_{k+1} = d_k @f$ read through
 * @f$ y_k = C x_k + C_d d_k @f$, and the walk of d weighted by the inverse of the disturbance
 * model's `.walk` as the plant's process noise is by Q's, so a reading the model of x
 * does not explain moves d̂ rather than x̂. Unconstrained, the estimate is design::kalman's filter
 * on [x; d] with the same options; a DisturbanceLimits bounds d̂, hard, and set_limits moves it at
 * run time.
 *
 * Feedthrough is not supported (D = 0), matching the MPC. Bounds use the
 * `numeric_limits` sentinels (never infinity; -ffinite-math-only).
 *
 * @note Compare with MATLAB®'s nlmhe / nlmheMultistage restricted to the linear
 *       case, with mhestate's bounds as a hard StateLimits.
 * @see estimation/kalman.hpp for the unconstrained recursive equivalent,
 *      controllers/qp_solvers.hpp for the solver, controllers/mpc.hpp for the control-side
 *      mirror of this formulation
 * @see "Constrained State Estimation for Nonlinear Discrete-Time Systems:
 *      Stability and Moving Horizon Approximations" (Rao, Rawlings & Mayne, 2003)
 * @see "Model Predictive Control: Theory, Computation, and Design"
 *      (Rawlings, Mayne & Diehl, 2017), ch. 4
 * @see "Predictive Control with Constraints" (Maciejowski, 2002), §3.4: the soft constraints
 *
 * @code
 * constexpr double kTs = 0.1;
 * // Level estimator that can never report a negative level (a hard lower end), its QP capped at 20 iterations a tick:
 * constexpr design::StateLimits level{.states = {0}, .lower = 0.0, .softness = {.lower = {0.0}}};
 * constexpr auto res = design::mhe<8>(tank, design::KalmanNoise{.Q = Q, .R = R}, level, design::QPIterations{20});
 * static constinit MHE estimator{res.as<float>()}; // a failed design does not compile
 * // each tick: x_hat = estimator.step(y, u_previous);
 * // or, low latency: estimator.update(y); u = law.step(estimator.state()); write(u); estimator.predict(u);
 * // state() is the estimate, absolute about an operating point, as a law on the measured state takes it
 * // From the continuous model at Ts = 0.1, the process noise a density, the pump's command 30 ms late:
 * constexpr auto sampled = design::mhe<8>(
 *     tank_c, kTs, design::KalmanNoise{.Q = Qc, .R = R}, level, design::InputDelay{0.03});
 *
 * // Offset-free: a leak of unknown size on the inflow, d's walk a density of 1e-4:
 * constexpr auto leak = design::mhe<8>(
 *     tank_c, kTs, design::KalmanNoise{.Q = Qc, .R = R}, level, design::InputDisturbance{.walk = 1e-4});
 *
 * // each tick: x_hat = estimator.step(y, u_previous); d_hat = estimator.disturbance_estimate();
 * @endcode
 */


#include "damp/backend.hpp"
#include "damp/controllers/detail/qp_store.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/disturbance.hpp" // IWYU pragma: export
#include "damp/design/options.hpp"
#include "damp/design/plant_model.hpp"
#include "damp/design/qp.hpp"           // IWYU pragma: export
#include "damp/design/state_limits.hpp" // IWYU pragma: export
#include "damp/design/status.hpp"
#include "damp/detail/law.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/detail/mhe_design.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/innovation_gate.hpp" // IWYU pragma: export
#include "damp/estimation/mhe_shape.hpp"       // IWYU pragma: export
#include "damp/estimation/mhe_types.hpp"       // IWYU pragma: export
#include "damp/estimation/update_status.hpp"   // IWYU pragma: export
#include "damp/law.hpp"                        // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/const_matrix.hpp"
#include "damp/matrix/decomposition.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/toolbox/bounds.hpp" // IWYU pragma: export

namespace damp {

namespace design {


/**
 * @brief Designs a moving-horizon estimator on a discrete plant, a window QP over the last NH + 1
 *        states with Q per step.
 *
 * Designs a moving-horizon estimator (MHE), which fits the last NH + 1 states to the readings and holds the
 * estimate inside limits. It is the estimation counterpart of MPC. Instead of the Kalman
 * filter's recursive update, each tick solves a weighted least-squares problem over the last NH + 1
 * window states, subject to the limits on the states that a StateLimits lists and to those of a
 * DisturbanceLimits. Unlike a Kalman filter, it can enforce limits on the estimate: a level, a
 * pressure, or a state of charge that is never negative. With no limit active, the window's end agrees
 * with the steady-state Kalman filter's estimate on the same noise. Use an MHE when those limits
 * matter, and `design::kalman` when they do not. The result runs on MHE, `MHE estimator{res}`. Its QP
 * is fixed-size and allocation-free, and the warm-started active-set solver solves it each tick.
 *
 * This form takes a discrete plant (Ts > 0), with Q the covariance added per step. The noise is the
 * argument after the plant, a KalmanNoise spelled and sized to the plant:
 * `mhe<4>(tank, KalmanNoise{.Q = 1e-4, .R = 1e-3})`. Bare braces do not compile, and neither does a
 * KalmanNoise among the trailing options. Feedthrough is not supported (D = 0), as in `design::mpc`.
 *
 * The plant is a StateSpace or a linearization, the result of `design::linearize`, which carries its
 * operating point. An OperatingPoint option names one for a StateSpace. About a point the QP works in
 * deviations, and its rows are the StateLimits less x_op. The estimator takes absolute readings and
 * inputs, reports an absolute estimate, which a law on the measured state takes as it is, and keeps
 * its limits absolute. A disturbance model's d has no point: d̂ estimates what the model about the
 * point leaves. A linearization that failed is refused with its own status.
 *
 * Q is the trust in the model (smaller: the dynamics are enforced harder), and R the trust in the
 * sensor. They are the covariances a Kalman filter design uses: give both designs the same numbers.
 *
 * @code
 * // A level estimator that never reports a negative level (a hard lower end), its QP capped at 20 iterations a tick:
 * constexpr design::StateLimits level{.states = {0}, .lower = 0.0, .softness = {.lower = {0.0}}};
 * constexpr auto res = design::mhe<8>(tank, design::KalmanNoise{.Q = Q, .R = R}, level, design::QPIterations{20});
 * static constinit MHE estimator{res.as<float>()}; // a failed design does not compile
 * // each tick: x_hat = estimator.step(y, u_previous);
 * // or, low latency: estimator.update(y); u = law.step(estimator.state()); write(u); estimator.predict(u);
 * @endcode
 *
 * @tparam NH Estimation horizon: the window covers NH + 1 states and measurements (≥ 1, else it does not compile).
 * @param plant The discrete plant (D = 0), a StateSpace or a linearization that carries its operating point, with the noise entering through G and H.
 * @param noise The noise, a KalmanNoise sized to the plant: Q the process covariance per step, R the covariance of each sample's readings.
 * @param opts The options, in any order, at most one of each kind.
 * @return The design, an @ref MHEResult, which holds the window QP's data: deploy it with `MHE estimator{res}`.
 *
 * @par Options
 * - `StateLimits`: bounds the listed plant states, never d, at every window state. The bounds are soft
 *   by default; `.softness = {.lower = {0.0}}` makes a lower end hard, and the estimate then never
 *   leaves it. The slack's weight is 10⁵, the default of an MPC's `SlackWeight`, against a window cost
 *   whose residuals are counted in standard deviations of their noise. A violation of V/100 in the
 *   state's units, with V the end's softness, costs about as much as one reading 3σ off. A soft limit
 *   therefore holds against noise, but gives way to a run of readings that disagree with it (a sensor
 *   offset, or a limit set wrong). `MHE::set_limits()` moves the bounds at run time.
 *   Left out, the QP has no rows on the states.
 * - `QPIterations`: left out, the budget is ten times the sum of the QP's variables and the ends of its
 *   rows.
 * - `InputDisturbance`, `OutputDisturbance`, `PlantDisturbance`, `CustomDisturbance`: makes the
 *   estimate offset-free. The model is that of `design::kalman`, with the same checks and messages:
 *   each window state is [x; d], with d(k+1) = d(k) + w(k). The window weights a move of d by the
 *   inverse of the model's `walk`, and the arrival weight is the inverse of P∞ on [x; d]. With no
 *   limit active the estimate, d̂ included, is that filter's: an offset the plant's model does not
 *   explain goes to d̂ rather than to x̂. The readings must detect d, so ND ≤ NY, else it does not
 *   compile.
 * - `DisturbanceLimits`: holds d̂ inside hard rows at every window state. An LQG and an MPC clamp d̂
 *   after the update; here the estimate of x is the one that fits the readings with d̂ inside its
 *   bounds. `MHE::set_limits()` moves them. Left out, the `Law<kRes, T>` of
 *   a `constexpr` design carries no rows for d̂, and its `::Dense` carries them unbounded until
 *   `set_limits` bounds them.
 * - `MeasuredDisturbance`: the runtime takes the known d after u, `step(y, [u; d])`.
 * - `OperatingPoint`: the window's rows are the StateLimits less x_op, and the estimator works in
 *   absolute units about the point, each input delay state at u_op and each late reading's at y_op.
 * - `InitialEstimate`: the state the estimator starts from and `MHE::reset()` returns to, the `x0` of
 *   `reset(x0)`: one entry per state of the design's model, as `state()` reports it, so the plant's
 *   states, then the input delay states, the late readings', and d. About an operating point it is
 *   absolute, and `set_operating_point` leaves it where it is. Left out, the estimate starts from 0, or
 *   the point about one, wherever it is.
 * - `InitialCovariance`: the covariance the arrival starts from in place of P∞, and `MHE::reset()` returns
 *   to: the `P0` of `reset(x0, P0)`, one row per state of the design's model, as in InitialEstimate. It needs
 *   a RecursiveArrival, else it does not compile: without one P∞ weights the arrival on every tick. With no
 *   limit active the estimate is then that of a KalmanFilter started from the same P₀. The rows of an
 *   InputDelay's states are not read, since the inputs applied are known. √ε of each variance is added to it,
 *   as to the noise. A P₀ so large that its weight is lost in the rounding of what the first reading says
 *   (above about 1/ε of that reading's variance, 10¹⁵ in `double` and 10⁷ in `float`, where it reads a mix of
 *   states) is refused in the scalar that loses it: a `double` design can succeed and its `.as<float>()` fail.
 * - `InnovationGate`: puts every reading behind a threshold on its NIS, and gives the estimator `nis()`,
 *   `log_likelihood()`, and `innovation()`. It needs a RecursiveArrival, else it does not compile: a window without
 *   a reading leaves a covariance above P∞. A rejected reading, or one that is not finite, costs one tick, and the
 *   window goes on without it. The estimator then carries one more covariance, of its newest state, and a tick
 *   whose window misses a reading forms the window's factor again, a few n³ for each of its states.
 *
 * @par Errors
 * - `invalid_sample_time`: the plant is not discrete. A continuous one takes `mhe<NH>(plant, Ts, …)`.
 * - `non_finite_model`: an entry of the model or of a measured channel is not finite.
 * - `bad_weights`: an entry of the noise is not finite; there is a feedthrough, D ≠ 0; a covariance
 *   is zero; a StateLimits softness is negative or not finite; or a disturbance model's `walk` is not
 *   positive definite.
 * - `bad_index_lists`: an index in StateLimits is past the plant's states or listed twice.
 * - `invalid_parameter`: an end of a StateLimits or a DisturbanceLimits is NaN or ±Inf, or a lower
 *   end is above its upper one; the budget is `QPIterations{0}`; the operating point or the
 *   InitialEstimate has an entry that is not finite; an InnovationGate's `max_nis` is not finite and
 *   positive, in the scalar of `.as<U>()` too; or an InitialCovariance is not finite, not
 *   symmetric, not positive semidefinite, or 0 in every entry, which leaves the arrival no weight.
 * - `not_detectable`: the readings do not detect the disturbance model's d: the rank of
 *   `[A − I, B_d; C, C_d]` is below NX + ND.
 * - `singular`: P∞ or the window Hessian is not positive definite, the full window's or a shorter one's while
 *   the window fills; an InitialCovariance is so large that the design's scalar loses its weight; on
 *   `.as<U>()`, a window factor or an InitialCovariance's weight that does not hold in U, as where the noise
 *   leaves two states known to be equal, and `Law<kRes, U>` then does not compile.
 * - `not_converged`: the DARE of the arrival filter does not converge. That filter is the one
 *   `design::kalman` designs, and its other refusals come through as they are.
 * - `not_at_rest`: the plant is a linearization whose point is not an equilibrium of its model
 *   (`LinearizationResult::drift`). The window's deviation model would rest at x_op under u_op, where
 *   the model moves.
 * - `output_offset`: the plant is a linearization without an OperatingPoint, and its output at the
 *   origin, h(0, 0), is not 0. The estimator, about no point, would take that offset for a deviation.
 *
 * @par Algorithm
 * Each tick minimizes, over the NH + 1 window states x₀ … x_NH, the cost
 * @f[
 *   J = \lVert x_0 - \bar x \rVert^2_{P^{-1}}
 *     + \sum_{k=0}^{NH-1} \lVert x_{k+1} - A x_k - B u_k \rVert^2_{Q^{-1}}
 *     + \sum_{k=0}^{NH} \lVert y_k - C x_k \rVert^2_{R^{-1}}
 *     + \rho_\varepsilon \varepsilon^2 ,
 * @f]
 * where @f$\rho_\varepsilon@f$ is the weight of the soft rows' slack @f$\varepsilon@f$. The dynamics
 * residuals are the process noises, and the measurement residuals the sensor noises. The arrival term
 * anchors the window's start to the prior mean @f$\bar x@f$, weighted by the inverse of that prior's
 * covariance P. By default P is the steady-state Kalman covariance on the same Q and R, so the
 * unconstrained estimator agrees with that Kalman filter.
 *
 * The noise enters through the plant's G and H, as in `design::kalman`. The window's weights are the
 * inverses of @f$G Q G^\top@f$ and @f$H R H^\top@f$, each with a small variance added to its diagonal,
 * about @f$\sqrt{\varepsilon_{\mathrm{mach}}}@f$ of the state's or the reading's own, with
 * @f$\varepsilon_{\mathrm{mach}}@f$ the machine epsilon. The matrix @f$G Q G^\top@f$ is singular
 * whenever the noise drives fewer channels than states: a G with fewer columns than rows, or the delay
 * states of a model with its delay built in, which get no noise. What is added keeps the window solvable.
 *
 * The window holds each state in a unit near its standard deviation in P∞ (`MHEResult::scale_state`), so
 * the estimate does not depend on the units of the plant's states, in float either. The QP's unknowns are
 * the moves of the window states from those the model reaches from the prior with no process noise.
 *
 * The arrival mean is the a-priori prediction of the window's start. Each tick advances it by one
 * Kalman step over the sample leaving the window,
 * @f$\bar x \leftarrow A\bigl(\bar x + M(y_0 - C\bar x)\bigr) + B u_0@f$, with the innovation gain M
 * (the filtering prior of Rao et al.). The previous solve's smoothed estimate in its place would count
 * the measurements still inside the window twice.
 *
 * One slack @f$\varepsilon \ge 0@f$, shared by every soft row, relaxes each to
 * @f$x_i \le x_{\max,i} + V_i \varepsilon@f$, with @f$V_i@f$ the end's softness. A violation v costs
 * @f$\rho_\varepsilon (v / V_i)^2@f$. The QP scales the slack to
 * match the states' units, which leaves its minimizer where it was. The Hessian and the constraint
 * rows are constant, and only the gradient and the bounds change with the data. At steady state the active set
 * barely changes between ticks, so a solve takes a few iterations.
 *
 * @note Compare with MATLAB®'s nlmhe / nlmheMultistage restricted to the linear case, with
 *       mhestate's bounds as a hard StateLimits.
 * @see StateLimits, QPIterations, RecursiveArrival, InitialCovariance, damp::MHE, design::kalman
 * @see "Constrained State Estimation for Nonlinear Discrete-Time Systems: Stability and Moving
 *      Horizon Approximations" (Rao, Rawlings & Mayne, 2003)
 * @see "Predictive Control with Constraints" (Maciejowski, 2002), §3.4: the soft constraints
 * @see "Disturbance Models for Offset-Free Model-Predictive Control" (Pannocchia & Rawlings,
 *      2003), AIChE Journal 49(2)
 * @see "Model Predictive Control: Theory, Computation, and Design" (Rawlings, Mayne & Diehl, 2017),
 *      §1.5.2: the disturbance model and its estimator for offset-free control
 */
template<size_t NH, PlantModel P, typename Noise = detail::Unspelled, typename... Opts>
    requires(!damp::is_arithmetic_v<Noise>)
[[nodiscard]] constexpr auto mhe(const P& plant, const Noise& noise = Noise{}, const Opts&... opts) {
    return detail::mhe_spec_of<detail::Domain::plant, NH>(plant, detail::plant_scalar_t<P>{0}, noise, opts...);
}

/**
 * @brief Designs a moving-horizon estimator for a continuous plant sampled at Ts, its window on the
 *        plant's ZOH model with its delays.
 *
 * The window is that of `design::mhe` on `discretize(plant, Ts)`, with an InputDelay, an OutputDelay,
 * or both, and it reads the noise as `design::kalman(plant, Ts, …)` does. The process noise Q is a
 * power spectral density, the intensity of the white noise w in ẋ = Ax + Bu + Gw. The design
 * integrates it over the period (Van Loan), so the same Q means the same
 * at any rate. The measurement noise R is the variance of one reading, never scaled by Ts. With no
 * limit active, the estimate is that of `design::kalman(plant, Ts, noise, …)`'s filter with the same
 * delays and disturbance model, delay states included.
 *
 * The other options are the discrete form's, with B_d continuous, and so are the errors past the
 * discretization.
 *
 * @code
 * constexpr double kTs = 0.1;
 * constexpr double kTsFast = 0.01;
 * constexpr auto pump_late = design::mhe<8>(
 *     tank_c, kTs, design::KalmanNoise{.Q = Qc, .R = R}, level, design::InputDelay{0.03});
 *
 * constexpr auto camera = design::mhe<10>(
 *     cart, kTsFast, design::KalmanNoise{.Q = Qc, .R = R}, design::OutputDelay<2>{0.015});
 *
 * // Offset-free: a leak of unknown size on the inflow, d's walk a density of 1e-4:
 * constexpr auto leak = design::mhe<8>(
 *     tank_c, kTs, design::KalmanNoise{.Q = Qc, .R = R}, level, design::InputDisturbance{.walk = 1e-4});
 *
 * // each tick: x_hat = estimator.step(y, u_previous); d_hat = estimator.disturbance_estimate();
 * @endcode
 *
 * @tparam NH Estimation horizon: the window covers NH + 1 states and measurements (≥ 1, else it does not compile).
 * @param plant The continuous plant (D = 0), a StateSpace or a linearization that carries its operating point, with the noise entering through G and H.
 * @param Ts The window's sample period [s], finite and positive.
 * @param noise The noise, a KalmanNoise sized to the plant: Q the process-noise density, R the covariance of each sample's readings.
 * @param opts The options, in any order, at most one of each kind.
 * @return The design, an @ref MHEResult on the sampled model: deploy it with `MHE estimator{res}`.
 *
 * @par Options
 * - `InputDelay`: the delay states v(k−1) … v(k−N) are the inputs applied over the last N periods,
 *   known exactly. The runtime holds them and shifts in the input of each predict. The window reads
 *   them as inputs and does not estimate them, so the QP has the size and the conditioning of the
 *   plant's without the delay, and deploys in float as that one does.
 * - `OutputDelay`: the window reads each late reading at the window state it was taken at. A delay of
 *   any length therefore deploys in float, and one longer than a sample adds nothing more to the QP.
 *   The window must hold the delay, NH ≥ N, else it does not compile. Readings with correlated noise
 *   that are taken at different samples and arrive together are weighted as independent. After a restart
 *   the readings taken before the first sample are not used, so the estimate differs from that of a
 *   Kalman filter started at the same state. That transient decays with the filter's poles.
 * - `InputDisturbance`, `OutputDisturbance`, `PlantDisturbance`, `CustomDisturbance`: the model is that
 *   of `design::kalman(plant, Ts, …)`, and `walk` is the density of d's walk. The noise on [x; d] is one
 *   period of ẋ = Ax + B_d d + Gw, ḋ = w_d (Van Loan, cross terms included). A late reading holds d as it
 *   was when the reading was taken.
 * - `CustomDisturbance`: its B_d is continuous and discretized with the plant.
 * - `InputDisturbance`: with an InputDelay it adds d to u on its way through the delay, so the delay
 *   states hold u + d and are not known. The window estimates them after the plant's states
 *   (`MheShape::holds_input_delay()` is false), which makes the QP larger. A load on the plant itself,
 *   `CustomDisturbance{.Bd = plant.B}` or a PlantDisturbance, leaves the delay states out of it.
 * - `StateLimits`: indexes the plant's states only. The delay states are commands already sent or
 *   readings already taken, with no physical limits, and an index past the plant's states is refused
 *   (`invalid_parameter`).
 *
 * @par Errors
 * - `invalid_sample_time`: the plant is already discrete, or Ts is not finite and positive.
 * - `invalid_parameter`: `discretize` refuses the delay: it is negative, not finite, or longer than its
 *   delay states hold.
 *
 * @see "Computing Integrals Involving the Matrix Exponential" (Van Loan, 1978), IEEE TAC 23(3)
 */
template<size_t NH, PlantModel P, typename Noise = detail::Unspelled, typename... Opts>
[[nodiscard]] constexpr auto mhe(const P& plant, damp::type_identity_t<detail::plant_scalar_t<P>> Ts, const Noise& noise = Noise{}, const Opts&... opts) {
    return detail::mhe_spec_of<detail::Domain::sampled, NH>(plant, Ts, noise, opts...);
}

/** @brief Refuses a call without its window, `mhe(plant, …)`. */
template<size_t NH = 0, PlantModel P, typename Second = detail::Unspelled, typename Third = detail::Unspelled, typename... Opts>
    requires(NH == 0)
constexpr auto mhe(const P& /*plant*/, const Second& /*Ts or noise*/ = Second{}, const Third& /*noise or option*/ = Third{}, const Opts&... /*opts*/) {
    static_assert(
        detail::mhe_horizon<NH>,
        "design::mhe takes its window as a template argument: design::mhe<NH>(plant, kTs, KalmanNoise{.Q = ..., .R = ...}, opts...), NH steps, at least 1."
    );
    return detail::Unspelled{};
}

} // namespace design

namespace detail {

/** @brief Where an MHE holds what it takes of its design, in members: its ::Dense, and on the design's rows its ::Tunable. */
template<typename T>
struct MheMembers {
    static constexpr bool constant = false; ///< Members: the estimator holds the design it was built from

    template<typename Result>
    using QpData = MemberQp<Result>; ///< The QP
    template<size_t NI>
    using Rows = HeldValue<QPRows<NI, T>>; ///< The norms of the rows

    /** @brief The design's data. */
    template<typename Result>
    [[nodiscard]] static constexpr const Result& data(const MemberQp<Result>& qp) {
        return qp.value();
    }

    /** @brief The maps, the design's matrices. */
    template<typename Result>
    [[nodiscard]] static constexpr const Result& maps(const MemberQp<Result>& qp) {
        return qp.value();
    }
};

} // namespace detail

/**
 * @brief Runs a moving-horizon estimator, which fits the states over a window of samples to the readings and
 *        holds the estimate inside limits.
 *
 * Call `step(y, u)` once per sample, with the reading and the input applied over the period before it:
 *
 * @code
 * // A tank: its level h [m] falls by 5 %/s through the outlet and rises 0.1 m/s per unit of inflow u
 * constexpr double     kTs = 0.1;
 * constexpr StateSpace kTank{.A = Matrix{{-0.05}}, .B = Matrix{{0.1}}, .C = Matrix{{1.0}}};
 * constexpr design::StateLimits level{.states = {0}, .lower = 0.0}; // the level is never below 0
 * constexpr auto kRes = design::mhe<8>(kTank, kTs, design::KalmanNoise{.Q = 1e-4, .R = 1e-4}, level);
 * static constinit MHE estimator{kRes.as<float>()}; // a failed design does not compile
 *
 * // Each tick, for low latency: the reading, a law on the estimate, then the prediction with its command
 * float tick(float level_read, float level_ref) {
 *     estimator.update(ColVec{level_read});
 *     const float u = 2.0F * (level_ref - estimator.state()[0]);
 *     estimator.predict(ColVec{u});
 *     return u;
 * }
 * // Or both in one call, with the inflow applied over the last period:
 * // const auto x_hat = estimator.step(ColVec{level_read}, ColVec{u_last});
 * @endcode
 *
 * `predict(u)` takes the input applied now, held over the coming period, and `update(y)` the reading at its
 * end. `update` slides the window by one sample, solves the QP within the design's iteration budget, and
 * holds the estimate of the current state. Call one `predict` and one `update` per sample. An update without a
 * predict slides the window with the input of the last one, which the plant still holds, and a second predict
 * replaces the input the next update takes.
 *
 * @par Start-up
 * The window grows from the first sample to its NH + 1, and is the full-information estimator until
 * then. The prior of its first state is the seed (the design's InitialEstimate, else 0 or the point,
 * or reset(x0)'s) taken over the period to that sample. Its covariance is P∞, or with a RecursiveArrival the
 * P₀ of the design's InitialCovariance or of reset(x0, P0). With no limit active the estimate is therefore
 * the Kalman filter's from the same start on every tick, not only once the window is full: the steady-state filter's, or a KalmanFilter's with a RecursiveArrival. A seed that is
 * far off is held as if known to P∞, as the steady-state filter holds it. Where the start is uncertain,
 * give it a P₀. The QP keeps its size while the window fills: the states without a sample are uncoupled
 * from the rest and unbounded. The design holds the Hessian's factor for each length of the window, and with
 * a RecursiveArrival a tick factors one block of it, its first state's.
 *
 * @par What it reports
 * state() is the estimate on the design's model, [x; v; late readings; d]. After update it is the
 * window's last state, and after predict its prediction A x̂ + B u, as KalmanFilter's. The delay states
 * of an InputDelay are the inputs applied, which predict shifts in (the window estimates them when an
 * InputDisturbance adds d to them). Those of a late reading are the readings of the window states it was
 * taken at. window_state() reads the smoothed window states: index 0 is the oldest and NH the current
 * estimate, and one the window has no sample at yet reads the prior of the first that has.
 *
 * A QP can give no estimate: it is infeasible or degenerate, or a reading is not finite
 * (last_qp_status() is then neither Success nor MaxIterations). The prediction then stands,
 * last_status() is refused, and the window moves on with the prediction as its last state.
 *
 * @par Limits
 * state_limits() and disturbance_limits() return the bounds on the listed states and on d̂ as the design's options, and
 * set_limits() takes them at run time, one or both. last_slack() reports how far the last solve relaxed the soft ones. After each
 * update the window is projected onto its hard ends (a softness of 0, and d̂'s bounds), which it can
 * leave by a little through rounding on an active bound, or through a solve cut short by the iteration
 * budget. A soft end is left as the QP gave it.
 *
 * @par Disturbance model
 * With a disturbance model the window estimates d with x. state() holds both, state_estimate() reads
 * the model's states without d, and disturbance_estimate() reads d̂, as on FixedGainObserver. The
 * estimate is absolute, as KalmanFilter's on [x; d]. There is no target anchor: a law holds that (the
 * FixedGainObserver of an LQG or MPC with a disturbance model).
 *
 * @par Arrival cost
 * The arrival step is the Kalman step on the sample leaving the window. It refuses a departing input
 * that is not finite (the arrival holds) and a reading that is not finite (the prediction stands). A
 * reading dropped as NaN therefore costs the NH + 1 ticks it spends in the window, each QP NonFinite and
 * the estimate the prediction, and nothing after. With a RecursiveArrival the step also propagates the
 * arrival covariance, and the weight with it (design::RecursiveArrival). last_arrival_status() says
 * whether the last step was taken.
 *
 * @par Outliers
 * With an InnovationGate among the design's options, every reading is weighed before the window takes it: its NIS
 * νᵀS⁻¹ν, with ν its difference from the reading that the prediction gives, and S the covariance that a KalmanFilter on
 * the same readings has for it. One past the threshold is `rejected`, one that is not finite `refused`, and each costs
 * its own tick alone: the prediction stands, and the later ticks solve the window without that reading. With no
 * limit active the estimate and the NIS are those of a KalmanFilter with the same gate. While readings are
 * rejected the covariance grows, so a plant that did jump is found again.
 *
 * @code
 * constexpr auto kGated = design::mhe<8>(kTank, kTs, design::KalmanNoise{.Q = 1e-4, .R = 1e-4}, level,
 *                                        design::RecursiveArrival{}, design::InnovationGate{.max_nis = 6.63}); // rejects 1 % of good readings
 * static constinit Law<kGated, float> estimator;
 * // estimator.step(y, u) as before; estimator.last_status() == UpdateStatus::rejected after a glitch
 * @endcode
 *
 * @par Operating point
 * About an operating point (a design on a linearization, or with an OperatingPoint option) the window
 * works in deviations from the point, and everything the estimator takes or reports is absolute:
 * `predict` and `step` take the absolute input, `update` and `step` the absolute reading, and `state()`,
 * `state_estimate()`, `window_state()`, `reset(x0)`, `state_limits()`, and `set_limits()` are absolute. On the
 * model the point is u_op in each input delay state, y_op in each late reading's, and 0 on d. The
 * estimate starts at the design's InitialEstimate, which is absolute too, or else at the point, and
 * returns there after `reset()`. `set_operating_point(op)` moves the point and keeps the window's data
 * and an InitialEstimate's start where they are, in absolute units; without one the start is the point,
 * which moves with it. The point is a member on every spelling, and a design without a point has none. The
 * start is the design's, held with its data.
 *
 * The window holds deviations from the point, so it keeps its precision in float far from zero.
 *
 * @par A plant that changes
 * `set_gains(res)` installs a design on the plant's new model, linearized or identified again at run time. The
 * readings and the inputs in the window stay, and the next `update` fits them on the new model.
 *
 * @tparam Shape  The design's sizes and parts (MheShape), which `MHE estimator{res}` deduces: step() and
 *                predict() take [u; d], `Shape.nut()` entries, and state() gives `Shape.nxk()`
 * @tparam T      Scalar type (default: float)
 * @tparam Solver The QP solver, named without a size: the warm-started active set (the default), or another
 *                such as `MHE estimator{res, AdmmSolver{}}`, which the estimator sizes
 * @tparam Store  Where the design lives: left out, in members. `Law<kRes, T>` of a `constexpr` design names
 *                its own, which holds the QP's data as constants of the type and the limits as members
 *
 * @see design::mhe, KalmanFilter for the unconstrained equivalent
 */
template<MheShape Shape, typename T = float, typename Solver = WarmStartActiveSetSolver, typename Store = void>
    requires damp::is_floating_point_v<T>
class MHE {
    // the design's sizes (the template parameter is Shape, since S names the arrival covariance's factor)
    static constexpr size_t NX = Shape.nx;   ///< Plant states
    static constexpr size_t NU = Shape.nu;   ///< Plant inputs u
    static constexpr size_t NY = Shape.ny;   ///< Outputs
    static constexpr size_t NH = Shape.nh;   ///< Estimation horizon: the window holds NH + 1 samples
    static constexpr size_t NXC = Shape.nxc; ///< States with bounds (0: none, no rows)
    static constexpr size_t NID = Shape.nid; ///< Input delay states per input (0: none)
    static constexpr size_t NOD = Shape.nod; ///< Delay states per output of a late reading (0: none)
    static constexpr size_t ND = Shape.nd;   ///< Disturbance states, last in the estimate (0: none)
    static constexpr size_t NDC = Shape.ndc; ///< Disturbance states with rows on d̂: ND, or 0 on a `constexpr` design's Law without a DisturbanceLimits

    static constexpr bool   kPoint = Shape.about_point();           ///< It runs about an operating point
    static constexpr bool   kRecursive = Shape.recursive_arrival(); ///< It propagates the arrival covariance each tick (a RecursiveArrival)
    static constexpr bool   kGated = Shape.gated();                 ///< Every reading passes a gate (an InnovationGate)
    static constexpr size_t NXL = Shape.nxl();                      ///< The plant's states, then the input delay states: the late readings' first state on the model

public:
    /** @brief The design it runs. */
    using Result = design::MHEResult<Shape, T>;

    static constexpr MheShape shape = Shape; ///< The design's sizes and parts

    static constexpr size_t NV = Result::NV;   ///< Window states
    static constexpr size_t NZ1 = Result::NZ1; ///< QP decision variables
    static constexpr size_t NI = Result::NI;   ///< QP constraint rows
    static constexpr size_t NXK = Shape.nxk(); ///< The estimate's states: the plant, the input delay states, the late readings, d
    static constexpr size_t NXE = Shape.nxe(); ///< The model before the disturbance: the estimate's states but d
    static constexpr size_t NUT = Shape.nut(); ///< The input predict() and step() take, [u; d]
    static constexpr size_t NXW = Result::NXW; ///< States the window estimates at each sample: the plant's, the input delay states when not held, the late readings', d
    static constexpr size_t NXD = Shape.nxd(); ///< Input delay states, which the estimator holds
    static constexpr size_t NXR = Shape.nxr(); ///< The late readings' delay states, which the window's states read
    static constexpr size_t NUW = Result::NUW; ///< Inputs the window reads, [u; d; v]

private:
    friend struct detail::Access; // the limits as it holds them, limits(), take_limits(lim), holds_limit, and same_rows

    using Limits = detail::MHELimits<detail::mhe_limits_shape<Shape>, T>; ///< The limits in force, those on d̂ unbounded where it holds none

    /** @brief Whether the estimator has rows for a limit of the option kind @p Kind: on the states its design lists, and on d̂ but on the Law of a `constexpr` design without a DisturbanceLimits. */
    template<typename Kind>
    static constexpr bool holds_limit = (damp::is_same_v<Kind, design::kind::StateLimits> && NXC > 0) || (damp::is_same_v<Kind, design::kind::DisturbanceLimits> && NDC > 0);

    static constexpr bool kHoldsFactor = damp::is_same_v<Solver, WarmStartActiveSetSolver>; ///< The default solver runs on the window's own factor (detail::WindowFactor), any other factors H itself

    static constexpr bool kLate = NXR > 0; ///< It reads late readings, an OutputDelay's, whose delay states the window's states carry

    static constexpr bool kFactorsStart = kRecursive && kHoldsFactor; ///< The tick factors the block of the window's first state: its weight is a RecursiveArrival's. Without one the design's factors hold (detail::WindowFactor)

    // where the design lives: in members, or on the Law of a `constexpr` design in constants of the type (detail::MheConstants)
    using Slots = damp::conditional_t<damp::is_same_v<Store, void>, detail::MheMembers<T>, Store>;
    using QpData = Slots::template QpData<Result>;                                                                    ///< The design's data, and the bounds and limits in force
    using Valid = detail::Validity<Slots::constant ? detail::Checked::where_declared : detail::Checked::at_run_time>; ///< Whether it runs a successful design

    /** @brief The update's QP on the solver policy, sized. */
    using QP = damp::conditional_t<kHoldsFactor, detail::WarmStart<NZ1, NI, T, typename Slots::template Rows<NI>>, detail::TickSolver<Solver, NZ1, NI, T>>;

    using HeldHessian = detail::maybe<!kHoldsFactor, Matrix<NZ1, NZ1, T>, detail::MheSlot::mhe_hessian>; ///< H, for a solver that factors it itself (none on the default solver)

    /** @brief The operating point on the design's model: x_op with u_op in each input delay state, y_op in each late reading's, and 0 on d; u_op then 0 on a measured d; y_op; and the plant's own. */
    struct HeldPoint {
        ColVec<NXK, T>                        x{};     ///< x_op on the model
        ColVec<NUT, T>                        u{};     ///< [u_op; 0]
        ColVec<NY, T>                         y{};     ///< y_op
        design::OperatingPoint<NX, NU, NY, T> plant{}; ///< The plant's point, as the design or set_operating_point gave it
    };
    using Point = detail::maybe<kPoint, HeldPoint, detail::MheSlot::mhe_point>; ///< The operating point, where the design took one

    /** @brief The arrival covariance a RecursiveArrival propagates, and its weight. */
    struct HeldArrival {
        Matrix<NXW, NXW, T>              weight{};     ///< The factor √2·S⁻ᵀ of the weight 2P⁻¹ in force, upper triangular
        Matrix<NXW, NXW, T>              S{};          ///< The covariance's factor, P = S Sᵀ
        detail::ReadingNoiseScale<NY, T> scale{};      ///< The reciprocals of the reading factor's pivots, taken once: what the measurement update multiplies by
        bool                             given{false}; ///< The seed has a covariance of its own: P₀ (an InitialCovariance, or reset(x0, P0)), or the estimate's (set_state)
    };
    using Arrival = detail::maybe<kRecursive, HeldArrival, detail::MheSlot::mhe_arrival>; ///< With a RecursiveArrival; without one the arrival's covariance and its weight are the design's

    /** @brief The first state's block as the tick factors it. */
    struct HeldStart {
        detail::HessianFactor<NXW, T> factor{};      ///< The factor of the block of H of the window's first state with a sample (refactor)
        bool                          factors{true}; ///< It is the factor on the samples the window holds: false where H did not factor
    };
    using Start = detail::maybe<kFactorsStart, HeldStart, detail::MheSlot::mhe_start>; ///< With a RecursiveArrival on the default solver

    /** @brief What the gate weighs a reading with, and what it made of those in the window. */
    struct HeldGate {
        Matrix<Shape.nxg(), Shape.nxg(), T>     S{};            ///< The factor of the covariance of the last update's estimate (or the seed's), a KalmanFilter's: on the window's states, or with late readings on MheLateModel's
        ColVec<NY, T>                           innovation{};   ///< The innovation of the last reading taken or rejected
        detail::InnovationFit<T>                fit{};          ///< Its NIS, and what its log-likelihood takes
        damp::array<UpdateStatus, Shape.nh + 1> readings{};     ///< What the update made of each reading of ys_: one not ok is missing from the window
        bool                                    partial{false}; ///< The Hessian of a solver that factors it itself is without the missing readings
    };
    using Gate = detail::maybe<kGated, HeldGate, detail::MheSlot::mhe_gate>; ///< Where the design took an InnovationGate

    /** @brief The window's blocks without the missing readings, as a tick forms them (window_without_lost). */
    struct WindowWithoutLost {
        damp::array<detail::HessianFactor<NXW, T>, Shape.nh> later{};        ///< WindowFactor::later
        damp::array<Matrix<NXW, NXW, T>, Shape.nh>           step{};         ///< WindowFactor::step
        detail::HessianFactor<NXW, T>                        start{};        ///< The first state's block
        bool                                                 factors{false}; ///< The first state's block factors
    };

    // ---- members ------------------------------------------------------------------------

    // the design and its solver
    [[no_unique_address]] QpData      art_{};   ///< The design it runs: its QP data, and its limits and rows as set_limits leaves them
    QP                                qp_{};    ///< The QP's solver, and the rows in the form it takes
    [[no_unique_address]] Start       start_{}; ///< The factor of the first state's block, where a tick forms it
    [[no_unique_address]] HeldHessian H_{};     ///< H, for a solver that factors it itself

    // the window, its states in the design's units (MHEResult::scale_state)
    damp::array<ColVec<NY, T>, NH + 1> ys_{};    ///< The readings of the window's samples as they arrived, the newest last (deviations about a point)
    damp::array<ColVec<NUW, T>, NH>    us_{};    ///< The inputs the window reads over each interval, [u; d; v], the newest last
    ColVec<NV, T>                      z_{};     ///< The window states of the last solve, the oldest first
    ColVec<NXW, T>                     x_bar_{}; ///< The arrival prior, the a-priori mean of the window's first state

    // the estimate
    ColVec<NXW, T> c_last_{}; ///< The window's part of the estimate at the last update (or the seed)
    ColVec<NXD, T> v_{};      ///< The input delay states at the last update: the inputs applied before it
    ColVec<NXR, T> late_{};   ///< The late readings' delay states at the last update (or the seed)
    ColVec<NUT, T> u_held_{}; ///< The input of the last predict, which the plant holds
    ColVec<NXK, T> x_hat_{};  ///< What state() returns

    // the statuses
    UpdateStatus last_status_{UpdateStatus::ok};     ///< What the last update did
    QPStatus     last_qp_status_{QPStatus::Success}; ///< The last solve's status
    size_t       last_iterations_{0};                ///< The last solve's iterations
    T            last_slack_{0};                     ///< The slack ε of the last solve, in the states' units (last_slack())
    UpdateStatus arrival_status_{UpdateStatus::ok};  ///< What the last arrival step did

    [[no_unique_address]] Valid valid_{}; ///< Whether it runs a successful design (valid())

    // the window's progress since the restart
    size_t empty_{NH + 1}; ///< Window states with no sample yet, the first ones: NH + 1 before the first update, 0 once the window is full
    bool   moved_{false};  ///< A predict since the last update, or since the restart

    [[no_unique_address]] Arrival arrival_{}; ///< The arrival covariance the tick propagates (a RecursiveArrival)
    [[no_unique_address]] Gate    gate_{};    ///< The gate's covariance, and what it made of the window's readings (an InnovationGate)
    [[no_unique_address]] Point   point_{};   ///< The operating point the window's deviations are about (a design that took one)

public:
    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs an estimator with no design, which is not `valid()` until it is assigned one. */
    constexpr MHE() = default;

    /**
     * @brief Constructs the estimator from its design, at the design's InitialEstimate, or else at 0 or its
     *        operating point.
     *
     * A failed design does not compile when constant-evaluated, and the error names its status. At run time
     * `valid()` is false, `step` holds the estimate without solving, and `last_status()` is refused.
     *
     * @param result The design, from `design::mhe`.
     * @param solver The QP's solver, for another than the warm-started active set or one with settings.
     */
    constexpr MHE(const Result& result, const Solver& solver = Solver{}) // NOLINT(google-explicit-constructor): assign-from-design
        requires(!Slots::constant)
        : art_{result},
          qp_(sized(solver)),
          valid_(result.success && result.limits.valid()) { // limits edited on the result are tested as set_limits tests them
        if (!result.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(result.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
        if constexpr (kPoint) {
            point_ = model_point(result.operating_point);
        }
        if constexpr (kRecursive) {
            arrival_ = arrival_of(result);
        }
        if constexpr (kGated) {
            gate_.S = gate_start();
        }
        hold_limits();
        seed(start_estimate()); // the design's start, its deviation from the point formed once (deviation): else 0, the window's 0 at the point
        if (valid_) {
            prepare(); // what the solver reads that no tick changes, where the estimator is built
        }
        if constexpr (detail::factors_hessian_alone<Solver>) {
            // A solver that factors H alone factors it in T: as<U>() checked the window's own factor, which the
            // default solver runs on, and H in U can fail where that factor holds (detail::mhe_factor_holds). ADMM
            // factors H + σI + ρAᵀA, which holds there.
            if (valid_ && !mat::cholesky(H_)) {
                if (damp::is_constant_evaluated()) {
                    detail::refuse_failed_design(design::DesignStatus::singular);
                }
                valid_ = false;
            }
        }
    }

    /** @brief Constructs the Law of a `constexpr` design, which its type holds: this starts its memory. */
    constexpr explicit MHE(const Result& /*result*/)
        requires(Slots::constant)
    {
        if constexpr (kPoint) {
            point_ = model_point(art().operating_point);
        }
        if constexpr (kRecursive) {
            arrival_ = arrival_of(art());
        }
        if constexpr (kGated) {
            gate_.S = gate_start();
        }
        hold_limits();
        seed(start_estimate());
    }

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Takes the input that the plant holds over the coming period, and predicts the state at its end.
     *
     * The next `update` slides the window with this input. An estimator that is not valid() changes nothing.
     *
     * @param u The input applied, with a measured disturbance after it.
     */
    constexpr void predict(const ColVec<NUT, T>& u) {
        if (!valid_) {
            return;
        }
        u_held_ = input_deviation(u);
        moved_ = true;
        const ColVec<NXW, T> next = predicted(window_input(u_held_));
        report(x_hat_, next, shifted(v_, u_held_), late_after(next));
    }

    /**
     * @brief Slides the window with the reading and the last input, and solves for the current state.
     *
     * `last_status()` is `ok` when the QP gave the estimate. `last_qp_status()` is then Success, or
     * MaxIterations, where the estimate is the minimizer on the last active set, held to the hard limits. It is
     * `refused` when the QP gave none, and the prediction stands. On an estimator that is not valid() it is
     * `refused` and nothing else changes.
     *
     * On a design with an InnovationGate every reading passes that gate first. One whose NIS passes the threshold is
     * `rejected`, and one that is not finite `refused`: the prediction stands, no QP is solved, and the window goes on
     * without that reading.
     *
     * @param y The reading, as it arrives where the design has an OutputDelay.
     */
    constexpr void update(const ColVec<NY, T>& y) {
        if constexpr (kGated) {
            take(y, design::InnovationGate<T>{.max_nis = art().gate.max_nis});
        } else {
            take(y, detail::NoGate{});
        }
    }

    /**
     * @brief Slides the window with a reading behind a gate of its own, in place of the design's.
     *
     * A gate whose threshold is not finite and positive refuses the reading. The function is absent on a design
     * without an InnovationGate, which holds no covariance to weigh a reading with.
     *
     * @param y    The reading.
     * @param gate The largest NIS taken, a χ² quantile for NY entries: `{.max_nis = 9.21F}` for two.
     */
    constexpr void update(const ColVec<NY, T>& y, const design::InnovationGate<T>& gate)
        requires kGated
    {
        take(y, gate);
    }

    /**
     * @brief Runs one tick, given the reading first and then the last input: predicts with the input, then updates with the reading.
     *
     * With one input and one output, the two swapped compile too, so mind the order.
     *
     * @param y The reading taken now.
     * @param u The input applied over the period before it, with a measured disturbance after it.
     * @return The estimate, as `state()` gives it.
     */
    constexpr const ColVec<NXK, T>& step(const ColVec<NY, T>& y, const ColVec<NUT, T>& u) {
        predict(u);
        update(y);
        return x_hat_;
    }

    /**
     * @brief Runs one tick with the reading behind a gate of its own, in place of the design's: predicts with the last
     *        input, then updates with the reading unless its NIS passes the threshold.
     *
     * The function is absent on a design without an InnovationGate.
     *
     * @param y    The reading taken now.
     * @param u    The input applied over the period before it, with a measured disturbance after it.
     * @param gate The largest NIS taken, as `update(y, gate)` takes it.
     * @return The estimate, as `state()` gives it.
     */
    constexpr const ColVec<NXK, T>& step(const ColVec<NY, T>& y, const ColVec<NUT, T>& u, const design::InnovationGate<T>& gate)
        requires kGated
    {
        predict(u);
        update(y, gate);
        return x_hat_;
    }

    // ---- the estimate -------------------------------------------------------------------

    /**
     * @brief Returns the estimate of the states of the design's model: the plant's, then the delay states, then
     *        the disturbance's.
     *
     * It is the window's last state after `update`, and the prediction after `predict`.
     */
    [[nodiscard]] constexpr const ColVec<NXK, T>& state() const { return x_hat_; }

    /**
     * @brief Returns the estimate of the model's states without the disturbance's, `state()`'s first entries.
     */
    constexpr ColVec<NXE, T> state_estimate() const {
        ColVec<NXE, T> x{};
        for (size_t i = 0; i < NXE; ++i) {
            x(i) = x_hat_(i);
        }
        return x;
    }

    /**
     * @brief Returns the estimate of the disturbance, the last ND entries of `state()`: a number where the model has one, else a ColVec, with no entries when ND = 0.
     *
     * With an `InputDisturbance` it is in the units of u and adds to u.
     */
    [[nodiscard]] constexpr detail::reported_t<ND, T> disturbance_estimate() const {
        if constexpr (ND == 1) {
            return x_hat_(NXE);
        } else {
            ColVec<ND, T> d{};
            for (size_t i = 0; i < ND; ++i) {
                d(i) = x_hat_(NXE + i);
            }
            return d;
        }
    }

    /** @brief Returns the smoothed state `k` of the window, 0 the oldest and NH the current estimate. A larger index reads the current one. */
    constexpr ColVec<NXK, T> window_state(size_t k) const {
        const size_t   kk = (k <= NH) ? k : NH;
        ColVec<NXD, T> v = v_;
        if (kk < NH) {
            for (size_t i = 0; i < NXD; ++i) {
                v(i) = us_[kk](NUT + i); // the input delay states over interval kk, as the window read them
            }
        }
        ColVec<NXK, T> x{};
        report(x, window_part_of_z(kk), v, late_at(kk));
        return x;
    }

    /**
     * @brief Overwrites the estimate, as `state()` reports it, with its covariance, the last input, and the statuses kept.
     *
     * Use it after a tick to wrap an angle, or to move the estimate by a known jump. The next tick runs from
     * `x_new`, as a Kalman filter's does: the readings in the window gave the estimate it replaces, so the
     * window forgets them and fills again. Its covariance is the design's steady-state one, or with a
     * RecursiveArrival the arrival's taken over the window's samples, which costs about NH ticks of a Kalman
     * filter. A late reading of a state before the call is not used. To restart, use `reset(x0)`.
     *
     * @param x_new The estimate, as `state()` reports it.
     * @return True when it is in force. False, with nothing changed, for an entry that is not finite, on an
     *         estimator that is not valid(), and where the covariance gives no weight that factors.
     */
    [[nodiscard]] constexpr bool set_state(const ColVec<NXK, T>& x_new) {
        if (!valid_ || !detail::entries_finite(deviation(x_new))) {
            return false;
        }
        if constexpr (kRecursive) {
            const Matrix<NXW, NXW, T> S = estimate_factor();
            if (!weigh_arrival(S, NH)) {
                return false;
            }
            if constexpr (kGated) {
                if (moved_ && (arrival_.given || empty_ <= NH)) {
                    gate_time_update(); // as estimate_factor()
                }
            }
            arrival_.S = S;
            arrival_.given = arrival_.given || empty_ <= NH; // P∞ before the first sample stays a prediction's
        }
        forget_samples();
        seed(x_new);
        return true;
    }

    // ---- reset --------------------------------------------------------------------------

    /**
     * @brief Restarts the estimator from the state `x0`, and forgets the window.
     *
     * The state is that of the design's model, as `state()` reports it: the input delay states are the inputs
     * applied before the restart. A RecursiveArrival starts again from the design's covariance, as in `reset()`.
     *
     * @param x0 The state of the design's model, as `state()` reports it.
     * @return True when the estimator restarted. False, with nothing changed, for an entry that is not finite,
     *         and on an estimator that is not valid().
     */
    [[nodiscard]] constexpr bool reset(const ColVec<NXK, T>& x0) {
        if (!valid_ || !detail::entries_finite(deviation(x0))) {
            return false;
        }
        restart();
        seed(x0);
        return true;
    }

    /**
     * @brief Restarts the estimator from a state and its covariance, on a design with a RecursiveArrival.
     *
     * Call it before the first step with the uncertainty of the first guess, or after an event that moved the
     * state by an unknown amount. The covariance then propagates from there. It is taken with √ε of
     * each diagonal entry added to it, or √ε of the largest against P∞ where the entry is 0, as the design takes its noise. The rows and columns of an
     * InputDelay's states are not read, since the inputs applied are known.
     *
     * The function is absent on a design without a RecursiveArrival, whose arrival is weighted by P∞.
     *
     * @param x0 The state of the design's model, as `state()` reports it.
     * @param P0 Its covariance.
     * @return True when the estimator restarted. False, with nothing changed, on an estimator that is not
     *         valid(), for an x0 with an entry that is not finite, and for a P0 that is not finite, is not
     *         symmetric, does not factor, or is so large that its weight is lost in the rounding of what the
     *         first reading says (above about 1/ε of that reading's variance, 10⁷ in `float`, where it reads
     *         a mix of states).
     */
    [[nodiscard]] constexpr bool reset(const ColVec<NXK, T>& x0, const Matrix<NXK, NXK, T>& P0)
        requires kRecursive
    {
        if (!valid_ || !detail::entries_finite(deviation(x0))) {
            return false;
        }
        const auto S = detail::mhe_start_factor<Shape>(P0, art().scale_state);
        if (!S) {
            return false;
        }
        if constexpr (kGated && kLate) {
            const auto on_late = detail::mhe_gate_start<Shape>(P0);
            if (!on_late || !weigh_arrival(*S, NH)) {
                return false;
            }
            forget_window();
            gate_.S = *on_late;
        } else {
            if (!weigh_arrival(*S, NH)) { // the weight is tested on the first sample's Hessian, the window P0 starts, not the one held
                return false;
            }
            forget_window(); // the arrival's weight is P0's now, not the design's
            if constexpr (kGated) {
                gate_.S = *S;
            }
        }
        arrival_.S = *S;
        arrival_.given = true;
        seed(x0);
        return true;
    }

    /**
     * @brief Restarts the estimator from its start: the design's InitialEstimate, or else 0 (the point, about
     *        one), and forgets the window, the last input, and the statuses.
     *
     * A RecursiveArrival starts again from the design's covariance, as after construction: its
     * InitialCovariance's P₀, or else the steady-state one. `reset(x0)` restarts it elsewhere.
     */
    constexpr void reset() {
        restart();
        seed(start_estimate());
    }

    // ---- limits -------------------------------------------------------------------------

    /** @brief Returns the limits on the listed states in force, as the design's option, with its list and softness. An end without a limit is ∓max(). */
    [[nodiscard]] constexpr design::StateLimits<NXC, T> state_limits() const
        requires(NXC > 0)
    {
        using Option = design::StateLimits<NXC, T>;
        return detail::listed_option<Option>(limits(), &Option::states, art().states, art().softness);
    }

    /** @brief Returns the limits on the disturbance estimate in force, in its units. An end without a limit is ∓max(). */
    [[nodiscard]] constexpr design::DisturbanceLimits<ND, T> disturbance_limits() const
        requires(ND > 0)
    {
        return detail::limit_option<design::DisturbanceLimits<ND, T>>(limits());
    }

    /**
     * @brief Changes the limits given, from the next step, and keeps the others.
     *
     * It takes the options that the design takes, `StateLimits` and `DisturbanceLimits`: one or both, in any
     * order. An end left out is unbounded. To move one end, change it on what the getter returns:
     * `auto lim = mhe.state_limits(); lim.lower(0) = 0.1f;`. The `.states` and the `.softness` of a
     * `StateLimits` are the design's, and the limits on the disturbance are hard. A limit that the design
     * left out does not compile. `::Dense` takes one on the disturbance.
     *
     * @param opts The limits to change.
     * @return True when they are in force. False, with nothing changed, for an end that is NaN or ±Inf, a lower
     *         end above its upper one, or a list or a softness other than the design's.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename... Opts>
        requires(sizeof...(Opts) > 0)
    [[nodiscard]] constexpr bool set_limits(const Opts&... opts) {
        return detail::set_limit_options<detail::mhe_limit_kinds>(*this, opts...);
    }

    // ---- operating point ----------------------------------------------------------------

    /** @brief Returns the operating point the estimator runs about: the plant's states, inputs, and outputs there. */
    [[nodiscard]] constexpr const design::OperatingPoint<NX, NU, NY, T>& operating_point() const
        requires kPoint
    {
        return point_.plant;
    }

    /**
     * @brief Moves the operating point of the estimator's model, with the estimate, the window, and the limits
     *        kept.
     *
     * The readings and the inputs from then on are about the new point. It is the plant's point, as
     * `design::linearize` and `design::trim` hold it: the estimator places it on its own model, u in each input
     * delay state, y in each late reading's, and 0 on the disturbance. `.x` or `.u` left out is 0. The estimator
     * reads `.y`, so a point without it does not compile, and neither does a `.x` or a `.u` of another size than
     * the plant's. The model stays the one the design linearized, and is then read at the new point.
     *
     * The function is absent on a design without a point.
     *
     * @param op The new point, in any scalar.
     * @return True when it is in force. False, with nothing changed, for an entry that is not finite.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<size_t GX, size_t GU, size_t GY, typename U>
        requires kPoint
    [[nodiscard]] constexpr bool set_operating_point(const design::OperatingPoint<GX, GU, GY, U>& op) {
        static_assert(
            (GX == 0 || GX == NX) && (GU == 0 || GU == NU) && (GY == 0 || GY == NY), "The point is the plant's: .x one entry per state, .u one per input, .y one per output."
        );
        static_assert(GY == NY, "The estimator reads the point's y (its readings are absolute about it): give .y, as linearize's point holds it.");
        design::OperatingPoint<NX, NU, NY, T> p{};
        if constexpr (GX > 0) {
            p.x = damp::as<T>(op.x);
        }
        if constexpr (GU > 0) {
            p.u = damp::as<T>(op.u);
        }
        if constexpr (GY == NY) {
            p.y = damp::as<T>(op.y);
        }
        if (!detail::point_finite(p)) {
            return false;
        }
        move_to(model_point(p));
        return true;
    }

    // ---- a redesign ---------------------------------------------------------------------

    /**
     * @brief Installs another design of `design::mhe` with the same options, in any scalar, for a plant linearized or
     *        identified again at run time, or a noise tuned again.
     *
     * The design brings its model, its noise, the softness of its limits, its operating point, and the start that `reset()`
     * returns to. The estimate, the readings and the inputs in the window, the last input, and the limits in force
     * (`set_limits`) stay, and the next `update` fits the whole window on the new model: also the samples taken before the
     * plant changed, for up to `NH` periods. The arrival's mean stays too, and with a RecursiveArrival its covariance, which
     * goes on propagating on the new model; without one the design brings its steady-state covariance. An estimator that is
     * not valid() starts on the design, its limits included.
     *
     * The estimator is made anew beside the one that runs, so for the call the stack holds one more, `sizeof` this type.
     * `Law<kRes, T>`, whose design is a constant of the type, has no `set_gains`: use its `::Tunable` or its `::Dense`.
     *
     * @code
     * const auto design_at = [](const auto& plant) { return design::mhe<8>(plant, kTs, kNoise, kLimits); };
     * MHE estimator{design_at(plant_now())};
     * // when the plant has changed, and between ticks
     * if (!estimator.set_gains(design_at(plant_now()))) { … } // the last design still runs
     * @endcode
     *
     * @param result The design, from `design::mhe`.
     * @return True when it is in force. False, with nothing changed, for a failed design, one with an entry that is not
     *         finite, one for another `sample_time()` than a running estimator's, one that limits other states, and one on
     *         whose model the covariance of a RecursiveArrival weighs nothing in this scalar.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<MheShape Given, typename U>
        requires(!Slots::constant && Given.ndc == Given.nd && detail::with_disturbance_rows(Given, NDC) == Shape)
    [[nodiscard]] constexpr bool set_gains(const design::MHEResult<Given, U>& result) {
        if (!result.success) {
            return false; // before the conversion, which goes by the status
        }
        const auto& next = detail::design_for<MHE, T>(result);
        const auto  redesign = detail::redesign_on(*this, next);
        return (redesign == detail::Redesign::retunes) ? take_redesign(next) : redesign == detail::Redesign::started;
    }

    // ---- status and the solver ----------------------------------------------------------

    /** @brief Returns the sample time of the design [s], or 0 on an estimator without one. */
    [[nodiscard]] constexpr T sample_time() const { return art().Ts; }

    /** @brief Returns true when the estimator was built from a successful design. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /** @brief Returns whether the last update gave an estimate (`ok`), or gave none and the prediction stands: `refused`, and `last_qp_status()` says why, or `rejected` where the reading failed the InnovationGate. */
    constexpr UpdateStatus last_status() const { return last_status_; }

    /**
     * @brief Returns the innovation of the last reading taken or rejected: the reading less the one the prediction
     *        gives, 0 before any. A refused reading leaves it as it was. Only a design with an InnovationGate has one.
     */
    [[nodiscard]] constexpr const ColVec<NY, T>& innovation() const
        requires kGated
    {
        return gate_.innovation;
    }

    /**
     * @brief Returns the normalized innovation squared νᵀ S⁻¹ ν of the last reading taken or rejected, 0 before any.
     *
     * S is the innovation covariance of a KalmanFilter that took the same readings, propagated from the covariance
     * that the RecursiveArrival starts from. With no limit active, and a model and a noise that fit the plant, the NIS
     * is χ² with NY degrees of freedom: its mean over many readings is NY. To read it and reject nothing, give the design a
     * threshold that no reading passes, `InnovationGate{.max_nis = 1e30F}`.
     */
    [[nodiscard]] constexpr T nis() const
        requires kGated
    {
        return gate_.fit.nis;
    }

    /** @brief Returns the Gaussian log-likelihood of the last reading taken or rejected, −½(NIS + log det S + NY·log 2π), 0 before any reading. */
    [[nodiscard]] constexpr T log_likelihood() const
        requires kGated
    {
        return gate_.fit.log_likelihood();
    }

    /** @brief Returns the status of the last QP solve, or Refused for a reading given to an estimator that is not valid(). */
    constexpr QPStatus last_qp_status() const { return last_qp_status_; }
    /** @brief Returns the iterations of the last QP solve. */
    [[nodiscard]] constexpr size_t last_iterations() const { return last_iterations_; }
    /**
     * @brief Returns how far the last solve relaxed the soft limits: the slack ε, or 0 when none was relaxed.
     *
     * A limit is exceeded by up to its softness times ε, in the state's units.
     */
    [[nodiscard]] constexpr T last_slack() const { return last_slack_; }
    /**
     * @brief Returns whether the arrival cost took the last sample that left the window (`ok`) or refused a part
     *        of it (`refused`).
     *
     * It refuses an input or a reading that is not finite, a reading that the covariance update refuses, and a
     * weight that is not finite or whose Hessian does not factor. See Arrival cost for what it then holds. Behind an
     * InnovationGate it is what the gate made of that sample's reading, `rejected` for one it rejected.
     */
    constexpr UpdateStatus last_arrival_status() const { return arrival_status_; }
    /** @brief Returns the covariance of the window's first state in the arrival cost: the steady-state one, or with a RecursiveArrival the propagated one. */
    constexpr Matrix<NXW, NXW, T> arrival_covariance() const {
        Matrix<NXW, NXW, T> P = detail::covariance_of_factor(arrival_factor());
        for (size_t r = 0; r < NXW; ++r) {
            for (size_t c = 0; c < NXW; ++c) {
                P(r, c) *= art().scale_state(r) * art().scale_state(c);
            }
        }
        return P;
    }
    /** @brief Returns the QP's solver, writable in place, with its settings and its warm start. */
    [[nodiscard]] constexpr auto& qp_solver() {
        if constexpr (kHoldsFactor) {
            return qp_;
        } else {
            return qp_.solver;
        }
    }

private:
    /** @brief The design's data, under its names: the member, or constants of the type. */
    [[nodiscard]] constexpr decltype(auto) art() const { return Slots::data(art_); }

    /** @brief The maps a tick multiplies by, under their names in the design: its matrices, or on constants of the type their nonzeros. */
    [[nodiscard]] constexpr decltype(auto) maps() const { return Slots::maps(art_); }

    /** @brief The arrival covariance the design @p result starts from, P∞ or an InitialCovariance's P₀, and its weight. */
    template<typename Data>
    [[nodiscard]] static constexpr HeldArrival arrival_of(const Data& result)
        requires kRecursive
    {
        return {
            .weight = detail::arrival_weight_factor(result.arrival_factor),
            .S = result.arrival_factor,
            .scale = detail::reading_noise_scale(result.reading_factor),
            .given = Shape.start_covariance(),
        };
    }

    // ---- the solver ---------------------------------------------------------------------

    /** @brief The solver of the policy @p solver on the window's QP. */
    [[nodiscard]] static constexpr QP sized(const Solver& solver) {
        if constexpr (kHoldsFactor) {
            static_cast<void>(solver); // it has no settings
            return QP{};
        } else {
            return QP(solver);
        }
    }

    /** @brief Form what the solver reads that no tick changes, where it is missing. */
    constexpr void prepare() {
        if constexpr (kHoldsFactor) {
            qp_.prepare(detail::two_sided(art().A_con, art_.bounds()));
        } else {
            H_ = art().hessian();
            qp_.prepare(H_, art().A_con);
        }
    }

    // ---- the tick: a reading ------------------------------------------------------------

    /** @brief update(@p y) behind @p gate: the design's or the reading's own InnovationGate, or detail::NoGate on a design without one. */
    template<typename Gated>
    constexpr void take(const ColVec<NY, T>& y, const Gated& gate) {
        if (!valid_) {
            last_status_ = UpdateStatus::refused; // no design to run: changes nothing
            last_qp_status_ = QPStatus::Refused;
            return;
        }
        const ColVec<NUW, T> uw = window_input(u_held_);
        const bool           at_seed = empty_ > NH && !moved_; // the first sample, no predict before it: the seed is the state now, its delay states too (start)
        ColVec<NY, T>        reading = reading_deviation(y);
        UpdateStatus         weighed = UpdateStatus::ok;
        if constexpr (kGated) {
            weighed = weigh(reading, at_seed ? c_last_ : predicted(uw), at_seed, gate);
        } else {
            static_cast<void>(gate);
        }
        slide(reading, uw);
        if constexpr (kGated) {
            gate_.readings[NH] = weighed;
        }
        moved_ = false;
        if (!at_seed) {
            v_ = shifted(v_, u_held_);
        }
        if (weighed != UpdateStatus::ok) {
            last_status_ = weighed; // the reading alone is lost: no solve
            stand_on_prediction(uw, at_seed);
        } else {
            fit_window(uw, at_seed);
        }
        for (size_t v = 0; v < empty_ * NXW; ++v) {
            z_(v) = x_bar_(v % NXW); // no sample there yet: the prior
        }
        if constexpr (NXC > 0 || NDC > 0) {
            hold_hard_limits();
        }
        c_last_ = window_part_of_z(NH);
        late_ = late_at(NH);
        report(x_hat_, c_last_, v_, late_);
    }

    /** @brief Solve the window's QP for its states, or where it gives none let the prediction stand. */
    constexpr void fit_window(const ColVec<NUW, T>& uw, bool at_seed) {
        const ColVec<NV, T> free = noise_free();
        const auto          qp = solve_window(free);
        last_qp_status_ = qp.status;
        last_iterations_ = qp.iterations;
        const bool solved = (qp.status == QPStatus::Success) || (qp.status == QPStatus::MaxIterations);
        last_status_ = solved ? UpdateStatus::ok : UpdateStatus::refused;
        if (!solved) {
            stand_on_prediction(uw, at_seed);
            return;
        }
        for (size_t v = 0; v < NV; ++v) {
            z_(v) = free(v) + qp.x(v);
        }
        if constexpr (Result::NS > 0) {
            last_slack_ = qp.x(NV) * art().scale_slack; // back to the states' own units
        }
    }

    /** @brief The window moves on with the prediction A ĉ + B [u; d; v] as its last state, from the last estimate, or the seed on a first sample that no predict came before. */
    constexpr void stand_on_prediction(const ColVec<NUW, T>& uw, bool at_seed) {
        last_slack_ = T{0}; // no solve, no limit relaxed
        const ColVec<NXW, T> prediction = at_seed ? c_last_ : predicted(uw);
        for (size_t v = 0; v + NXW < NV; ++v) {
            z_(v) = z_(v + NXW);
        }
        for (size_t i = 0; i < NXW; ++i) {
            z_(NV - NXW + i) = prediction(i);
        }
    }

    // ---- the tick: the gate -------------------------------------------------------------

    /**
     * @brief Weighs the reading @p y, before the window slides, against the one that the estimate @p expected of its
     *        sample gives: the NIS with the covariance of a KalmanFilter on the same readings, and whether it passes @p gate
     *
     * The covariance S Sᵀ takes the period to the sample, then the reading if it is taken. It is of the estimate
     * with no limit active: a limit narrows the estimate, and the gate is then the wider for it. With late readings
     * a reading of a state before the window moves nothing of the window, so it does not narrow the covariance.
     *
     * A reading not taken leaves in @p y the one expected, which late_at() reads for a state before the window. An
     * estimate that is not finite, as after an input that is not, weighs nothing: a finite reading is then taken, or
     * no reading would bring the estimate back once that input has left the window.
     */
    constexpr UpdateStatus weigh(ColVec<NY, T>& y, const ColVec<NXW, T>& expected, bool at_seed, const design::InnovationGate<T>& gate)
        requires kGated
    {
        const auto& noise = art().reading_factor;
        if (!at_seed && (arrival_.given || empty_ <= NH)) {
            gate_time_update(); // P∞ before the first sample is a prediction's already
        }
        ColVec<NY, T> reads_as{};
        size_t        lag = 0; // the longest
        if constexpr (kLate) {
            const ColVec<NXR, T> late = at_seed ? late_ : late_after(expected);
            for (size_t i = 0; i < NY; ++i) {
                const size_t m = art().reading_lag[i] + art().part_period[i]; // its delay state that arrives
                reads_as(i) = (m == 0) ? read_of(expected, i) : late(((m - 1) * NY) + i);
                lag = damp::max(lag, art().reading_lag[i]);
            }
        } else {
            for (size_t i = 0; i < NY; ++i) {
                reads_as(i) = read_of(expected, i);
            }
        }
        const bool   in_window = ((empty_ > 0) ? (empty_ - 1) : 0) + lag <= NH; // each entry is of a state the window holds once it has slid
        UpdateStatus status = UpdateStatus::refused;
        if (!detail::entries_finite(reads_as)) {
            if (detail::entries_finite(y)) {
                return UpdateStatus::ok;
            }
            reads_as = ColVec<NY, T>{};
        } else {
            const ColVec<NY, T> innovation = y - reads_as;
            const auto          measure = [&](const auto& C) {
                using Factor = Matrix<Shape.nxg(), Shape.nxg(), T>;
                Factor                     S = gate_.S;
                ColVec<Shape.nxg(), T>     none{}; // the covariance alone: the window gives the estimate
                Matrix<NY, Shape.nxg(), T> CS{detail::unfilled};
                detail::reading_times_factor(C, S, CS);
                status = detail::sqrt_measurement_update_on_factor(
                    S, none, innovation, CS, noise, arrival_.scale, detail::FactorRowReach<Matrix<NY, Shape.nxg(), T>, Shape.nxg(), T>{C, S}, gate_.fit, gate
                );
                if (status == UpdateStatus::ok && in_window) {
                    gate_.S = S;
                }
            };
            if constexpr (kLate) {
                measure(art().gate.late.C);
            } else {
                measure(art().C);
            }
            if (status != UpdateStatus::refused) {
                gate_.innovation = innovation;
            }
        }
        if (status != UpdateStatus::ok) {
            y = reads_as;
        }
        return status;
    }

    /** @brief The gate's covariance over one period. */
    constexpr void gate_time_update()
        requires kGated
    {
        if constexpr (kLate) {
            detail::sqrt_time_update<detail::FactorShape::lower>(gate_.S, art().gate.late.A, art().gate.late.process_factor);
        } else {
            detail::sqrt_time_update<detail::FactorShape::lower>(gate_.S, art().A, art().process_factor);
        }
    }

    /** @brief The factor of the covariance the gate starts from: the arrival's, or on the late readings' model its own. */
    [[nodiscard]] constexpr const Matrix<Shape.nxg(), Shape.nxg(), T>& gate_start() const
        requires kGated
    {
        if constexpr (kLate) {
            return art().gate.late.start_factor;
        } else {
            return art().arrival_factor;
        }
    }

    /** @brief Whether the window is without a reading that has arrived: one rejected or refused. */
    [[nodiscard]] constexpr bool lost_any() const
        requires kGated
    {
        bool lost = false;
        for (size_t k = empty_; k <= NH; ++k) {
            lost = lost || gate_.readings[k] != UpdateStatus::ok;
        }
        return lost;
    }

    /** @brief C on the readings the window has of its state @p k: 0 in the row of one still on its way, or missing. */
    constexpr Matrix<NY, NXW, T> rows_read(size_t k) const {
        Matrix<NY, NXW, T> C{};
        for (size_t i = 0; i < NY; ++i) {
            for (size_t c = 0; c < NXW; ++c) {
                C(i, c) = reads(k, i) ? art().C(i, c) : T{0};
            }
        }
        return C;
    }

    /**
     * @brief The blocks of the window's factor without its missing readings: the design's elimination
     *        (detail::WindowFactor), with their weight left out
     *
     * The pass is the one that the design takes for a RecursiveArrival, on factors (detail::readings_before), as
     * the sums of the other lose their digits in float. Block k is the factor of W + Πₖ, triangularized from
     * W's and Πₖ's. It costs a few n³ for each window state, on the ticks whose window misses a reading.
     */
    [[nodiscard]] constexpr WindowWithoutLost window_without_lost() const
        requires kGated
    {
        const Matrix<NXW, NXW, T>& LW = art().gate.process_weight;
        const Matrix<NXW, NXW, T>  WA = LW * Matrix<NXW, NXW, T>(LW.transpose() * art().A);
        WindowWithoutLost          out{};
        Matrix<NXW, NXW, T>        G{};
        for (size_t k = NH; k > empty_; --k) {
            detail::add_readings(G, rows_read(k), art().reading_factor);
            Matrix<NXW, NXW, T> L = LW;
            detail::sqrt_add_noise(L, G);
            out.step[k - 1] = detail::lower_solve(L, WA);
            for (size_t i = 0; i < NXW; ++i) {
                L(i, i) = T{1} / L(i, i);
            }
            out.later[k - 1].L = L;
            G = detail::readings_before(G, LW, art().A);
        }
        detail::add_readings(G, rows_read(empty_), art().reading_factor);
        if (const auto start = detail::first_state_factor(arrival_.weight, G)) {
            out.start = *start;
            out.factors = true;
        }
        return out;
    }

    // ---- the tick: the window -----------------------------------------------------------

    /**
     * @brief Take the new sample into the window: it grows from the first one until it is full, then
     *        each new sample advances its start through the arrival step
     */
    constexpr void slide(const ColVec<NY, T>& y, const ColVec<NUW, T>& uw) {
        if (empty_ > NH) {
            start(y, uw);
            return;
        }
        const bool growing = empty_ > 0;
        if (!growing) {
            arrival_step(reading_of(0), us_[0]);
        }
        for (size_t k = 0; k < NH; ++k) {
            ys_[k] = ys_[k + 1];
        }
        if constexpr (kGated) {
            for (size_t k = 0; k < NH; ++k) {
                gate_.readings[k] = gate_.readings[k + 1]; // the newest is the update's to say
            }
        }
        ys_[NH] = y;
        for (size_t k = 0; k + 1 < NH; ++k) {
            us_[k] = us_[k + 1];
        }
        us_[NH - 1] = uw;
        if (growing) {
            --empty_; // the first state, its prior, and the weight of it stay, one place back
            bound_first_state();
            refactor_window();
        }
    }

    /**
     * @brief The first sample: its state is the window's one, its prior the seed taken over the
     *        period to it when an input was applied since the restart (predict), else the seed
     *        itself, as a KalmanFilter's first update has it
     *
     * The prior's covariance is P∞, what the steady-state filter gives a prediction, or the P₀ of an
     * InitialCovariance or of reset(x0, P0) taken over the same period, or P₀'s own weight where that one is refused. An input
     * that is not finite is refused, and the seed stands; last_arrival_status() reports both.
     */
    constexpr void start(const ColVec<NY, T>& y, const ColVec<NUW, T>& uw) {
        const bool moved = moved_ && mat::all_of(uw, [](T v) { return damp::isfinite(v); });
        x_bar_ = moved ? ColVec<NXW, T>((maps().A * c_last_) + (maps().Ap_u * uw)) : c_last_;
        arrival_status_ = (moved || !moved_) ? UpdateStatus::ok : UpdateStatus::refused;
        ys_[NH] = y;
        empty_ = NH;
        hold_limits();
        if constexpr (kRecursive) {
            if (arrival_.given && moved) {
                detail::sqrt_time_update<detail::FactorShape::lower>(arrival_.S, art().A, art().process_factor);
                if (weigh_arrival(arrival_.S, NH)) {
                    return; // H factored with the weight
                }
                arrival_status_ = UpdateStatus::refused;
            }
        }
        refactor_window();
    }

    /**
     * @brief The window start advances by one: carry its a-priori mean through one Kalman step over
     *        the departing sample (y₀, u₀), the steady-state one or, with a RecursiveArrival, the
     *        step of its covariance and the weight from it
     */
    constexpr void arrival_step(const ColVec<NY, T>& y0, const ColVec<NUW, T>& u0) {
        const auto finite = [](T v) { return damp::isfinite(v); };
        if (!mat::all_of(u0, finite)) {
            arrival_status_ = UpdateStatus::refused; // the prediction would carry it: the arrival holds
            return;
        }
        const bool reading = mat::all_of(y0, finite);
        if constexpr (kGated) {
            const Matrix<NY, NXW, T> C = rows_read(0); // a missing entry reads nothing: 0 in y0 too (reading_of)
            const bool               taken = detail::correct_estimate(x_bar_, [this, &y0, &C](ColVec<NXW, T>& xb) {
                return detail::sqrt_measurement_update(arrival_.S, xb, ColVec<NY, T>(y0 - (C * xb)), C, art().reading_factor, arrival_.scale);
            });
            x_bar_ = (maps().A * x_bar_) + (maps().Ap_u * u0);
            detail::sqrt_time_update<detail::FactorShape::lower>(arrival_.S, art().A, art().process_factor);
            arrival_status_ = (weigh_arrival(arrival_.S, 0) && taken) ? status_of_readings(0) : UpdateStatus::refused;
        } else if constexpr (kRecursive) {
            bool taken = reading && detail::correct_estimate(x_bar_, [this, &y0](ColVec<NXW, T>& xb) {
                return detail::sqrt_measurement_update(arrival_.S, xb, ColVec<NY, T>(y0 - (art().C * xb)), art().C, art().reading_factor, arrival_.scale);
            });
            x_bar_ = (maps().A * x_bar_) + (maps().Ap_u * u0);
            detail::sqrt_time_update<detail::FactorShape::lower>(arrival_.S, art().A, art().process_factor);
            taken = weigh_arrival(arrival_.S, 0) && taken;
            arrival_status_ = taken ? UpdateStatus::ok : UpdateStatus::refused;
        } else {
            x_bar_ = reading ? ColVec<NXW, T>((maps().Ap_x * x_bar_) + (maps().Ap_y * y0) + (maps().Ap_u * u0)) : ColVec<NXW, T>((maps().A * x_bar_) + (maps().Ap_u * u0));
            arrival_status_ = reading ? UpdateStatus::ok : UpdateStatus::refused;
        }
    }

    /** @brief The factor of the covariance of the window's first state: P∞'s, or a RecursiveArrival's. */
    [[nodiscard]] constexpr const Matrix<NXW, NXW, T>& arrival_factor() const {
        if constexpr (kRecursive) {
            return arrival_.S;
        } else {
            return art().arrival_factor;
        }
    }

    /**
     * @brief The arrival weight of the factor @p S into force, with the block of H's factor for window
     *        state @p first, the first with a sample: false, and the weight in force kept, when it is not
     *        finite or refactor() refuses it
     */
    [[nodiscard]] constexpr bool weigh_arrival(const Matrix<NXW, NXW, T>& S, size_t first)
        requires kRecursive
    {
        const auto weight = detail::arrival_weight(S);
        if (!weight || !refactor(*weight, first)) {
            return false;
        }
        arrival_.weight = *weight;
        if constexpr (kFactorsStart) {
            start_.factors = true;
        }
        return true;
    }

    // ---- the tick: the solve ------------------------------------------------------------

    /**
     * @brief The window's QP, or NotPositiveDefinite without a solve while the Hessian of the samples
     *        it holds does not factor. Its unknowns are the window's moves from @p free (noise_free).
     */
    [[nodiscard]] constexpr auto solve_window(const ColVec<NV, T>& free) {
        if constexpr (kGated) {
            return solve_window_read(free);
        } else {
            return solve_window_whole(free);
        }
    }

    /** @brief solve_window() on a design with a gate: on the design's blocks, or where a reading is missing on those formed without it (window_without_lost). */
    [[nodiscard]] constexpr auto solve_window_read(const ColVec<NV, T>& free)
        requires kGated
    {
        const bool lost = lost_any();
        if constexpr (kHoldsFactor) {
            using Blocks = detail::WindowBlocks<NXW, NH, T>;
            const auto solve = [this, &free](const auto& later, const auto& step, const auto& start) {
                const Bounds<NI, T> b = bounds_from(free);
                const Blocks        blocks{later, step, art().window.slack};
                prepare();
                return qp_.solve(detail::WindowSolve<NXW, NH, NZ1, T, Result::kWeight, Blocks>{blocks, start, empty_}, gradient(free), detail::two_sided(art().A_con, b), art().max_iterations);
            };
            decltype(solve(art().window.later, art().window.step, start_.factor)) none{};
            none.status = QPStatus::NotPositiveDefinite;
            if (lost) {
                const WindowWithoutLost w = window_without_lost();
                return w.factors ? solve(w.later, w.step, w.start) : none;
            }
            return start_.factors ? solve(art().window.later, art().window.step, start_.factor) : none;
        } else {
            if (lost || gate_.partial) {
                H_ = detail::mhe_hessian(art(), Matrix<NXW, NXW, T>(arrival_.weight * arrival_.weight.transpose()), empty_, [this](size_t k) { return rows_read(k); });
                if constexpr (requires { qp_.solver.reset(); }) {
                    qp_.solver.reset();
                }
                gate_.partial = lost;
            }
            return qp_.solve(H_, gradient(free), art().A_con, bounds_from(free), art().max_iterations);
        }
    }

    /** @brief solve_window() on a design without a gate, whose window holds every reading. */
    [[nodiscard]] constexpr auto solve_window_whole(const ColVec<NV, T>& free) {
        const auto solve = [this, &free] {
            const Bounds<NI, T> b = bounds_from(free);
            if constexpr (kHoldsFactor) {
                prepare();
                return qp_.solve(detail::WindowSolve<NXW, NH, NZ1, T, Result::kWeight>{art().window, start_factor(), empty_}, gradient(free), detail::two_sided(art().A_con, b), art().max_iterations);
            } else {
                return qp_.solve(H_, gradient(free), art().A_con, b, art().max_iterations);
            }
        };
        if constexpr (kFactorsStart) {
            if (!start_.factors) {
                decltype(solve()) none{};
                none.status = QPStatus::NotPositiveDefinite;
                return none;
            }
        }
        return solve();
    }

    /**
     * @brief H with the arrival weight of factor @p weight on window state @p first, the first with a
     *        sample: the factor of that state's block, the one that changes (detail::WindowFactor), or
     *        for a solver that factors H itself H
     *
     * @return false, nothing changed, where it does not factor (detail::first_state_factor), known before
     *         the solve only on the window's own factor: the updates then solve nothing until it does (solve_window)
     */
    [[nodiscard]] constexpr bool refactor(const Matrix<NXW, NXW, T>& weight, size_t first)
        requires kRecursive
    {
        if constexpr (kFactorsStart) {
            const auto start = detail::first_state_factor(weight, art().window.first[first]);
            if (!start) {
                return false;
            }
            start_.factor = *start;
        } else {
            form_hessian(weight * weight.transpose(), first);
        }
        return true;
    }

    /** @brief H with the weight @p Ma on window state @p first, the first with a sample, for a solver that factors H itself, that solver reset. */
    constexpr void form_hessian(const Matrix<NXW, NXW, T>& Ma, size_t first)
        requires(!kHoldsFactor)
    {
        H_ = detail::mhe_hessian(art(), Ma, first);
        if constexpr (requires { qp_.solver.reset(); }) {
            qp_.solver.reset();
        }
    }

    /** @brief H on the samples the window holds now, with the arrival's weight in force. The design holds its factors where the weight is its own. */
    constexpr void refactor_window() {
        if constexpr (kFactorsStart) {
            start_.factors = refactor(arrival_.weight, empty_);
        } else if constexpr (kRecursive) {
            static_cast<void>(refactor(arrival_.weight, empty_));
        } else if constexpr (!kHoldsFactor) {
            form_hessian(art().M_a, empty_);
        }
    }

    /** @brief The factor of the first state's block on the samples the window holds: the tick's, or the design's. */
    [[nodiscard]] constexpr const detail::HessianFactor<NXW, T>& start_factor() const {
        if constexpr (kFactorsStart) {
            return start_.factor;
        } else {
            return art().window.first[empty_];
        }
    }

    /**
     * @brief The window's states with no process noise: the prior of the first one with a sample, then
     *        A x + B u over the inputs. 0 in those before it.
     *
     * The QP's unknowns are the moves from these states. In absolute states the gradient holds Q⁻¹B u and
     * AᵀQ⁻¹B u beside the readings' CᵀR⁻¹y, and Q⁻¹ is up to 1/√ε of the noise that a state without its own
     * is given: their rounding hid the readings where Q/R is small. On the moves the process terms are 0,
     * and the gradient is the readings' alone.
     */
    constexpr ColVec<NV, T> noise_free() const {
        ColVec<NV, T>  z{};
        ColVec<NXW, T> x = x_bar_;
        for (size_t k = empty_; k <= NH; ++k) {
            if (k > empty_) {
                x = (maps().A * x) + (maps().Ap_u * us_[k - 1]);
            }
            for (size_t i = 0; i < NXW; ++i) {
                z((k * NXW) + i) = x(i);
            }
        }
        return z;
    }

    /** @brief The QP gradient at @p free (noise_free): what each reading in the window leaves of the state it is of there (none on ε, nor on a state without a sample). */
    constexpr ColVec<NZ1, T> gradient(const ColVec<NV, T>& free) const {
        ColVec<NZ1, T> f{};
        for (size_t k = empty_; k <= NH; ++k) {
            const ColVec<NXW, T> x = window_part_of(free, k);
            ColVec<NY, T>        left = reading_of(k);
            for (size_t i = 0; i < NY; ++i) {
                left(i) -= reads(k, i) ? read_of(x, i) : T{0}; // one still on its way says nothing
            }
            const auto gy = maps().M_cy * left;
            for (size_t i = 0; i < NXW; ++i) {
                f((k * NXW) + i) = -gy(i);
            }
        }
        return f;
    }

    /** @brief The rows' bounds on the moves from @p free (noise_free): each less its state there. An unbounded end, at the scalar's largest number, stays there. */
    constexpr Bounds<NI, T> bounds_from(const ColVec<NV, T>& free) const {
        Bounds<NI, T> b = art_.bounds();
        const auto    less = [&b](size_t row, T x) {
            b.lower(row) -= x;
            b.upper(row) -= x;
        };
        for (size_t k = empty_; k <= NH; ++k) {
            for (size_t j = 0; j < NXC; ++j) {
                less((k * NXC) + j, free((k * NXW) + art().states[j]));
            }
            for (size_t i = 0; i < NDC; ++i) {
                less(Result::NIB + (k * NDC) + i, free((k * NXW) + (NXW - ND) + i));
            }
        }
        return b;
    }

    /** @brief The window's state one period after the last estimate, held to the hard limits: A ĉ + B [u; d; v]. */
    constexpr ColVec<NXW, T> predicted(const ColVec<NUW, T>& uw) const {
        ColVec<NXW, T> c = (maps().A * c_last_) + (maps().Ap_u * uw);
        if constexpr (NXC > 0 || NDC > 0) {
            clamp_hard(c);
        }
        return c;
    }

    /** @brief The inputs the window reads over the coming period: [u; d], then the input delay states now. */
    constexpr ColVec<NUW, T> window_input(const ColVec<NUT, T>& u) const {
        ColVec<NUW, T> out{};
        for (size_t i = 0; i < NUT; ++i) {
            out(i) = u(i);
        }
        for (size_t i = 0; i < NXD; ++i) {
            out(NUT + i) = v_(i);
        }
        return out;
    }

    /** @brief The input delay states one period on: the applied u shifted in, d not (discretize's v(k−1) … v(k−N)). */
    static constexpr ColVec<NXD, T> shifted(const ColVec<NXD, T>& v, const ColVec<NUT, T>& u) {
        ColVec<NXD, T> out{};
        for (size_t i = 0; i < NXD; ++i) {
            out(i) = (i < NU) ? u(i) : v(i - NU);
        }
        return out;
    }

    // ---- the estimate on the design's model ---------------------------------------------

    /** @brief A window state's index on the design's model (detail::mhe_model_index). */
    [[nodiscard]] static constexpr size_t model_index(size_t c) { return detail::mhe_model_index<Shape>(c); }

    /** @brief The window's part of a state on the design's model, in the window's units: the plant's, then the late readings'. */
    constexpr ColVec<NXW, T> window_part(const ColVec<NXK, T>& x) const {
        ColVec<NXW, T> c{};
        for (size_t i = 0; i < NXW; ++i) {
            c(i) = x(model_index(i)) / art().scale_state(i);
        }
        return c;
    }

    /**
     * @brief Writes into @p x the state on the design's model, absolute, from the window's part @p c, in the
     *        window's units, the input delay states @p v, and the late readings' @p late: in place, as a copy
     *        of the whole went through the stack on a design about no point
     */
    constexpr void report(ColVec<NXK, T>& x, const ColVec<NXW, T>& c, const ColVec<NXD, T>& v, const ColVec<NXR, T>& late) const {
        for (size_t i = 0; i < NXW; ++i) {
            x(model_index(i)) = c(i) * art().scale_state(i);
        }
        for (size_t i = 0; i < NXD; ++i) {
            x(NX + i) = v(i);
        }
        for (size_t i = 0; i < NXR; ++i) {
            x(NXL + i) = late(i);
        }
        if constexpr (kPoint) {
            x += point_.x;
        }
    }

    /** @brief Window state @p k of the window's states @p z. */
    static constexpr ColVec<NXW, T> window_part_of(const ColVec<NV, T>& z, size_t k) {
        ColVec<NXW, T> c{};
        for (size_t i = 0; i < NXW; ++i) {
            c(i) = z((k * NXW) + i);
        }
        return c;
    }

    /** @brief Window state @p k of the last solve, the window's part. */
    constexpr ColVec<NXW, T> window_part_of_z(size_t k) const { return window_part_of(z_, k); }

    /** @brief The reading of output @p i the window has of its state @p c: C's row. */
    [[nodiscard]] constexpr T read_of(const ColVec<NXW, T>& c, size_t i) const {
        T y{0};
        for (size_t j = 0; j < NXW; ++j) {
            y += art().C(i, j) * c(j);
        }
        return y;
    }

    /**
     * @brief The late readings' delay states at window state @p k: output i's m-th is the reading of
     *        state k − m, or of k − m + 1 for one taken within a period; one of a state before the
     *        window is the reading as it arrived
     */
    constexpr ColVec<NXR, T> late_at(size_t k) const {
        ColVec<NXR, T> late{};
        if constexpr (kLate) {
            for (size_t m = 1; m <= NOD; ++m) {
                for (size_t i = 0; i < NY; ++i) {
                    const size_t at = k + art().part_period[i]; // m past the state it is of
                    const size_t arrival = at + art().reading_lag[i];
                    late(((m - 1) * NY) + i) = (at >= m) ? read_of(window_part_of_z(at - m), i) : ys_[(arrival >= m) ? (arrival - m) : 0](i);
                }
            }
        }
        return late;
    }

    /** @brief The late readings' delay states a period on, the window's state then @p next: each shifted, the first the reading taken over the period. */
    constexpr ColVec<NXR, T> late_after(const ColVec<NXW, T>& next) const {
        ColVec<NXR, T> late{};
        if constexpr (kLate) {
            for (size_t i = 0; i < NY; ++i) {
                late(i) = read_of((art().part_period[i] > 0) ? next : c_last_, i);
            }
            for (size_t i = NY; i < NXR; ++i) {
                late(i) = late_(i - NY);
            }
        }
        return late;
    }

    /** @brief The readings of window state @p k as they arrived: ys_[k] on time, each late one reading_lag samples on, 0 for one still on its way or missing (reads). */
    constexpr ColVec<NY, T> reading_of(size_t k) const {
        if constexpr (!kLate && !kGated) {
            return ys_[k];
        } else {
            ColVec<NY, T> y{};
            for (size_t i = 0; i < NY; ++i) {
                if (reads(k, i)) {
                    y(i) = ys_[k + art().reading_lag[i]](i);
                }
            }
            return y;
        }
    }

    /** @brief Whether the window has output @p i's reading of its state @p k: it has arrived, and passed the gate. */
    [[nodiscard]] constexpr bool reads(size_t k, size_t i) const {
        const size_t arrival = k + art().reading_lag[i];
        if constexpr (kGated) {
            return arrival <= NH && gate_.readings[arrival] == UpdateStatus::ok;
        } else {
            return arrival <= NH;
        }
    }

    /** @brief What the gate made of the readings of window state @p k, which have all arrived: `ok` when it took every one. */
    constexpr UpdateStatus status_of_readings(size_t k) const
        requires kGated
    {
        UpdateStatus status = UpdateStatus::ok;
        for (size_t i = 0; i < NY; ++i) {
            const UpdateStatus one = gate_.readings[k + art().reading_lag[i]];
            status = (one != UpdateStatus::ok) ? one : status;
        }
        return status;
    }

    // ---- reset --------------------------------------------------------------------------

    /** @brief The arrival-state prior and the estimate at @p x0 (absolute about an operating point); the window and the arrival's weight stay. */
    constexpr void seed(const ColVec<NXK, T>& x0) {
        const ColVec<NXK, T> dx = deviation(x0);
        x_bar_ = window_part(dx);
        c_last_ = x_bar_;
        for (size_t i = 0; i < NXD; ++i) {
            v_(i) = dx(NX + i);
        }
        for (size_t i = 0; i < NXR; ++i) {
            late_(i) = dx(NXL + i);
        }
        x_hat_ = x0;
    }

    /**
     * @brief The state the estimator starts from and reset() returns to: the design's InitialEstimate, absolute,
     *        which set_operating_point leaves where it is; else 0, or the point about one, wherever it is now.
     */
    constexpr ColVec<NXK, T> start_estimate() const {
        if constexpr (kPoint) {
            return art().start_absolute ? art().initial_estimate : point_.x;
        } else {
            return art().initial_estimate;
        }
    }

    /**
     * @brief The factor of the covariance of the estimate state() gives: the arrival's, taken over each sample
     *        of the window as the arrival step takes it, and over the period of a predict since the last update
     *
     * A state whose readings have not all arrived (an OutputDelay's) counts none of them, nor one with a reading
     * that is not finite. Before the first sample it is the seed's: P₀, taken over the same period, or P∞, which
     * is a prediction's already.
     */
    constexpr Matrix<NXW, NXW, T> estimate_factor() const
        requires kRecursive
    {
        Matrix<NXW, NXW, T> S = arrival_.S;
        ColVec<NXW, T>      none{}; // the covariance alone: no estimate moves
        for (size_t k = empty_; k <= NH; ++k) {
            if (k > empty_) {
                detail::sqrt_time_update<detail::FactorShape::lower>(S, art().A, art().process_factor);
            }
            bool taken = mat::all_of(reading_of(k), [](T v) { return damp::isfinite(v); });
            for (size_t i = 0; i < NY; ++i) {
                taken = taken && reads(k, i);
            }
            if (taken) {
                static_cast<void>(detail::sqrt_measurement_update(S, none, ColVec<NY, T>{}, art().C, art().reading_factor, arrival_.scale)); // refused: S as it was
            }
        }
        if (moved_ && (arrival_.given || empty_ <= NH)) {
            detail::sqrt_time_update<detail::FactorShape::lower>(S, art().A, art().process_factor);
        }
        return S;
    }

    /** @brief Forget the window, the estimate, the held input, and the statuses, and take the design's arrival covariance and its weight again: reset() without the seed. */
    constexpr void restart() {
        forget_window();
        if constexpr (kRecursive) {
            arrival_.S = art().arrival_factor;
            arrival_.weight = detail::arrival_weight_factor(art().arrival_factor); // H is factored with the next sample, the first of the window
            arrival_.given = Shape.start_covariance();
        }
    }

    /** @brief Forget the window's samples: the next update's is its first, taken at the seed unless a predict comes before it. */
    constexpr void forget_samples() {
        empty_ = NH + 1;
        moved_ = false;
        if constexpr (kGated) {
            gate_.readings = {};
        }
        ys_ = {};
        us_ = {};
        z_ = ColVec<NV, T>{};
    }

    /** @brief Forget the window, the estimate, the held input, and the statuses: restart() without the arrival's weight. */
    constexpr void forget_window() {
        forget_samples();
        if constexpr (kRecursive) {
            arrival_.given = false;
        }
        if constexpr (kGated) {
            gate_.S = gate_start();
            gate_.innovation = ColVec<NY, T>{};
            gate_.fit = {};
        }
        x_bar_ = ColVec<NXW, T>{};
        c_last_ = ColVec<NXW, T>{};
        v_ = ColVec<NXD, T>{};
        late_ = ColVec<NXR, T>{};
        u_held_ = ColVec<NUT, T>{};
        report(x_hat_, c_last_, v_, late_); // 0, or the point about one
        last_status_ = UpdateStatus::ok;
        last_qp_status_ = QPStatus::Success;
        last_iterations_ = 0;
        last_slack_ = T{0};
        arrival_status_ = UpdateStatus::ok;
    }

    // ---- the limits it holds ------------------------------------------------------------

    /** @brief The limits in force as the estimator holds them: the design's, or the last set_limits' (detail::Access). */
    [[nodiscard]] constexpr Limits limits() const {
        Limits out{.state = art_.limits().state};
        if constexpr (NDC > 0) {
            out.disturbance = art_.limits().disturbance;
        }
        return out;
    }

    /** @brief Puts @p lim in force, or refuses it: false, nothing changed (set_limits). */
    [[nodiscard]] constexpr bool take_limits(const Limits& lim) {
        if (!lim.valid() || (NDC == 0 && detail::bounds_anything(lim.disturbance))) {
            return false;
        }
        art_.limits().state = lim.state;
        if constexpr (NDC > 0) {
            art_.limits().disturbance = lim.disturbance;
        }
        hold_limits();
        return true;
    }

    /** @brief Whether the list and the softness of the limit option @p o are the design's, which the QP's rows were built for (set_limits). */
    template<typename Option>
    [[nodiscard]] constexpr bool same_rows(const Option& o) const {
        if constexpr (damp::is_same_v<typename Option::option_kind, design::kind::StateLimits>) {
            detail::check_planned_states<Option>();
            return !detail::outer_given(o) && detail::same_listed(art().states, art().softness, o.states, o.softness);
        } else {
            static_cast<void>(o);
            return true;
        }
    }

    /**
     * @brief The limits in force into the window's rows, in its units and about a point less x_op: formed
     *        here, where the limits or the point are set, and what the ticks clamp into (clamp_hard). The
     *        last window state's rows always hold them.
     */
    constexpr void hold_limits() {
        const size_t empty = damp::min(empty_, NH);
        if constexpr (kPoint) {
            detail::mhe_box_bounds<Shape>(art_.bounds(), detail::mhe_limits_about(art_.limits(), art().states, point_.x), art().states, art().scale_state, empty);
        } else {
            detail::mhe_box_bounds<Shape>(art_.bounds(), art_.limits(), art().states, art().scale_state, empty);
        }
    }

    /** @brief The rows of the window's first state with a sample, new as the window grows, bounded as the state's after it: the same limits, scaled already. */
    constexpr void bound_first_state() {
        const auto take = [this](size_t row, size_t count) {
            for (size_t i = row; i < row + count; ++i) {
                art_.bounds().upper(i) = art_.bounds().upper(i + count);
                art_.bounds().lower(i) = art_.bounds().lower(i + count);
            }
        };
        take(empty_ * NXC, NXC);
        take(Result::NIB + (empty_ * NDC), NDC);
    }

    /** @brief Hold the listed states of a window state @p c to their hard ends (softness 0), and d to its bounds: the last window state's rows, which are every one's (hold_limits). */
    constexpr void clamp_hard(ColVec<NXW, T>& c) const {
        for (size_t j = 0; j < NXC; ++j) {
            const size_t row = (NH * NXC) + j;
            T&           x = c(art().states[j]);
            if (art().softness.lower(j) == T{0}) {
                x = damp::max(x, art_.bounds().lower(row));
            }
            if (art().softness.upper(j) == T{0}) {
                x = damp::min(x, art_.bounds().upper(row));
            }
        }
        for (size_t i = 0; i < NDC; ++i) {
            const size_t row = Result::NIB + (NH * NDC) + i;
            T&           d = c(NXW - ND + i);
            d = damp::min(damp::max(d, art_.bounds().lower(row)), art_.bounds().upper(row));
        }
    }

    /**
     * @brief Project the window onto its hard ends (softness 0, and d̂'s bounds), the part of the QP's
     *        feasible set a slack cannot widen: a solution leaves it by rounding on an active bound
     *        (−1e-17 for a bound of 0 when multiply-adds are fused), a dual iterate that ran out of
     *        iterations by more. A soft end holds for some ε, so the estimate is left as the QP gave it.
     */
    constexpr void hold_hard_limits() {
        for (size_t k = 0; k <= NH; ++k) {
            ColVec<NXW, T> c = window_part_of_z(k);
            clamp_hard(c);
            for (size_t i = 0; i < NXW; ++i) {
                z_((k * NXW) + i) = c(i);
            }
        }
    }

    // ---- a redesign ---------------------------------------------------------------------

    /**
     * @brief Put the design @p result in force on an estimator that runs (set_gains): false, nothing changed, for one it
     *        does not take
     *
     * The window's states and the arrival are held in the units of the design in force, powers of two, so they go into
     * the new one's exactly.
     */
    [[nodiscard]] constexpr bool take_redesign(const Result& result) {
        const auto finite = [](const auto&... maps) { return (mat::all_of(maps, [](T v) { return damp::isfinite(v); }) && ...); };
        if (!finite(result.A, result.C, result.Ap_x, result.Ap_y, result.Ap_u, result.M_cy, result.initial_estimate) || !detail::same_list(result.states, art().states)) {
            return false;
        }
        MHE next = *this;
        next.art_ = QpData{result};
        static_cast<void>(next.take_limits(limits())); // boxes this one runs in
        next.rescale(art().scale_state);
        if constexpr (kPoint) {
            if (!detail::point_finite(result.operating_point)) {
                return false;
            }
            next.move_to(model_point(result.operating_point));
        }
        if constexpr (kRecursive) {
            const HeldArrival start = arrival_of(result);
            next.arrival_.scale = start.scale;
            if (empty_ > NH && !arrival_.given) {
                next.arrival_ = start; // no sample, and no covariance of its own: the design's
                if constexpr (kGated) {
                    next.gate_.S = next.gate_start();
                }
            }
        }
        if (!next.renew_solver()) {
            return false;
        }
        *this = next;
        return true;
    }

    /** @brief The window's states and the arrival, held in the units @p from, into the design's. */
    constexpr void rescale(const ColVec<NXW, T>& from) {
        for (size_t i = 0; i < NXW; ++i) {
            const T ratio = from(i) / art().scale_state(i);
            for (size_t k = 0; k <= NH; ++k) {
                z_((k * NXW) + i) *= ratio;
            }
            x_bar_(i) *= ratio;
            c_last_(i) *= ratio;
            if constexpr (kRecursive) {
                for (size_t j = 0; j < NXW; ++j) {
                    arrival_.S(i, j) *= ratio;      // P = S Sᵀ
                    arrival_.weight(i, j) /= ratio; // 2P⁻¹
                }
            }
            if constexpr (kGated && !kLate) { // a late reading's covariance is in the plant's units
                for (size_t j = 0; j < NXW; ++j) {
                    gate_.S(i, j) *= ratio;
                }
            }
        }
    }

    /** @brief What the solver reads of a design just installed, its last active set kept where it holds one: false where the Hessian of the samples in the window does not factor. */
    [[nodiscard]] constexpr bool renew_solver() {
        const bool samples = empty_ <= NH;
        if constexpr (kHoldsFactor) {
            QP rows{};
            rows.prepare(detail::two_sided(art().A_con, art_.bounds()));
            qp_.take_rows(rows);
            if (samples) {
                refactor_window();
            }
        } else {
            if (samples) {
                refactor_window();
            } else {
                H_ = art().hessian();
            }
            qp_.renew(H_, art().A_con);
        }
        if constexpr (kFactorsStart) {
            return !samples || start_.factors;
        } else {
            return true;
        }
    }

    // ---- the operating point ------------------------------------------------------------

    /** @brief Move the point to @p next, the estimate, the window, and the limits kept where they are, absolute. */
    constexpr void move_to(const HeldPoint& next)
        requires kPoint
    {
        const ColVec<NXK, T> dx = detail::formed(ColVec<NXK, T>(point_.x - next.x)); // each move formed first: fast-math would add the points to the window and take them back
        const ColVec<NUT, T> du = detail::formed(ColVec<NUT, T>(point_.u - next.u));
        const ColVec<NY, T>  dy = detail::formed(ColVec<NY, T>(point_.y - next.y));
        const ColVec<NXW, T> dc = window_part(dx);
        for (size_t k = 0; k <= NH; ++k) {
            ys_[k] += dy;
            for (size_t i = 0; i < NXW; ++i) {
                z_((k * NXW) + i) += dc(i);
            }
        }
        for (size_t k = 0; k < NH; ++k) {
            for (size_t i = 0; i < NUT; ++i) {
                us_[k](i) += du(i);
            }
            for (size_t i = 0; i < NXD; ++i) {
                us_[k](NUT + i) += dx(NX + i);
            }
        }
        x_bar_ += dc;
        c_last_ += dc;
        for (size_t i = 0; i < NXD; ++i) {
            v_(i) += dx(NX + i);
        }
        for (size_t i = 0; i < NXR; ++i) {
            late_(i) += dx(NXL + i);
        }
        u_held_ += du;
        point_ = next;
        hold_limits();
    }

    /** @brief The plant's point @p op on the design's model (filter_point, then 0 on d). */
    [[nodiscard]] static constexpr HeldPoint model_point(const design::OperatingPoint<NX, NU, NY, T>& op) {
        const auto on_model = detail::filter_point<NXE, NUT, NID>(op);
        HeldPoint  p{};
        for (size_t i = 0; i < NXE; ++i) {
            p.x(i) = on_model.x(i);
        }
        p.u = on_model.u;
        p.y = op.y;
        p.plant = op;
        return p;
    }

    /**
     * @brief An absolute state @p x on the design's model as the window's deviation from the point,
     *        formed before the window's terms meet it (detail::formed): `(x − x_op) − ĉ` is free to
     *        become `x − (x_op + ĉ)` under -fassociative-math, which rounds ĉ at x_op's resolution.
     */
    constexpr ColVec<NXK, T> deviation(const ColVec<NXK, T>& x) const {
        if constexpr (kPoint) {
            return detail::formed(ColVec<NXK, T>(x - point_.x));
        } else {
            return x;
        }
    }

    /** @brief An absolute input [u; d] as the window's deviation: u − u_op, formed first as deviation()'s, d as it is. */
    constexpr ColVec<NUT, T> input_deviation(const ColVec<NUT, T>& u) const {
        if constexpr (kPoint) {
            return detail::formed(ColVec<NUT, T>(u - point_.u));
        } else {
            return u;
        }
    }

    /** @brief An absolute reading @p y as the window's deviation, y − y_op, formed first as deviation()'s. */
    constexpr ColVec<NY, T> reading_deviation(const ColVec<NY, T>& y) const {
        if constexpr (kPoint) {
            return detail::formed(ColVec<NY, T>(y - point_.y));
        } else {
            return y;
        }
    }
};

/** @brief Deduce the runtime from its design, keeping its scalar and its point: MHE estimator{res.as<float>()}; for a float estimator. */
template<MheShape S, typename T>
MHE(const design::MHEResult<S, T>&) -> MHE<S, T>;

/** @brief MHE estimator{res, AdmmSolver{}}: as MHE estimator{res}, with that solver policy, which it sizes. */
template<MheShape S, typename T, typename Solver>
MHE(const design::MHEResult<S, T>&, const Solver&) -> MHE<S, T, Solver>;

namespace detail {

/** @brief The disturbance states a design's Law holds rows on: every one, or none where a `constexpr` design's DisturbanceLimits is left out or bounds nothing. */
template<const auto& Res>
[[nodiscard]] consteval size_t mhe_bounded_disturbances() {
    if constexpr (constant_design<Res>) {
        return bounds_anything(Res.limits.disturbance) ? design_t<Res>::shape.nd : 0;
    } else {
        return design_t<Res>::shape.nd;
    }
}

/** @brief The shape of a design's Law: the design's, with rows on the disturbance states mhe_bounded_disturbances gives. */
template<const auto& Res>
inline constexpr MheShape mhe_law_shape = with_disturbance_rows(design_t<Res>::shape, mhe_bounded_disturbances<Res>());

/**
 * @brief The design @p Res as the estimator @p Live takes it, in @p T. Of a design that the Law refuses, one
 *        that failed or that T does not hold, it is no design's, so that the Law's message is the error.
 */
template<const auto& Res, typename T, typename Live>
[[nodiscard]] consteval auto mhe_design_of() {
    if constexpr (Res.success && converted_status<Res, T>() == design::DesignStatus::ok) {
        return typename Live::Result(design_for<Live, T>(Res));
    } else {
        return typename Live::Result{};
    }
}

/**
 * @brief The design of a `constexpr` MHE's Law as constants of the type: @p Res in @p T, on the rows of its
 *        runtime on members, @p Live
 *
 * Each value is a constant of its own, so flash holds what the estimator reads and no more. The maps are
 * ConstMatrix, whose nonzeros fold into the tick. The rows and the window's factor are dense and read in
 * loops, so they are tables.
 */
template<const auto& Res, typename T, typename Live>
struct MheConstants {
    static constexpr bool constant = true; ///< The type's: set_limits and set_operating_point write the members beside them

    static constexpr auto kQp = mhe_design_of<Res, T, Live>(); ///< The whole, which the constants below are taken from: no tick reads it

    template<typename>
    using QpData = ConstantQp<kQp>; ///< The bounds and the limits in force

    /** @brief The design's data, under its names in MHEResult. */
    struct Data {
        // the rows and the factors
        static constexpr auto A_con = kQp.A_con;                   ///< The constraint rows
        static constexpr auto window = kQp.window;                 ///< The factor of the window's Hessian
        static constexpr auto arrival_factor = kQp.arrival_factor; ///< The factor of the covariance the arrival starts from, P∞ or P₀
        static constexpr auto process_factor = kQp.process_factor; ///< The factor of Q (with a RecursiveArrival)
        static constexpr auto reading_factor = kQp.reading_factor; ///< The factor of R (with a RecursiveArrival)
        static constexpr auto gate = kQp.gate;                     ///< What the gate reads (with an InnovationGate)

        // the window's model
        static constexpr auto A = kQp.A;                     ///< The state transition
        static constexpr auto C = kQp.C;                     ///< The output matrix
        static constexpr auto scale_state = kQp.scale_state; ///< The states' units
        static constexpr auto reading_lag = kQp.reading_lag; ///< The late readings' lags
        static constexpr auto part_period = kQp.part_period; ///< Which of them are taken within a period
        static constexpr T    Ts = kQp.Ts;                   ///< The sample time

        // the limits and the solve
        static constexpr auto   states = kQp.states;                 ///< The states with limits
        static constexpr auto   softness = kQp.softness;             ///< Their softness
        static constexpr T      scale_slack = kQp.scale_slack;       ///< The slack's unit
        static constexpr size_t max_iterations = kQp.max_iterations; ///< The iteration budget

        // the point and the start
        static constexpr auto operating_point = kQp.operating_point;   ///< The point
        static constexpr auto initial_estimate = kQp.initial_estimate; ///< The start
        static constexpr auto start_absolute = kQp.start_absolute;     ///< Whether it is an InitialEstimate's, about a point
    };

    static constexpr auto kApx = kQp.Ap_x; ///< The arrival's prior term
    static constexpr auto kApy = kQp.Ap_y; ///< Its measurement term
    static constexpr auto kApu = kQp.Ap_u; ///< Its input term
    static constexpr auto kMcy = kQp.M_cy; ///< The gradient's map

    /** @brief The maps, under their names in MHEResult. */
    struct Maps {
        [[no_unique_address]] ConstMatrix<Data::A> A{};    ///< The state transition
        [[no_unique_address]] ConstMatrix<kApx>    Ap_x{}; ///< The arrival's prior term
        [[no_unique_address]] ConstMatrix<kApy>    Ap_y{}; ///< Its measurement term
        [[no_unique_address]] ConstMatrix<kApu>    Ap_u{}; ///< Its input term
        [[no_unique_address]] ConstMatrix<kMcy>    M_cy{}; ///< The gradient's map
    };

    static constexpr auto kRows = QPRows<Live::NI, T>::of(two_sided(kQp.A_con, kQp.b_bound)); ///< The norms of the rows

    template<size_t>
    using Rows = TypeConstant<kRows>;

    /** @brief The design's data. */
    [[nodiscard]] static constexpr Data data(const ConstantQp<kQp>& /*qp*/) { return {}; }

    /** @brief The maps. */
    [[nodiscard]] static constexpr Maps maps(const ConstantQp<kQp>& /*qp*/) { return {}; }
};

/**
 * @brief design::mhe deploys as MHE. The Law holds the QP's data and its factors as constants of the type
 *        (MheConstants), and ::Tunable as members. Both hold the limits in force as members, which
 *        set_limits rewrites, and the operating point, which set_operating_point does.
 *
 * On both, a `constexpr` design with a disturbance model and no DisturbanceLimits has no rows on d̂, and
 * set_limits with one does not compile. ::Dense holds them.
 */
template<MheShape S, typename U>
    requires(S.ndc == S.nd)
struct law_family<design::MHEResult<S, U>> {
    static constexpr bool refused_by_scalar = true; ///< `.as<T>()` refuses a window whose factor does not hold in T

    template<const auto& Res, typename T>
    using dense = MHE<S, T>; ///< The runtime, every limit's rows held
    template<const auto& Res, typename T>
    using tunable = MHE<mhe_law_shape<Res>, T>; ///< The runtime on the rows the design has
    template<const auto& Res, typename T>
    using constant = MHE<mhe_law_shape<Res>, T, WarmStartActiveSetSolver, MheConstants<Res, T, tunable<Res, T>>>; ///< The same, the design's data constants of the type
};

} // namespace detail

} // namespace damp
