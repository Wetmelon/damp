// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file mhe.hpp
 * @brief Moving Horizon Estimation: constrained sliding-window state estimation
 *        (`design::mhe` + `damp::MHE`, roadmap #15).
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
 * @f$ \rho_\varepsilon = 10^5 @f$ (MPCCost::slack_weight's default). A violation v therefore costs
 * @f$ \rho_\varepsilon (v / V_i)^2 @f$. The residuals of J are in standard deviations of their noise,
 * so a violation of @f$ V_i / 100 @f$, in the state's units, costs about as much as one reading 3σ off.
 * Such a limit holds against noise but gives way to a run of readings that disagree with it (a sensor
 * offset, a limit set wrong). A softness of 0 makes a row hard, and the estimate then never leaves it.
 * A larger one lets it go more readily.
 *
 * The QP is fixed-size and allocation-free. Its Hessian and constraint rows are constant, and only the
 * gradient changes with the data. The warm-started active-set solver solves it: at steady state the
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
 * on [x; d] with the same options; a DisturbanceLimits bounds d̂, hard, and MHELimits::disturbance
 * moves it at run time.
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
 * constexpr design::StateLimits level{.states = {0}, .lower = {0.0}, .softness = {.lower = {0.0}}};
 * constexpr auto res = design::mhe<8>(tank, design::KalmanNoise{.Q = Q, .R = R}, level, design::QPIterations{20});
 * static constinit MHE estimator{res.as<float>()}; // a failed design does not compile
 * // each tick: x_hat = estimator.step(y, u_previous);
 * // or, low latency: estimator.update(y); u = law.step(estimator.state()); write(u); estimator.predict(u); // state() is the estimate, absolute about an operating point, as a law on the measured state takes it
 * // From the continuous model at Ts = 0.1, the process noise a density, the pump's command 30 ms late:
 * constexpr auto sampled = design::mhe<8>(tank_c, kTs, design::KalmanNoise{.Q = Qc, .R = R}, level, design::InputDelay{0.03});
 * // Offset-free: a leak of unknown size on the inflow, d's walk a density of 1e-4:
 * constexpr auto leak = design::mhe<8>(tank_c, kTs, design::KalmanNoise{.Q = Qc, .R = R}, level, design::InputDisturbance{.walk = 1e-4});
 * // each tick: x_hat = estimator.step(y, u_previous); d_hat = estimator.disturbance_estimate();
 * @endcode
 */


#include "damp/backend.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/disturbance.hpp" // IWYU pragma: export
#include "damp/design/options.hpp"
#include "damp/design/plant_model.hpp"
#include "damp/design/qp.hpp"           // IWYU pragma: export
#include "damp/design/state_limits.hpp" // IWYU pragma: export
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/law.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/estimation/sqrt_covariance.hpp" // IWYU pragma: export
#include "damp/holds.hpp"                      // IWYU pragma: export (MHE<…, Holds::point>)
#include "damp/law.hpp"                        // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/block.hpp"
#include "damp/matrix/decomposition.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/matrix_traits.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/systems/detail/delay_split.hpp" // DelaySplit, channel_delay_splits
#include "damp/systems/detail/point_plant.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/toolbox/bounds.hpp" // IWYU pragma: export

namespace damp {

/**
 * @brief Says who holds an MHE's input delay states: the runtime, which records the inputs applied, or the
 *        window, which estimates them.
 *
 * The states of an InputDelay are the inputs applied over the last NID periods. The runtime knows them, so
 * it holds them and the window reads them as inputs, at no cost to the QP. An InputDisturbance on a delayed
 * input adds d to u on its way through them, so they are unknown and the window estimates them.
 * design::mhe picks it from its options, and a declaration deduces it (`MHE estimator{res}`).
 */
enum class InputDelayStates : uint8_t {
    held,      ///< The runtime holds them and the window reads them as inputs (every design but an InputDisturbance on a delayed input)
    estimated, ///< The window estimates them, after the plant's states (an InputDisturbance on a delayed input)
};

namespace detail {

/** @brief Which of the MHE's optional members an Off stands in for (Off, maybe). */
enum class MheSlot : uint8_t {
    mhe_point,          ///< MHEResult::operating_point and MHE's (a design about no point)
    mhe_start_absolute, ///< MHEResult::start_absolute (a design about no point, whose start nothing moves)
    mhe_hessian,        ///< MHE's Hessian (the default solver, which runs on the factor of its blocks)
};

} // namespace detail

namespace design {
namespace detail {

using ::damp::detail::MheSlot;

} // namespace detail
} // namespace design
} // namespace damp

namespace damp {

namespace detail {

/**
 * @brief The factor of the window's Hessian, what of it no tick changes: H = G Gᵀ, eliminated from
 *        the newest window state back to the first
 *
 * H is block tridiagonal: W, AᵀWA, and the readings' weight on the diagonal, −AᵀW beside it, W = 2Q⁻¹.
 * Eliminating the newest state first leaves on state k the weight W of its own prior and Πₖ, what the
 * readings from k on say of it:
 * @f[
 *   \Pi_{N_H} = V_{N_H}, \quad S_k = W + \Pi_k = L_k L_k^\top, \quad F_k = L_k^{-1} W A, \quad
 *   \Pi_{k-1} = V_{k-1} + (L_k^{-1} \Pi_k A)^\top F_k ,
 * @f]
 * Vₖ = 2CᵀR⁻¹C on the readings of state k that have arrived. G is block bidiagonal, Lₖ on its
 * diagonal and −Fₖᵀ above it. The first state's prior is the arrival's, so its block is the factor of
 * Mₐ + Π, the one block that an arrival weight or a window that grows changes (WindowSolve). Every
 * Πₖ is the same whichever state is the first, so they are formed once, in the design's scalar.
 *
 * What it guards against. AᵀWA − FᵀF, the elimination as it is usually written, leaves Π's digits in
 * the rounding of W where Q⁻¹ is far above R⁻¹, and a window of a few samples then did not factor in
 * float. With W − W S⁻¹W = ΠS⁻¹W it is the product above, which cancels nothing, and the block formed
 * at run time is a sum of two information matrices.
 *
 * @see "The optimum linear smoother as a combination of two optimum linear filters" (Fraser & Potter,
 *      1969), IEEE TAC 14(4): the backward filter in information form, whose matrix Πₖ is
 */
template<size_t N, size_t NH, typename T>
struct WindowFactor {
    damp::array<HessianFactor<N, T>, NH> later{};       ///< Lₖ of window states k = 1 … NH, at k − 1
    damp::array<Matrix<N, N, T>, NH>     step{};        ///< Fₖ of window states k = 1 … NH, at k − 1
    damp::array<Matrix<N, N, T>, NH + 1> information{}; ///< Πₖ, what the readings of states k … NH say of state k
    T                                    slack{1};      ///< The reciprocal of the slack's pivot, 1/√(2ρ_ε·scale_slack²) (unused without a StateLimits)

    /** @brief The factor in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr WindowFactor<N, NH, U> as() const {
        return convert<T, U>(*this);
    }
};

/**
 * @brief The substitutions of a window solve, what gi_iterate() asks of a factor of H: on the
 *        WindowFactor and the block of the first window state with a sample. The states before it are
 *        in no reading and on no limit, and come out 0.
 */
template<size_t N, size_t NH, size_t NZ, typename T>
struct WindowSolve {
    const WindowFactor<N, NH, T>& window; ///< The blocks no tick changes
    const HessianFactor<N, T>&    start;  ///< The factor of Mₐ + Π, the first state's block
    size_t                        first;  ///< The first window state with a sample, ≤ NH

    static constexpr size_t NV = N * (NH + 1);
    static_assert(NZ >= NV && NZ <= NV + 1, "The window states, then at most one slack.");

    /** @brief G⁻¹·@p rhs: the states from the newest back to the first. */
    constexpr ColVec<NZ, T> forward(const ColVec<NZ, T>& rhs) const {
        ColVec<NZ, T> out{};
        ColVec<N, T>  part = block(rhs, NH);
        for (size_t k = NH; k > first; --k) {
            const ColVec<N, T> y = window.later[k - 1].forward(part);
            put(out, k, y);
            part = block(rhs, k - 1);
            for (size_t r = 0; r < N; ++r) { // + Fₖᵀ·y
                for (size_t c = 0; c < N; ++c) {
                    part(c) += window.step[k - 1](r, c) * y(r);
                }
            }
        }
        put(out, first, start.forward(part));
        if constexpr (NZ > NV) {
            out(NV) = rhs(NV) * window.slack;
        }
        return out;
    }

    /** @brief G⁻ᵀ·@p rhs: the first state, then each from the one before it. */
    constexpr ColVec<NZ, T> backward(const ColVec<NZ, T>& rhs) const {
        ColVec<NZ, T> out{};
        ColVec<N, T>  x = start.backward(block(rhs, first));
        put(out, first, x);
        for (size_t k = first + 1; k <= NH; ++k) {
            x = window.later[k - 1].backward(ColVec<N, T>(block(rhs, k) + (window.step[k - 1] * x)));
            put(out, k, x);
        }
        if constexpr (NZ > NV) {
            out(NV) = rhs(NV) * window.slack;
        }
        return out;
    }

private:
    /** @brief Window state @p k's entries of @p z. */
    static constexpr ColVec<N, T> block(const ColVec<NZ, T>& z, size_t k) {
        ColVec<N, T> out{unfilled};
        for (size_t i = 0; i < N; ++i) {
            out(i) = z((k * N) + i);
        }
        return out;
    }

    /** @brief Window state @p k's entries of @p z, set to @p v. */
    static constexpr void put(ColVec<NZ, T>& z, size_t k, const ColVec<N, T>& v) {
        for (size_t i = 0; i < N; ++i) {
            z((k * N) + i) = v(i);
        }
    }
};

/** @brief Vₖ = 2CᵀR⁻¹C on the readings of window state @p k that have arrived: all of them but on the last states, whose late readings are still on their way. */
template<typename Result, size_t N = Result::nxw, typename T = Result::scalar>
constexpr Matrix<N, N, T> mhe_readings_weight(const Result& art, size_t k) {
    auto arrived = art.C;
    for (size_t i = 0; i < Result::ny; ++i) {
        for (size_t c = 0; c < N; ++c) {
            arrived(i, c) = (k + art.reading_lag[i] <= Result::nh) ? arrived(i, c) : T{0}; // R couples no two readings of different lags
        }
    }
    return art.M_cy * arrived;
}

/**
 * @brief The Hessian of the window QP of design @p art (×2 for the ½zᵀHz convention) while its first
 *        sample is window state @p first (0: full), that state's prior weighted by @p Ma: block
 *        tridiagonal in the window states, then the slack's 2ρ_ε·scale_slack²
 *
 * The states before @p first couple to nothing and have no gradient, unknowns of their own that come
 * out 0. What a solver that factors H itself reads; WarmStartActiveSetSolver runs on the WindowFactor.
 */
template<typename Result, size_t N, typename T>
constexpr Matrix<Result::NZ, Result::NZ, T> mhe_hessian(const Result& art, const Matrix<N, N, T>& Ma, size_t first) {
    const Matrix<N, N, T>             WA = art.M_q * art.A;
    const Matrix<N, N, T>             AtWA = art.A.transpose() * WA;
    Matrix<Result::NZ, Result::NZ, T> H{};
    for (size_t k = 0; k <= Result::nh; ++k) {
        Matrix<N, N, T> D = ((k == first) ? Ma : art.M_q) + mhe_readings_weight(art, k);
        if (k >= first && k < Result::nh) {
            D += AtWA;
            H.template block<N, N>(k * N, (k + 1) * N) = -WA.transpose();
            H.template block<N, N>((k + 1) * N, k * N) = -WA;
        }
        H.template block<N, N>(k * N, k * N) = D;
    }
    if constexpr (Result::NS > 0) {
        H(Result::NV, Result::NV) = T{1} / (art.window.slack * art.window.slack);
    }
    return H;
}

/**
 * @brief Whether the window factor of design @p art holds in the scalar @p U it is converted to,
 *        @p out: each block's pivots against U's precision, and the first state's block factored in U
 *
 * The runtime eliminates the window from the newest state back (WindowFactor). Its substitutions
 * carry each state's weight through Fₖ = Lₖ⁻¹WA into the state before it, so a pivot Lₖ(i,i)² far
 * below H's diagonal entry at that place, W + AᵀWA + Vₖ, is what is left of a weight the rounding of U
 * carries: U's error relative to that pivot is about ε_U·H(i,i)/Lₖ(i,i)². The test asks for
 * Lₖ(i,i)² ≥ √ε_U·H(i,i), at least half of U's digits on every block. It is measured on the
 * design's own factor, and holds the noise-free directions a G with fewer channels than states
 * leaves (weighted by 1/√ε_T, pivots near √ε_T of their diagonal) out of float, while a small Q/R
 * on every channel, whose blocks are W plus little, deploys. The first state's block, which the
 * runtime factors on each new arrival weight, must factor in U with the design's weight.
 *
 * H itself is not asked to factor in U: no tick of the default solver forms it, and its elimination
 * as written, AᵀWA − FᵀF, cancels what the runtime's product form keeps.
 */
template<typename U, typename Result, typename Deployed>
[[nodiscard]] constexpr bool mhe_factor_holds(const Result& art, const Deployed& out) {
    using T = Result::scalar;
    using Block = Matrix<Result::nxw, Result::nxw, T>;
    constexpr size_t N = Result::nxw;
    const T          tol = damp::sqrt(static_cast<T>(eps<U>()));
    const Block      AtWA = art.A.transpose() * Block(art.M_q * art.A);
    for (size_t k = 1; k <= Result::nh; ++k) {
        const Block V = mhe_readings_weight(art, k);
        const auto& L = art.window.later[k - 1].L;
        const auto& inv = out.window.later[k - 1].inv_diag;
        for (size_t i = 0; i < N; ++i) {
            const T h = art.M_q(i, i) + V(i, i) + ((k < Result::nh) ? AtWA(i, i) : T{0});
            if (L(i, i) * L(i, i) < tol * h || !damp::finite_positive(inv(i))) { // both finite: the design factored them
                return false;
            }
        }
    }
    using UBlock = Matrix<N, N, U>;
    return factor_hessian(UBlock(out.M_a + out.window.information[0])).has_value();
}

} // namespace detail

/** @brief The window's factor and its Hessian, under the designs' own detail: design::mhe forms them and its result holds them. */
namespace design::detail {

using ::damp::detail::factor_hessian;
using ::damp::detail::mhe_factor_holds;
using ::damp::detail::mhe_hessian;
using ::damp::detail::mhe_readings_weight;
using ::damp::detail::WindowFactor;

} // namespace design::detail

namespace design {

/**
 * @struct RecursiveArrival
 * @brief Propagates a moving-horizon estimator's arrival weight each tick with a Kalman covariance
 *        step, in place of the steady-state P∞⁻¹.
 *
 * Without this option the arrival weight is P∞⁻¹, the inverse of the steady-state Kalman covariance,
 * and the QP's Hessian and its factor are constant. With it the runtime carries the arrival
 * covariance P as a lower-triangular factor S, P = S Sᵀ. P starts from the design's P∞, or from the
 * P₀ given to `MHE::reset(x0, P0)`, and takes one Kalman step each time a sample leaves the window:
 * @f[
 *   P^+ = P - P C^\top (C P C^\top + R)^{-1} C P, \qquad P \leftarrow A P^+ A^\top + Q .
 * @f]
 * The measurement update is Carlson's, on S, with the departing reading y₀. The time update is a
 * Householder triangularization of [A S, Q½], with the departing input u₀. The arrival mean moves by
 * the same gain, and the new weight is (S Sᵀ)⁻¹.
 *
 * The weight enters one block of the window Hessian's factor, n × n for the n states the window
 * estimates at each sample. A tick factors that one block, whatever the window's length, and spends
 * 2·n³ multiply-adds on the covariance step. A steady-state weight costs neither. Every loop is
 * bounded by the template sizes.
 *
 * On a linear model this is the Riccati recursion of the Kalman filter. It reads no data and
 * converges to P∞ from any P₀. Started at P∞, it gives the steady-state estimator, to rounding. The
 * option is for the time before it has converged:
 *
 * - After `reset(x0, P0)` with the uncertainty of a guess (at start-up, or after an event that moved
 *   the state by an unknown amount), the readings outweigh the guess at once. P∞⁻¹ would hold the
 *   guess as if it were known to P∞.
 * - After a reading it refuses (not finite), the covariance grows by the time update alone, and the
 *   weight loosens with it.
 *
 * A step the covariance cannot take is refused, and `MHE::last_arrival_status()` reports it:
 *
 * - A departing reading that is not finite, or that the update refuses: the prediction stands.
 * - A departing input that is not finite: the arrival stays as it was.
 * - A weight that is not finite, or whose Hessian does not factor: the previous weight stays.
 *
 * The default solver keeps its warm start through a change of the weight. Any other solver policy is
 * reset and factors the whole Hessian on its next call.
 *
 * Example: `design::mhe<8>(tank, noise, design::RecursiveArrival{})`.
 *
 * @see "Constrained State Estimation for Nonlinear Discrete-Time Systems: Stability and Moving
 *      Horizon Approximations" (Rao, Rawlings & Mayne, 2003), IEEE TAC 48(2): the arrival cost and
 *      its approximation by the filter's covariance update
 * @see "Model Predictive Control: Theory, Computation, and Design" (Rawlings, Mayne & Diehl, 2017),
 *      §4.3: the prior weighting of moving horizon estimation and its filtering update
 * @see "Fast triangular formulation of the square root filter" (Carlson, 1973), AIAA Journal 11(9)
 */
struct RecursiveArrival {
    using option_kind = kind::ArrivalCost; ///< Design option kind
};

/**
 * @brief Runtime limits of a moving-horizon estimator: bounds on the states its StateLimits lists, in
 *        physical units and in the order of StateLimits::states, and with a disturbance model bounds
 *        on the disturbance estimate d̂, in d's units.
 *
 * An end left out is unbounded, and a field the estimator does not have is empty. To move one limit,
 * read them all, change it, and set them, as on an MPC (`MPCLimits::state`):
 * `auto l = mhe.limits(); l.state.lower(0) = …; mhe.set_limits(l);`. The softness, the weights, and the
 * QP budget stay as designed. The limits the runtime starts with are in `MHEResult::limits`.
 *
 * The field `disturbance` bounds the load the estimate takes, as `StateFeedbackLimits::disturbance`
 * and `MPCLimits::disturbance` do, and is unbounded without a DisturbanceLimits. Those two clamp d̂
 * after the observer's update. The window instead holds the bounds as hard rows on d at every window
 * state, so the estimate of x is the one that fits the readings with d̂ inside its bounds.
 *
 * @tparam NXC States with bounds (the design's StateLimits; 0: none, state empty)
 * @tparam ND  Disturbance states (the design's disturbance model; 0: none, disturbance empty)
 */
template<size_t NXC = 0, typename T = double, size_t ND = 0>
struct MHELimits {
    Bounds<NXC, T> state{};       ///< Bounds on the constrained states listed by StateLimits
    Bounds<ND, T>  disturbance{}; ///< Hard QP bounds on the disturbance estimate d̂ across the window (in d's units; ND > 0)

    /** @brief The limits in another scalar (an unbounded end stays one). */
    template<typename U>
    [[nodiscard]] constexpr MHELimits<NXC, U, ND> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @struct MHEResult
 * @brief Moving-horizon estimator design: the window QP's data, which `design::mhe` forms and `damp::MHE`
 *        runs on.
 *
 * The factor of the Hessian (`window`), the constraint rows, and the gradient maps are constant. Each
 * tick the runtime rebuilds only the gradient, from its measurement and input ring buffers.
 * `set_limits()` rewrites the bound vector, and `hessian()` forms the Hessian on the call. The QP's
 * variables are the NH + 1 window states and, with a StateLimits, the slack ε of its soft rows. Use
 * `.as<float>()` for embedded deployment: an unbounded end stays unbounded, and a window whose factor
 * keeps less than half of float's digits on some pivot is refused (`singular`). The default solver
 * runs on that factor and never forms H, so a design whose H does not factor in float can deploy; an
 * MHE on `ActiveSetSolver` or `InteriorPointSolver`, which factor H alone, checks H in its own scalar
 * where it is built, and is not `valid()` where H does not factor (a `constexpr` one does not compile).
 * `AdmmSolver` factors H + σI + ρAᵀA, which holds there, and takes no such check.
 *
 * The window is on the model the design is on. Each window sample has `nxw` states, which the window
 * estimates: the plant's, then with an OutputDelay one delay state per output, then a disturbance
 * model's d. A late reading's other delay states are the readings of earlier window states, so a
 * longer delay adds nothing to the QP. The delay states v of an InputDelay are the inputs applied over
 * the last NID periods, so they are known: the runtime holds them, the window reads them as inputs
 * after u and the measured d (`nuw` inputs in all), and they cost the QP nothing. The exception is an
 * InputDisturbance, which adds d to u on its way through the delay. The delay states are then not
 * known, and the window estimates them after the plant's states (InputDelayStates::estimated).
 * `MHE::state()` is the whole model's state, [x; v; late readings; d].
 *
 * About an operating point (a linearization as the plant, or an OperatingPoint option) the window is
 * the deviation model's: the QP works in deviations from the point, and its rows on the listed states
 * are the StateLimits less x_op. The runtime takes absolute readings and inputs and reports an
 * absolute estimate. `limits` and `initial_estimate` stay absolute, and `operating_point` holds the point.
 * Without an InitialEstimate the estimator starts from the point, wherever `set_operating_point` puts it.
 *
 * @tparam NX  Plant states
 * @tparam NU  Plant inputs u
 * @tparam NH  Estimation horizon (the window holds NH + 1 states)
 * @tparam NXC States with bounds (the design's StateLimits; 0: none, no rows)
 * @tparam NID Input delay states per input (InputDelay<NID>; 0: none)
 * @tparam NOD Delay states per output of a late reading (OutputDelay<NOD>; 0: none)
 * @tparam NM  Measured-disturbance inputs after u (MeasuredDisturbance; 0: none)
 * @tparam ND  Disturbance states of the disturbance model, last in the window (0: none)
 * @tparam Delay Who holds the input delay states: the runtime, which the window reads as inputs, or the
 *               window, which estimates them when an InputDisturbance adds to u on its way through them
 * @tparam Parts What the design holds beyond the window's QP: Holds::point about an operating point
 *               (operating_point)
 * @tparam NDC Disturbance states with rows on d̂: ND, or 0 on the Law<kRes, T> of a `constexpr` design
 *             without a DisturbanceLimits
 */
template<
    size_t NX, size_t NU, size_t NY, size_t NH, typename T = double, size_t NXC = 0, size_t NID = 0, size_t NOD = 0, size_t NM = 0, size_t ND = 0,
    InputDelayStates Delay = InputDelayStates::held, Holds Parts = Holds::none, size_t NDC = ND>
struct [[nodiscard]] MHEResult {
    /** @brief The design in another scalar: as<U>()'s type. */
    template<typename U>
    using as_t = MHEResult<NX, NU, NY, NH, U, NXC, NID, NOD, NM, ND, Delay, Parts, NDC>;
    using Point = detail::maybe<detail::has(Parts, Holds::point), OperatingPoint<NX, NU, NY, T>, detail::MheSlot::mhe_point>; ///< The operating point, where the design took one

    using scalar = T;                                                              ///< The scalar of its matrices
    static constexpr size_t nx = NX;                                               ///< Plant states
    static constexpr size_t nu = NU;                                               ///< Plant inputs u
    static constexpr size_t ny = NY;                                               ///< Outputs
    static constexpr size_t nh = NH;                                               ///< Estimation horizon
    static constexpr size_t nxc = NXC;                                             ///< Bounded states
    static constexpr size_t nid = NID;                                             ///< Input delay states per input
    static constexpr size_t nod = NOD;                                             ///< Delay states per output of a late reading
    static constexpr size_t nm = NM;                                               ///< Measured-disturbance inputs
    static constexpr size_t nd = ND;                                               ///< Disturbance states, last in the window
    static constexpr size_t ndc = NDC;                                             ///< Disturbance states with rows
    static constexpr bool   holds_input_delay = (Delay == InputDelayStates::held); ///< The runtime holds the input delay states (false: the window estimates them)
    static constexpr bool   kPoint = detail::has(Parts, Holds::point);             ///< The design runs about an operating point
    static constexpr size_t nxd = holds_input_delay ? (NID * NU) : 0;              ///< Input delay states held by the runtime, the inputs applied over the last NID periods
    static constexpr size_t nxe = NX + (NID * NU) + (NOD * NY) + ND;               ///< The model's states, [x; v; late readings; d]: what MHE::state() returns
    static constexpr size_t nxl = (NOD > 1) ? ((NOD - 1) * NY) : 0;                ///< Late readings' delay states past the first of each output: earlier window states' readings, not unknowns
    static constexpr size_t nxw = nxe - nxd - nxl;                                 ///< States the window estimates at each sample: the model's but the held ones and those
    static constexpr size_t nut = NU + NM;                                         ///< Inputs the runtime takes, [u; d]
    static constexpr size_t nuw = nut + nxd;                                       ///< Inputs the window reads: u, d, then the input delay states held
    static constexpr size_t NV = nxw * (NH + 1);                                   ///< Window states
    static constexpr size_t NS = (NXC > 0) ? 1 : 0;                                ///< Slack ε of the soft rows: one with a StateLimits, none without
    static constexpr size_t NZ = NV + NS;                                          ///< QP decision variables: the window states, then ε
    static constexpr size_t NIB = NXC * (NH + 1);                                  ///< Box rows, two-sided: the listed states at every window state
    static constexpr size_t NDB = NDC * (NH + 1);                                  ///< Rows on d̂, two-sided and hard, at every window state
    static constexpr size_t NI = NIB + NDB + NS;                                   ///< QP constraint rows: the box rows, the rows on d̂, then ε ≥ 0
    static_assert(NH >= NOD, "The window must be longer than the readings' delay: NH at least OutputDelay<N>'s N.");
    static_assert(NDC == 0 || NDC == ND, "The rows on d̂ are every disturbance state's, or none.");
    static_assert(holds_input_delay || (ND == NU && NID > 0), "Only an InputDisturbance on a delayed input puts the input delay states in the window.");
    using StartGiven = detail::maybe<kPoint, bool, detail::MheSlot::mhe_start_absolute>; ///< Whether the start is an InitialEstimate's, about a point

    TwoSidedRows<NZ, NI, T>          A_con{};                             ///< Constraint rows: the scaled listed states, with −V·scale_slack/scale_x on the scaled ε for each end, then d̂ (hard), then −ε ≤ 0
    Bounds<NI, T>                    b_bound{};                           ///< The rows' scaled bounds: the listed states', d̂'s, then 0 for the slack (an unbounded end is a sentinel)
    Matrix<nxw, nxw, T>              M_a{};                               ///< Arrival gradient map 2·P∞⁻¹
    Matrix<nxw, nxw, T>              M_q{};                               ///< Process weight map 2·Q⁻¹ (used by hessian())
    Matrix<nxw, NY, T>               M_cy{};                              ///< Measurement gradient map 2·CᵀR⁻¹
    Matrix<nxw, nuw, T>              M_qu{};                              ///< Process gradient map 2·Q⁻¹B (next window state)
    Matrix<nxw, nuw, T>              M_aqu{};                             ///< Process gradient map 2·AᵀQ⁻¹B (current window state)
    Matrix<nxw, nxw, T>              Ap_x{};                              ///< Arrival-prior update, prior term: A(I − M·C), M the innovation gain
    Matrix<nxw, NY, T>               Ap_y{};                              ///< Arrival-prior update, measurement term: A·M, the Kalman predictor gain
    Matrix<nxw, nuw, T>              Ap_u{};                              ///< Arrival-prior update, input term: B, the window's input map (also the prediction's)
    Matrix<nxw, nxw, T>              A{};                                 ///< Window state transition matrix A (used for prediction and RecursiveArrival time updates)
    Matrix<NY, nxw, T>               C{};                                 ///< Window output matrix C: each reading from the window state it is of (used for RecursiveArrival measurement updates and late readings)
    detail::WindowFactor<nxw, NH, T> window{};                            ///< The factor of the window's Hessian, by blocks: all but the first block, which the arrival weight sets
    Matrix<nxw, nxw, T>              arrival_factor{};                    ///< Lower-triangular Cholesky factor of P∞ = S·Sᵀ (initial covariance for RecursiveArrival)
    Matrix<nxw, nxw, T>              process_factor{};                    ///< Lower-triangular Cholesky factor of window process covariance Q (for RecursiveArrival)
    Matrix<NY, NY, T>                reading_factor{};                    ///< Lower-triangular Cholesky factor of measurement covariance R (for RecursiveArrival)
    MHELimits<NXC, T, NDC>           limits{};                            ///< The limits in force: the design's, or the last set_limits
    damp::array<size_t, NXC>         states{};                            ///< Constrained plant state indices (from StateLimits::states)
    Softness<NXC, T>                 softness{};                          ///< Per-bound softness values for limits.state (0 = hard)
    ColVec<NXC, T>                   scale_x{};                           ///< Scaling factors for constrained states (bound range, or 1)
    T                                scale_slack{1};                      ///< Slack variable scaling factor (physical ε = scale_slack × QP slack)
    size_t                           max_qp_iterations{};                 ///< Per-tick QP iteration budget
    bool                             recursive_arrival{false};            ///< True when arrival weight is propagated each tick (RecursiveArrival) instead of fixed at P∞⁻¹
    bool                             success{false};                      ///< True when status == DesignStatus::ok
    DesignStatus                     status{DesignStatus::not_converged}; ///< DesignStatus::ok, or the reason the design failed
    damp::array<size_t, NY>          reading_lag{};                       ///< Samples from the window state a reading is of to its arrival (0 for one on time)
    damp::array<size_t, NY>          part_period{};                       ///< 1 for a reading taken within a period (it is of the window's late-reading state), 0 for one taken at a sample
    [[no_unique_address]] Point      operating_point{};                   ///< The point the design runs about (Holds::point); the readings, the inputs, the estimate, and the limits are absolute
    ColVec<nxe, T>                   initial_estimate{};                  ///< The state the estimator starts from and reset() returns to: the InitialEstimate, absolute on the model [x; v; late readings; d], else 0 (the point about one: start_absolute)
    [[no_unique_address]] StartGiven start_absolute{};                    ///< About a point: true where initial_estimate is an InitialEstimate's, which set_operating_point leaves where it is; false where the estimator starts from the point, wherever it is

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The Hessian H of the window's QP, the window full and its arrival weighted by P∞⁻¹ (positive definite), 2ρ_ε·scale_slack² on the scaled ε: formed on the call, as the estimator holds its factor by blocks and never H. */
    constexpr Matrix<NZ, NZ, T> hessian() const { return detail::mhe_hessian(*this, M_a, 0); }

    /** @brief The design in another scalar; refused (singular) when its window factor loses more than half of that scalar's digits, and never in its own scalar, where the design certified it. The factors are converted, not refactored. */
    template<typename U>
    [[nodiscard]] constexpr as_t<U> as() const {
        static_assert(detail::member_count<MHEResult> == 30, "MHEResult: a member added here needs a line in as<U>()");
        as_t<U> out{
            .A_con = A_con.template as<U>(),
            .b_bound = b_bound.template as<U>(),
            .M_a = M_a.template as<U>(),
            .M_q = M_q.template as<U>(),
            .M_cy = M_cy.template as<U>(),
            .M_qu = M_qu.template as<U>(),
            .M_aqu = M_aqu.template as<U>(),
            .Ap_x = Ap_x.template as<U>(),
            .Ap_y = Ap_y.template as<U>(),
            .Ap_u = Ap_u.template as<U>(),
            .A = A.template as<U>(),
            .C = C.template as<U>(),
            .window = window.template as<U>(),
            .arrival_factor = arrival_factor.template as<U>(),
            .process_factor = process_factor.template as<U>(),
            .reading_factor = reading_factor.template as<U>(),
            .limits = limits.template as<U>(),
            .states = states,
            .softness = softness.template as<U>(),
            .scale_x = ColVec<NXC, U>{scale_x.template as<U>()},
            .scale_slack = static_cast<U>(scale_slack),
            .max_qp_iterations = max_qp_iterations,
            .recursive_arrival = recursive_arrival,
            .success = success,
            .status = status,
            .reading_lag = reading_lag,
            .part_period = part_period,
            .initial_estimate = initial_estimate.template as<U>(),
        };
        if constexpr (kPoint) {
            out.operating_point = operating_point.template as<U>();
            out.start_absolute = start_absolute;
        }
        //! The design certified its factor in its own scalar. Noise on fewer channels than states
        //! weights the noise-free directions by 1/√ε_T: the rounding of U would then hide what the
        //! readings say, on a factor converted from the design's too (detail::mhe_factor_holds).
        //! In the design's own scalar the factor is copied, and the design's certificate stands: the
        //! test, at √ε of that scalar, would refuse the pivots of those directions it certified.
        if (out.success && !damp::is_same_v<U, T> && !detail::mhe_factor_holds<U>(*this, out)) {
            out.success = false;
            out.status = DesignStatus::singular;
        }
        return out;
    }
};

} // namespace design

namespace detail {

/**
 * @brief An MHE design without its rows on d̂, for the Law of a `constexpr` design that does not
 *        bound it (design_for). A design whose limits on d̂ bound anything is refused
 *        (DesignStatus::invalid_parameter): the rows would leave with the limit.
 */
template<size_t NX, size_t NU, size_t NY, size_t NH, typename T, size_t NXC, size_t NID, size_t NOD, size_t NM, size_t ND, InputDelayStates Delay, Holds Parts>
struct WithoutUnboundedRows<design::MHEResult<NX, NU, NY, NH, T, NXC, NID, NOD, NM, ND, Delay, Parts, ND>> {
    using Design = design::MHEResult<NX, NU, NY, NH, T, NXC, NID, NOD, NM, ND, Delay, Parts, ND>; ///< The design
    using Result = design::MHEResult<NX, NU, NY, NH, T, NXC, NID, NOD, NM, ND, Delay, Parts, 0>;  ///< The design without rows on d̂

    /** @brief The design @p res without its rows on d̂. */
    [[nodiscard]] static constexpr Result of(const Design& res) {
        static_assert(member_count<Design> == 30, "MHEResult: a member added here needs a line in WithoutUnboundedRows");
        const bool bounded = bounds_anything(res.limits.disturbance);
        Result     out{
            .M_a = res.M_a,
            .M_q = res.M_q,
            .M_cy = res.M_cy,
            .M_qu = res.M_qu,
            .M_aqu = res.M_aqu,
            .Ap_x = res.Ap_x,
            .Ap_y = res.Ap_y,
            .Ap_u = res.Ap_u,
            .A = res.A,
            .C = res.C,
            .window = res.window,
            .arrival_factor = res.arrival_factor,
            .process_factor = res.process_factor,
            .reading_factor = res.reading_factor,
            .limits = {.state = res.limits.state},
            .states = res.states,
            .softness = res.softness,
            .scale_x = res.scale_x,
            .scale_slack = res.scale_slack,
            .max_qp_iterations = res.max_qp_iterations,
            .recursive_arrival = res.recursive_arrival,
            .success = res.success && !bounded,
            .status = (res.success && bounded) ? design::DesignStatus::invalid_parameter : res.status,
            .reading_lag = res.reading_lag,
            .part_period = res.part_period,
            .operating_point = res.operating_point,
            .initial_estimate = res.initial_estimate,
            .start_absolute = res.start_absolute,
        };
        for (size_t row = 0; row < Result::NI; ++row) {
            const size_t from = (row < Design::NIB) ? row : (row + Design::NDB); // the listed states' rows, then the slack's
            for (size_t c = 0; c < Design::NZ; ++c) {
                out.A_con.A(row, c) = res.A_con.A(from, c);
            }
            out.A_con.lower_offset(row) = res.A_con.lower_offset(from);
            out.b_bound.lower(row) = res.b_bound.lower(from);
            out.b_bound.upper(row) = res.b_bound.upper(from);
        }
        return out;
    }
};

/**
 * @brief Write the box rows of the window QP's bounds from @p lim with the design's scales:
 *        the listed states', then d̂'s (unscaled), at every window
 *        state. The design writes the first, set_limits each one after. The first @p empty window
 *        states, which a window still filling holds no sample at, are left unbounded.
 */
template<size_t NX, size_t NU, size_t NY, size_t NH, typename T, size_t NXC, size_t NID, size_t NOD, size_t NM, size_t ND, InputDelayStates Delay, Holds Parts, size_t NDC>
constexpr void mhe_box_bounds(design::MHEResult<NX, NU, NY, NH, T, NXC, NID, NOD, NM, ND, Delay, Parts, NDC>& art, const design::MHELimits<NXC, T, NDC>& lim, size_t empty = 0) {
    constexpr size_t                         d_rows = design::MHEResult<NX, NU, NY, NH, T, NXC, NID, NOD, NM, ND, Delay, Parts, NDC>::NIB; // d̂'s
    constexpr design::MHELimits<NXC, T, NDC> none{};
    design::MHELimits<NXC, T, NDC>           scaled = lim;
    for (size_t j = 0; j < NXC; ++j) { // the divisions once, not per window state
        scaled.state.upper(j) = scaled_bound(lim.state.upper(j), art.scale_x(j));
        scaled.state.lower(j) = scaled_bound(lim.state.lower(j), art.scale_x(j));
    }
    for (size_t k = 0; k <= NH; ++k) {
        const auto& box = (k < empty) ? none : scaled;
        for (size_t j = 0; j < NXC; ++j) {
            art.b_bound.upper((k * NXC) + j) = box.state.upper(j);
            art.b_bound.lower((k * NXC) + j) = box.state.lower(j);
        }
        for (size_t i = 0; i < NDC; ++i) {
            art.b_bound.upper(d_rows + (k * NDC) + i) = box.disturbance.upper(i);
            art.b_bound.lower(d_rows + (k * NDC) + i) = box.disturbance.lower(i);
        }
    }
}

/**
 * @brief MHE limits @p lim about an operating point whose state is @p x_op (the plant's states
 *        first), in the window's deviations: the state box less x_op on the listed @p states
 *        (bounds_less), d̂'s as it is (d has no point). An index past @p x_op, which the design
 *        refuses, reads no point.
 */
template<size_t NXC, typename T, size_t ND, size_t NXS>
[[nodiscard]] constexpr design::MHELimits<NXC, T, ND> mhe_limits_about(const design::MHELimits<NXC, T, ND>& lim, const damp::array<size_t, NXC>& states, const ColVec<NXS, T>& x_op) {
    ColVec<NXC, T> listed{};
    for (size_t j = 0; j < NXC; ++j) {
        listed(j) = (states[j] < NXS) ? x_op(states[j]) : T{0};
    }
    return {bounds_less(lim.state, listed), lim.disturbance};
}

/**
 * @brief The window's covariance W + δ I, δ = √ε·max diag(W): invertible when W is singular
 *        (noise on fewer channels than states, the input delay states an InputDisturbance rides, which
 *        hold no noise of their own). The design takes its noise so, and MHE::reset(x0, P0) its P₀.
 */
template<size_t N, typename T>
constexpr Matrix<N, N, T> window_covariance(const Matrix<N, N, T>& W) {
    T w_max{0};
    for (size_t i = 0; i < N; ++i) {
        w_max = damp::max(w_max, damp::abs(W(i, i)));
    }
    return W + (Matrix<N, N, T>::identity() * (damp::sqrt(eps<T>()) * w_max));
}

/** @brief A window state's index on the design's model [x; v; late readings; d]: past the @p NXD input delay states held, and d past the @p NXL late readings the window does not estimate. */
template<size_t NX, size_t NXD, size_t NXL, size_t NXW, size_t ND>
[[nodiscard]] constexpr size_t mhe_model_index(size_t c) {
    if (c < NX) {
        return c;
    }
    return (c < NXW - ND) ? (c + NXD) : (c + NXD + NXL);
}

} // namespace detail

namespace design {

namespace detail {

using ::damp::detail::mhe_box_bounds;
using ::damp::detail::mhe_limits_about;
using ::damp::detail::mhe_model_index;
using ::damp::detail::window_covariance;

/** @brief The options design::mhe takes after the noise: limits on states and on d̂, a QP budget, the delays, a disturbance model, a measured disturbance, the arrival's recursion, an operating point, and a start. */
using mhe_options = option_set<
    kind::StateLimits, kind::DisturbanceLimits, kind::QPIterations, kind::InputDelay, kind::OutputDelay, kind::Disturbance, kind::MeasuredDisturbance, kind::ArrivalCost, kind::OperatingPoint,
    kind::InitialEstimate>;

/** @brief The slack penalty ρ_ε of an MHE's soft rows, on ε in the states' units: 10⁵, MPCCost::slack_weight's default. */
template<typename T>
inline constexpr T mhe_slack_weight = static_cast<T>(1.0e5);

/** @brief The listed states of a design::mhe call, their limits, and the softness of their rows: none without a StateLimits. */
template<size_t NXC, typename T>
struct MHEStateSet {
    MHELimits<NXC, T>        limits{};   ///< Their bounds (StateLimits::lower, upper)
    damp::array<size_t, NXC> states{};   ///< The bounded states (StateLimits::states)
    Softness<NXC, T>         softness{}; ///< Of the rows
};

/** @brief The StateLimits among @p opts in the scalar @p T, as the design holds it: none without one. */
template<typename T, typename... Opts>
[[nodiscard]] constexpr MHEStateSet<listed_by<kind::StateLimits, Opts...>, T> mhe_state_set(const Opts&... opts) {
    constexpr size_t    NXC = listed_by<kind::StateLimits, Opts...>;
    MHEStateSet<NXC, T> out{};
    if constexpr (NXC > 0) {
        const auto limits = the<kind::StateLimits>(opts...);
        copy_listed(out.states, limits.states);
        out.limits.state = box_of<T>(limits.lower, limits.upper);
        out.softness = limits.softness.template as<T>();
    } else {
        (static_cast<void>(opts), ...);
    }
    return out;
}

/** @brief The QP budget among `opts`: QPIterations::budget, else ten times the window QP's variables and the sides of its rows. */
template<typename Result, typename... Opts>
[[nodiscard]] constexpr size_t mhe_budget_of(const Opts&... opts) {
    return option<kind::QPIterations>(QPIterations{10 * (Result::NZ + (2 * (Result::NIB + Result::NDB)) + Result::NS)}, opts...).budget;
}

/** @brief The listed states are the plant's, each once (bad_index_lists), inside a box (invalid_parameter), and their softness finite and ≥ 0 (bad_weights); else ok. */
template<size_t NX, size_t NXC, typename T>
constexpr DesignStatus mhe_limits_status(const MHEStateSet<NXC, T>& set) {
    if (!indices_valid<NX>(set.states)) {
        return DesignStatus::bad_index_lists; // an index past the plant's states (a delay state's too) or listed twice
    }
    if (!set.limits.state.valid()) {
        return DesignStatus::invalid_parameter; // a NaN, infinite, or inverted end
    }
    if (!set.softness.valid()) {
        return DesignStatus::bad_weights; // as design::mpc's
    }
    return DesignStatus::ok;
}

/**
 * @brief The window's model: the states it estimates (the plant's, then the late readings', then a
 *        disturbance model's), its inputs (u, the measured d, then the input delay states it
 *        reads), its reading, and the noise on them as covariances, before the window regularizes
 *        them (window_covariance).
 */
template<size_t NXW, size_t NUW, size_t NY, typename T>
struct MHEWindow {
    Matrix<NXW, NXW, T> A{};           ///< State update
    Matrix<NXW, NUW, T> B{};           ///< Input map, [B, B_d, A on the input delay states]
    Matrix<NY, NXW, T>  C{};           ///< Reading
    Matrix<NXW, NXW, T> process{};     ///< G Q Gᵀ on the window's states
    Matrix<NY, NY, T>   measurement{}; ///< H R Hᵀ
    T                   Ts{};          ///< Sample time

    damp::array<size_t, NY> reading_lag{}; ///< Samples from the state each reading is of to its arrival
    damp::array<size_t, NY> part_period{}; ///< 1 for a reading taken within a period (its state is the window's), 0 for one taken at a sample
};

/**
 * @brief The window of a model of NXE states whose @p NXD input delay states start at @p NXP (the
 *        plant's states): those columns of A become inputs after u and the measured channel @p Bm,
 *        and the rest, the plant, the first delay state of each late reading, then a disturbance
 *        model's d, are the window's (@p NXW states).
 *
 * An input delay state holds a command already sent, with no noise and nothing that moves it but
 * the next command, so the window reads it rather than estimating it; its rows of A, B, and the noise
 * are dropped, and the reading has none on it (C's columns there are the plant's D, zero for MHE).
 * With @p NXD = 0 (an InputDisturbance adds d to u on its way through them) the window is the model.
 */
template<size_t NXP, size_t NXD, size_t NXW, size_t ND, size_t NXE, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t NM>
[[nodiscard]] constexpr MHEWindow<NXW, NU + NM + NXD, NY, T> mhe_window_of(
    const StateSpace<NXE, NU, NY, T, NW, NV>& model,
    const KalmanNoise<NW, NV, T>&             noise,
    const Matrix<NXE, NM, T>&                 Bm
) {
    const Matrix<NXE, NXE, T>            Wq = model.G * noise.Q * model.G.t();
    MHEWindow<NXW, NU + NM + NXD, NY, T> out{.measurement = model.H * noise.R * model.H.t(), .Ts = model.Ts};
    const auto                           at = [](size_t c) { return mhe_model_index<NXP, NXD, NXE - NXD - NXW, NXW, ND>(c); };
    for (size_t r = 0; r < NXW; ++r) {
        for (size_t c = 0; c < NXW; ++c) {
            out.A(r, c) = model.A(at(r), at(c));
            out.process(r, c) = Wq(at(r), at(c));
        }
        for (size_t j = 0; j < NU; ++j) {
            out.B(r, j) = model.B(at(r), j);
        }
        for (size_t j = 0; j < NM; ++j) {
            out.B(r, NU + j) = Bm(at(r), j);
        }
        for (size_t j = 0; j < NXD; ++j) {
            out.B(r, NU + NM + j) = model.A(at(r), NXP + j);
        }
    }
    for (size_t i = 0; i < NY; ++i) {
        for (size_t c = 0; c < NXW; ++c) {
            out.C(i, c) = model.C(i, at(c));
        }
    }
    return out;
}

/**
 * @brief The window @p w of a model whose readings arrive late, each read at the window state it is of
 *
 * The model carries each reading on its way in delay states: the first loads the reading taken
 * during the period before, the others shift it on. A shift holds no noise, and neither does the
 * first state of a reading taken at a sample, C·x of an earlier state. As unknowns the window would
 * weigh them by 1/δ, and the design would not deploy in float. So the window has none of them: a
 * reading taken at a sample reads C at the state it was taken at, d samples before it arrives, and
 * one taken within a period reads the delay state it loaded, which holds the noise of the part of
 * the period before it, one sample less before it arrives. The slot of that state on an output with
 * no part of a period is an unknown nothing reads.
 *
 * Readings that arrive together with correlated noise but are of different states are weighed as
 * independent.
 *
 * @param out_delays Each output's delay, d·Ts + τ
 */
template<size_t ND, size_t NXW, size_t NUW, size_t NY, typename T>
[[nodiscard]] constexpr MHEWindow<NXW, NUW, NY, T> read_where_taken(MHEWindow<NXW, NUW, NY, T> w, const damp::array<DelaySplit<T>, NY>& out_delays) {
    constexpr size_t slot = NXW - ND - NY; // the first late-reading state of each output
    T                w_max{0};
    for (size_t r = 0; r < NXW; ++r) {
        const bool idle = r >= slot && r < slot + NY && !(out_delays[r - slot].fraction > T{0});
        w_max = idle ? w_max : damp::max(w_max, w.process(r, r));
    }
    for (size_t i = 0; i < NY; ++i) {
        const bool part = out_delays[i].fraction > T{0};
        w.reading_lag[i] = out_delays[i].whole;
        w.part_period[i] = part ? 1 : 0;
        for (size_t c = 0; c < NXW; ++c) {
            w.C(i, c) = part ? ((c == slot + i) ? T{1} : T{0}) : w.A(slot + i, c); // what the delay state loads, C·x at the sample
        }
        if (!part) {
            for (size_t c = 0; c < NXW; ++c) {
                w.A(slot + i, c) = T{0};
                w.process(slot + i, c) = T{0};
                w.process(c, slot + i) = T{0};
            }
            for (size_t c = 0; c < NUW; ++c) {
                w.B(slot + i, c) = T{0};
            }
            w.process(slot + i, slot + i) = w_max; // at the scale of the others, so the window's δ stays theirs
        }
    }
    for (size_t i = 0; i < NY; ++i) {
        for (size_t j = 0; j < NY; ++j) {
            w.measurement(i, j) = (w.reading_lag[i] == w.reading_lag[j]) ? w.measurement(i, j) : T{0};
        }
    }
    return w;
}

/**
 * @brief The window's factor (WindowFactor), from the weights and the maps @p art holds: one backward
 *        pass over its states.
 * @return false if a block does not factor (Q⁻¹ not positive definite to its rounding, or not finite)
 */
template<typename Result>
[[nodiscard]] constexpr bool form_window_factor(Result& art) {
    using T = Result::scalar;
    using Block = Matrix<Result::nxw, Result::nxw, T>;
    const Block WA = art.M_q * art.A;
    Block       info = mhe_readings_weight(art, Result::nh);
    for (size_t k = Result::nh; k > 0; --k) {
        info = static_cast<T>(0.5) * Block(info + info.transpose());
        art.window.information[k] = info;
        const auto S = factor_hessian(Block(art.M_q + info));
        if (!S) {
            return false;
        }
        art.window.later[k - 1] = *S;
        const auto forward = [&S](const Block& M) { // L⁻¹·M, by columns
            Block out{};
            for (size_t c = 0; c < Result::nxw; ++c) {
                ColVec<Result::nxw, T> v{};
                for (size_t r = 0; r < Result::nxw; ++r) {
                    v(r) = M(r, c);
                }
                v = S->forward(v);
                for (size_t r = 0; r < Result::nxw; ++r) {
                    out(r, c) = v(r);
                }
            }
            return out;
        };
        art.window.step[k - 1] = forward(WA);
        info = mhe_readings_weight(art, k - 1) + Block(forward(info * art.A).transpose() * art.window.step[k - 1]);
    }
    art.window.information[0] = static_cast<T>(0.5) * Block(info + info.transpose());
    if constexpr (Result::NS > 0) {
        art.window.slack = T{1} / (damp::sqrt(T{2} * mhe_slack_weight<T>) * art.scale_slack);
    }
    return true;
}

/**
 * @brief The rows of the window QP, at every window state: on the listed states, scaled by their
 *        range, and the slack ε = s_ε·ε′, lower/s_i − (V⁻s_ε/s_i)ε′ ≤ x_i/s_i ≤
 *        upper/s_i + (V⁺s_ε/s_i)ε′, which is lower − V⁻ε ≤ x_i ≤ upper + V⁺ε; on a disturbance
 *        model's d, hard, lower ≤ d_i ≤ upper; then −ε′ ≤ 0. None without a StateLimits or a
 *        disturbance model, and the rows on d̂ unbounded (skipped) without a DisturbanceLimits,
 *        until set_limits bounds them.
 */
template<typename Result>
constexpr void mhe_rows(Result& art) {
    using T = Result::scalar;
    constexpr size_t NXC = Result::nxc;
    constexpr size_t ND = Result::nd;
    constexpr size_t NDC = Result::ndc;
    constexpr size_t NH = Result::nh;
    if constexpr (NXC > 0) {
        for (size_t k = 0; k <= NH; ++k) {
            for (size_t j = 0; j < NXC; ++j) {
                const size_t col = (k * Result::nxw) + art.states[j];
                const size_t row = (k * NXC) + j;
                art.A_con.A(row, col) = T{1} / art.scale_x(j);
                const T unit = art.scale_slack / art.scale_x(j); // x ≤ upper + V·ε, scaled
                art.A_con.A(row, Result::NV) = -art.softness.upper(j) * unit;
                art.A_con.lower_offset(row) = -(art.softness.upper(j) + art.softness.lower(j)) * unit;
            }
        }
        art.A_con.A(Result::NIB + Result::NDB, Result::NV) = T{-1}; // −ε′ ≤ 0
        art.b_bound.upper(Result::NIB + Result::NDB) = T{0};
    }
    for (size_t k = 0; k <= NH; ++k) {
        for (size_t i = 0; i < NDC; ++i) {
            const size_t col = (k * Result::nxw) + (Result::nxw - ND) + i; // d, last in the window state
            const size_t row = Result::NIB + (k * NDC) + i;
            art.A_con.A(row, col) = T{1};
        }
    }
    mhe_box_bounds(art, art.limits);
}

/**
 * @brief The window QP of @p art on the window's model `w`: its weights, the arrival filter, the
 *        gradient maps, the factors a RecursiveArrival runs on, and the rows on the listed states
 *        and on d̂.
 */
template<typename Result, size_t NXW, size_t NUW, size_t NY, typename T>
[[nodiscard]] constexpr Result mhe_window(Result art, const MHEWindow<NXW, NUW, NY, T>& w) {
    // Weights: W_q = Q⁻¹, W_r = R⁻¹, W_a = P∞⁻¹ (steady-state Kalman covariance), on the noise
    // as it reaches the window's states and the outputs.
    const Matrix<NXW, NXW, T> Q_process = window_covariance(w.process);
    const Matrix<NY, NY, T>   R_measurement = window_covariance(w.measurement);
    const auto                Wq = mat::solve(Q_process, Matrix<NXW, NXW, T>::identity());
    const auto                Wr = mat::solve(R_measurement, Matrix<NY, NY, T>::identity());
    if (!Wq || !Wr) {
        return set_status(art, DesignStatus::bad_weights); // a zero or indefinite covariance
    }

    const StateSpace<NXW, NUW, NY, T, NXW, NY> sys_noise{.A = w.A, .B = w.B, .C = w.C, .Ts = w.Ts};
    const auto                                 kf = kalman(sys_noise, KalmanNoise{.Q = Q_process, .R = R_measurement});
    if (!kf.success) {
        return set_status(art, kf.status);
    }
    const auto Wa = mat::solve(kf.P, Matrix<NXW, NXW, T>::identity());
    const auto S_inf = mat::cholesky(kf.P);
    const auto Gamma = mat::cholesky(Q_process);
    const auto Lr = mat::cholesky(R_measurement);
    if (!Wa || !S_inf || !Gamma || !Lr) {
        return set_status(art, DesignStatus::singular);
    }

    art.reading_lag = w.reading_lag;
    art.part_period = w.part_period;

    // Gradient maps for the runtime.
    art.M_a = T{2} * *Wa;
    art.M_q = T{2} * *Wq;
    art.M_cy = T{2} * (w.C.transpose() * *Wr);
    art.M_qu = T{2} * (*Wq * w.B);
    art.M_aqu = T{2} * (w.A.transpose() * (*Wq * w.B));
    for (size_t j = 0; j < Result::nxc; ++j) {
        art.scale_x(j) = scale_from_range(art.limits.state.lower(j), art.limits.state.upper(j));
    }
    art.scale_slack = slack_scale(softest_row(art.softness, art.scale_x)); // the slack's cost and its rows both read it

    // Arrival prior: one steady-state Kalman step over the sample leaving the window.
    art.Ap_x = w.A * (Matrix<NXW, NXW, T>::identity() - (kf.M * w.C));
    art.Ap_y = w.A * kf.M;
    art.Ap_u = w.B;
    art.A = w.A;
    art.C = w.C;
    art.arrival_factor = *S_inf;
    art.process_factor = *Gamma;
    art.reading_factor = *Lr;

    mhe_rows(art);

    if (!form_window_factor(art) || !mat::cholesky(art.hessian())) {
        return set_status(art, DesignStatus::singular);
    }
    return set_status(art, DesignStatus::ok);
}

/**
 * @brief design::mhe on the discrete @p model a filter design is on (mhe_filter_model(): the plant's
 *        own, or sampled_filter_model()'s, its delay states after the plant's, then a disturbance
 *        model's d), its noise inputs G and H given (noise_model), a measured disturbance's channel
 *        @p Bm on it: the checks, then the window (mhe_window_of, mhe_window).
 *
 * @param out_delays Each output's delay as discretize split it, d·Ts + τ (none: zeros)
 * @param feedthrough_free The plant has no feedthrough, D = 0 (a delayed model holds the plant's D
 *                         in its C on the input delay states)
 */
template<typename Result, size_t NXE, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t NM, size_t NXC, size_t ND>
[[nodiscard]] constexpr Result mhe_on_model(
    const StateSpace<NXE, NU, NY, T, NW, NV>& model,
    const KalmanNoise<NW, NV, T>&             noise,
    const damp::optional<Matrix<NXE, NM, T>>& Bm,
    bool                                      feedthrough_free,
    const MHEStateSet<NXC, T>&                set,
    const Bounds<ND, T>&                      disturbance,
    const damp::array<DelaySplit<T>, NY>&     out_delays,
    size_t                                    budget,
    bool                                      recursive
) {
    static_assert(Result::nh >= 1, "The estimation window must cover at least two states.");
    static_assert(NXE == Result::nxe && NM == Result::nm && NU == Result::nu, "The model is the design's: the plant, its delay states, then d.");
    Result art{};
    art.limits.state = set.limits.state;
    art.limits.disturbance = disturbance;
    art.states = set.states;
    art.softness = set.softness;
    art.max_qp_iterations = budget;
    art.recursive_arrival = recursive;

    if (!damp::finite_positive(model.Ts)) {
        return set_status(art, DesignStatus::invalid_sample_time); // a discrete plant here; a continuous one takes mhe(plant, Ts, …)
    }
    if (const DesignStatus st = filter_model_status(model, noise.Q, noise.R); st != DesignStatus::ok) {
        return set_status(art, st);
    }
    if (const auto st = mhe_limits_status<Result::nx>(set); st != DesignStatus::ok) {
        return set_status(art, st);
    }
    if (!disturbance.valid()) {
        return set_status(art, DesignStatus::invalid_parameter); // an end NaN or ±Inf, or a lower end above its upper one
    }
    if (art.max_qp_iterations == 0) {
        return set_status(art, DesignStatus::invalid_parameter); // QPIterations{0}: not one active-set step, as design::mpc
    }
    if (!feedthrough_free || !mat::all_of(model.D, [](T v) { return v == T{0}; })) {
        return set_status(art, DesignStatus::bad_weights); // feedthrough unsupported
    }
    if (!Bm) {
        return set_status(art, DesignStatus::non_finite_model); // a non-finite B_d
    }
    const auto w = mhe_window_of<Result::nx, Result::nxd, Result::nxw, Result::nd>(model, noise, *Bm);
    if constexpr (Result::nod > 0) {
        return mhe_window(art, read_where_taken<Result::nd>(w, out_delays));
    } else {
        static_cast<void>(out_delays);
        return mhe_window(art, w);
    }
}

/**
 * @brief Who holds the input delay states of design::mhe with @p Opts: the runtime always, but where
 *        an InputDisturbance adds d to u on its way through them, which the window then estimates.
 */
template<typename... Opts>
inline constexpr InputDelayStates mhe_input_delay_states = (instance_of<option_t<kind::Disturbance, detail::Absent, Opts...>, InputDisturbance> && (input_delay_states<option_t<kind::InputDelay, NoDelay, Opts...>> > 0))
                                                             ? InputDelayStates::estimated
                                                             : InputDelayStates::held;

/** @brief The result of design::mhe<NH> on a plant of NX states, NU inputs, NY outputs, and NW columns of G (0: none named), with @p Opts, holding @p Parts: Holds::point about an operating point. */
template<size_t NX, size_t NU, size_t NY, size_t NW, size_t NH, typename T, Holds Parts, typename... Opts>
using mhe_result_t = MHEResult<
    NX, NU, NY, NH, T, listed_by<kind::StateLimits, Opts...>, input_delay_states<option_t<kind::InputDelay, NoDelay, Opts...>>,
    output_delay_states<PlantDelays<NoDelay, option_t<kind::OutputDelay, NoDelay, Opts...>>>, option_t<kind::MeasuredDisturbance, MeasuredDisturbance<NX, 0, T>, Opts...>::inputs,
    disturbance_states_in<NX, NU, NY, NW, Opts...>, mhe_input_delay_states<Opts...>, Parts, disturbance_states_in<NX, NU, NY, NW, Opts...>>;

/**
 * @brief @p out with the start of the InitialEstimate among @p opts, as given: absolute, on the model
 *        [x; v; late readings; d], as MHE::reset(x0) takes it, and about a point marked as one that
 *        stays where it is (start_absolute). Without one, @p out as it is: its start 0, or the point
 *        about one. A count other than the model's states does not compile, and an entry that is not
 *        finite in the design's scalar is refused (invalid_parameter).
 */
template<typename Result, typename... Opts>
[[nodiscard]] constexpr Result mhe_started(Result out, const Opts&... opts) {
    if constexpr (option_count<kind::InitialEstimate, Opts...> > 0) {
        using T = typename Result::scalar;
        using Given = option_t<kind::InitialEstimate, InitialEstimate<Result::nxe, T>, Opts...>;
        static_assert(
            Given::parameters == Result::nxe,
            "An MHE's InitialEstimate gives each state of its model a start, as reset(x0) takes it: the plant's states, then the input delay states, the late readings', and d, as state() reports them."
        );
        if constexpr (Given::parameters == Result::nxe) {
            const auto given = the<kind::InitialEstimate>(opts...);
            for (size_t i = 0; i < Result::nxe; ++i) {
                out.initial_estimate(i) = static_cast<T>(given.values[i]);
            }
            if (out.success && !mat::all_of(out.initial_estimate, [](T v) { return damp::isfinite(v); })) {
                return refused<Result>(DesignStatus::invalid_parameter);
            }
            if constexpr (Result::kPoint) {
                out.start_absolute = true; // set_operating_point leaves it where it is
            }
        }
    } else {
        (static_cast<void>(opts), ...);
    }
    return out;
}

/**
 * @brief The discrete model design::mhe's window is on and its noise, those design::kalman's filter
 *        is on with the same options: the plant's own (@p D plant, which mhe_on_model checks),
 *        sampled_filter_model()'s at @p Ts, and with a disturbance model @p spec
 *        disturbance_filter_model()'s on [x; d].
 */
template<Domain D, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Spec, typename Delay>
[[nodiscard]] constexpr auto mhe_filter_model(const StateSpace<NX, NU, NY, T, NW, NV>& sys, T Ts, const KalmanNoise<NW, NV, T>& noise, const Spec& spec, const Delay& delay) {
    if constexpr (disturbance_states<Spec, NU, NY, NW> > 0) {
        return disturbance_filter_model<D>(sys, Ts, noise, spec, delay);
    } else if constexpr (D == Domain::plant) {
        static_cast<void>(Ts);
        static_cast<void>(spec);
        static_cast<void>(delay);
        return FilterModel<NX, NU, NY, T, NW, NV>{.sys = sys, .noise = noise};
    } else {
        static_cast<void>(spec);
        return sampled_filter_model(sys, Ts, noise, delay);
    }
}

/** @brief Each output's delay among `opts` as discretize splits it, d·Ts + τ: none without an OutputDelay, or for one the model was refused for. */
template<size_t NY, typename T, typename... Opts>
[[nodiscard]] constexpr damp::array<DelaySplit<T>, NY> output_delays_of(T Ts, const Opts&... opts) {
    if constexpr (option_count<kind::OutputDelay, Opts...> > 0) {
        using Late = option_t<kind::OutputDelay, NoDelay, Opts...>;
        const auto split = channel_delay_splits<NY>(the<kind::OutputDelay>(opts...).seconds, Ts, output_delay_states<PlantDelays<NoDelay, Late>>);
        return split ? *split : damp::array<DelaySplit<T>, NY>{};
    } else {
        static_cast<void>(Ts);
        (static_cast<void>(opts), ...);
        return {};
    }
}

/** @brief A measured disturbance's channel on the model before d (measured_channel), on the model with @p ND disturbance states after: none on d's rows, which it does not move. */
template<size_t ND, size_t NXE, size_t NM, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<NXE + ND, NM, T>> on_disturbance_model(const damp::optional<Matrix<NXE, NM, T>>& Bm) {
    if (!Bm) {
        return damp::nullopt;
    }
    Matrix<NXE + ND, NM, T> out{};
    for (size_t r = 0; r < NXE; ++r) {
        for (size_t c = 0; c < NM; ++c) {
            out(r, c) = (*Bm)(r, c);
        }
    }
    return out;
}

/**
 * @brief design::mhe with its @p noise and its trailing options, in the plant's own domain (@p D
 *        plant) or at @p Ts, about the operating point @p point (point_of's: an OperatingPoint, or
 *        NoPoint). The window is the deviation model's: about a point its rows are the StateLimits
 *        less x_op, as a design on deviations by hand would take them, and the result's limits stay
 *        absolute.
 */
template<Domain D, size_t NH, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Point, typename... Opts>
[[nodiscard]] constexpr mhe_result_t<NX, NU, NY, NW, NH, T, part_if(has_point<Point>, Holds::point), Opts...> mhe_with(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    T                                        Ts,
    const plant_noise<NX, NY, T, NW, NV>&    noise,
    const Point&                             point,
    const Opts&... opts
) {
    static_assert(
        option_count<kind::KalmanNoise, Opts...> == 0,
        "mhe takes its noise once, as the argument after the plant (and Ts): mhe<NH>(plant, kTs, KalmanNoise{.Q = ..., .R = ...}, opts...)."
    );
    if constexpr (option_count<kind::KalmanNoise, Opts...> == 0) {
        mhe_options::check<Opts...>();
    }
    using Result = mhe_result_t<NX, NU, NY, NW, NH, T, part_if(has_point<Point>, Holds::point), Opts...>;
    using Measured = option_t<kind::MeasuredDisturbance, MeasuredDisturbance<NX, 0, T>, Opts...>;
    constexpr bool kModelFits = check_delays<D, Opts...>() && check_disturbance<NX, NU, NY, T, NW, NV, Walk::read, Opts...>()
                             && damp::is_same_v<Measured, MeasuredDisturbance<NX, Measured::inputs, T>>; // measured_of says why not
    const auto     set = mhe_state_set<T>(opts...);
    const auto     budget = mhe_budget_of<Result>(opts...);
    const auto     measured = measured_of<NX, T>(opts...);
    const auto     delay = delays_of(opts...);
    constexpr bool kRecursive = option_count<kind::ArrivalCost, Opts...> > 0;
    const auto     no_feedthrough = mat::all_of(sys.D, [](T v) { return v == T{0}; });
    if constexpr (!kModelFits) {
        static_cast<void>(Ts);
        static_cast<void>(noise);
        static_cast<void>(set);
        static_cast<void>(budget);
        static_cast<void>(measured);
        static_cast<void>(delay);
        static_cast<void>(no_feedthrough);
        static_cast<void>(point);
        return Result{}; // the message says why: nothing further
    } else {
        const auto m = mhe_filter_model<D>(noise_model(sys), Ts, noise, option<kind::Disturbance>(detail::Absent{}, opts...), delay);
        if (m.status != DesignStatus::ok) {
            return refused<Result>(m.status); // a bad plant or Ts, a non-finite entry, a delay discretize refuses, an overflow, or an augment not detectable
        }
        const auto Bm = on_disturbance_model<Result::nd>(measured_channel<D>(sys, Ts, measured, delay));
        const auto out_delays = output_delays_of<NY>(Ts, opts...);
        const auto d_limits = disturbance_limits_of<Result::nd, T>(option<kind::DisturbanceLimits>(Absent{}, opts...)); // one without a disturbance model does not compile
        if constexpr (has_point<Point>) {
            MHEStateSet<Result::nxc, T> about = set;
            about.limits = mhe_limits_about(set.limits, set.states, point.x); // the window's rows on deviations, as a design by hand on them
            Result out = mhe_on_model<Result>(m.sys, m.noise, Bm, no_feedthrough, about, d_limits, out_delays, budget, kRecursive);
            out.limits.state = set.limits.state; // absolute, as the runtime reads and sets them
            out.operating_point = point;
            return (out.success && !point_finite(point)) ? refused<Result>(DesignStatus::invalid_parameter) : mhe_started(out, opts...);
        } else {
            static_cast<void>(point);
            return mhe_started(mhe_on_model<Result>(m.sys, m.noise, Bm, no_feedthrough, set, d_limits, out_delays, budget, kRecursive), opts...);
        }
    }
}

/**
 * @brief design::mhe once the noise in its slot is read: a KalmanNoise sized to the plant, in its
 *        scalar, designed by mhe_with; anything else, bare braces included, refused as
 *        design::kalman refuses it (noise_spec_fits).
 */
template<Domain D, size_t NH, PlantModel P, typename Noise, typename... Opts>
[[nodiscard]] constexpr auto mhe_spec_of(const P& plant, plant_scalar_t<P> Ts, const Noise& noise, const Opts&... opts) {
    using T = plant_scalar_t<P>;
    constexpr size_t NX = plant_states<P>;
    constexpr size_t NU = plant_inputs<P>;
    constexpr size_t NY = plant_outputs<P>;
    constexpr size_t NW = plant_shape<plant_t<P>>::NW;
    constexpr size_t NV = plant_shape<plant_t<P>>::NV;
    if constexpr (!noise_spec_fits<NX, NY, T, NW, NV, Noise>() || !check_point<P, Opts...>()) {
        static_cast<void>(plant);
        static_cast<void>(Ts);
        static_cast<void>(noise);
        (static_cast<void>(opts), ...);
        return MHEResult<NX, NU, NY, NH, T>{}; // the message says why: nothing further
    } else {
        auto out = mhe_with<D, NH>(plant_of(plant), Ts, noise.template as<T>(), point_of(plant, opts...), opts...);
        if (const DesignStatus model = model_status(plant); model != DesignStatus::ok) {
            out = refused<decltype(out)>(model); // a linearization that failed: refused as any failed design
        }
        return out;
    }
}

} // namespace detail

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
 * constexpr design::StateLimits level{.states = {0}, .lower = {0.0}, .softness = {.lower = {0.0}}};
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
 *   leaves it. The slack's weight is 10⁵, the default of `MPCCost::slack_weight`, against a window cost
 *   whose residuals are counted in standard deviations of their noise. A violation of V/100 in the
 *   state's units, with V the end's softness, costs about as much as one reading 3σ off. A soft limit
 *   therefore holds against noise, but gives way to a run of readings that disagree with it (a sensor
 *   offset, or a limit set wrong). `MHE::set_limits()` moves the bounds at run time
 *   (`MHELimits::state`, in the order of `states`). Left out, the QP has no rows on the states.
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
 *   bounds. `MHE::set_limits()` moves them (`MHELimits::disturbance`). Left out, the `Law<kRes, T>` of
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
 *
 * @par Errors
 * - `invalid_sample_time`: the plant is not discrete. A continuous one takes `mhe<NH>(plant, Ts, …)`.
 * - `non_finite_model`: an entry of the model or of a measured channel is not finite.
 * - `bad_weights`: an entry of the noise is not finite; there is a feedthrough, D ≠ 0; a covariance
 *   is zero; a StateLimits softness is negative or not finite; or a disturbance model's `walk` is not
 *   positive definite.
 * - `bad_index_lists`: an index in StateLimits is past the plant's states or listed twice.
 * - `invalid_parameter`: an end of a StateLimits or a DisturbanceLimits is NaN or ±Inf, or a lower
 *   end is above its upper one; the budget is `QPIterations{0}`; or the operating point or the
 *   InitialEstimate has an entry that is not finite.
 * - `not_detectable`: the readings do not detect the disturbance model's d: the rank of
 *   `[A − I, B_d; C, C_d]` is below NX + ND.
 * - `singular`: P∞ or the window Hessian is not positive definite; on `.as<U>()`, a window factor that
 *   keeps less than half of U's digits on some pivot.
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
 * inverses of @f$G Q G^\top + \delta_q I@f$ and @f$H R H^\top + \delta_r I@f$, each
 * @f$\delta = \sqrt{\varepsilon_{\mathrm{mach}}}\,\max_i W_{ii}@f$ of its own matrix W, with
 * @f$\varepsilon_{\mathrm{mach}}@f$ the machine epsilon. The matrix @f$G Q G^\top@f$ is singular
 * whenever the noise drives fewer channels than states: a G with fewer columns than rows, or the delay
 * states of a model with its delay built in, which get no noise. The δ keeps the window solvable.
 *
 * The arrival mean is the a-priori prediction of the window's start. Each tick advances it by one
 * Kalman step over the sample leaving the window,
 * @f$\bar x \leftarrow A\bigl(\bar x + M(y_0 - C\bar x)\bigr) + B u_0@f$, with the innovation gain M
 * (the filtering prior of Rao et al.). The previous solve's smoothed estimate in its place would count
 * the measurements still inside the window twice.
 *
 * One slack @f$\varepsilon \ge 0@f$, shared by every soft row, relaxes each to
 * @f$x_i \le x_{\max,i} + V_i \varepsilon@f$, with @f$V_i@f$ the end's softness. A violation v costs
 * @f$\rho_\varepsilon (v / V_i)^2@f$. The QP scales each row by its state's range, and the slack to
 * match. That conditions the QP and leaves its minimizer where it was. The Hessian and the constraint
 * rows are constant, and only the gradient changes with the data. At steady state the active set
 * barely changes between ticks, so a solve takes a few iterations.
 *
 * @note Compare with MATLAB®'s nlmhe / nlmheMultistage restricted to the linear case, with
 *       mhestate's bounds as a hard StateLimits.
 * @see StateLimits, QPIterations, RecursiveArrival, damp::MHE, design::kalman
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
 * integrates it over the period (Van Loan, `discretize_process_noise`), so the same Q means the same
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
 * constexpr auto pump_late = design::mhe<8>(tank_c, kTs, design::KalmanNoise{.Q = Qc, .R = R}, level, design::InputDelay{0.03});
 * constexpr auto camera = design::mhe<10>(cart, kTsFast, design::KalmanNoise{.Q = Qc, .R = R}, design::OutputDelay<2>{0.015});
 * // Offset-free: a leak of unknown size on the inflow, d's walk a density of 1e-4:
 * constexpr auto leak = design::mhe<8>(tank_c, kTs, design::KalmanNoise{.Q = Qc, .R = R}, level, design::InputDisturbance{.walk = 1e-4});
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
 *   of `design::kalman(plant, Ts, …)`. A CustomDisturbance's B_d is continuous and discretized with the
 *   plant, and `walk` is the density of d's walk. The noise on [x; d] is one period of
 *   ẋ = Ax + B_d d + Gw, ḋ = w_d (Van Loan, cross terms included). A late reading holds d as it was
 *   when the reading was taken. With an InputDelay, an InputDisturbance adds d to u on its way through
 *   the delay, so the delay states hold u + d and are not known. The window estimates them after the
 *   plant's states (`MHEResult::holds_input_delay` is false). Their shift holds no noise of its own, so
 *   the window weights it by the inverse of its small δ (see Algorithm). The window factor's pivots
 *   fall to about √ε of the Hessian's diagonal, and such a design does not deploy in float:
 *   `.as<float>()` is `singular`. A
 *   load on the plant itself, `CustomDisturbance{.Bd = plant.B}` or a PlantDisturbance, leaves the delay
 *   states out of the QP.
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

} // namespace design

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
 * constexpr design::StateLimits level{.states = {0}, .lower = {0.0}}; // the level is never below 0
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
 * or reset(x0)'s) taken over the period to that sample. Its covariance is P∞, or with a RecursiveArrival the P₀ of reset(x0, P0). With no limit active
 * the estimate is therefore the Kalman filter's from the same start on every tick, not only once the
 * window is full: the steady-state filter's, or a KalmanFilter's with a RecursiveArrival. A seed that is
 * far off is held as if known to P∞, as the steady-state filter holds it. Where the start is uncertain,
 * give it a P₀. The QP keeps its size while the window fills: the states without a sample are uncoupled
 * from the rest and unbounded, and each of those ticks factors one block of the Hessian, its first
 * state's.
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
 * limits() and set_limits() read and move the bounds on the listed states and on d̂ at run time
 * (design::MHELimits), and last_slack() reports how far the last solve relaxed the soft ones. After each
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
 * @par Operating point
 * About an operating point (a design on a linearization, or with an OperatingPoint option) the window
 * works in deviations from the point, and everything the estimator takes or reports is absolute:
 * `predict` and `step` take the absolute input, `update` and `step` the absolute reading, and `state()`,
 * `state_estimate()`, `window_state()`, `reset(x0)`, `limits()`, and `set_limits()` are absolute. On the
 * model the point is u_op in each input delay state, y_op in each late reading's, and 0 on d. The
 * estimate starts at the design's InitialEstimate, which is absolute too, or else at the point, and
 * returns there after `reset()`. `set_operating_point(op)` moves the point and keeps the window's data
 * and an InitialEstimate's start where they are, in absolute units; without one the start is the point,
 * which moves with it. The point is a member, as the QP's data are, and a design without a point has
 * none. The start is a member of the design the estimator holds, on every design.
 *
 * The window holds deviations from the point, so it keeps its precision in float far from zero.
 *
 * @tparam NX     Plant states
 * @tparam NU     Plant inputs u; step() and predict() take [u; d], NU + NM
 * @tparam NY     Outputs
 * @tparam NH     Estimation horizon: the window holds NH + 1 samples
 * @tparam T      Scalar type (default: float)
 * @tparam NXC    States with bounds, from the design's StateLimits (0: none, no rows)
 * @tparam NID    Input delay states per input, from the design's InputDelay (0: none)
 * @tparam NOD    Delay states per output of a late reading, from the design's OutputDelay (0: none)
 * @tparam NM     Measured-disturbance inputs after u (0: none)
 * @tparam ND     Disturbance states of the design's disturbance model, last in the estimate (0: none)
 * @tparam Delay  Who holds the input delay states: the estimator (InputDelayStates::held), or the window, which
 *                estimates them where an InputDisturbance adds d to them (InputDelayStates::estimated)
 * @tparam Solver The QP solver, named without a size: the warm-started active set (the default), or another
 *                such as `MHE estimator{res, AdmmSolver{}}`, which the estimator sizes
 * @tparam Parts  What the estimator holds beyond the design's window: Holds::point about an operating point
 *                (Holds::none: no point)
 * @tparam NDC    Disturbance states with rows on d̂: ND, or 0 on a `constexpr` design's Law<kRes, T>
 *                without a DisturbanceLimits
 *
 * @see design::mhe, KalmanFilter for the unconstrained equivalent
 */
template<
    size_t NX, size_t NU, size_t NY, size_t NH, typename T = float, size_t NXC = 0, size_t NID = 0, size_t NOD = 0, size_t NM = 0, size_t ND = 0,
    InputDelayStates Delay = InputDelayStates::held,
    typename Solver = WarmStartActiveSetSolver,
    Holds Parts = Holds::none, size_t NDC = ND>
    requires damp::is_floating_point_v<T>
class MHE {
    using HeldLimits = design::MHELimits<NXC, T, NDC>; ///< The limits it holds: d̂'s where it has rows

public:
    using Result = design::MHEResult<NX, NU, NY, NH, T, NXC, NID, NOD, NM, ND, Delay, Parts, NDC>; ///< The design it runs
    using Limits = design::MHELimits<NXC, T, ND>;                                                  ///< What limits() returns and set_limits() takes
    static constexpr size_t NV = Result::NV;                                                       ///< Window states
    static constexpr size_t NZ = Result::NZ;                                                       ///< QP decision variables
    static constexpr size_t NI = Result::NI;                                                       ///< QP constraint rows
    static constexpr size_t NXE = Result::nxe;                                                     ///< The estimate's states: the plant, the input delay states, the late readings, d
    static constexpr size_t NUT = Result::nut;                                                     ///< The input predict() and step() take, [u; d]
    static constexpr size_t NXW = Result::nxw;                                                     ///< States the window estimates at each sample: the plant's, the input delay states when not held, the late readings', d
    static constexpr size_t NXD = Result::nxd;                                                     ///< Input delay states, which the estimator holds
    static constexpr size_t NXR = NOD * NY;                                                        ///< The late readings' delay states, which the window's states read
    static constexpr size_t NUW = Result::nuw;                                                     ///< Inputs the window reads, [u; d; v]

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
    constexpr MHE(const Result& result, const Solver& solver = Solver{})                                                                                                                                                                                // NOLINT(google-explicit-constructor): assign-from-design
        : art(result), qp_(sized(solver)), Ma_(result.M_a), S_(result.arrival_factor), arrival_scale_(detail::reading_noise_scale(result.reading_factor)), valid_(result.success && result.limits.state.valid() && result.limits.disturbance.valid()) { // limits edited on the result are tested as set_limits tests them
        if (!result.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(result.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
        if constexpr (Result::kPoint) {
            point_ = model_point(result.operating_point);
            point_.limits = detail::mhe_limits_about(art.limits, art.states, point_.x);
        }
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

    /**
     * @brief Restarts the estimator from the state `x0`, and forgets the window.
     *
     * The state is that of the design's model, as `state()` reports it: the input delay states are the inputs
     * applied before the restart.
     */
    constexpr void reset(const ColVec<NXE, T>& x0) {
        restart();
        seed(x0);
    }

private:
    /** @brief The arrival-state prior and the estimate at @p x0 (absolute about an operating point); the window and the arrival's weight stay. */
    constexpr void seed(const ColVec<NXE, T>& x0) {
        const ColVec<NXE, T> dx = deviation(x0);
        x_bar = window_part(dx);
        c_last_ = x_bar;
        for (size_t i = 0; i < NXD; ++i) {
            v_(i) = dx(NX + i);
        }
        for (size_t i = 0; i < NXR; ++i) {
            late_(i) = dx(kLate + i);
        }
        x_hat_ = x0;
    }

    /**
     * @brief The state the estimator starts from and reset() returns to: the design's InitialEstimate, absolute,
     *        which set_operating_point leaves where it is; else 0, or the point about one, wherever it is now.
     */
    [[nodiscard]] constexpr ColVec<NXE, T> start_estimate() const {
        if constexpr (Result::kPoint) {
            return art.start_absolute ? art.initial_estimate : point_.x;
        } else {
            return art.initial_estimate;
        }
    }

    /** @brief Forget the window, the estimate, the held input, and the statuses, and take the design's arrival weight again: reset() without the seed. */
    constexpr void restart() {
        forget_window();
        if (art.recursive_arrival) {
            S_ = art.arrival_factor;
            Ma_ = art.M_a; // H is factored with the next sample, the first of the window
        }
    }

    /** @brief Forget the window, the estimate, the held input, and the statuses: restart() without the arrival's weight. */
    constexpr void forget_window() {
        empty_ = NH + 1;
        moved_ = false;
        given_ = false;
        ys = {};
        us = {};
        z = ColVec<NV, T>{};
        x_bar = ColVec<NXW, T>{};
        c_last_ = ColVec<NXW, T>{};
        v_ = ColVec<NXD, T>{};
        late_ = ColVec<NXR, T>{};
        u_held_ = ColVec<NUT, T>{};
        x_hat_ = absolute(ColVec<NXE, T>{}); // the point, about one
        last_status_ = UpdateStatus::ok;
        last_qp_status_ = QPStatus::Success;
        last_iterations_ = 0;
        last_slack_ = T{0};
        arrival_status_ = UpdateStatus::ok;
    }

public:
    /**
     * @brief Restarts the estimator from a state and its covariance, on a design with a RecursiveArrival.
     *
     * Call it before the first step with the uncertainty of the first guess, or after an event that moved the
     * state by an unknown amount. The covariance then propagates from there. It is taken as P₀ + δ·I, with
     * δ = √ε times its largest diagonal entry, as the design takes its noise. The rows and columns of an
     * InputDelay's states are not read, since the inputs applied are known.
     *
     * @param x0 The state of the design's model, as `state()` reports it.
     * @param P0 Its covariance.
     * @return True when it was taken. False, with nothing changed, on a design without a RecursiveArrival, on an
     *         estimator that is not valid(), and for a covariance that is not finite or that does not factor.
     */
    [[nodiscard]] constexpr bool reset(const ColVec<NXE, T>& x0, const Matrix<NXE, NXE, T>& P0) {
        if (!valid_ || !art.recursive_arrival) {
            return false;
        }
        Matrix<NXW, NXW, T> Pw{};
        for (size_t r = 0; r < NXW; ++r) { // a covariance: the same about any point
            for (size_t c = 0; c < NXW; ++c) {
                Pw(r, c) = P0(model_index(r), model_index(c));
            }
        }
        const auto S = mat::cholesky(detail::window_covariance(Pw));
        if (!S) {
            return false;
        }
        if (!weigh_arrival(*S, NH)) { // the weight is tested on the first sample's Hessian, the window P0 starts, not the one held
            return false;
        }
        forget_window(); // the arrival's weight is P0's now, not the design's
        S_ = *S;
        given_ = true;
        seed(x0);
        return true;
    }

    /** @brief Returns true when the estimator was built from a successful design. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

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
        x_hat_ = absolute(assemble(next, shifted(v_, u_held_), late_after(next)));
    }

    /**
     * @brief Slides the window with the reading and the last input, and solves for the current state.
     *
     * `last_status()` is `ok` when the QP gave the estimate. `last_qp_status()` is then Success, or
     * MaxIterations, where the estimate is the minimizer on the last active set, held to the hard limits. It is
     * `refused` when the QP gave none, and the prediction stands. On an estimator that is not valid() it is
     * `refused` and nothing else changes.
     *
     * @param y The reading, as it arrives where the design has an OutputDelay.
     */
    constexpr void update(const ColVec<NY, T>& y) {
        if (!valid_) {
            last_status_ = UpdateStatus::refused; // no design to run: changes nothing
            last_qp_status_ = QPStatus::Refused;
            return;
        }
        const ColVec<NUW, T> uw = window_input(u_held_);
        const bool           at_seed = empty_ > NH && !moved_; // the first sample, no predict before it: the seed is the state now, its delay states too (start)
        slide(reading_deviation(y), uw);
        if (!at_seed) {
            v_ = shifted(v_, u_held_);
        }
        const auto qp = solve_window();
        last_qp_status_ = qp.status;
        last_iterations_ = qp.iterations;
        const bool solved = (qp.status == QPStatus::Success) || (qp.status == QPStatus::MaxIterations);
        last_status_ = solved ? UpdateStatus::ok : UpdateStatus::refused;
        if (solved) {
            for (size_t v = 0; v < NV; ++v) {
                z(v) = qp.x(v);
            }
            if constexpr (NXC > 0) {
                last_slack_ = qp.x(NV) * art.scale_slack; // back to the states' own units
            }
        } else {
            // Only here is the prediction read: A ĉ + B [u; d; v] from the last estimate, which
            // neither the slide nor the solve has moved.
            last_slack_ = T{0}; // no solve, no limit relaxed
            const ColVec<NXW, T> prediction = predicted(uw);
            for (size_t v = 0; v + NXW < NV; ++v) {
                z(v) = z(v + NXW); // the window moves on, the prediction its last state
            }
            for (size_t i = 0; i < NXW; ++i) {
                z(NV - NXW + i) = prediction(i);
            }
        }
        for (size_t v = 0; v < empty_ * NXW; ++v) {
            z(v) = x_bar(v % NXW); // no sample there yet: the prior
        }
        if constexpr (NXC > 0 || NDC > 0) {
            hold_hard_limits();
        }
        c_last_ = window_part_of_z(NH);
        late_ = late_at(NH);
        x_hat_ = absolute(assemble(c_last_, v_, late_));
    }

    /**
     * @brief Runs one tick: predicts with the last input, then updates with the reading.
     *
     * @param y The reading taken now.
     * @param u The input applied over the period before it, with a measured disturbance after it.
     * @return The estimate, as `state()` gives it.
     */
    constexpr const ColVec<NXE, T>& step(const ColVec<NY, T>& y, const ColVec<NUT, T>& u) {
        predict(u);
        update(y);
        return x_hat_;
    }

    /**
     * @brief Returns the estimate of the states of the design's model: the plant's, then the delay states, then
     *        the disturbance's.
     *
     * It is the window's last state after `update`, and the prediction after `predict`.
     */
    [[nodiscard]] constexpr const ColVec<NXE, T>& state() const { return x_hat_; }

    /**
     * @brief Returns the estimate of the model's states without the disturbance's, `state()`'s first entries.
     */
    constexpr ColVec<NXE - ND, T> state_estimate() const {
        ColVec<NXE - ND, T> x{};
        for (size_t i = 0; i < NXE - ND; ++i) {
            x(i) = x_hat_(i);
        }
        return x;
    }

    /** @brief Returns the estimate of the disturbance, the last ND entries of `state()`, with no entries without a disturbance model. */
    constexpr ColVec<ND, T> disturbance_estimate() const {
        ColVec<ND, T> d{};
        for (size_t i = 0; i < ND; ++i) {
            d(i) = x_hat_(NXE - ND + i);
        }
        return d;
    }

    /** @brief Returns the smoothed state `k` of the window, 0 the oldest and NH the current estimate. A larger index reads the current one. */
    constexpr ColVec<NXE, T> window_state(size_t k) const {
        const size_t   kk = (k <= NH) ? k : NH;
        ColVec<NXD, T> v = v_;
        if (kk < NH) {
            for (size_t i = 0; i < NXD; ++i) {
                v(i) = us[kk](NUT + i); // the input delay states over interval kk, as the window read them
            }
        }
        return absolute(assemble(window_part_of_z(kk), v, late_at(kk)));
    }

    /**
     * @brief Changes the limits on the listed states and on the disturbance, from the next step.
     *
     * The states' limits are in the order of the design's `StateLimits::states`, and keep the design's
     * softness. Those on the disturbance are hard.
     *
     * @param lim The new limits, a design::MHELimits: read `limits()`, change an end, and pass it back.
     * @return True when they are in force. False, with nothing changed, for an end that is NaN or ±Inf or a lower
     *         end above its upper one, and, on a `constexpr` design's `Law<kRes, T>`, for a limit on the
     *         disturbance where the design gave no DisturbanceLimits.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_limits(const Limits& lim) {
        if (!lim.state.valid() || !lim.disturbance.valid() || (NDC == 0 && detail::bounds_anything(lim.disturbance))) {
            return false;
        }
        art.limits.state = lim.state;
        if constexpr (NDC > 0) {
            art.limits.disturbance = lim.disturbance;
        }
        hold_limits();
        return true;
    }

    /** @brief Returns the operating point the estimator runs about: the plant's states, inputs, and outputs there. */
    [[nodiscard]] constexpr const design::OperatingPoint<NX, NU, NY, T>& operating_point() const
        requires Result::kPoint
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
        requires Result::kPoint
    [[nodiscard]] constexpr bool set_operating_point(const design::OperatingPoint<GX, GU, GY, U>& op) {
        static_assert((GX == 0 || GX == NX) && (GU == 0 || GU == NU) && (GY == 0 || GY == NY), "The point is the plant's: .x one entry per state, .u one per input, .y one per output.");
        static_assert(GY == NY, "The estimator reads the point's y (its readings are absolute about it): give .y, as linearize's point holds it.");
        design::OperatingPoint<NX, NU, NY, T> p{};
        if constexpr (GX > 0) {
            p.x = op.x.template as<T>();
        }
        if constexpr (GU > 0) {
            p.u = op.u.template as<T>();
        }
        if constexpr (GY == NY) {
            p.y = op.y.template as<T>();
        }
        if (!detail::point_finite(p)) {
            return false;
        }
        const HeldPoint      next = model_point(p);
        const ColVec<NXE, T> dx = point_.x - next.x;
        const ColVec<NUT, T> du = point_.u - next.u;
        const ColVec<NY, T>  dy = point_.y - next.y;
        for (size_t k = 0; k <= NH; ++k) {
            ys[k] += dy;
            for (size_t i = 0; i < NXW; ++i) {
                z((k * NXW) + i) += dx(model_index(i));
            }
        }
        for (size_t k = 0; k < NH; ++k) {
            for (size_t i = 0; i < NUT; ++i) {
                us[k](i) += du(i);
            }
            for (size_t i = 0; i < NXD; ++i) {
                us[k](NUT + i) += dx(NX + i);
            }
        }
        x_bar += window_part(dx);
        c_last_ += window_part(dx);
        for (size_t i = 0; i < NXD; ++i) {
            v_(i) += dx(NX + i);
        }
        for (size_t i = 0; i < NXR; ++i) {
            late_(i) += dx(kLate + i);
        }
        u_held_ += du;
        point_ = next;
        hold_limits();
        return true;
    }

    /** @brief Returns the limits in force: the design's, or those of the last `set_limits`. */
    [[nodiscard]] constexpr Limits limits() const {
        Limits out{.state = art.limits.state};
        if constexpr (NDC > 0) {
            out.disturbance = art.limits.disturbance;
        }
        return out;
    }

    /**
     * @brief Restarts the estimator from its start: the design's InitialEstimate, or else 0 (the point, about
     *        one), and forgets the window, the last input, and the statuses.
     *
     * A RecursiveArrival starts again from the design's steady-state covariance, as after construction.
     * `reset(x0)` restarts it elsewhere.
     */
    constexpr void reset() {
        restart();
        seed(start_estimate());
    }

    /** @brief Returns whether the last update gave an estimate (`ok`), or gave none and the prediction stands (`refused`). `last_qp_status()` says why. */
    constexpr UpdateStatus last_status() const { return last_status_; }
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
     * weight that is not finite or whose Hessian does not factor. See Arrival cost for what it then holds.
     */
    constexpr UpdateStatus last_arrival_status() const { return arrival_status_; }
    /** @brief Returns the covariance of the window's first state in the arrival cost: the steady-state one, or with a RecursiveArrival the propagated one. */
    constexpr Matrix<Result::nxw, Result::nxw, T> arrival_covariance() const { return detail::covariance_of_factor(S_); }
    /** @brief Returns the QP's solver, writable in place, with its settings and its warm start. */
    [[nodiscard]] constexpr auto& qp_solver() {
        if constexpr (kHoldsFactor) {
            return qp_;
        } else {
            return qp_.solver;
        }
    }

private:
    static constexpr bool kHoldsFactor = damp::is_same_v<Solver, WarmStartActiveSetSolver>;                            ///< The default solver runs on the window's own factor (detail::WindowFactor), any other factors H itself
    using QP = damp::conditional_t<kHoldsFactor, detail::WarmStart<NZ, NI, T>, detail::TickSolver<Solver, NZ, NI, T>>; ///< The update's QP on the solver policy, sized
    using HeldHessian = detail::maybe<!kHoldsFactor, Matrix<NZ, NZ, T>, detail::MheSlot::mhe_hessian>;

    /** @brief The operating point on the design's model: x_op with u_op in each input delay state, y_op in each late reading's, and 0 on d; u_op then 0 on a measured d; y_op; and the plant's own. */
    struct HeldPoint {
        ColVec<NXE, T>                        x{};      ///< x_op on the model
        ColVec<NUT, T>                        u{};      ///< [u_op; 0]
        ColVec<NY, T>                         y{};      ///< y_op
        design::OperatingPoint<NX, NU, NY, T> plant{};  ///< The plant's point, as the design or set_operating_point gave it
        HeldLimits                            limits{}; ///< The limits in force as the window reads them, less x_op: formed where the limits or the point are set (hold_limits)
    };
    using Point = detail::maybe<Result::kPoint, HeldPoint, detail::MheSlot::mhe_point>; ///< The operating point, where the design took one

    /** @brief The plant's point @p op on the design's model (filter_point, then 0 on d). */
    [[nodiscard]] static constexpr HeldPoint model_point(const design::OperatingPoint<NX, NU, NY, T>& op) {
        const auto on_model = detail::filter_point<NXE - ND, NUT, NID>(op);
        HeldPoint  p{};
        for (size_t i = 0; i < NXE - ND; ++i) {
            p.x(i) = on_model.x(i);
        }
        p.u = on_model.u;
        p.y = op.y;
        p.plant = op;
        return p;
    }

    /** @brief A state on the design's model from the window's deviation @p dx: absolute, the point's x added about one. */
    constexpr ColVec<NXE, T> absolute(const ColVec<NXE, T>& dx) const {
        if constexpr (Result::kPoint) {
            return ColVec<NXE, T>(dx + point_.x);
        } else {
            return dx;
        }
    }

    /**
     * @brief An absolute state @p x on the design's model as the window's deviation from the point,
     *        formed before the window's terms meet it (detail::formed): `(x − x_op) − ĉ` is free to
     *        become `x − (x_op + ĉ)` under -fassociative-math, which rounds ĉ at x_op's resolution.
     */
    constexpr ColVec<NXE, T> deviation(const ColVec<NXE, T>& x) const {
        if constexpr (Result::kPoint) {
            return detail::formed(ColVec<NXE, T>(x - point_.x));
        } else {
            return x;
        }
    }

    /** @brief An absolute input [u; d] as the window's deviation: u − u_op, formed first as deviation()'s, d as it is. */
    constexpr ColVec<NUT, T> input_deviation(const ColVec<NUT, T>& u) const {
        if constexpr (Result::kPoint) {
            return detail::formed(ColVec<NUT, T>(u - point_.u));
        } else {
            return u;
        }
    }

    /** @brief An absolute reading @p y as the window's deviation, y − y_op, formed first as deviation()'s. */
    constexpr ColVec<NY, T> reading_deviation(const ColVec<NY, T>& y) const {
        if constexpr (Result::kPoint) {
            return detail::formed(ColVec<NY, T>(y - point_.y));
        } else {
            return y;
        }
    }

    /** @brief The limits in force as the window reads them: less x_op on the listed states about a point (held: hold_limits), themselves without one. */
    [[nodiscard]] constexpr HeldLimits window_limits() const {
        if constexpr (Result::kPoint) {
            return point_.limits;
        } else {
            return art.limits;
        }
    }

    /**
     * @brief The limits in force into the window: its rows, and about a point the limits less x_op
     *        that the ticks clamp into, formed here, where the limits or the point are set
     *        (mhe_limits_about leaves an unbounded end unbounded, which no tick should test).
     */
    constexpr void hold_limits() {
        if constexpr (Result::kPoint) {
            point_.limits = detail::mhe_limits_about(art.limits, art.states, point_.x);
        }
        detail::mhe_box_bounds(art, window_limits(), empty_);
    }

    /** @brief The rows of the window's first state with a sample, new as the window grows, bounded as the state's after it: the same limits, scaled already. */
    constexpr void bound_first_state() {
        const auto take = [this](size_t row, size_t count) {
            for (size_t i = row; i < row + count; ++i) {
                art.b_bound.upper(i) = art.b_bound.upper(i + count);
                art.b_bound.lower(i) = art.b_bound.lower(i + count);
            }
        };
        take(empty_ * NXC, NXC);
        take(Result::NIB + (empty_ * NDC), NDC);
    }

    static constexpr size_t kLate = NX + (NID * NU); ///< The late readings' first state on the design's model

    /** @brief A window state's index on the design's model (detail::mhe_model_index). */
    [[nodiscard]] static constexpr size_t model_index(size_t c) { return detail::mhe_model_index<NX, NXD, Result::nxl, NXW, ND>(c); }

    /** @brief The window's part of a state on the design's model: the plant's, then the late readings'. */
    static constexpr ColVec<NXW, T> window_part(const ColVec<NXE, T>& x) {
        ColVec<NXW, T> c{};
        for (size_t i = 0; i < NXW; ++i) {
            c(i) = x(model_index(i));
        }
        return c;
    }

    /** @brief The state on the design's model from the window's part @p c, the input delay states @p v, and the late readings' @p late. */
    static constexpr ColVec<NXE, T> assemble(const ColVec<NXW, T>& c, const ColVec<NXD, T>& v, const ColVec<NXR, T>& late) {
        ColVec<NXE, T> x{};
        for (size_t i = 0; i < NXW; ++i) {
            x(model_index(i)) = c(i);
        }
        for (size_t i = 0; i < NXD; ++i) {
            x(NX + i) = v(i);
        }
        for (size_t i = 0; i < NXR; ++i) {
            x(kLate + i) = late(i);
        }
        return x;
    }

    /** @brief The reading of output @p i the window has of its state @p c: C's row. */
    [[nodiscard]] constexpr T read_of(const ColVec<NXW, T>& c, size_t i) const {
        T y{0};
        for (size_t j = 0; j < NXW; ++j) {
            y += art.C(i, j) * c(j);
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
        if constexpr (NXR > 0) {
            for (size_t m = 1; m <= NOD; ++m) {
                for (size_t i = 0; i < NY; ++i) {
                    const size_t at = k + art.part_period[i]; // m past the state it is of
                    const size_t arrival = at + art.reading_lag[i];
                    late(((m - 1) * NY) + i) = (at >= m) ? read_of(window_part_of_z(at - m), i) : ys[(arrival >= m) ? (arrival - m) : 0](i);
                }
            }
        }
        return late;
    }

    /** @brief The late readings' delay states a period on, the window's state then @p next: each shifted, the first the reading taken over the period. */
    constexpr ColVec<NXR, T> late_after(const ColVec<NXW, T>& next) const {
        ColVec<NXR, T> late{};
        if constexpr (NXR > 0) {
            for (size_t i = 0; i < NY; ++i) {
                late(i) = read_of((art.part_period[i] > 0) ? next : c_last_, i);
            }
            for (size_t i = NY; i < NXR; ++i) {
                late(i) = late_(i - NY);
            }
        }
        return late;
    }

    /** @brief The readings of window state @p k as they arrived: ys[k] on time, each late one reading_lag samples on, 0 for one still on its way (reads). */
    constexpr ColVec<NY, T> reading_of(size_t k) const {
        if constexpr (NOD == 0) {
            return ys[k];
        } else {
            ColVec<NY, T> y{};
            for (size_t i = 0; i < NY; ++i) {
                if (reads(k, i)) {
                    y(i) = ys[k + art.reading_lag[i]](i);
                }
            }
            return y;
        }
    }

    /** @brief Whether output @p i's reading of window state @p k has arrived. */
    [[nodiscard]] constexpr bool reads(size_t k, size_t i) const { return k + art.reading_lag[i] <= NH; }

    /** @brief The input delay states one period on: the applied u shifted in, d not (discretize's v(k−1) … v(k−N)). */
    static constexpr ColVec<NXD, T> shifted(const ColVec<NXD, T>& v, const ColVec<NUT, T>& u) {
        ColVec<NXD, T> out{};
        for (size_t i = 0; i < NXD; ++i) {
            out(i) = (i < NU) ? u(i) : v(i - NU);
        }
        return out;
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

    /** @brief The window's state one period after the last estimate, held to the hard limits: A ĉ + B [u; d; v]. */
    constexpr ColVec<NXW, T> predicted(const ColVec<NUW, T>& uw) const {
        ColVec<NXW, T> c = (art.A * c_last_) + (art.Ap_u * uw);
        if constexpr (NXC > 0 || NDC > 0) {
            clamp_hard(c, window_limits());
        }
        return c;
    }

    /** @brief Window state @p k of the last solve, the window's part. */
    constexpr ColVec<NXW, T> window_part_of_z(size_t k) const {
        ColVec<NXW, T> c{};
        for (size_t i = 0; i < NXW; ++i) {
            c(i) = z((k * NXW) + i);
        }
        return c;
    }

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
            arrival_step(reading_of(0), us[0]);
        }
        for (size_t k = 0; k < NH; ++k) {
            ys[k] = ys[k + 1];
        }
        ys[NH] = y;
        for (size_t k = 0; k + 1 < NH; ++k) {
            us[k] = us[k + 1];
        }
        us[NH - 1] = uw;
        if (growing) {
            --empty_; // the first state, its prior, and the weight of it stay, one place back
            bound_first_state();
            factors_ = refactor(Ma_, empty_);
        }
    }

    /**
     * @brief The first sample: its state is the window's one, its prior the seed taken over the
     *        period to it when an input was applied since the restart (predict), else the seed
     *        itself, as a KalmanFilter's first update has it
     *
     * The prior's covariance is P∞, what the steady-state filter gives a prediction, or the P₀ of
     * reset(x0, P0) taken over the same period, or P₀'s own weight where that one is refused. An input
     * that is not finite is refused, and the seed stands; last_arrival_status() reports both.
     */
    constexpr void start(const ColVec<NY, T>& y, const ColVec<NUW, T>& uw) {
        const bool moved = moved_ && mat::all_of(uw, [](T v) { return damp::isfinite(v); });
        x_bar = moved ? ColVec<NXW, T>((art.A * c_last_) + (art.Ap_u * uw)) : c_last_;
        arrival_status_ = (moved || !moved_) ? UpdateStatus::ok : UpdateStatus::refused;
        ys[NH] = y;
        empty_ = NH;
        hold_limits();
        if (given_ && moved) {
            detail::sqrt_time_update<detail::FactorShape::lower>(S_, art.A, art.process_factor);
            if (weigh_arrival(S_, NH)) {
                return; // H factored with the weight
            }
            arrival_status_ = UpdateStatus::refused;
        }
        factors_ = refactor(Ma_, NH);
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
        if (!art.recursive_arrival) {
            x_bar = reading ? ColVec<NXW, T>((art.Ap_x * x_bar) + (art.Ap_y * y0) + (art.Ap_u * u0)) : ColVec<NXW, T>((art.A * x_bar) + (art.Ap_u * u0));
            arrival_status_ = reading ? UpdateStatus::ok : UpdateStatus::refused;
            return;
        }
        bool taken = reading && detail::correct_estimate(x_bar, [this, &y0](ColVec<NXW, T>& xb) {
            return detail::sqrt_measurement_update(S_, xb, ColVec<NY, T>(y0 - (art.C * xb)), art.C, art.reading_factor, arrival_scale_);
        });
        x_bar = (art.A * x_bar) + (art.Ap_u * u0);
        detail::sqrt_time_update<detail::FactorShape::lower>(S_, art.A, art.process_factor);
        taken = weigh_arrival(S_, 0) && taken;
        arrival_status_ = taken ? UpdateStatus::ok : UpdateStatus::refused;
    }

    /**
     * @brief The arrival weight 2(S Sᵀ)⁻¹ of the factor @p S, into the gradient map and the block of
     *        H's factor for window state @p first, the first with a sample: false, and the weight in
     *        force kept, when it is not finite or H does not factor with it
     */
    [[nodiscard]] constexpr bool weigh_arrival(const Matrix<NXW, NXW, T>& S, size_t first) {
        for (size_t i = 0; i < NXW; ++i) {
            if (!damp::finite_positive(S(i, i))) {
                return false; // a direction of no variance: no weight
            }
        }
        T inv[NXW]; // 1/S(i, i), once each: finite, as the test above found S(i, i) finite and positive
        for (size_t i = 0; i < NXW; ++i) {
            inv[i] = T{1} / S(i, i);
        }
        Matrix<NXW, NXW, T> Si{detail::unfilled}; // S⁻¹, lower triangular: its strict upper triangle is neither written nor read
        for (size_t j = 0; j < NXW; ++j) {
            for (size_t i = j; i < NXW; ++i) {
                T s = (i == j) ? T{1} : T{0};
                for (size_t k = j; k < i; ++k) {
                    s -= S(i, k) * Si(k, j);
                }
                Si(i, j) = s * inv[i];
            }
        }
        Matrix<NXW, NXW, T> Ma{detail::unfilled}; // 2 S⁻ᵀ S⁻¹, exactly symmetric: every entry written
        for (size_t i = 0; i < NXW; ++i) {
            for (size_t j = 0; j <= i; ++j) {
                T s{0};
                for (size_t k = i; k < NXW; ++k) {
                    s += Si(k, i) * Si(k, j);
                }
                Ma(i, j) = T{2} * s;
                Ma(j, i) = Ma(i, j);
            }
        }
        if (!mat::all_of(Ma, [](T v) { return damp::isfinite(v); })) {
            return false;
        }
        if (!refactor(Ma, first)) {
            return false;
        }
        Ma_ = Ma;
        factors_ = true;
        return true;
    }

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
            qp_.prepare(detail::two_sided(art.A_con, art.b_bound));
        } else {
            H_ = art.hessian();
            qp_.prepare(H_, art.A_con);
        }
    }

    /**
     * @brief The window's QP, or NotPositiveDefinite without a solve while the Hessian of the samples
     *        it holds does not factor
     */
    [[nodiscard]] constexpr auto solve_window() {
        const auto solve = [this] {
            if constexpr (kHoldsFactor) {
                prepare();
                return qp_.solve(detail::WindowSolve<NXW, NH, NZ, T>{art.window, start_, empty_}, gradient(), detail::two_sided(art.A_con, art.b_bound), art.max_qp_iterations);
            } else {
                return qp_.solve(H_, gradient(), art.A_con, art.b_bound, art.max_qp_iterations);
            }
        };
        if (!factors_) {
            decltype(solve()) none{};
            none.status = QPStatus::NotPositiveDefinite;
            return none;
        }
        return solve();
    }

    /**
     * @brief H with the weight @p Ma on window state @p first, the first with a sample: the factor of
     *        that state's block, the one that changes (detail::WindowFactor), or for a solver that
     *        factors H itself H, that solver reset
     * @return false, nothing changed, if H does not factor (known before the solve only on the window's
     *         own factor): the updates then solve nothing until it does (solve_window)
     */
    [[nodiscard]] constexpr bool refactor(const Matrix<NXW, NXW, T>& Ma, size_t first) {
        if constexpr (kHoldsFactor) {
            auto start = detail::factor_hessian(Matrix<NXW, NXW, T>(Ma + art.window.information[first]));
            if (!start) {
                return false;
            }
            start_ = damp::move(*start);
        } else {
            H_ = detail::mhe_hessian(art, Ma, first);
            if constexpr (requires { qp_.solver.reset(); }) {
                qp_.solver.reset();
            }
        }
        return true;
    }

    /** @brief The QP gradient from the samples in the ring buffers and the prior of the first of them (the Hessian and the rows are constant; none on ε, nor on a state without a sample). */
    constexpr ColVec<NZ, T> gradient() const {
        ColVec<NZ, T> f{};
        for (size_t k = empty_; k <= NH; ++k) {
            const auto gy = art.M_cy * reading_of(k);
            for (size_t i = 0; i < NXW; ++i) {
                f((k * NXW) + i) -= gy(i);
            }
        }
        for (size_t k = empty_; k < NH; ++k) {
            const auto gu_next = art.M_qu * us[k];
            const auto gu_curr = art.M_aqu * us[k];
            for (size_t i = 0; i < NXW; ++i) {
                f((k * NXW) + i) += gu_curr(i);
                f(((k + 1) * NXW) + i) -= gu_next(i);
            }
        }
        const auto ga = Ma_ * x_bar;
        for (size_t i = 0; i < NXW; ++i) {
            f((empty_ * NXW) + i) -= ga(i);
        }
        return f;
    }

    /** @brief Hold the listed states of a window state @p c to their hard ends (softness 0), and d to its bounds, @p lim the limits as the window reads them (window_limits). */
    constexpr void clamp_hard(ColVec<NXW, T>& c, const HeldLimits& lim) const {
        for (size_t j = 0; j < NXC; ++j) {
            T& x = c(art.states[j]);
            if (art.softness.lower(j) == T{0}) {
                x = damp::max(x, lim.state.lower(j));
            }
            if (art.softness.upper(j) == T{0}) {
                x = damp::min(x, lim.state.upper(j));
            }
        }
        for (size_t i = 0; i < NDC; ++i) {
            T& d = c(NXW - ND + i);
            d = damp::min(damp::max(d, lim.disturbance.lower(i)), lim.disturbance.upper(i));
        }
    }

    /**
     * @brief Project the window onto its hard ends (softness 0, and d̂'s bounds), the part of the QP's
     *        feasible set a slack cannot widen: a solution leaves it by rounding on an active bound
     *        (−1e-17 for a bound of 0 when multiply-adds are fused), a dual iterate that ran out of
     *        iterations by more. A soft end holds for some ε, so the estimate is left as the QP gave it.
     */
    constexpr void hold_hard_limits() {
        const HeldLimits lim = window_limits();
        for (size_t k = 0; k <= NH; ++k) {
            ColVec<NXW, T> c = window_part_of_z(k);
            clamp_hard(c, lim);
            for (size_t i = 0; i < NXW; ++i) {
                z((k * NXW) + i) = c(i);
            }
        }
    }

    Result                              art{};
    QP                                  qp_{};    ///< The QP's solver, and the rows in the form it takes
    detail::HessianFactor<NXW, T>       start_{}; ///< The factor of the block of H of the window's first state with a sample (refactor)
    [[no_unique_address]] HeldHessian   H_{};     ///< H, for a solver that factors it itself
    damp::array<ColVec<NY, T>, NH + 1>  ys{};
    damp::array<ColVec<NUW, T>, NH>     us{};
    ColVec<NV, T>                       z{};
    ColVec<NXW, T>                      x_bar{};                        ///< The arrival prior, the a-priori mean of the window's first state
    ColVec<NXW, T>                      c_last_{};                      ///< The window's part of the estimate at the last update (or the seed)
    ColVec<NXD, T>                      v_{};                           ///< The input delay states at the last update: the inputs applied before it
    ColVec<NXR, T>                      late_{};                        ///< The late readings' delay states at the last update (or the seed)
    ColVec<NUT, T>                      u_held_{};                      ///< The input of the last predict, which the plant holds
    ColVec<NXE, T>                      x_hat_{};                       ///< What state() returns
    Matrix<Result::nxw, Result::nxw, T> Ma_{};                          ///< The arrival gradient map in force, 2P⁻¹
    Matrix<Result::nxw, Result::nxw, T> S_{};                           ///< The arrival covariance's factor, P = S Sᵀ (propagated with a RecursiveArrival)
    detail::ReadingNoiseScale<NY, T>    arrival_scale_{};               ///< The reciprocals of the reading factor's pivots, taken once: what the arrival's measurement update multiplies by
    UpdateStatus                        last_status_{UpdateStatus::ok}; ///< What the last update did
    QPStatus                            last_qp_status_{QPStatus::Success};
    size_t                              last_iterations_{0};
    T                                   last_slack_{0};
    UpdateStatus                        arrival_status_{UpdateStatus::ok}; ///< What the last arrival step did
    bool                                valid_{false};
    size_t                              empty_{NH + 1}; ///< Window states with no sample yet, the first ones: NH + 1 before the first update, 0 once the window is full
    bool                                factors_{true}; ///< The solver holds the factor of H on the samples the window holds (refactor)
    bool                                moved_{false};  ///< A predict since the restart
    bool                                given_{false};  ///< The seed has a covariance of its own, P₀ (reset(x0, P0))
    [[no_unique_address]] Point         point_{};       ///< The operating point the window's deviations are about (a design that took one)
};

/** @brief Deduce the runtime from its design, keeping its scalar and its point: MHE estimator{res.as<float>()}; for a float estimator. */
template<size_t NX, size_t NU, size_t NY, size_t NH, typename T, size_t NXC, size_t NID, size_t NOD, size_t NM, size_t ND, InputDelayStates Delay, Holds Parts, size_t NDC>
MHE(const design::MHEResult<NX, NU, NY, NH, T, NXC, NID, NOD, NM, ND, Delay, Parts, NDC>&) -> MHE<NX, NU, NY, NH, T, NXC, NID, NOD, NM, ND, Delay, WarmStartActiveSetSolver, Parts, NDC>;

/** @brief MHE estimator{res, AdmmSolver{}}: as MHE estimator{res}, with that solver policy, which it sizes. */
template<size_t NX, size_t NU, size_t NY, size_t NH, typename T, size_t NXC, size_t NID, size_t NOD, size_t NM, size_t ND, InputDelayStates Delay, Holds Parts, size_t NDC, typename Solver>
MHE(const design::MHEResult<NX, NU, NY, NH, T, NXC, NID, NOD, NM, ND, Delay, Parts, NDC>&, const Solver&) -> MHE<NX, NU, NY, NH, T, NXC, NID, NOD, NM, ND, Delay, Solver, Parts, NDC>;

namespace detail {

/** @brief The disturbance states a design's Law holds rows on: every one, or none where a `constexpr` design's DisturbanceLimits is left out or bounds nothing. */
template<const auto& Res>
[[nodiscard]] consteval size_t mhe_bounded_disturbances() {
    if constexpr (constant_design<Res>) {
        return bounds_anything(Res.limits.disturbance) ? design_t<Res>::nd : 0;
    } else {
        return design_t<Res>::nd;
    }
}

/**
 * @brief design::mhe deploys as MHE on every spelling: its QP data, its limits, its operating
 *        point, and its start are members, which set_limits and set_operating_point rewrite
 *
 * Its one structure is its limit on d̂: a `constexpr` design with a disturbance model and no
 * DisturbanceLimits gives a Law with no rows on d̂, whose set_limits refuses to add one. ::Dense,
 * and the Law of a design made at start-up, hold them.
 */
template<size_t NX, size_t NU, size_t NY, size_t NH, typename U, size_t NXC, size_t NID, size_t NOD, size_t NM, size_t ND, InputDelayStates Delay, Holds Parts>
struct law_family<design::MHEResult<NX, NU, NY, NH, U, NXC, NID, NOD, NM, ND, Delay, Parts, ND>> {
    /** @brief The design's MHE with rows on @p NDC disturbance states. */
    template<typename T, size_t NDC>
    using with = MHE<NX, NU, NY, NH, T, NXC, NID, NOD, NM, ND, Delay, WarmStartActiveSetSolver, Parts, NDC>;
    template<const auto& Res>
    static constexpr bool members = true; ///< Nothing of the design is folded
    template<const auto& Res, typename T>
    using dense = with<T, ND>; ///< The runtime, every limit's rows held
    template<const auto& Res, typename T>
    using tunable = with<T, mhe_bounded_disturbances<Res>()>; ///< The runtime on the rows the design has
};

} // namespace detail

} // namespace damp
