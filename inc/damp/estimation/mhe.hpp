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
 * Soft limits, as design::mpc's. A StateLimits is soft by default: one slack
 * @f$ \varepsilon \ge 0 @f$ relaxes every soft row, @f$ x_i / s_i \le \bar x_i / s_i + V_i \varepsilon @f$
 * with @f$ s_i @f$ the state's range (1 where an end is unbounded) and @f$ V_i @f$ the row's
 * ECR coefficient (StateLimits::lower_ecr, upper_ecr), at the cost
 * @f$ \rho_\varepsilon \varepsilon^2 @f$, @f$ \rho_\varepsilon = 10^5 @f$ (MPCCost::ecr_weight's
 * default). The residuals of J are in standard deviations of their noise, so a violation of
 * @f$ s_i V_i / 100 @f$ costs about as much as one reading 3σ off: a limit that holds against
 * noise but gives way to a run of readings that disagree with it (a sensor offset, a limit set
 * wrong). A coefficient
 * of 0 makes a row hard, and the estimate then never leaves it; a larger one lets it go more
 * readily (a violation v costs @f$ \rho_\varepsilon (v / (s_i V_i))^2 @f$).
 *
 * The QP is fixed-size and allocation-free (Hessian and constraint rows are
 * constant; only the gradient changes with data), solved by the warm-started
 * active-set solver — at steady state the active constraint set barely changes
 * between ticks, so solves are a few iterations. It carries rows for the listed states alone (and
 * for d̂ with a disturbance model, skipped until set_limits bounds it), and with neither none at
 * all: the solve is the unconstrained minimum. The arrival mean
 * is the a-priori prediction of the window start, advanced each tick by one Kalman step over the
 * sample leaving the window, @f$ \bar x \leftarrow A\bigl(\bar x + M(y_0 - C\bar x)\bigr) + B u_0 @f$
 * with the innovation gain M (the filtering prior of Rao et al.). Using the previous solve's
 * smoothed estimate instead would count the measurements still inside the window twice.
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
 * OutputDisturbance, PlantDisturbance or CustomDisturbance): each window state is [x; d], the
 * dynamics @f$ x_{k+1} = A x_k + B u_k + B_d d_k @f$, @f$ d_{k+1} = d_k @f$ read through
 * @f$ y_k = C x_k + C_d d_k @f$, and the walk of d weighted by the inverse of the disturbance
 * model's `.walk` as the plant's process noise is by Q's, so a reading the model of x
 * does not explain moves d̂ rather than x̂. Unconstrained, the estimate is design::kalman's filter
 * on [x; d] with the same options; MHELimits::disturbance bounds d̂ at run time, hard.
 *
 * Feedthrough is not supported (D = 0), matching the MPC. Bounds use the
 * `numeric_limits` sentinels (never infinity; -ffinite-math-only).
 *
 * @note Compare with MATLAB®'s nlmhe / nlmheMultistage restricted to the linear
 *       case, with mhestate's bounds as a hard StateLimits.
 * @see estimation/kalman.hpp for the unconstrained recursive equivalent,
 *      design/qp.hpp for the solver, controllers/mpc.hpp for the control-side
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
 * constexpr design::StateLimits level{.states = {0}, .lower = {0.0}, .lower_ecr = {0.0}};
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
#include "damp/controllers/detail/law_detail.hpp"
#include "damp/controllers/law.hpp"    // IWYU pragma: export
#include "damp/design/disturbance.hpp" // IWYU pragma: export
#include "damp/design/input_limits.hpp"
#include "damp/design/options.hpp"
#include "damp/design/plant_model.hpp"
#include "damp/design/qp.hpp"           // IWYU pragma: export
#include "damp/design/state_limits.hpp" // IWYU pragma: export
#include "damp/design/status.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/estimation/sqrt_covariance.hpp" // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/block.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/matrix_traits.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/toolbox/bounds.hpp" // IWYU pragma: export

namespace damp {

namespace design {

/**
 * @struct RecursiveArrival
 * @brief A moving-horizon estimator's arrival weight propagated each tick: a Kalman covariance
 *        step on the window's first state, in place of the steady-state P∞⁻¹.
 *
 * Without it the arrival weight is P∞⁻¹, the steady-state Kalman covariance's inverse, and the QP's
 * Hessian and its factor are constant. With it the runtime carries the arrival covariance P as its
 * lower-triangular factor S, P = S Sᵀ, from the design's P∞ or the P₀ of
 * MHE::reset(x0, P0), and as each sample leaves the window takes one Kalman step on it:
 * @f[
 *   P^+ = P - P C^\top (C P C^\top + R)^{-1} C P, \qquad P \leftarrow A P^+ A^\top + Q,
 * @f]
 * the measurement update with the departing reading y₀ (Carlson's, on S) and the time update with
 * u₀ (a Householder triangularization of [A S, Q½]), the arrival mean moved by the same gain. The
 * weight is then (S Sᵀ)⁻¹, and the first diagonal block of the Hessian with it, refactored on the
 * band of the window's block-tridiagonal Hessian: about 4·(NH + 1)·NX³ multiply-adds a tick for
 * NX window states, against 2·NX³ for the covariance step and nothing for the steady-state weight.
 * Every loop is bounded by the template sizes.
 *
 * On a linear model the recursion is the Riccati recursion of the Kalman filter, which reads no
 * data and converges to P∞ from any P₀: started at P∞ the estimator is the steady-state one, to
 * rounding. What it adds is a weight that is right while it has not converged: after
 * reset(x0, P0) with the uncertainty of a prior guess (at start-up, or after an event
 * that moved the state by an unknown amount), the readings take over the window at once where
 * P∞⁻¹ holds the guess as if it were known to P∞; and after a reading it refuses (not finite),
 * the covariance grows by a time update alone and the weight loosens with it.
 *
 * A step the covariance cannot take is refused and reported through MHE::last_arrival_status():
 * a departing reading that is not finite or that the update refuses (the prediction stands), an
 * input that is not finite (the arrival holds), or a weight that is not finite or whose Hessian
 * does not factor (the previous weight stays). The solver keeps its warm start through the
 * refactor; a solver policy without WarmStartActiveSetSolver::refactor() is reset and factors H on
 * its next call instead.
 *
 * `design::mhe<8>(tank, noise, design::RecursiveArrival{})`.
 *
 * @see "Constrained State Estimation for Nonlinear Discrete-Time Systems: Stability and Moving
 *      Horizon Approximations" (Rao, Rawlings & Mayne, 2003), IEEE TAC 48(2): the arrival cost and
 *      its approximation by the filter's covariance update
 * @see "Model Predictive Control: Theory, Computation, and Design" (Rawlings, Mayne & Diehl, 2017),
 *      §4.3: the prior weighting of moving horizon estimation and its filtering update
 * @see "Fast triangular formulation of the square root filter" (Carlson, 1973), AIAA Journal 11(9)
 */
struct RecursiveArrival {
    using option_kind = kind::ArrivalCost; ///< Its kind of design option
};

/**
 * @brief The limits an MHE takes at run time: the bounds on the states its design's StateLimits
 *        lists, in physical units and in the order of StateLimits::states, and with a disturbance
 *        model the bounds on the disturbance estimate d̂, in d's units. One left out is unbounded,
 *        and a field the estimator does not have is empty.
 *
 * The softness (ECR), the weights and the QP budget stay as designed. `auto l = mhe.limits();
 * l.state.lower(0) = …; mhe.set_limits(l);` moves one, as on an MPC (MPCLimits::state). A design's
 * result holds the limits its runtime starts with in the same struct (MHEResult::limits).
 *
 * @c disturbance means what StateFeedbackLimits::disturbance and MPCLimits::disturbance mean, the
 * most of a load the estimate takes, and is the runtime's alone (unbounded from the design), but
 * the window holds it as hard rows on d at every window state rather than clamping d̂ after the
 * update: the estimate of x is then the one that fits the readings with d̂ inside its bounds.
 *
 * @tparam NXC States with bounds (the design's StateLimits; 0: none, state empty)
 * @tparam ND  Disturbance states (the design's disturbance model; 0: none, disturbance empty)
 */
template<size_t NXC = 0, typename T = double, size_t ND = 0>
struct MHELimits {
    Bounds<NXC, T> state{};       ///< Bounds on the states the design's StateLimits lists
    Bounds<ND, T>  disturbance{}; ///< Bounds on the disturbance estimate d̂, in d's units (ND > 0): hard rows of the window

    /** @brief The limits in another scalar (an unbounded end stays one). */
    template<typename U>
    [[nodiscard]] constexpr MHELimits<NXC, U, ND> as() const {
        return {state.template as<U>(), disturbance.template as<U>()};
    }
};

/**
 * @struct MHEResult
 * @brief Window QP data produced by mhe(), consumed by damp::MHE
 *
 * The Hessian and constraint rows are constant; the runtime rebuilds only the
 * gradient from its measurement/input ring buffers each tick using the stored
 * weight maps, and set_limits rewrites the bound vector. The QP is over the window states and,
 * with a StateLimits, the slack ε of its soft rows. Use .as<float>() for embedded deployment
 * (bound sentinels convert safely); it refuses (singular) a Hessian that does not factor in float.
 *
 * The window is on the model the design is on: the plant, then the delay states of a late reading
 * (OutputDelay), then the disturbance states of a disturbance model, NXW = NX + NOD·NY + ND states
 * at each window sample, which it estimates. The delay states of an InputDelay, the inputs applied
 * over the last NID periods, are known: the runtime holds them and the window reads them as inputs
 * after u and the measured d, NUW = NU + NM + NID·NU in all, so they cost the QP nothing. An
 * InputDisturbance adds d to u on its way through them, so they are not known then: the window
 * estimates them after the plant's states (@p HoldsInputDelay false). MHE::state() is the model's
 * state, [x; v; late readings; d].
 *
 * @tparam NX  Plant states
 * @tparam NU  Plant inputs u
 * @tparam NH  Estimation horizon (the window holds NH + 1 states)
 * @tparam NXC States with bounds (the design's StateLimits; 0: none, no rows)
 * @tparam NID Input delay states per input (InputDelay<NID>; 0: none)
 * @tparam NOD Delay states per output of a late reading (OutputDelay<NOD>; 0: none)
 * @tparam NM  Measured-disturbance inputs after u (MeasuredDisturbance; 0: none)
 * @tparam ND  Disturbance states of the disturbance model, last in the window (0: none)
 * About an operating point (a linearization as the plant, or an OperatingPoint option) the window
 * is the deviation model's: the QP works in deviations from the point, its rows on the listed
 * states the StateLimits less x_op. The runtime takes absolute readings and inputs and reports an
 * absolute estimate, and limits stays absolute; operating_point holds the point.
 *
 * @tparam HoldsInputDelay The runtime holds the input delay states and the window reads them as
 *                         inputs; false when an InputDisturbance rides u through them and the
 *                         window estimates them
 * @tparam OP  Whether the design runs about an operating point (operating_point; false: none)
 */
template<
    size_t NX, size_t NU, size_t NY, size_t NH, typename T = double, size_t NXC = 0, size_t NID = 0, size_t NOD = 0, size_t NM = 0, size_t ND = 0,
    bool HoldsInputDelay = true, bool OP = false>
struct [[nodiscard]] MHEResult {
    /** @brief The design in another scalar: as<U>()'s type. */
    template<typename U>
    using as_t = MHEResult<NX, NU, NY, NH, U, NXC, NID, NOD, NM, ND, HoldsInputDelay, OP>;
    using Point = detail::maybe<OP, OperatingPoint<NX, NU, NY, T>, detail::OffSlot::mhe_point>; ///< The operating point, where the design took one

    using scalar = T;                                                ///< The scalar of its matrices
    static constexpr size_t nx = NX;                                 ///< Plant states
    static constexpr size_t nu = NU;                                 ///< Plant inputs u
    static constexpr size_t ny = NY;                                 ///< Outputs
    static constexpr size_t nh = NH;                                 ///< Estimation horizon
    static constexpr size_t nxc = NXC;                               ///< Bounded states
    static constexpr size_t nid = NID;                               ///< Input delay states per input
    static constexpr size_t nod = NOD;                               ///< Delay states per output of a late reading
    static constexpr size_t nm = NM;                                 ///< Measured-disturbance inputs
    static constexpr size_t nd = ND;                                 ///< Disturbance states, last in the window
    static constexpr bool   holds_input_delay = HoldsInputDelay;     ///< The runtime holds the input delay states (false: the window estimates them)
    static constexpr bool   kPoint = OP;                             ///< The design runs about an operating point
    static constexpr size_t nxd = HoldsInputDelay ? (NID * NU) : 0;  ///< Input delay states held by the runtime, the inputs applied over the last NID periods
    static constexpr size_t nxe = NX + (NID * NU) + (NOD * NY) + ND; ///< The model's states, [x; v; late readings; d]: what MHE::state() returns
    static constexpr size_t nxw = nxe - nxd;                         ///< States the window estimates at each sample: the model's but the held ones
    static constexpr size_t nut = NU + NM;                           ///< Inputs the runtime takes, [u; d]
    static constexpr size_t nuw = nut + nxd;                         ///< Inputs the window reads: u, d, then the input delay states held
    static constexpr size_t NV = nxw * (NH + 1);                     ///< Window states
    static constexpr size_t NS = (NXC > 0) ? 1 : 0;                  ///< Slack ε of the soft rows: one with a StateLimits, none without
    static constexpr size_t NZ = NV + NS;                            ///< QP decision variables: the window states, then ε
    static constexpr size_t NIB = 2 * NXC * (NH + 1);                ///< Box rows: the listed states' upper rows, then their lower ones, at every window state
    static constexpr size_t NDB = 2 * ND * (NH + 1);                 ///< Rows on d̂, hard: its upper rows, then its lower ones, at every window state
    static constexpr size_t NI = NIB + NDB + NS;                     ///< QP constraint rows: the box rows, the rows on d̂, then ε ≥ 0
    static_assert(HoldsInputDelay || (ND == NU && NID > 0), "Only an InputDisturbance on a delayed input puts the input delay states in the window.");

    Matrix<NZ, NZ, T>           H{};                                           ///< Window QP Hessian (positive definite), 2ρ_ε on ε
    Matrix<NI, NZ, T>           A_con{};                                       ///< Box rows on the scaled listed states, −V on ε, rows on d̂, then −ε ≤ 0
    ColVec<NI, T>               b_bound{};                                     ///< The scaled bounds, [upper…; −lower…; d̂'s upper…; −lower…; 0], sentinel rows disabled
    Matrix<nxw, nxw, T>         M_a{};                                         ///< 2·P∞⁻¹ (arrival gradient map)
    Matrix<nxw, NY, T>          M_cy{};                                        ///< 2·CᵀR⁻¹ (measurement gradient map)
    Matrix<nxw, nuw, T>         M_qu{};                                        ///< 2·Q⁻¹B (process gradient map, next state)
    Matrix<nxw, nuw, T>         M_aqu{};                                       ///< 2·AᵀQ⁻¹B (process gradient map, current state)
    Matrix<nxw, nxw, T>         Ap_x{};                                        ///< A(I − M C), M the innovation gain (arrival-prior update, prior term)
    Matrix<nxw, NY, T>          Ap_y{};                                        ///< A·M, the Kalman predictor gain (arrival-prior update, measurement term)
    Matrix<nxw, nuw, T>         Ap_u{};                                        ///< B, the window's input map (arrival-prior update, input term; predict)
    Matrix<nxw, nxw, T>         A{};                                           ///< The window's state update (predict, the recursive arrival's time update)
    Matrix<NY, nxw, T>          C{};                                           ///< The window's reading (the recursive arrival's measurement update)
    Matrix<nxw, nxw, T>         H_first{};                                     ///< 2(CᵀR⁻¹C + AᵀQ⁻¹A): H's first diagonal block without its arrival weight, H = H_first + M_a there
    Matrix<nxw, nxw, T>         arrival_factor{};                              ///< Lower-triangular factor of P∞ = S Sᵀ: the arrival covariance a RecursiveArrival starts from
    Matrix<nxw, nxw, T>         process_factor{};                              ///< Lower-triangular factor of the window's process covariance Q (the recursive arrival's time update)
    Matrix<NY, NY, T>           reading_factor{};                              ///< Lower-triangular factor of the window's reading covariance R (its measurement update)
    MHELimits<NXC, T, ND>       limits{};                                      ///< The limits in force: the design's (d̂ unbounded), or the last set_limits
    damp::array<size_t, NXC>    states{};                                      ///< The bounded states (StateLimits::states), the plant's
    ColVec<NXC, T>              lower_ecr = Matrix<NXC, 1, T>::constant(T{1}); ///< Softness of the limits.state.lower rows (0: hard)
    ColVec<NXC, T>              upper_ecr = Matrix<NXC, 1, T>::constant(T{1}); ///< Softness of the limits.state.upper rows (0: hard)
    ColVec<NXC, T>              scale_x{};                                     ///< Scale factors of the bounded states (their range, else 1)
    size_t                      max_qp_iterations{};                           ///< Per-tick QP iteration budget
    bool                        recursive_arrival{false};                      ///< The arrival weight is propagated each tick (RecursiveArrival), not held at P∞⁻¹
    bool                        success{false};                                ///< status == DesignStatus::ok
    DesignStatus                status{DesignStatus::not_converged};           ///< ok, or why the design failed
    [[no_unique_address]] Point operating_point{};                             ///< The point the model was linearized about (OP): the readings, the inputs, the estimate and the limits are absolute about it

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The design in another scalar; refused (singular) when H does not factor in it. The factors are converted, not refactored. */
    template<typename U>
    [[nodiscard]] constexpr as_t<U> as() const {
        as_t<U> out{
            .H = H.template as<U>(),
            .A_con = A_con.template as<U>(),
            .b_bound = detail::convert_bounds<U>(b_bound),
            .M_a = M_a.template as<U>(),
            .M_cy = M_cy.template as<U>(),
            .M_qu = M_qu.template as<U>(),
            .M_aqu = M_aqu.template as<U>(),
            .Ap_x = Ap_x.template as<U>(),
            .Ap_y = Ap_y.template as<U>(),
            .Ap_u = Ap_u.template as<U>(),
            .A = A.template as<U>(),
            .C = C.template as<U>(),
            .H_first = H_first.template as<U>(),
            .arrival_factor = arrival_factor.template as<U>(),
            .process_factor = process_factor.template as<U>(),
            .reading_factor = reading_factor.template as<U>(),
            .limits = limits.template as<U>(),
            .states = states,
            .lower_ecr = ColVec<NXC, U>{lower_ecr.template as<U>()},
            .upper_ecr = ColVec<NXC, U>{upper_ecr.template as<U>()},
            .scale_x = ColVec<NXC, U>{scale_x.template as<U>()},
            .max_qp_iterations = max_qp_iterations,
            .recursive_arrival = recursive_arrival,
            .success = success,
            .status = status,
        };
        if constexpr (OP) {
            out.operating_point = operating_point.template as<U>();
        }
        //! The design certified chol(H) in its own scalar. Noise on fewer channels than states
        //! weights the noise-free directions by 1/√ε_T, past 1/ε_U in condition for a float U,
        //! and every tick would fail with NotPositiveDefinite.
        if (out.success && !mat::cholesky(out.H)) {
            out.success = false;
            out.status = DesignStatus::singular;
        }
        return out;
    }
};

} // namespace design

namespace detail {

/**
 * @brief Write the box rows of the window QP's bound vector from @p lim with the design's scales:
 *        the listed states' upper rows, then their lower ones, then d̂'s (unscaled), at every window
 *        state. The design writes the first, set_limits each one after.
 */
template<size_t NX, size_t NU, size_t NY, size_t NH, typename T, size_t NXC, size_t NID, size_t NOD, size_t NM, size_t ND, bool HID, bool OP>
constexpr void mhe_box_bounds(design::MHEResult<NX, NU, NY, NH, T, NXC, NID, NOD, NM, ND, HID, OP>& art, const design::MHELimits<NXC, T, ND>& lim) {
    constexpr size_t lower_rows = NXC * (NH + 1);
    constexpr size_t d_rows = design::MHEResult<NX, NU, NY, NH, T, NXC, NID, NOD, NM, ND, HID, OP>::NIB; // d̂'s upper rows, then its lower ones
    for (size_t k = 0; k <= NH; ++k) {
        for (size_t j = 0; j < NXC; ++j) {
            const T s = art.scale_x(j);
            art.b_bound((k * NXC) + j) = scaled_bound(lim.state.upper(j), s);
            art.b_bound(lower_rows + (k * NXC) + j) = scaled_bound(-lim.state.lower(j), s);
        }
        for (size_t i = 0; i < ND; ++i) {
            art.b_bound(d_rows + (k * ND) + i) = lim.disturbance.upper(i);
            art.b_bound(d_rows + (ND * (NH + 1)) + (k * ND) + i) = -lim.disturbance.lower(i);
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
 *        (noise on fewer channels than states, a late reading's delay states that hold no noise of
 *        their own). The design takes its noise so, and MHE::reset(x0, P0) its P₀.
 */
template<size_t N, typename T>
[[nodiscard]] constexpr Matrix<N, N, T> window_covariance(const Matrix<N, N, T>& W) {
    T w_max{0};
    for (size_t i = 0; i < N; ++i) {
        w_max = damp::max(w_max, damp::abs(W(i, i)));
    }
    return W + (Matrix<N, N, T>::identity() * (damp::sqrt(eps<T>()) * w_max));
}

/**
 * @brief The Cholesky factor of an MHE's window Hessian into @p L, every entry written: block
 *        tridiagonal in NB blocks of N window states, then the slack, which nothing couples to.
 *
 * mat::cholesky()'s recursion and pivot test on the band alone: L is block lower bidiagonal, the
 * entries outside the band exactly zero, so the dense recursion's terms there vanish and skipping
 * them gives the same factor. About 4·NB·N³ multiply-adds against (NB·N)³/3 for the dense one:
 * what a RecursiveArrival's refactor costs a tick.
 *
 * @return false if a pivot does not exceed the rounding of its terms or is not finite (H not
 *         positive definite): L is then partly written
 */
template<size_t N, size_t NB, size_t NZ, typename T>
[[nodiscard]] constexpr bool mhe_factor(const Matrix<NZ, NZ, T>& H, Matrix<NZ, NZ, T>& L) {
    constexpr size_t NV = N * NB;
    static_assert(NZ >= NV && NZ <= NV + 1, "The window states, then at most one slack.");
    const auto first = [](size_t i) -> size_t { // the band's first column in row i: the block before its own, the slack's own
        if (i >= NV) {
            return i;
        }
        return (i < N) ? 0 : (((i / N) - 1) * N);
    };
    for (size_t i = 0; i < NZ; ++i) {
        const size_t fi = first(i);
        for (size_t j = 0; j < fi; ++j) {
            L(i, j) = T{0};
        }
        for (size_t j = fi; j <= i; ++j) {
            const size_t k0 = damp::max(fi, first(j));
            T            sum = H(i, j);
            for (size_t k = k0; k < j; ++k) {
                sum -= L(i, k) * L(j, k);
            }
            if (i != j) {
                L(i, j) = sum / L(j, j);
                continue;
            }
            T mag = damp::abs(H(i, i)); // the size of the terms that formed the pivot, as mat::cholesky
            for (size_t k = fi; k < i; ++k) {
                mag += L(i, k) * L(i, k);
            }
            if (!damp::isfinite(sum) || !(sum > T{16} * static_cast<T>(i + 1) * eps<T>() * mag)) {
                return false;
            }
            L(i, i) = damp::sqrt(sum);
        }
        for (size_t j = i + 1; j < NZ; ++j) {
            L(i, j) = T{0};
        }
    }
    return true;
}

} // namespace detail

namespace design {

namespace detail {

using ::damp::detail::mhe_box_bounds;
using ::damp::detail::mhe_limits_about;
using ::damp::detail::window_covariance;

/** @brief The options design::mhe takes after the noise: limits, a QP budget, the delays, a disturbance model, a measured disturbance, the arrival's recursion, an operating point. */
using mhe_options = option_set<kind::StateLimits, kind::QPIterations, kind::InputDelay, kind::OutputDelay, kind::Disturbance, kind::MeasuredDisturbance, kind::ArrivalCost, kind::OperatingPoint>;

/** @brief The slack penalty ρ_ε of an MHE's soft rows: 10⁵, MPCCost::ecr_weight's default. */
template<typename T>
inline constexpr T mhe_ecr_weight = static_cast<T>(1.0e5);

/** @brief The listed states of a design::mhe call, their limits and the softness of their rows: none without a StateLimits. */
template<size_t NXC, typename T>
struct MHEStateSet {
    MHELimits<NXC, T>        limits{};                                      ///< Their bounds (StateLimits::lower, upper)
    damp::array<size_t, NXC> states{};                                      ///< The bounded states (StateLimits::states)
    ColVec<NXC, T>           lower_ecr = Matrix<NXC, 1, T>::constant(T{1}); ///< Softness of the lower rows
    ColVec<NXC, T>           upper_ecr = Matrix<NXC, 1, T>::constant(T{1}); ///< Softness of the upper rows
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
        out.lower_ecr = ColVec<NXC, T>{limits.lower_ecr.template as<T>()};
        out.upper_ecr = ColVec<NXC, T>{limits.upper_ecr.template as<T>()};
    } else {
        (static_cast<void>(opts), ...);
    }
    return out;
}

/** @brief The QP budget among `opts`: QPIterations::budget, else 10·(NZ + NI), the window QP's variables and rows. */
template<typename Result, typename... Opts>
[[nodiscard]] constexpr size_t mhe_budget_of(const Opts&... opts) {
    return option<kind::QPIterations>(QPIterations{10 * (Result::NZ + Result::NI)}, opts...).budget;
}

/** @brief The listed states are the plant's, each once, inside a box (invalid_parameter), and their softness finite and ≥ 0 (bad_weights); else ok. */
template<size_t NX, size_t NXC, typename T>
[[nodiscard]] constexpr DesignStatus mhe_limits_status(const MHEStateSet<NXC, T>& set) {
    if (!indices_valid<NX>(set.states) || !set.limits.state.valid()) {
        return DesignStatus::invalid_parameter; // an index past the plant's states (a delay state's too) or listed twice, or a NaN, infinite or inverted end
    }
    const auto softness = [](T v) { return damp::isfinite(v) && v >= T{0}; };
    if (!mat::all_of(set.lower_ecr, softness) || !mat::all_of(set.upper_ecr, softness)) {
        return DesignStatus::bad_weights; // as design::mpc's ECR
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
};

/**
 * @brief The window of a model of NXE states whose @p NXD input delay states start at @p NXP (the
 *        plant's states): those columns of A become inputs after u and the measured channel @p Bm,
 *        and the rest, the plant, a late reading's delay states, then a disturbance model's d, are
 *        the window's.
 *
 * An input delay state holds a command already sent, with no noise and nothing that moves it but
 * the next command, so the window reads it rather than estimating it; its rows of A, B and the noise
 * are dropped, and the reading has none on it (C's columns there are the plant's D, zero for MHE).
 * With @p NXD = 0 (an InputDisturbance adds d to u on its way through them) the window is the model.
 */
template<size_t NXP, size_t NXD, size_t NXE, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t NM>
[[nodiscard]] constexpr MHEWindow<NXE - NXD, NU + NM + NXD, NY, T> mhe_window_of(
    const StateSpace<NXE, NU, NY, T, NW, NV>& model,
    const KalmanNoise<NW, NV, T>&             noise,
    const Matrix<NXE, NM, T>&                 Bm
) {
    constexpr size_t                     NXW = NXE - NXD;
    const Matrix<NXE, NXE, T>            Wq = model.G * noise.Q * model.G.t();
    MHEWindow<NXW, NU + NM + NXD, NY, T> out{.measurement = model.H * noise.R * model.H.t(), .Ts = model.Ts};
    const auto                           at = [](size_t c) { return (c < NXP) ? c : (c + NXD); }; // a window state's index in the model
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
 * @brief The constant window Hessian (×2 for the ½zᵀHz convention): block tridiagonal in the window
 *        states, 2ρ_ε on the slack. The first block is H_first + M_a, its arrival weight added
 *        last, as a RecursiveArrival's runtime adds its own.
 */
template<typename Result, size_t NXW, size_t NY, typename T>
constexpr void mhe_hessian(Result& art, const Matrix<NXW, NXW, T>& A, const Matrix<NY, NXW, T>& C, const Matrix<NXW, NXW, T>& Wq, const Matrix<NY, NY, T>& Wr) {
    constexpr size_t          NH = Result::nh;
    const Matrix<NXW, NXW, T> AtWqA = A.transpose() * (Wq * A);
    const Matrix<NXW, NXW, T> AtWq = A.transpose() * Wq;
    const Matrix<NXW, NXW, T> CtWrC = C.transpose() * (Wr * C);
    art.H_first = T{2} * Matrix<NXW, NXW, T>(CtWrC + AtWqA);
    for (size_t k = 0; k <= NH; ++k) {
        if (k == 0) {
            art.H.template block<NXW, NXW>(0, 0) = art.H_first + art.M_a;
        } else {
            Matrix<NXW, NXW, T> diag = CtWrC;
            if (k < NH) {
                diag += AtWqA;
            }
            diag += Wq;
            art.H.template block<NXW, NXW>(k * NXW, k * NXW) = T{2} * diag;
        }
        if (k < NH) {
            art.H.template block<NXW, NXW>(k * NXW, (k + 1) * NXW) = T{-2} * AtWq;
            art.H.template block<NXW, NXW>((k + 1) * NXW, k * NXW) = T{-2} * AtWq.transpose();
        }
    }
    if constexpr (Result::NS > 0) {
        art.H(Result::NV, Result::NV) = T{2} * mhe_ecr_weight<T>;
    }
}

/**
 * @brief The rows of the window QP, at every window state: on the listed states, scaled by their
 *        range, x_i/s_i ≤ upper/s_i + V⁺ε and −x_i/s_i ≤ −lower/s_i + V⁻ε; on a disturbance model's
 *        d, hard, d_i ≤ upper and −d_i ≤ −lower; then −ε ≤ 0. None without a StateLimits or a
 *        disturbance model, and the rows on d̂ unbounded (skipped) until set_limits bounds them.
 */
template<typename Result>
constexpr void mhe_rows(Result& art) {
    using T = Result::scalar;
    constexpr size_t NXC = Result::nxc;
    constexpr size_t ND = Result::nd;
    constexpr size_t NH = Result::nh;
    if constexpr (NXC > 0) {
        constexpr size_t lower_rows = NXC * (NH + 1);
        for (size_t j = 0; j < NXC; ++j) {
            art.scale_x(j) = scale_from_range(art.limits.state.lower(j), art.limits.state.upper(j));
        }
        for (size_t k = 0; k <= NH; ++k) {
            for (size_t j = 0; j < NXC; ++j) {
                const size_t col = (k * Result::nxw) + art.states[j];
                const size_t hi = (k * NXC) + j;
                art.A_con(hi, col) = T{1} / art.scale_x(j);
                art.A_con(lower_rows + hi, col) = T{-1} / art.scale_x(j);
                art.A_con(hi, Result::NV) = -art.upper_ecr(j);
                art.A_con(lower_rows + hi, Result::NV) = -art.lower_ecr(j);
            }
        }
        art.A_con(Result::NIB + Result::NDB, Result::NV) = T{-1};
        art.b_bound(Result::NIB + Result::NDB) = T{0};
    }
    for (size_t k = 0; k <= NH; ++k) {
        for (size_t i = 0; i < ND; ++i) {
            const size_t col = (k * Result::nxw) + (Result::nxw - ND) + i; // d, last in the window state
            const size_t hi = Result::NIB + (k * ND) + i;
            art.A_con(hi, col) = T{1};
            art.A_con(hi + (ND * (NH + 1)), col) = T{-1};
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

    // Gradient maps for the runtime.
    art.M_a = T{2} * *Wa;
    art.M_cy = T{2} * (w.C.transpose() * *Wr);
    art.M_qu = T{2} * (*Wq * w.B);
    art.M_aqu = T{2} * (w.A.transpose() * (*Wq * w.B));
    mhe_hessian(art, w.A, w.C, *Wq, *Wr);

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

    if (!mat::cholesky(art.H)) {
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
 * @param feedthrough_free The plant has no feedthrough, D = 0 (a delayed model holds the plant's D
 *                         in its C on the input delay states)
 */
template<typename Result, size_t NXE, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t NM, size_t NXC>
[[nodiscard]] constexpr Result mhe_on_model(
    const StateSpace<NXE, NU, NY, T, NW, NV>& model,
    const KalmanNoise<NW, NV, T>&             noise,
    const damp::optional<Matrix<NXE, NM, T>>& Bm,
    bool                                      feedthrough_free,
    const MHEStateSet<NXC, T>&                set,
    size_t                                    budget,
    bool                                      recursive
) {
    static_assert(Result::nh >= 1, "The estimation window must cover at least two states.");
    static_assert(NXE == Result::nxe && NM == Result::nm && NU == Result::nu, "The model is the design's: the plant, its delay states, then d.");
    Result art{};
    art.limits.state = set.limits.state; // d̂ unbounded: the runtime's limit
    art.states = set.states;
    art.lower_ecr = set.lower_ecr;
    art.upper_ecr = set.upper_ecr;
    art.max_qp_iterations = budget;
    art.recursive_arrival = recursive;

    if (!damp::finite_positive(model.Ts)) {
        return set_status(art, DesignStatus::invalid_sample_time); // a discrete plant here; a continuous one takes mhe(plant, Ts, …)
    }
    if (!finite_filter_model(model, noise.Q, noise.R)) {
        return set_status(art, DesignStatus::bad_weights);
    }
    if (const auto st = mhe_limits_status<Result::nx>(set); st != DesignStatus::ok) {
        return set_status(art, st);
    }
    if (art.max_qp_iterations == 0) {
        return set_status(art, DesignStatus::invalid_parameter); // QPIterations{0}: not one active-set step, as design::mpc
    }
    if (!feedthrough_free || !mat::all_of(model.D, [](T v) { return v == T{0}; })) {
        return set_status(art, DesignStatus::bad_weights); // feedthrough unsupported
    }
    if (!Bm) {
        return set_status(art, DesignStatus::bad_weights); // a non-finite B_d
    }
    return mhe_window(art, mhe_window_of<Result::nx, Result::nxd>(model, noise, *Bm));
}

/**
 * @brief Whether the runtime of design::mhe with @p Opts holds the input delay states: always but
 *        when an InputDisturbance adds d to u on its way through them, which the window estimates.
 */
template<typename... Opts>
inline constexpr bool mhe_holds_input_delay = !(instance_of<option_t<kind::Disturbance, detail::Absent, Opts...>, InputDisturbance> && (input_delay_states<option_t<kind::InputDelay, NoDelay, Opts...>> > 0));

/** @brief The result of design::mhe<NH> on a plant of NX states, NU inputs, NY outputs and NW columns of G (0: none named), with @p Opts, about an operating point where @p OP. */
template<size_t NX, size_t NU, size_t NY, size_t NW, size_t NH, typename T, bool OP, typename... Opts>
using mhe_result_t = MHEResult<
    NX, NU, NY, NH, T, listed_by<kind::StateLimits, Opts...>, input_delay_states<option_t<kind::InputDelay, NoDelay, Opts...>>,
    output_delay_states<PlantDelays<NoDelay, option_t<kind::OutputDelay, NoDelay, Opts...>>>, option_t<kind::MeasuredDisturbance, MeasuredDisturbance<NX, 0, T>, Opts...>::inputs,
    disturbance_states_in<NX, NU, NY, NW, Opts...>, mhe_holds_input_delay<Opts...>, OP>;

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
[[nodiscard]] constexpr mhe_result_t<NX, NU, NY, NW, NH, T, has_point<Point>, Opts...> mhe_with(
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
    using Result = mhe_result_t<NX, NU, NY, NW, NH, T, has_point<Point>, Opts...>;
    using Measured = option_t<kind::MeasuredDisturbance, MeasuredDisturbance<NX, 0, T>, Opts...>;
    constexpr bool kModelFits = check_delays<D, Opts...>() && check_disturbance<NX, NU, NY, T, NW, NV, true, Opts...>()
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
            return refused<Result>(m.status); // a bad plant or Ts, a non-finite entry, a delay discretize refuses, an overflow or an augment not detectable
        }
        const auto Bm = on_disturbance_model<Result::nd>(measured_channel<D>(sys, Ts, measured, delay));
        if constexpr (has_point<Point>) {
            MHEStateSet<Result::nxc, T> about = set;
            about.limits = mhe_limits_about(set.limits, set.states, point.x); // the window's rows on deviations, as a design by hand on them
            Result out = mhe_on_model<Result>(m.sys, m.noise, Bm, no_feedthrough, about, budget, kRecursive);
            out.limits.state = set.limits.state; // absolute, as the runtime reads and sets them
            out.operating_point = point;
            return (out.success && !point_finite(point)) ? refused<Result>(DesignStatus::invalid_parameter) : out;
        } else {
            static_cast<void>(point);
            return mhe_on_model<Result>(m.sys, m.noise, Bm, no_feedthrough, set, budget, kRecursive);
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
 * @brief The moving-horizon estimator on a discrete plant: a window QP over the last NH + 1
 *        states, with Q per step.
 *
 * Moving horizon estimation, the estimation counterpart of MPC: instead of the Kalman filter's
 * recursive update, each tick solves a weighted least-squares problem over the last NH + 1 window
 * states, subject to the limits a StateLimits sets on the states it lists. Relative to a Kalman
 * filter it can enforce limits on the estimate (a level, a pressure or a state of charge that is
 * never negative); unconstrained, the window's end agrees with the steady-state Kalman filter's
 * estimate on the same noise. Use it when those limits matter, and keep the Kalman filter when
 * they do not. The result runs on MHE, `MHE estimator{res}`, its QP fixed-size and allocation-free,
 * solved each tick by the warm-started active-set solver.
 *
 * This form takes a discrete plant (Ts > 0), with Q per step. It builds the constant window
 * Hessian (block tridiagonal from the dynamics and measurement weights), the rows on the listed
 * states, and the gradient maps. The plant and the noise are positional, the noise spelled and
 * sized to the plant: `mhe<4>(tank, KalmanNoise{.Q = 1e-4, .R = 1e-3})`; bare braces do not
 * compile. The rest trails as options. A KalmanNoise among them does not compile, with a message
 * of its own: the noise is given once, after the plant. Feedthrough is not supported (D = 0),
 * matching the MPC.
 *
 * The plant is a StateSpace or a linearization, design::linearize's result, which carries its
 * operating point (an OperatingPoint option names one for a StateSpace). About a point the window
 * is the deviation model's and its QP works in deviations from the point, its rows the StateLimits
 * less x_op; the estimator takes absolute readings and inputs and reports an absolute estimate, and
 * its limits stay absolute (MHE). A disturbance model's d has no point: d̂ estimates what the model
 * about the point leaves. A linearization that failed is refused with its own status.
 *
 * Q is the trust in the model (smaller = dynamics enforced harder); R the trust in the
 * sensor — the same covariances a Kalman filter design uses, and a good design reuses exactly
 * those numbers.
 *
 * @code
 * // A level estimator that never reports a negative level (a hard lower end), its QP capped at 20 iterations a tick:
 * constexpr design::StateLimits level{.states = {0}, .lower = {0.0}, .lower_ecr = {0.0}};
 * constexpr auto res = design::mhe<8>(tank, design::KalmanNoise{.Q = Q, .R = R}, level, design::QPIterations{20});
 * static constinit MHE estimator{res.as<float>()}; // a failed design does not compile
 * // each tick: x_hat = estimator.step(y, u_previous);
 * // or, low latency: estimator.update(y); u = law.step(estimator.state()); write(u); estimator.predict(u); // state() is the estimate, absolute about an operating point, as a law on the measured state takes it
 * @endcode
 *
 * @tparam NH Estimation horizon (window covers NH+1 states / measurements; ≥ 1, else it does not compile)
 * @param plant The plant (D = 0), a StateSpace or a linearization that carries its operating point, G and H carrying the noise: discrete, or continuous with `Ts`.
 * @param noise KalmanNoise{.Q, .R} sized to the plant: Q the process covariance per step, or with `Ts` its density, NW × NW; R the covariance of each sample's readings, NV × NV; both positive semidefinite.
 * @param opts The options, in any order, at most one of each kind.
 * @return The design, an @ref MHEResult, the window QP's data: deploy it with `MHE estimator{res}`.
 *
 * @par Options
 * - `StateLimits`: rows on every state of the estimation window: a level, a pressure or a state of
 *   charge the estimate must respect. The states it lists are the plant's, never d, bounded at
 *   every window state, soft by default (`.lower_ecr = {0.0}` for a hard lower end, which the
 *   estimate then never leaves). The slack's weight is 10⁵, MPCCost::ecr_weight's default,
 *   against a window cost whose residuals are counted in standard deviations of their noise: a
 *   violation of sᵢ·Vᵢ/100, sᵢ the state's range and Vᵢ the row's ECR, costs about as much as one
 *   reading 3σ off, so a soft limit holds against noise but gives way to a run of readings that
 *   disagree with it (a sensor offset, a limit set wrong). Without one the QP has no rows on the
 *   states. MHE::set_limits() moves the bounds at run time (MHELimits::state, in the order of
 *   states).
 * - `QPIterations`: left out, the budget is 10·(NZ + NI), MHEResult's QP variables and rows: the
 *   window states, its StateLimits' rows and their slack.
 * - `InputDisturbance`, `OutputDisturbance`, `PlantDisturbance`, `CustomDisturbance`: offset-free.
 *   The model is design::kalman's, through the same checks and with the same messages, and the
 *   window is on the model design::kalman's filter is on: ND disturbance states after the plant's,
 *   d(k+1) = d(k) + w(k), entering the state through B_d and the readings through C_d, the model
 *   [A, B_d; 0, I], read through [C, C_d], each window state holding [x; d]. The walk is required,
 *   per step here: a model without one does not compile, and one that is not positive definite is
 *   refused with bad_weights. The window weights
 *   a move of d by the walk's inverse, as it does the plant's process noise, and the arrival weight
 *   is the inverse of P∞ on [x; d]: unconstrained, the estimate is that filter's, d̂ included, and
 *   an offset the plant's model does not explain goes to d̂ rather than to x̂. The augment must be
 *   detectable (ND ≤ NY, else it does not compile). The window carries rows on d̂ at every window
 *   state, hard and unbounded from the design, which MHE::set_limits() bounds
 *   (MHELimits::disturbance): the most of a load the estimate takes, as an LQG's or an MPC's with
 *   a disturbance model, and the estimate of x the one that fits the readings with d̂ inside them.
 * - `MeasuredDisturbance`: a disturbance read each tick, a known input after u, its B_d per step on
 *   this form. The window's model's B is [B, B_d], and its noise is unchanged; the runtime takes
 *   step(y, [u; d]). Beside a disturbance model, d̂ estimates only the part of a load that is not
 *   measured.
 * - `OperatingPoint`: the point a StateSpace plant was linearized about, its fields left out filled
 *   (x and u zero, y the model's C·x + D·u there). The window's rows are the StateLimits less x_op,
 *   and the estimator works in absolute units about it, each input delay state at u_op and each
 *   late reading's at y_op. Beside a linearization, which carries its own point, it does not
 *   compile.
 *
 * @par Errors
 * - `invalid_sample_time`: a plant that is not discrete; a continuous one takes mhe(plant, Ts, …).
 * - `bad_weights`: an entry of the model, the noise or a measured channel that is not finite; a
 *   feedthrough D ≠ 0; a zero covariance; a StateLimits ECR that is negative or not finite; a
 *   disturbance model's walk that is not positive definite.
 * - `invalid_parameter`: a StateLimits index past the plant's states or listed twice, an end that
 *   is NaN or ±Inf, or a lower end above its upper one; a QPIterations{0}; an operating point with
 *   an entry that is not finite.
 * - `not_detectable`: a disturbance augment the readings do not detect: NX + ND exceeds the rank
 *   of [A − I, B_d; C, C_d].
 * - `singular`: P∞ or the window Hessian is not positive definite.
 * - `not_converged`: the arrival filter's DARE does not converge. The arrival filter is
 *   design::kalman's, and its other refusals come through as they are.
 * - `not_at_rest`: a linearization as the plant whose point is not an equilibrium of its model
 *   (LinearizationResult::drift): the window's deviation model would rest at x_op under u_op,
 *   where the model moves.
 *
 * @par Algorithm
 * Each tick minimizes, over the NH + 1 window states x₀ … x_NH, the cost
 * @f[
 *   J = \lVert x_0 - \bar x \rVert^2_{P^{-1}}
 *     + \sum_{k=0}^{NH-1} \lVert x_{k+1} - A x_k - B u_k \rVert^2_{Q^{-1}}
 *     + \sum_{k=0}^{NH} \lVert y_k - C x_k \rVert^2_{R^{-1}}
 *     + \rho_\varepsilon \varepsilon^2 ,
 * @f]
 * @f$\rho_\varepsilon@f$ the weight of the soft rows' slack.
 * The dynamics residuals are the process noises, the measurement residuals the sensor noises, and
 * the arrival term anchors the window start to the prior mean @f$ \bar x @f$ with the covariance
 * P of that prior as its weight: by default the steady-state Kalman covariance on the same two
 * covariances, so the unconstrained estimator agrees with that Kalman filter. The noise enters
 * through the plant's G and H, as in design::kalman: the window weights are the inverses of
 * @f$ G Q G^\top + \delta_q I @f$ and @f$ H R H^\top + \delta_r I @f$, each
 * @f$ \delta = \sqrt{\varepsilon}\, \max_i W_{ii} @f$ of its own matrix. G Q Gᵀ is singular
 * whenever the noise drives fewer channels than states (a G with fewer columns than rows, or
 * the delay states of a model with its delay built in, which get no noise); δ keeps the window
 * solvable.
 *
 * The arrival mean is the a-priori prediction of the window start, advanced each tick by one
 * Kalman step over the sample leaving the window,
 * @f$ \bar x \leftarrow A\bigl(\bar x + M(y_0 - C\bar x)\bigr) + B u_0 @f$ with the innovation
 * gain M (the filtering prior of Rao et al.). Using the previous solve's smoothed estimate instead
 * would count the measurements still inside the window twice.
 *
 * A soft row is relaxed by one slack @f$ \varepsilon \ge 0 @f$ shared by every soft row,
 * @f$ x_i / s_i \le \bar x_i / s_i + V_i \varepsilon @f$, with @f$ s_i @f$ the state's range (1
 * where an end is unbounded) and @f$ V_i @f$ the row's ECR coefficient; a violation v costs
 * @f$ \rho_\varepsilon (v / (s_i V_i))^2 @f$. The Hessian and the constraint rows are constant and
 * only the gradient changes with data, so at steady state, where the active set barely changes
 * between ticks, a solve takes a few iterations.
 *
 * @note Compare with MATLAB®'s nlmhe / nlmheMultistage restricted to the linear
 *       case, with mhestate's bounds as a hard StateLimits.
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
 * @brief The moving-horizon estimator for a continuous plant sampled at Ts: the window on its ZOH
 *        model, with its delays.
 *
 * design::mhe(discretize(plant, Ts), …)'s window, the options as there, with the noise read as
 * design::kalman(plant, Ts, …) reads it: the process noise is a power spectral density, the
 * intensity of the white noise in ẋ = Ax + Bu + Gw, discretized exactly over the period (Van
 * Loan, discretize_process_noise), so the same density means the same at any rate; the
 * measurement noise is the variance of one reading, with no Ts scaling. The unconstrained window
 * then agrees with design::kalman(plant, Ts, KalmanNoise{…})'s filter.
 *
 * The delays are design::kalman's, and the window is on the model its filter is on,
 * discretize(plant, Ts) with an InputDelay, an OutputDelay or both, with the same noise
 * (sampled_filter_model), so the unconstrained window agrees with design::kalman(plant, Ts, noise,
 * the same delays)'s filter, delay states and all. The options are the discrete form's otherwise,
 * B_d continuous, and the errors are the discrete form's past the discretization.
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
 * @tparam NH Estimation horizon (window covers NH+1 states / measurements; ≥ 1, else it does not compile)
 * @param plant The plant (D = 0), a StateSpace or a linearization that carries its operating point, G and H carrying the noise: discrete, or continuous with `Ts`.
 * @param Ts The window's sample period, finite and positive [s]
 * @param noise KalmanNoise{.Q, .R} sized to the plant: Q the process covariance per step, or with `Ts` its density, NW × NW; R the covariance of each sample's readings, NV × NV; both positive semidefinite.
 * @param opts The options, in any order, at most one of each kind.
 * @return The design, an @ref MHEResult on the sampled model: deploy it with `MHE estimator{res}`.
 *
 * @par Options
 * - `InputDelay`: the delay states v(k−1) … v(k−N) hold the inputs applied over the last N
 *   periods, known exactly. The runtime holds them, shifting in the input of each predict, and
 *   the window reads them as inputs rather than estimating them: the QP is the size of the plant's,
 *   its conditioning the plant's, and a float deployment holds as without the delay.
 * - `OutputDelay`: each reading arrives θ late (one θ, or a ColVec of one per output). The window
 *   estimates M delay states per output after the plant's, the readings already taken, and
 *   update(y) takes the reading as it arrives: the estimate is the current state. A delay state
 *   that loads a reading taken at a sample instant, or loads the delay state before it, holds no
 *   noise of its own, so the window weights its shift by the inverse of its δ, as it does any
 *   direction without noise, and the Hessian's condition grows to about 1/√ε of the design's
 *   scalar. A delay of a whole sample or more has one: designed in double, as<float>() refuses it
 *   (singular). OutputDelay<1>{θ} with θ < Ts holds the noise of the part of the period before
 *   the reading, and deploys in float.
 * - `MeasuredDisturbance`: on the sampled form B_d is continuous, ZOH'd with the plant, none on
 *   the input's delay states, and on a late reading's what the plant moved under it until the
 *   reading was taken: a known input after u.
 * - `InputDisturbance`, `OutputDisturbance`, `PlantDisturbance`, `CustomDisturbance`: the model is
 *   design::kalman(plant, Ts, …)'s: B_d continuous (a CustomDisturbance's) ZOH'd with the plant,
 *   the model's `walk` the density of d's walk, and the noise, on [x; d], one period of
 *   ẋ = Ax + B_d d + Gw, ḋ = w_d (Van Loan, cross terms included). On a late reading, d reaches it
 *   as it was when the reading was taken. An InputDisturbance adds d to u, which the model carries
 *   through the input's delay states, so with an InputDelay they hold u + d and are not known: the
 *   window estimates them, after the plant's states (MHEResult::holds_input_delay false), and as a
 *   late reading's shift they hold no noise of their own, so such a design does not deploy in
 *   float. A load on the plant itself, CustomDisturbance{.Bd = plant.B} or PlantDisturbance,
 *   leaves them held, the QP the size of the plant's.
 * - `StateLimits`: it indexes the plant's states only, and bounds them at every window state: the
 *   delay states are commands already sent or readings already taken, not states with physical
 *   limits, and an index past the plant's states is refused (invalid_parameter) as without a delay.
 *
 * @par Errors
 * - `invalid_sample_time`: @p plant is already discrete, or @p Ts is not finite and positive.
 * - `invalid_parameter`: a delay discretize refuses: negative, not finite or longer than its delay
 *   states hold.
 *
 * @see "Computing Integrals Involving the Matrix Exponential" (Van Loan, 1978), IEEE TAC 23(3)
 */
template<size_t NH, PlantModel P, typename Noise = detail::Unspelled, typename... Opts>
[[nodiscard]] constexpr auto mhe(const P& plant, damp::type_identity_t<detail::plant_scalar_t<P>> Ts, const Noise& noise = Noise{}, const Opts&... opts) {
    return detail::mhe_spec_of<detail::Domain::sampled, NH>(plant, Ts, noise, opts...);
}

} // namespace design

/**
 * @brief Runtime moving-horizon estimator (fixed per-tick iteration budget)
 *
 * The tick of the recursive filters: predict(u) takes the input applied now, held over the coming
 * period, and update(y) the reading at its end. update slides the window by one sample (the
 * reading, and the input of the last predict), rebuilds the QP gradient from its ring buffers,
 * solves under the iteration budget and holds the constrained estimate of the current state;
 * step(y, u) is predict(u) then update(y), u the input applied over the previous interval. On
 * the low-latency tick the order is update(y) → control → write → back_calculate → predict(u).
 * One predict and one update per sample: an update without a predict slides the window with the
 * input of the last one, the plant still holding it, and a second predict replaces the input the
 * next update takes.
 *
 * The first update primes the whole window with the first sample, so there is no warm-up branch
 * — early estimates simply assume the system was at rest at the first measurement. Seed
 * the prior with reset(x0) beforehand when a better one is available.
 *
 * state() is the estimate on the design's model, [x; v; late readings; d]: after update the
 * window's last state, after predict its prediction A x̂ + B u, as KalmanFilter's. A QP that gives
 * no estimate (last_status() neither Success nor MaxIterations: infeasible, degenerate, a reading
 * that is not finite) leaves the prediction standing, and the window moves on with it as its last
 * state. The delay states of an InputDelay are the inputs applied, which predict shifts in (the
 * window's to estimate when an InputDisturbance adds d to them); a late reading's are estimated in
 * the window. The smoothed window states are available via window_state() — index 0 is the oldest,
 * NH the current estimate. limits() and set_limits() read and move the bounds on the listed states
 * and on d̂ at run time (design::MHELimits), and last_slack() reports how far the last solve
 * relaxed the soft ones. After each update the window is projected onto its hard ends (an ECR of
 * 0, and d̂'s bounds), which rounding on an active bound, or a solve cut short by the iteration
 * budget, can leave by a little; a soft end is left as the QP gave it.
 *
 * With a disturbance model the window estimates d with x: state() holds both, state_estimate()
 * reads the model's states without d and disturbance_estimate() reads d̂, as on FixedGainObserver.
 * The estimate is absolute, as KalmanFilter's on [x; d]: there is no target anchor, which a law
 * holds (the FixedGainObserver of an LQG or MPC with a disturbance model).
 *
 * The arrival step, the Kalman step on the sample leaving the window, refuses a departing input
 * that is not finite (the arrival holds) and a reading that is not finite (the prediction stands),
 * so a reading dropped as NaN costs the NH + 1 ticks it spends in the window (each QP NonFinite,
 * the estimate the prediction) and nothing after. With a RecursiveArrival it also propagates the
 * arrival covariance and the weight with it (design::RecursiveArrival). last_arrival_status() says
 * whether the last step was taken.
 *
 * @tparam NX     Plant states
 * @tparam NU     Plant inputs u; step() and predict() take [u; d], NU + NM
 * @tparam NXC    States with bounds (the design's StateLimits; 0: none, no rows)
 * @tparam NID    Input delay states per input (InputDelay<NID>; 0: none)
 * @tparam NOD    Delay states per output of a late reading (OutputDelay<NOD>; 0: none)
 * @tparam NM     Measured-disturbance inputs after u (0: none)
 * @tparam ND     Disturbance states of the design's disturbance model, last in the estimate (0: none)
 * About an operating point (a design on a linearization, or with an OperatingPoint option) the
 * window works in deviations from it and everything the estimator takes or reports is absolute:
 * predict and step take the absolute input, update the absolute reading, and state(),
 * state_estimate(), window_state() and reset(x0) are absolute, the point on the model
 * (u_op in each input delay state, y_op in each late reading's, none on d) added. limits() and
 * set_limits() are absolute, the window's rows the limits less x_op. The estimate starts at the
 * point, and returns there after reset(). set_operating_point(op) moves the point and keeps the
 * window's data where they are, absolute. The point is a member, as the QP's data are; a design
 * without a point has none.
 *
 * The window never holds an absolute value: each reading, input and seed comes to it less the
 * point, the difference formed first (detail::formed), so a term of the window's own size is not
 * rounded at the point's resolution, under -ffast-math either. The point is added once, to what
 * the estimator reports. The limits less the point are formed where the limits or the point are
 * set, not on a tick.
 *
 * @tparam HoldsInputDelay The input delay states are held, not estimated (false: an InputDisturbance rides them)
 * @tparam Solver The QP solver (default: the warm-started active set of the design's QP)
 * @tparam OP     Whether the design runs about an operating point (false: none)
 *
 * @see design::mhe, KalmanFilter for the unconstrained equivalent
 */
template<
    size_t NX, size_t NU, size_t NY, size_t NH, typename T = float, size_t NXC = 0, size_t NID = 0, size_t NOD = 0, size_t NM = 0, size_t ND = 0,
    bool HoldsInputDelay = true,
    typename Solver = design::WarmStartActiveSetSolver<
        design::MHEResult<NX, NU, NY, NH, T, NXC, NID, NOD, NM, ND, HoldsInputDelay>::NZ, design::MHEResult<NX, NU, NY, NH, T, NXC, NID, NOD, NM, ND, HoldsInputDelay>::NI, T>,
    bool OP = false>
    requires damp::is_floating_point_v<T>
class MHE {
public:
    using Result = design::MHEResult<NX, NU, NY, NH, T, NXC, NID, NOD, NM, ND, HoldsInputDelay, OP>; ///< The design it runs
    using Limits = design::MHELimits<NXC, T, ND>;                                                    ///< What limits() returns and set_limits() takes
    static constexpr size_t NV = Result::NV;                                                         ///< Window states
    static constexpr size_t NZ = Result::NZ;                                                         ///< QP decision variables
    static constexpr size_t NI = Result::NI;                                                         ///< QP constraint rows
    static constexpr size_t NXE = Result::nxe;                                                       ///< The estimate's states: the plant, the input delay states, the late readings, d
    static constexpr size_t NUT = Result::nut;                                                       ///< The input predict() and step() take, [u; d]
    static constexpr size_t NXW = Result::nxw;                                                       ///< States the window estimates at each sample: the plant's, the input delay states when not held, the late readings', d
    static constexpr size_t NXD = Result::nxd;                                                       ///< Input delay states, which the estimator holds
    static constexpr size_t NUW = Result::nuw;                                                       ///< Inputs the window reads, [u; d; v]

    constexpr MHE() = default;
    /**
     * @brief From design::mhe. A failed design does not compile when constant-evaluated; at run
     *        time valid() is false and step() holds the last estimate, skipping the QP (last_status() Refused).
     */
    constexpr MHE(const Result& result) // NOLINT(google-explicit-constructor): assign-from-design
        : art(result), Ma_(result.M_a), S_(result.arrival_factor), arrival_scale_(detail::reading_noise_scale(result.reading_factor)), valid_(result.success) {
        if (!result.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(result.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
        if (art.recursive_arrival) {
            first_block(Ma_); // H's first block as the runtime forms it, so reset() restores it bit for bit
        }
        if constexpr (OP) {
            point_ = model_point(result.operating_point);
            point_.limits = detail::mhe_limits_about(art.limits, art.states, point_.x);
            x_hat_ = absolute(ColVec<NXE, T>{}); // the estimate starts at the point: the deviation window's 0
        }
        if (valid_) {
            detail::prepare_tick_qp(qp_solver_, art.H, art.A_con); // the solver's caches where the estimator is built, not on its first tick
        }
    }

    /**
     * @brief Restart at @p x0, on the design's model: reset(), then the arrival-state prior and the
     *        estimate seeded with it, the input delay states the inputs applied before it. Absolute
     *        about an operating point.
     *
     * The window is forgotten, as every estimator's reset(x0) forgets what it held: readings taken
     * before a restart say nothing about a state set by hand.
     */
    constexpr void reset(const ColVec<NXE, T>& x0) {
        reset();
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
        x_hat_ = x0;
    }

    /** @brief Forget the window, the estimate, the held input and the statuses: reset() without the arrival's weight. */
    constexpr void forget_window() {
        primed = false;
        z = ColVec<NV, T>{};
        x_bar = ColVec<NXW, T>{};
        c_last_ = ColVec<NXW, T>{};
        v_ = ColVec<NXD, T>{};
        u_held_ = ColVec<NUT, T>{};
        x_hat_ = absolute(ColVec<NXE, T>{}); // the point, about one
        last_status_ = design::QPStatus::Success;
        last_iterations_ = 0;
        last_slack_ = T{0};
        arrival_status_ = UpdateStatus::ok;
    }

public:
    /**
     * @brief Restart at @p x0 with the arrival prior's covariance @p P0 as well, on the design's
     *        model: the weight of a RecursiveArrival, from which it propagates (call before the
     *        first step, or after an event that moved the state by an amount @p P0 describes)
     *
     * P₀'s block on the window's states is taken as the design takes its noise, P₀ + δ I with
     * δ = √ε·max diag(P₀), and factored; the input delay states the runtime holds are the inputs
     * applied, known exactly, and their rows and columns are not read.
     *
     * @return false, and nothing changed, on a steady-state arrival (no RecursiveArrival: its weight
     *         is P∞⁻¹), on an estimator that is not valid(), or when that block is not positive
     *         definite or not finite, or the Hessian does not factor with its inverse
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
        if (!S || !weigh_arrival(*S)) {
            return false;
        }
        forget_window(); // the arrival's weight is P0's now, not the design's
        S_ = *S;
        seed(x0);
        return true;
    }

    /** @brief true if constructed from a successful design::mhe result */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /**
     * @brief Time update with the input applied now, held over the coming period: state() becomes
     *        the prediction A x̂ + B u, the input delay states shifted, and the next update slides
     *        the window with @p u. An estimator that is not valid() changes nothing.
     *
     * @param u The input [u; d] (with a measured disturbance, d after u; absolute about an operating point)
     */
    constexpr void predict(const ColVec<NUT, T>& u) {
        if (!valid_) {
            return;
        }
        u_held_ = input_deviation(u);
        x_hat_ = absolute(assemble(predicted(window_input(u_held_)), shifted(v_, u_held_)));
    }

    /**
     * @brief Measurement update: slide the window with @p y and the input of the last predict,
     *        and solve for the current state
     *
     * last_status() says what it did: Success, or MaxIterations (the minimizer on the last active
     * set, held to the hard limits), when the QP gave the estimate; another status when it gave
     * none, the prediction then standing; Refused, nothing else changed, on an estimator that is
     * not valid().
     *
     * @param y Measurement taken now (the reading as it arrives, with an OutputDelay; absolute about an operating point)
     */
    constexpr void update(const ColVec<NY, T>& y) {
        if (!valid_) {
            last_status_ = design::QPStatus::Refused; // no design to run: changes nothing
            return;
        }
        const ColVec<NUW, T> uw = window_input(u_held_);
        slide(reading_deviation(y), uw);
        v_ = shifted(v_, u_held_);
        const auto qp = detail::solve_tick_qp(qp_solver_, art.H, gradient(), art.A_con, art.b_bound, art.max_qp_iterations);
        last_status_ = qp.status;
        last_iterations_ = qp.iterations;
        const bool solved = (qp.status == design::QPStatus::Success) || (qp.status == design::QPStatus::MaxIterations);
        if (solved) {
            for (size_t v = 0; v < NV; ++v) {
                z(v) = qp.x(v);
            }
            if constexpr (NXC > 0) {
                last_slack_ = qp.x(NV);
            }
        } else {
            // Only here is the prediction read: A ĉ + B [u; d; v] from the last estimate, which
            // neither the slide nor the solve has moved.
            const ColVec<NXW, T> prediction = predicted(uw);
            for (size_t v = 0; v + NXW < NV; ++v) {
                z(v) = z(v + NXW); // the window moves on, the prediction its last state
            }
            for (size_t i = 0; i < NXW; ++i) {
                z(NV - NXW + i) = prediction(i);
            }
        }
        if constexpr (NXC > 0 || ND > 0) {
            hold_hard_limits();
        }
        c_last_ = window_part_of_z(NH);
        x_hat_ = absolute(assemble(c_last_, v_));
    }

    /**
     * @brief One tick: predict(u), then update(y)
     *
     * @param y  Measurement taken now
     * @param u  Input [u; d] applied over the previous interval (drove the plant to now)
     * @return Constrained estimate of the current state, on the design's model
     */
    constexpr const ColVec<NXE, T>& step(const ColVec<NY, T>& y, const ColVec<NUT, T>& u) {
        predict(u);
        update(y);
        return x_hat_;
    }

    /** @brief The estimate on the design's model, [x; v; late readings; d]: the window's last state after update, the prediction after predict; absolute about an operating point. */
    [[nodiscard]] constexpr const ColVec<NXE, T>& state() const { return x_hat_; }

    /**
     * @brief The estimate of the model's states without d, [x; v; late readings]: state()'s first
     *        NXE − ND entries, the whole of it without a disturbance model, as
     *        FixedGainObserver::state_estimate(); d̂ is disturbance_estimate()
     *
     * Like state(), the window's last state after update and the prediction after predict.
     */
    [[nodiscard]] constexpr ColVec<NXE - ND, T> state_estimate() const {
        ColVec<NXE - ND, T> x{};
        for (size_t i = 0; i < NXE - ND; ++i) {
            x(i) = x_hat_(i);
        }
        return x;
    }

    /** @brief The disturbance estimate d̂, the last ND entries of state(), as FixedGainObserver::disturbance_estimate(); no entries without a disturbance model. */
    [[nodiscard]] constexpr ColVec<ND, T> disturbance_estimate() const {
        ColVec<ND, T> d{};
        for (size_t i = 0; i < ND; ++i) {
            d(i) = x_hat_(NXE - ND + i);
        }
        return d;
    }

    /** @brief Smoothed window state k on the design's model (0 = oldest, NH = current); absolute about an operating point */
    [[nodiscard]] constexpr ColVec<NXE, T> window_state(size_t k) const {
        const size_t   kk = (k <= NH) ? k : NH;
        ColVec<NXD, T> v = v_;
        if (kk < NH) {
            for (size_t i = 0; i < NXD; ++i) {
                v(i) = us[kk](NUT + i); // the input delay states over interval kk, as the window read them
            }
        }
        return absolute(assemble(window_part_of_z(kk), v));
    }

    /**
     * @brief Move the bounds on the listed states (design::MHELimits::state, in the order of the
     *        design's StateLimits::states) and on d̂ (MHELimits::disturbance, hard)
     *
     * The QP keeps its Hessian, constraint rows, scaling and softness; the bound vector takes the
     * new limits from the next step, about an operating point less x_op. Refused (false, limits
     * unchanged) when an end is NaN or ±Inf or a lower end is above its upper one.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_limits(const Limits& lim) {
        if (!lim.state.valid() || !lim.disturbance.valid()) {
            return false;
        }
        art.limits = lim;
        hold_limits();
        return true;
    }

    /** @brief The operating point the estimator runs about, the plant's. */
    [[nodiscard]] constexpr const design::OperatingPoint<NX, NU, NY, T>& operating_point() const
        requires OP
    {
        return point_.plant;
    }

    /**
     * @brief Move the operating point to @p op, the plant's (any scalar): the readings and inputs
     *        the estimator takes from then on are about it, and the estimate, the window and the
     *        limits stay where they are, absolute
     *
     * @p op is the point the design took, the plant's x, u and y, as design::linearize and
     * design::trim hold it and operating_point() returns it. The estimator places it on its own
     * model: u_op in each input delay state, y_op in each late reading's, and nothing on d
     * (detail::filter_point). .x or .u left out is 0; the estimator reads the point's y, its
     * readings' offset, so a point without .y does not compile, and neither does a .x or a .u of
     * another size than the plant's.
     *
     * Each stored deviation moves by the point's change, so the window's readings, inputs and
     * states keep their absolute values, and the QP's rows become the limits less the new x_op
     * (hold_limits): limits() reads the same box. The window's model is the deviation model the
     * design linearized; a point far from the one it was designed at reads that model there.
     *
     * Refused (false, nothing changed) for an entry that is not finite. Absent on a design without
     * a point.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<size_t GX, size_t GU, size_t GY, typename U>
        requires OP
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
        u_held_ += du;
        point_ = next;
        hold_limits();
        return true;
    }

    /** @brief The limits in force (the design's, or the last set_limits). */
    [[nodiscard]] constexpr const Limits& limits() const { return art.limits; }

    /** @brief Forget the window, the estimate, the held input and the statuses; a RecursiveArrival starts again from the design's P∞. */
    constexpr void reset() {
        forget_window();
        if (art.recursive_arrival) {
            S_ = art.arrival_factor;
            Ma_ = art.M_a;
            first_block(Ma_);
            (void)refactor(); // the design's H, which factored
        }
    }

    /** @brief The status of the last QP solve, or Refused for a reading handed to an estimator that is not valid(). */
    [[nodiscard]] constexpr design::QPStatus last_status() const { return last_status_; }
    /** @brief The iterations of the last QP solve. */
    [[nodiscard]] constexpr size_t last_iterations() const { return last_iterations_; }
    /** @brief Soft-limit slack ε from the last solve: 0 when no soft limit was relaxed (and always without a StateLimits). */
    [[nodiscard]] constexpr T last_slack() const { return last_slack_; }
    /**
     * @brief What the last arrival step did with the sample that left the window: taken, or refused
     *        (an input or a reading not finite, a reading the covariance update refuses, a weight
     *        that is not finite or whose Hessian does not factor), the arrival then holding what it
     *        could (see the class description)
     */
    [[nodiscard]] constexpr UpdateStatus last_arrival_status() const { return arrival_status_; }
    /** @brief The arrival covariance P of the window's first state, P = S Sᵀ (S its factor): P∞ for a steady-state arrival, the propagated one with a RecursiveArrival. */
    [[nodiscard]] constexpr Matrix<Result::nxw, Result::nxw, T> arrival_covariance() const { return detail::covariance_of_factor(S_); }
    /** @brief Access the solver policy (stateful solvers expose warm-start caches here) */
    [[nodiscard]] constexpr Solver& qp_solver() { return qp_solver_; }

private:
    /** @brief The operating point on the design's model: x_op with u_op in each input delay state, y_op in each late reading's and 0 on d; u_op then 0 on a measured d; y_op; and the plant's own. */
    struct HeldPoint {
        ColVec<NXE, T>                        x{};      ///< x_op on the model
        ColVec<NUT, T>                        u{};      ///< [u_op; 0]
        ColVec<NY, T>                         y{};      ///< y_op
        design::OperatingPoint<NX, NU, NY, T> plant{};  ///< The plant's point, as the design or set_operating_point gave it
        Limits                                limits{}; ///< The limits in force as the window reads them, less x_op: formed where the limits or the point are set (hold_limits)
    };
    using Point = detail::maybe<OP, HeldPoint, detail::OffSlot::mhe_point>; ///< The operating point, where the design took one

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
    [[nodiscard]] constexpr ColVec<NXE, T> absolute(const ColVec<NXE, T>& dx) const {
        if constexpr (OP) {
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
    [[nodiscard]] constexpr ColVec<NXE, T> deviation(const ColVec<NXE, T>& x) const {
        if constexpr (OP) {
            return detail::formed(ColVec<NXE, T>(x - point_.x));
        } else {
            return x;
        }
    }

    /** @brief An absolute input [u; d] as the window's deviation: u − u_op, formed first as deviation()'s, d as it is. */
    [[nodiscard]] constexpr ColVec<NUT, T> input_deviation(const ColVec<NUT, T>& u) const {
        if constexpr (OP) {
            return detail::formed(ColVec<NUT, T>(u - point_.u));
        } else {
            return u;
        }
    }

    /** @brief An absolute reading @p y as the window's deviation, y − y_op, formed first as deviation()'s. */
    [[nodiscard]] constexpr ColVec<NY, T> reading_deviation(const ColVec<NY, T>& y) const {
        if constexpr (OP) {
            return detail::formed(ColVec<NY, T>(y - point_.y));
        } else {
            return y;
        }
    }

    /** @brief The limits in force as the window reads them: less x_op on the listed states about a point (held: hold_limits), themselves without one. */
    [[nodiscard]] constexpr Limits window_limits() const {
        if constexpr (OP) {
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
        if constexpr (OP) {
            point_.limits = detail::mhe_limits_about(art.limits, art.states, point_.x);
        }
        detail::mhe_box_bounds(art, window_limits());
    }

    /** @brief A window state's index on the design's model: the plant's, then past the input delay states. */
    [[nodiscard]] static constexpr size_t model_index(size_t c) { return (c < NX) ? c : (c + NXD); }

    /** @brief The window's part of a state on the design's model: the plant's, then the late readings'. */
    [[nodiscard]] static constexpr ColVec<NXW, T> window_part(const ColVec<NXE, T>& x) {
        ColVec<NXW, T> c{};
        for (size_t i = 0; i < NXW; ++i) {
            c(i) = x(model_index(i));
        }
        return c;
    }

    /** @brief The state on the design's model from the window's part @p c and the input delay states @p v. */
    [[nodiscard]] static constexpr ColVec<NXE, T> assemble(const ColVec<NXW, T>& c, const ColVec<NXD, T>& v) {
        ColVec<NXE, T> x{};
        for (size_t i = 0; i < NXW; ++i) {
            x(model_index(i)) = c(i);
        }
        for (size_t i = 0; i < NXD; ++i) {
            x(NX + i) = v(i);
        }
        return x;
    }

    /** @brief The input delay states one period on: the applied u shifted in, d not (discretize's v(k−1) … v(k−N)). */
    [[nodiscard]] static constexpr ColVec<NXD, T> shifted(const ColVec<NXD, T>& v, const ColVec<NUT, T>& u) {
        ColVec<NXD, T> out{};
        for (size_t i = 0; i < NXD; ++i) {
            out(i) = (i < NU) ? u(i) : v(i - NU);
        }
        return out;
    }

    /** @brief The inputs the window reads over the coming period: [u; d], then the input delay states now. */
    [[nodiscard]] constexpr ColVec<NUW, T> window_input(const ColVec<NUT, T>& u) const {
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
    [[nodiscard]] constexpr ColVec<NXW, T> predicted(const ColVec<NUW, T>& uw) const {
        ColVec<NXW, T> c = (art.A * c_last_) + (art.Ap_u * uw);
        if constexpr (NXC > 0 || ND > 0) {
            clamp_hard(c, window_limits());
        }
        return c;
    }

    /** @brief Window state @p k of the last solve, the window's part. */
    [[nodiscard]] constexpr ColVec<NXW, T> window_part_of_z(size_t k) const {
        ColVec<NXW, T> c{};
        for (size_t i = 0; i < NXW; ++i) {
            c(i) = z((k * NXW) + i);
        }
        return c;
    }

    /** @brief Take the new sample into the window: the first primes it, each later one advances its start through the arrival step. */
    constexpr void slide(const ColVec<NY, T>& y, const ColVec<NUW, T>& uw) {
        if (!primed) {
            for (size_t k = 0; k <= NH; ++k) {
                ys[k] = y;
            }
            for (size_t k = 0; k < NH; ++k) {
                us[k] = uw;
            }
            primed = true;
            return;
        }
        arrival_step(ys[0], us[0]);
        for (size_t k = 0; k < NH; ++k) {
            ys[k] = ys[k + 1];
        }
        ys[NH] = y;
        for (size_t k = 0; k + 1 < NH; ++k) {
            us[k] = us[k + 1];
        }
        us[NH - 1] = uw;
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
        detail::sqrt_time_update<true>(S_, art.A, art.process_factor);
        taken = weigh_arrival(S_) && taken;
        arrival_status_ = taken ? UpdateStatus::ok : UpdateStatus::refused;
    }

    /**
     * @brief The arrival weight 2(S Sᵀ)⁻¹ of the factor @p S, into the gradient map and H's first
     *        block, H refactored: false, and the weight in force kept, when it is not finite or H
     *        does not factor with it
     */
    [[nodiscard]] constexpr bool weigh_arrival(const Matrix<NXW, NXW, T>& S) {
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
        first_block(Ma);
        if (!refactor()) {
            first_block(Ma_); // the weight in force, whose H factored
            (void)refactor();
            return false;
        }
        Ma_ = Ma;
        return true;
    }

    /** @brief H's first diagonal block with the arrival weight `Ma`: H_first + Ma. */
    constexpr void first_block(const Matrix<NXW, NXW, T>& Ma) { art.H.template block<NXW, NXW>(0, 0) = art.H_first + Ma; }

    /**
     * @brief The solver's factor of H after its first block changed: refactored in place on the
     *        band (detail::mhe_factor) by a solver that takes it (WarmStartActiveSetSolver::refactor),
     *        else the solver reset to factor H on its next call
     * @return false if H does not factor (known before the solve only with refactor)
     */
    [[nodiscard]] constexpr bool refactor() {
        if constexpr (requires(Solver& s, bool (&factor)(Matrix<NZ, NZ, T>&)) { s.refactor(factor); }) {
            return qp_solver_.refactor([this](Matrix<NZ, NZ, T>& L) { return detail::mhe_factor<NXW, NH + 1>(art.H, L); });
        } else {
            if constexpr (requires(Solver& s) { s.reset(); }) {
                qp_solver_.reset();
            }
            return true;
        }
    }

    /** @brief The QP gradient from the ring buffers (the Hessian and the rows are constant; none on ε). */
    [[nodiscard]] constexpr ColVec<NZ, T> gradient() const {
        ColVec<NZ, T> f{};
        for (size_t k = 0; k <= NH; ++k) {
            const auto gy = art.M_cy * ys[k];
            for (size_t i = 0; i < NXW; ++i) {
                f((k * NXW) + i) -= gy(i);
            }
        }
        for (size_t k = 0; k < NH; ++k) {
            const auto gu_next = art.M_qu * us[k];
            const auto gu_curr = art.M_aqu * us[k];
            for (size_t i = 0; i < NXW; ++i) {
                f((k * NXW) + i) += gu_curr(i);
                f(((k + 1) * NXW) + i) -= gu_next(i);
            }
        }
        const auto ga = Ma_ * x_bar;
        for (size_t i = 0; i < NXW; ++i) {
            f(i) -= ga(i);
        }
        return f;
    }

    /** @brief Hold the listed states of a window state @p c to their hard ends (ECR 0), and d to its bounds, @p lim the limits as the window reads them (window_limits). */
    constexpr void clamp_hard(ColVec<NXW, T>& c, const Limits& lim) const {
        for (size_t j = 0; j < NXC; ++j) {
            T& x = c(art.states[j]);
            if (art.lower_ecr(j) == T{0}) {
                x = damp::max(x, lim.state.lower(j));
            }
            if (art.upper_ecr(j) == T{0}) {
                x = damp::min(x, lim.state.upper(j));
            }
        }
        for (size_t i = 0; i < ND; ++i) {
            T& d = c(NXW - ND + i);
            d = damp::min(damp::max(d, lim.disturbance.lower(i)), lim.disturbance.upper(i));
        }
    }

    /**
     * @brief Project the window onto its hard ends (ECR 0, and d̂'s bounds), the part of the QP's
     *        feasible set a slack cannot widen: a solution leaves it by rounding on an active bound
     *        (−1e-17 for a bound of 0 when multiply-adds are fused), a dual iterate that ran out of
     *        iterations by more. A soft end holds for some ε, so the estimate is left as the QP gave it.
     */
    constexpr void hold_hard_limits() {
        const Limits lim = window_limits();
        for (size_t k = 0; k <= NH; ++k) {
            ColVec<NXW, T> c = window_part_of_z(k);
            clamp_hard(c, lim);
            for (size_t i = 0; i < NXW; ++i) {
                z((k * NXW) + i) = c(i);
            }
        }
    }

    Result                              art{};
    Solver                              qp_solver_{};
    damp::array<ColVec<NY, T>, NH + 1>  ys{};
    damp::array<ColVec<NUW, T>, NH>     us{};
    ColVec<NV, T>                       z{};
    ColVec<NXW, T>                      x_bar{};          ///< The arrival prior, the a-priori mean of the window's first state
    ColVec<NXW, T>                      c_last_{};        ///< The window's part of the estimate at the last update (or the seed)
    ColVec<NXD, T>                      v_{};             ///< The input delay states at the last update: the inputs applied before it
    ColVec<NUT, T>                      u_held_{};        ///< The input of the last predict, which the plant holds
    ColVec<NXE, T>                      x_hat_{};         ///< What state() returns
    Matrix<Result::nxw, Result::nxw, T> Ma_{};            ///< The arrival gradient map in force, 2P⁻¹
    Matrix<Result::nxw, Result::nxw, T> S_{};             ///< The arrival covariance's factor, P = S Sᵀ (propagated with a RecursiveArrival)
    detail::ReadingNoiseScale<NY, T>    arrival_scale_{}; ///< The reciprocals of the reading factor's pivots, taken once: what the arrival's measurement update multiplies by
    design::QPStatus                    last_status_{design::QPStatus::Success};
    size_t                              last_iterations_{0};
    T                                   last_slack_{0};
    UpdateStatus                        arrival_status_{UpdateStatus::ok}; ///< What the last arrival step did
    bool                                valid_{false};
    bool                                primed{false};
    [[no_unique_address]] Point         point_{}; ///< The operating point the window's deviations are about (a design that took one)
};

/** @brief Deduce the runtime from its design, keeping its scalar and its point: MHE estimator{res.as<float>()}; for a float estimator. */
template<size_t NX, size_t NU, size_t NY, size_t NH, typename T, size_t NXC, size_t NID, size_t NOD, size_t NM, size_t ND, bool HID, bool OP>
MHE(const design::MHEResult<NX, NU, NY, NH, T, NXC, NID, NOD, NM, ND, HID, OP>&) -> MHE<
    NX, NU, NY, NH, T, NXC, NID, NOD, NM, ND, HID,
    design::WarmStartActiveSetSolver<design::MHEResult<NX, NU, NY, NH, T, NXC, NID, NOD, NM, ND, HID>::NZ, design::MHEResult<NX, NU, NY, NH, T, NXC, NID, NOD, NM, ND, HID>::NI, T>, OP>;

namespace detail {

/** @brief The runtime a design result runs as, in the scalar `T`: none for other results. */
template<typename R, typename T>
struct mhe_runtime {};

/** @brief design::mhe runs as MHE, its QP data and its operating point in members (set_limits and set_operating_point rewrite them). */
template<size_t NX, size_t NU, size_t NY, size_t NH, typename U, size_t NXC, size_t NID, size_t NOD, size_t NM, size_t ND, bool HID, bool OP, typename T>
struct mhe_runtime<design::MHEResult<NX, NU, NY, NH, U, NXC, NID, NOD, NM, ND, HID, OP>, T> {
    using type = MHE<
        NX, NU, NY, NH, T, NXC, NID, NOD, NM, ND, HID,
        design::WarmStartActiveSetSolver<design::MHEResult<NX, NU, NY, NH, T, NXC, NID, NOD, NM, ND, HID>::NZ, design::MHEResult<NX, NU, NY, NH, T, NXC, NID, NOD, NM, ND, HID>::NI, T>, OP>; ///< The runtime
};

/** @brief A design::mhe design. */
template<const auto& Res, typename T>
concept mhe_design = requires { typename mhe_runtime<design_t<Res>, T>::type; };

} // namespace detail

/**
 * @brief Law<kRes, T> of a design::mhe: its MHE, which the Law's default constructor builds from
 *        `Res.as<T>()`. A failed `constexpr` design does not compile, and the error names its status.
 *
 * The MHE holds its QP data and limits in members, which set_limits rewrites: `::Dense` names the
 * same MHE, and there is no `::Tunable` yet, nor any of the design held as constants of the type.
 * The three spellings come in a follow-up to #153.
 */
template<const auto& Res, typename T>
    requires detail::mhe_design<Res, T>
struct Law<Res, T> : detail::mhe_runtime<detail::design_t<Res>, T>::type {
    using Dense = detail::mhe_runtime<detail::design_t<Res>, T>::type; ///< The runtime the design runs as
    static_assert(detail::member_law_runs<Res>());                     // a failed constexpr design does not compile: the error names its status

    /** @brief The design's estimator. */
    constexpr Law() : Dense{Res.template as<T>()} {}

    using Dense::operator=;
};

} // namespace damp
