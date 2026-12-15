// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file mpc.hpp
 * @brief Constrained linear MPC: condensed-QP synthesis (`design::mpc`) and the fixed-budget
 *        runtime `damp::MPC`, on the measured state or through a filter (Kalman, placed at ObserverPoles or given an ObserverGain), offset-free
 *        with a disturbance model, with a DARE terminal cost by default, an opt-in
 *        Gilbert–Tan positively invariant terminal set, and its unconstrained loop certified.
 *
 * Finite-horizon constrained control of a discrete-time plant
 * @f$ x_{k+1} = A x_k + B u_k + B_d d_k,\; y_k = C x_k @f$ (roadmap #14), where
 * @f$ u @f$ are the manipulated inputs and @f$ d @f$ optional disturbances: the estimate of an
 * unmeasured one (offset-free control, see design::mpc), measured ones (feedforward inputs the
 * controller knows but does not command, a MeasuredDisturbance), or both, the estimated first.
 * The move increments @f$ \Delta u @f$ are the decision variables (the
 * "velocity form"): the state is augmented as @f$ \tilde x = [x;\, u_{prev};\, d] @f$
 * so the held input and the disturbance are carried by the prediction
 * model and the controller has built-in integral action. The cost over
 * prediction horizon NP / control horizon NC is
 * @f[
 *   J = \sum_{k=1}^{NP-1} \lVert y_k - y_{r,k} \rVert^2_{Q_y} + V_f
 *     + \sum_{k=0}^{NC-1} \lVert \Delta u_k \rVert^2_{R_{\Delta u}}
 *     + \sum_{k=0}^{NC-1} \lVert u_k - u_{t,k} \rVert^2_{R_u}
 *     + \rho_\varepsilon\, \varepsilon^2,
 * @f]
 * on every output of the plant. The reference r is on the outputs the steady-state target holds
 * (every output, or those a TrackedOutputs or a disturbance model lists): @f$ y_{r,k} @f$ is r_k
 * itself when the target holds every output, else the target's output for r_k, the listed outputs
 * at r_k and the others where that steady state puts them. @f$ u_{t,k} @f$ is the target's input
 * for r_k, the steady input that holds it, so Ru leaves no offset; an input target set at run time
 * (set_input_target) takes its place. The terminal term is by default
 * @f$ V_f = z_N^\top P z_N @f$, the cost-to-go of this stage cost itself: a DARE on
 * @f$ z = [x - x_t;\; u'_{prev} - u'_t] @f$ with the move as input, solved once at design time,
 * so it is a control Lyapunov function for the Δu form, and it holds the last output's weight
 * (@ref damp::design::DareCost "DareCost" spells it). @ref damp::design::InvariantSet "InvariantSet"
 * adds the maximal positively invariant set of that terminal law, augmented with the constant
 * target (MPC for tracking), as hard inequalities on @f$ z_N @f$: one set valid for every
 * target that keeps @c target_margin of each half-range clear of its bounds, the
 * target moving each row's offset at run time. @ref damp::design::TerminalCost "TerminalCost"
 * opts out: @f$ V_f = \lVert y_{NP} - y_{r,NP} \rVert^2_{Q_{y,N}} @f$, the plain finite-horizon
 * cost (MATLAB®'s default), whose loop is stable only when the horizon covers its settling.
 * Whichever the terminal option, design::mpc certifies the loop the law closes while no limit is
 * active and refuses one that is not Schur stable (DesignStatus::not_stabilizable): the DARE
 * cost's own argument needs a free move at every step, NC = NP. Subject to box constraints on
 * @f$ u @f$ (hard, an
 * @ref damp::design::ActuatorLimits "ActuatorLimits"), on @f$ \Delta u @f$ (hard, an
 * @ref damp::design::ActuatorRateLimits "ActuatorRateLimits", a rate per second times T_s: the QP carries
 * those rows only with one),
 * and on the outputs an @ref damp::design::OutputLimits "OutputLimits" lists (soft by default)
 * over the horizon.
 *
 * That cost, with weights per step, is the discrete-plant form's. The continuous-plant form
 * design::mpc(plant, Ts, …) takes the weights per second and integrates the output error over
 * each period instead of sampling it,
 * @f[
 *   J = \sum_{k=0}^{NP-1} \int_{kT_s}^{(k+1)T_s} \lVert y(t) - y_{r,k} \rVert^2_{Q_y} dt + V_f
 *     + \sum_{k=0}^{NC-1} T_s \Bigl( \bigl\lVert \tfrac{\Delta u_k}{T_s} \bigr\rVert^2_{R_{\Delta u}}
 *     + \lVert u_k - u_{t,k} \rVert^2_{R_u} \Bigr) + \rho_\varepsilon\, \varepsilon^2,
 * @f]
 * with @f$ y(t) = C x(t) + D u_k @f$ under the held input, @f$ R_{\Delta u} @f$ on the rate
 * @f$ \Delta u/T_s @f$ (the Riemann sum of @f$ \int \dot u^\top R_{\Delta u} \dot u\, dt @f$) and
 * @f$ V_f @f$ the cost-to-go of this period cost from @f$ z_{NP} @f$, or with a TerminalCost none
 * and @f$ Q_{y,N} @f$ on the last period. Each period's integral is a quadratic form in
 * @f$ [x_k;\, u_k;\, d;\, y_{r,k}] @f$, cross terms included, computed exactly by one Van Loan
 * exponential, as the sampled-data LQ
 * designs discretize their cost. The weights then mean the same at any @f$ T_s @f$: halving
 * the period, with the horizons in steps doubled, leaves the closed loop nearly unchanged.
 *
 * The runtime poses the QP about the steady-state target (x_t, u_t) of the reference: the
 * terminal ingredients are on the deviation from it, and the gradient is a sum of small terms
 * however far the plant sits from zero. With a TerminalCost this is the QP in absolute
 * coordinates, exactly in exact arithmetic.
 *
 * Soft constraints (ECR). A single slack @f$ \varepsilon \ge 0 @f$ relaxes
 * the output rows: @f$ y \le y_{max} + V\varepsilon @f$ with per-channel
 * softness coefficients V (`OutputLimits::lower_ecr` / `upper_ecr`, default 1)
 * and penalty @f$ \rho_\varepsilon @f$ (`MPCCost::ecr_weight`). V = 0 makes
 * a row hard. Input and rate constraints are always hard (actuator physics), as MATLAB®'s are by
 * default.
 * This is MATLAB®'s equal-concern-for-relaxation scheme: one slack, so an
 * over-tight output limit degrades gracefully instead of making the QP
 * infeasible.
 *
 * Scaling. Per-channel scale factors are derived automatically from the
 * constraint ranges (max − min where both are finite, else 1) and applied
 * internally, so the QP conditioning does not depend on physical units. The
 * weights act on the scaled signals: Ru and RΔu on u divided by its ActuatorLimits'
 * range, Qy on an output divided by its OutputLimits' range. Adding a limit, even
 * one that never binds, retunes the loop (#255). MATLAB®'s ScaleFactor defaults
 * to 1 and is never derived from the limits. Disturbances are not rescaled (unit scale).
 *
 * Weighting a state that is not an output: add it as an extra
 * (unmeasured) output row in C and weight that row in Qy — the toolbox-standard
 * recipe. On the measured state (no filter) the measurement is the state x and the
 * plant's C still names the outputs the QP weights: C = [1 0] on a position–velocity plant tracks
 * the position with a scalar r and Qy, and C = I with TrackedOutputs{{0}} weights both states
 * while r holds the position alone. There is deliberately no separate state weight
 * (MATLAB®'s linear MPC has none either).
 *
 * r is the reference of the outputs the target holds. Feedforward from a planned trajectory adds
 * to the target, as on the LQ laws: control(r, x_ref, u_ref) and step(r, x_ref, u_ref, y) pose
 * the QP about @f$ (x_t + x^*, u_t + u^*) @f$, the delay states at @f$ u^* @f$, and each step's
 * reference on the outputs moves by @f$ C x^* @f$. The plan measures the state from that point
 * and carries it on the model, @f$ x^*_{k+1} = A x^*_k + B u^* @f$, as the LQ gain does: a
 * trajectory the model follows (a ramp in position at the speed @f$ x^* @f$ names, under the
 * input that holds it) is tracked without lag, and a point at rest is held. @f$ R_u @f$ pulls
 * toward @f$ u_t + u^* @f$ unless an input target is set. The output and state limits stay on
 * the absolute outputs and states the QP predicts, as MATLAB®'s are on the plant's: a limit that
 * should ride the reference (a speed window around the commanded speed) is moved at run time
 * with set_limits. Without feedforward the tick is the plain one, at no cost.
 *
 * Synthesis condenses the problem: predictions @f$ Y = \Phi \tilde x_0 +
 * \Gamma Z @f$ over the horizon give a dense strictly convex QP in
 * @f$ [Z; \varepsilon] @f$, @f$ Z = [\Delta u_0; \dots; \Delta u_{NC-1}] @f$,
 * solved each tick by the Goldfarb–Idnani active-set solver (design/qp.hpp)
 * under a hard iteration budget. Everything is fixed-size and allocation-free.
 *
 * Feedthrough is not supported: the outputs the QP weighs or bounds must have @f$ D = 0 @f$
 * (synthesis fails otherwise). Offset-free tracking under plant/model mismatch or unmeasured
 * disturbances needs a disturbance model and an estimator (design::mpc with a filter, a KalmanNoise, ObserverPoles or an ObserverGain, and a disturbance model); the velocity form alone rejects only what its integral action sees
 * through the measured state.
 *
 * Unbounded constraint entries use the `numeric_limits` sentinels
 * (`-max()`/`max()`, never infinity — the library builds with
 * -ffinite-math-only); sentinel rows cost nothing in the solver.
 *
 * @note Compare with MATLAB®'s mpc(plant, Ts, p, m, weights) + mpcmove, with
 *       Weights.OV/MV/MVRate/ECR, ManipulatedVariables Targets, measured
 *       disturbances via setmpcsignals, and the built-in estimator (setindist, setoutdist).
 * @see design/qp.hpp for the QP solver
 * @see design/invariant_set.hpp for the Gilbert–Tan terminal set
 * @see estimation/kalman.hpp for the estimator's design, estimation/fixed_gain_observer.hpp for the observer
 *      that runs it, and design/steady_state_target.hpp for the target
 * @see García, Prett & Morari, "Model Predictive Control: Theory and Practice —
 *      A Survey," Automatica 25(3), 1989, https://doi.org/10.1016/0005-1098(89)90002-2
 * @see Maciejowski, "Predictive Control with Constraints," Prentice Hall, 2002
 *      (condensed Δu formulation, ch. 2–3; soft constraints §3.4)
 * @see Rawlings, Mayne & Diehl, "Model Predictive Control: Theory, Computation,
 *      and Design," 2nd ed., Nob Hill, 2017
 * @see "Linear Systems with State and Control Constraints: The Theory and
 *      Application of Maximal Output Admissible Sets" (Gilbert & Tan, 1991)
 * @see "MPC for Tracking Piecewise Constant References for Constrained Linear Systems"
 *      (Limón, Alvarado, Alamo & Camacho, 2008), Automatica 44(9): the target-augmented set
 * @see "Computing Integrals Involving the Matrix Exponential" (Van Loan, 1978), IEEE TAC 23(3):
 *      the continuous-plant form's period integrals
 *
 * @code
 * // Double integrator, Ts = 0.1, the state measured: track the position, |u| ≤ 0.5, |u̇| ≤ 2 /s (0.2 a tick).
 * constexpr StateSpace<2, 1, 1> sys{
 *     .A = {{1.0, 0.1}, {0.0, 1.0}},
 *     .B = {{0.005}, {0.1}},
 *     .C = {{1.0, 0.0}}, // the output the QP weights and r holds: the position
 *     .Ts = 0.1,
 * };
 * constexpr design::ActuatorLimits     limits{.lower = {-0.5}, .upper = {0.5}};
 * constexpr design::ActuatorRateLimits moves{.lower = {-2.0}, .upper = {2.0}}; // per second
 * constexpr auto art = design::mpc<15, 5>(sys, design::MPCCost{}, limits, moves, design::TrackedOutputs{}); // r on every output; left out, a regulator: step(x)
 * // The position kept under 1.02, hard (the DARE terminal cost is the default, as above):
 * constexpr auto capped = design::mpc<15, 15>(sys, design::MPCCost{}, limits, moves, design::TrackedOutputs{}, design::OutputLimits{.outputs = {0}, .upper = {1.02}, .upper_ecr = {0.0}});
 * // MATLAB®'s plain finite-horizon cost instead, the loop certified: design::mpc<15, 5>(sys, design::MPCCost{}, limits, design::TrackedOutputs{}, design::TerminalCost{})
 * static constinit MPC controller{art.as<float>()}; // a failed design does not compile
 * // each tick: u = controller.step(ColVec<1, float>{r}, x); // the state x measured
 * //            controller.back_calculate(u_applied);         // when a downstream stage clamps it
 * // about a planned trajectory: u = controller.step(r, x_ref, u_ref, x);
 *
 * // From the position reading alone, offset-free under an unmeasured load at the input:
 * constexpr StateSpace<2, 1, 1, double, 2, 1> plant{.A = sys.A, .B = sys.B, .C = sys.C, .Ts = 0.1};
 * constexpr auto of = design::mpc<15, 5>(plant, design::MPCCost{}, design::ActuatorLimits{.lower = {-0.5}, .upper = {0.5}},
 *                                          design::KalmanNoise{.Q = Qn, .R = Rn}, design::InputDisturbance{.walk = Qd});
 * static constinit MPC offset_free{of.as<float>()};
 * // each tick: u = offset_free.step(ColVec<1, float>{r}, ColVec<1, float>{y});
 * @endcode
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/mpc_core.hpp"
#include "damp/controllers/detail/mpc_design.hpp"
#include "damp/controllers/detail/tick_forms.hpp"
#include "damp/controllers/law.hpp"                  // IWYU pragma: export
#include "damp/controllers/mpc_types.hpp"            // IWYU pragma: export
#include "damp/controllers/state_feedback_types.hpp" // IWYU pragma: export
#include "damp/design/actuator_limits.hpp"           // IWYU pragma: export
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/disturbance.hpp" // IWYU pragma: export
#include "damp/design/options.hpp"
#include "damp/design/plant_model.hpp"
#include "damp/design/qp.hpp"                  // IWYU pragma: export
#include "damp/design/state_limits.hpp"        // IWYU pragma: export
#include "damp/design/steady_state_target.hpp" // IWYU pragma: export
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/estimation/kalman.hpp"   // IWYU pragma: export
#include "damp/estimation/observer.hpp" // IWYU pragma: export
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/eigen.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/toolbox/bounds.hpp" // IWYU pragma: export

namespace damp {

namespace design {

/**
 * @brief Designs a constrained linear MPC on a discrete plant, its QP the condensed Δu QP and its
 *        weights per prediction step.
 *
 * The constrained linear model-predictive law, run as the kind its options pick: an MPC on the
 * measured state, an MPC through a filter (a KalmanNoise, ObserverPoles or an ObserverGain), and an
 * MPC with a filter and a disturbance model, which holds r without offset. Each tick the law solves
 * a condensed QP in the moves Δu over a prediction horizon of NP steps and a control horizon of NC
 * moves, the template arguments of design::mpc<NP, NC>, under hard limits on u and Δu and limits on
 * the outputs and states, soft by default. It deploys as MPC, as `Law<kRes, T>` or `MPC law{res}`,
 * whichever options it took.
 *
 * This form takes a discrete plant, and the cost's weights are per prediction step. The plant and
 * the cost are positional, the cost an MPCCost that names no size: the design sizes it from the
 * plant, and bare braces do not compile. The rest trails as options, at most one of each kind, in
 * any order. The plant is a StateSpace or a linearization, design::linearize's result, which
 * carries the operating point it was taken about (an OperatingPoint option names one for a
 * StateSpace). On either form the options pick what the law runs as:
 *
 * - with no filter, TrackedOutputs or MeasuredDisturbance: MPC on the measured state x, a
 *   regulator as an LQR is (no r: control(), step(x));
 * - with a TrackedOutputs{}: MPC holding every output at r, step(r, x);
 * - with a MeasuredDisturbance{Bd}: MPC with a known disturbance input, given each tick, a
 *   regulator under d, step(d, x);
 * - with a KalmanNoise: MPC through a Kalman filter on x from the outputs, a regulator, step(y);
 *   with a TrackedOutputs{} too, step(r, y), the QP about the target of r;
 * - with a KalmanNoise and a disturbance model: MPC through a Kalman filter on [x; d], which holds
 *   r without offset under a constant load;
 * - with a KalmanNoise, a disturbance model and a MeasuredDisturbance{Bd}: the same, taking d each
 *   tick, d̂ estimating the rest;
 * - with ObserverPoles{…} or ObserverGain{.M} in place of the KalmanNoise: the same, the filter's
 *   gain placed or given.
 *
 * The QP predicts and weighs every output of the plant, the rows of C, and bounds the ones an
 * OutputLimits lists: Qy is NY × NY and an OutputLimits index is a row of C. The outputs it weighs
 * or bounds must have D = 0: feedthrough is not supported. On the measured state the runtime takes
 * the plant state x as its measurement (update(x)), and C names those outputs, y = C·x, as the LQI
 * on a measured state integrates r − C·x; a state the cost weighs is a row of C. With a filter, C
 * and D are the measured outputs, which the filter reconstructs the state from.
 *
 * The runtime poses the QP about the steady state (x_t, u_t) of the reference, the result's
 * steady-state target (`res.target`), as the LQ laws do. The QP's reference on
 * each output at each step is r itself when the target holds every output, else that steady
 * state's output for r at that step, so an output r does not list settles where the target puts
 * it, the lean at which gravity balances a load. Ru weighs the input's deviation from the target's
 * input (set_input_target replaces it), so it leaves no offset. An equilibrium leaves the QP the
 * absolute one; the terminal cost and set are on the deviation from it. With neither a
 * TrackedOutputs nor a disturbance model the design is a regulator, as an LQR is: no r, the QP
 * posed about x = 0, u = 0, or under a MeasuredDisturbance about the steady state that holds every
 * output at 0; the runtime stores no map of r and takes control(), step(x), control(d), step(d, x).
 *
 * About an operating point, a linearization as the plant or an OperatingPoint option, the model is
 * the deviation from it and the QP works in those deviations: its rows are the limits less the
 * point, and x − x_op, u_prev − u_op and r − y_op are formed inside the runtime. Everything the
 * law takes or reports is absolute, as on the LQ laws: the state or the readings, r and a Preview,
 * the command, the limits (ActuatorLimits, OutputLimits and StateLimits, and limits() and
 * set_limits() at run time), the target, the input target and back_calculate. A planned
 * trajectory is a difference from the target with r, and absolute on a regulator. A regulator holds
 * the point itself, and a disturbance model estimates what the model about the point leaves. A
 * linearization that failed is refused with its own status.
 *
 * Beyond NC − 1 moves the input is held. With a TerminalCost, each input's first move has to
 * reach a predicted output within NP steps, or the law would never use that input: a shorter
 * horizon, NP = 1 on a model with a one-sample delay for one, is refused (invalid_parameter). An
 * input with an Ru weight is the exception, since Ru steers it to its input target, as long as some
 * input reaches an output. The test is relative to the data: the units of x, u and y and the
 * model's basis do not change it. The terminal cost weighs the state at NP, delay states included,
 * so it sees past the horizon. suggest_mpc_horizon(sys) counts the dead time into the horizon it
 * suggests.
 *
 * @code
 * constexpr design::ActuatorLimits     limits{.lower = {-0.5}, .upper = {0.5}};
 * constexpr design::ActuatorRateLimits moves{.lower = {-2.0}, .upper = {2.0}}; // per second
 * constexpr auto art = design::mpc<15, 5>(sys, design::MPCCost{}, limits, moves, design::TrackedOutputs{}); // sys discrete, Ts = 0.1
 * static constinit MPC controller{art.as<float>()}; // a failed design does not compile
 * // each tick: u = controller.step(ColVec<1, float>{r}, x); controller.back_calculate(u_applied);
 * @endcode
 *
 * @tparam NP Prediction horizon (steps, NP ≥ 1; 0 does not compile)
 * @tparam NC Control horizon (moves, 1 ≤ NC ≤ NP, else it does not compile; NC = NP with an InvariantSet)
 * @param sys The discrete plant, a StateSpace or a linearization that carries its operating point; C its outputs, D = 0 on those the QP weighs or bounds.
 * @param cost The cost, its weights per prediction step.
 * @param opts The options, in any order, at most one of each kind.
 * @return The design, an @ref MPCResult, with the condensed QP, the filter, the target and the limits the law starts with; deploy it with `MPC law{res}`.
 *
 * @par Options
 * - `ActuatorLimits`: hard rows on u over the control horizon, as MATLAB®'s are by default; left out,
 *   u is unbounded.
 * - `ActuatorRateLimits`: hard rows Δu ∈ [lower, upper]·Ts over the control horizon, so the plan is
 *   one a slew-limited actuator can make, and a clamp on the applied move; set_limits rewrites the
 *   rows the same way (MPCLimits::actuator_rate). u_prev is the held input.
 * - `KalmanNoise`: the law runs on a steady-state Kalman filter's estimate of the state from the
 *   measured outputs C and D (design::kalman's with the same options) and takes the outputs,
 *   update(y); with a disturbance model the filter estimates d too.
 * - `ObserverPoles`: in place of the KalmanNoise, the law's filter gets a placed gain where a
 *   KalmanNoise gives it the steady-state Kalman gain: the same filter on the same model, its
 *   error poles placed there as design::state_feedback places an LQG's, one per plant state and per
 *   disturbance state (a delay state's at 0). With a disturbance model they place d̂'s poles with
 *   the plant's, and the model's .walk is not read, only checked for its size.
 * - `ObserverGain`: in place of the KalmanNoise, the same filter on the same model with its gain M
 *   given, one row per state of the filter's model and one column per reading, checked as
 *   design::observer checks it: finite, its error dynamics Schur stable. A disturbance model's
 *   .walk is not read, only checked for its size.
 * - `InputDisturbance`, `OutputDisturbance`, `PlantDisturbance`, `CustomDisturbance`: with a
 *   filter, the law holds r without offset, the disturbance model of Muske and Badgwell and of
 *   Pannocchia and Rawlings. The filter estimates [x; d], design::observer's with the same options
 *   (design::kalman's for a KalmanNoise). The estimate rides the QP's disturbance channels B_d and
 *   C_d, so the predictions and the output limits carry it. Each tick the target holds the outputs
 *   the model's .outputs lists at
 *   r under d̂, every output when it lists none, as an LQG with a disturbance model does; r is on
 *   those outputs, while the weights and an OutputLimits are on every output, so
 *   CustomDisturbance{.Bd = …, .outputs = {0}} on a plant with four readings weighs all four and
 *   holds the first at a scalar r, the others at the target's. Offset-free tracking of every listed
 *   output needs NZ ≤ NU and a steady state that reaches any r: with NZ = NU the target is unique
 *   or the design is refused (singular), and more listed outputs than inputs, or no list on a plant
 *   with more outputs than inputs, does not compile. The augment must be detectable (so ND ≤ NY;
 *   see Algorithm), or the design is refused (not_detectable): an output disturbance on a plant
 *   with a pole at z = 1 is not, which is why MATLAB® falls back to input disturbances on
 *   integrating plants.
 * - `MeasuredDisturbance`: a regulator ticks control(d) and step(d, m). Beside a disturbance model,
 *   d's channels follow the estimated ones in the QP and the target, [d̂; d].
 * - `TrackedOutputs`: without a disturbance model, the outputs r holds through the target,
 *   TrackedOutputs{} every output; left out, with no disturbance model, the design is a regulator
 *   and takes no r. r is on the listed outputs, in their order: TrackedOutputs{{0}} on a plant with
 *   four outputs takes a scalar r, and a list of every output is in the plant's order (another is
 *   refused with bad_weights, as with every output held the runtime reads r as the QP's reference
 *   on each). The QP still weighs every output, those it does not list toward C·x*. With NZ = NU
 *   listed outputs the steady state is unique or the design is refused (singular), and with fewer
 *   it is the minimum-norm steady state that holds every r (refused when none does). More listed
 *   outputs than inputs does not compile, as no steady state holds them all: a plant with more
 *   outputs than inputs lists the ones r holds, at most NU. An index past the plant's outputs or
 *   listed twice is refused (bad_weights), as a disturbance model's is, and a TrackedOutputs beside
 *   a disturbance model does not compile: the model's outputs are the ones it holds.
 * - `OutputLimits`: soft rows on the outputs it lists, over the whole prediction horizon, on the
 *   absolute outputs the QP predicts, as MATLAB®'s are on the plant's: a limit that should ride
 *   the reference (a speed window around the commanded speed) is moved at run time with
 *   set_limits (MPCLimits::output). With a disturbance model the predicted outputs carry d̂ through
 *   C_d.
 * - `StateLimits`: rows on the predicted states it lists over the whole prediction horizon: a
 *   lean, a speed or a temperature the law must keep within without tracking it. They share the
 *   output limits' slack, its penalty ρ MPCCost::ecr_weight, and set_limits moves them at run
 *   time (MPCLimits::state). An InvariantSet, whose rows do not cover the states, does not compile
 *   beside it.
 * - `DisturbanceLimits`: d̂ is clamped before the target and the QP read it, and set_limits moves
 *   them at run time with an InvariantSet too.
 * - `DareCost`, `InvariantSet`, `TerminalCost`: the terminal option, at most one; left out, the
 *   DARE cost, which DareCost{} spells. The DARE cost replaces the last step's output weight with
 *   the cost-to-go of the stage cost itself, a DARE on the Δu form solved here once, nothing added
 *   to the tick. It needs RΔu + Ru positive definite, and a mode on the unit circle that no weight
 *   sees fails it (bad_weights: an input combination that moves no weighed output at steady state
 *   while Ru = 0, for one, which the plain cost would have left to drift too). An InvariantSet adds
 *   that cost's terminal set, hard rows in room for NT_max of them, and needs NC = NP and no
 *   StateLimits. A TerminalCost opts out, MATLAB®'s default: the last step weighed by its Qy
 *   (left out, MPCCost::Qy) and nothing past it, so the loop is stable only if the horizon
 *   covers its settling. Whichever is given, the design certifies the loop the law closes while no
 *   limit is active (see Algorithm).
 * - `QPIterations`: the QP's iteration budget each tick; left out, 10·(NZ + 1 + NI + 1), NZ the
 *   moves and NI the constraint rows.
 * - `InputDelay`: the output cost is integrated exactly over each period, the plant holding the
 *   older command until each input's switch. A measured-state MPC takes the plant's state,
 *   update(x), and holds the delay states itself from the input back_calculate recorded (else its
 *   command); a filter carries them, as design::kalman with the same delay does. The first outputs
 *   of the horizon are ones no decision can change, so a longer delay wants a longer NP.
 * - `OutputDelay`: the filter and the target are design::observer's (design::kalman's for a noise)
 *   and the steady-state target on the same delays, the late readings' delay states the filter's
 *   alone; the QP's model and its weights are as without it.
 * - `OperatingPoint`: the QP's rows are the limits less it, each input delay state at u_op, and the
 *   filter and the target carry it, so the law works in absolute units.
 *
 * @par Errors
 * - `invalid_sample_time`: the plant is not discrete; a continuous plant takes mpc(plant, Ts, …).
 * - `bad_weights`: an entry of the plant, a B_d or a C_d that is not finite; feedthrough on an
 *   output the QP weighs or bounds; a weight (an MPCCost's, a TerminalCost's Qy) that is not
 *   finite, symmetric and positive semidefinite, or a slack penalty that is not finite and
 *   positive; RΔu + Ru not positive definite under the DARE cost, or a mode on the unit circle that
 *   no weight sees; a negative or non-finite ECR; a TrackedOutputs or disturbance-model index past
 *   the plant's outputs or listed twice, or a list of every output in another order than the
 *   plant's; and a noise or a .walk the filter's design refuses (design::kalman's).
 * - `invalid_parameter`: an ActuatorLimits, ActuatorRateLimits, OutputLimits, StateLimits or
 *   DisturbanceLimits that is not a box (an end NaN or ±Inf, or a lower end above its upper one);
 *   an OutputLimits or StateLimits index past the plant's outputs or the model's states, or listed
 *   twice; QPIterations{0}; an InvariantSet margin outside (0, 1); with a TerminalCost, an input
 *   with no Ru whose first move reaches no output within NP steps; an ObserverPoles pole or an
 *   ObserverGain entry that is not finite; an operating point with an entry that is not finite.
 * - `singular`: the QP's Hessian is not positive definite, which RΔu ≻ 0 or Ru ≻ 0 rules out, and
 *   as<U>() refuses one that does not factor in U; the target's steady state is not unique
 *   (NZ = NU), or none holds every r (NZ < NU); ObserverPoles on a plant whose C is
 *   rank-deficient.
 * - `not_stabilizable`: the loop the law closes while no limit is active is not Schur stable; a
 *   mode on or past the unit circle that the move cannot reach (the DARE cost's, or a
 *   TerminalCost's test of its weights); an ObserverGain whose error dynamics are not Schur
 *   stable.
 * - `not_detectable`: a disturbance model whose augment the readings do not detect, through a
 *   KalmanNoise.
 * - `not_placeable`: ObserverPoles whose placement fails, a disturbance augment the readings do
 *   not detect among them (design::observer's).
 * - `not_converged`: the terminal cost's DARE does not converge; an InvariantSet's set does not fit
 *   its NT_max rows, is not closed within the 32 steps of its iteration, or is empty; the target's
 *   least-squares solve does not converge; the eigenvalues of an
 *   ObserverGain's error dynamics do not converge.
 * - `not_at_rest`: a linearization as the plant whose point is not an equilibrium of its model
 *   (LinearizationResult::drift): the QP's deviation model would rest at x_op under u_op, where
 *   the model moves.
 * - `output_offset`: a linearization without an OperatingPoint whose output at the origin,
 *   h(0, 0), is not 0: the law, about no point, would take it for a deviation.
 *
 * @par Algorithm
 * The QP is condensed on the model augmented with the held input and the disturbance, the state
 * the runtime solves from:
 * @f[
 *   \tilde A = \begin{bmatrix} A & B' & B_d \\ 0 & I & 0 \\ 0 & 0 & I \end{bmatrix},\quad
 *   \tilde B = \begin{bmatrix} B' \\ I \\ 0 \end{bmatrix},\quad
 *   \tilde C = [\,C' \;\; 0 \;\; 0\,],
 * @f]
 * the primes on the internally scaled B and C. The horizon cost condenses into
 * @f$ \tfrac{1}{2} \zeta^\top H \zeta + f^\top \zeta @f$ over @f$ \zeta = [Z; \varepsilon] @f$,
 * @f$ Z = [\Delta u_0; \dots; \Delta u_{NC-1}] @f$, with
 * @f$ f = [F_x \tilde x_0 - F_r y'_r - F_{ut} u'_t;\; 0] @f$, and the hard u and Δu rows and the
 * soft output and state rows stack as @f$ A_{con} \zeta \le b_{bound} + B_{map}\tilde x_0 @f$.
 * Beyond NC − 1 the input is held (Δu = 0), which the augmented model carries. The runtime solves
 * the QP each tick with the Goldfarb–Idnani active-set solver under its iteration budget.
 *
 * Without a terminal option the last step's output weight gives way to the cost-to-go of the stage
 * cost itself, @f$ V_f = z_N^\top P z_N @f$ on @f$ z = [x - x_t;\, u'_{prev} - u'_t] @f$, from a
 * DARE on the Δu form solved once at design time. An InvariantSet adds the maximal positively
 * invariant set of its terminal law, augmented with the constant target, as hard rows on
 * @f$ z_N @f$.
 *
 * The loop is certified. With no limit active the law is linear, Δu′₀ = −K·z plus the reference's
 * and the disturbance's terms, and the design checks the poles of the loop it closes on its model,
 * eig(A_z − B_z·K) in the Δu form, as a given gain's: each must be inside the unit circle. A
 * TerminalCost's weights are first tested as the DARE tests the terminal cost's: a mode on the
 * unit circle that no weight sees, which the law would leave where it is, is bad_weights. With the
 * DARE cost and NC = NP that loop is the terminal LQR's; the check covers NC < NP, where the
 * terminal cost's argument does not hold, and a TerminalCost. With a filter it is the law's loop,
 * the filter's poles its own design's (separation). A limit that becomes active leaves the
 * certified region: an InvariantSet is what keeps the constrained loop stable and feasible.
 *
 * With a disturbance model the filter's model is augmented with ND integrating disturbances,
 * @f[
 *   x_{k+1} = A x_k + B u_k + B_d d_k,\qquad d_{k+1} = d_k,\qquad
 *   y_k = C x_k + C_d d_k + D u_k ,
 * @f]
 * which the readings detect when
 * @f[
 *   \operatorname{rank} \begin{bmatrix} A - I & B_d \\ C & C_d \end{bmatrix} = NX + ND .
 * @f]
 * Each tick the steady-state target holds the outputs the model lists,
 * @f$ z = C_z x + C_{d,z} \hat d @f$, at r under the estimate,
 * @f[
 *   \begin{bmatrix} A-I & B \\ C_z & 0 \end{bmatrix}
 *   \begin{bmatrix} x_t \\ u_t \end{bmatrix}
 *   =
 *   \begin{bmatrix} -B_d\hat d \\ r - C_{d,z}\hat d \end{bmatrix},
 * @f]
 * solved once at design for unit d and r (the result's `target`), and the QP is posed in
 * deviations from (x_t, u_t). At a steady state of the closed loop the innovation is zero, so the
 * readings match the model with d̂ and z = r whatever the true disturbance or model error: no
 * offset under constant disturbances and plant/model mismatch. The estimator holds deviations from
 * the target (FixedGainObserver with the filter's fixed gain, anchored by SteadyStateTarget each
 * tick), so the QP's gradient stays a sum of small terms however far the plant sits from zero (a
 * temperature at 200 °C, a position in metres at micrometre precision).
 *
 * @note Compare with MATLAB®'s mpc(plant, Ts, p, m), p = NP and m = NC, with its built-in
 *       estimator (setindist, setoutdist, getEstimator) and mpcmove(mpcobj, xc, ym, r).
 * @see "Predictive Control with Constraints" (Maciejowski, 2002), ch. 2–3: the condensed Δu
 *      formulation
 * @see "Disturbance modeling for offset-free linear model predictive control" (Muske &
 *      Badgwell, 2002), Journal of Process Control 12(5)
 * @see "Disturbance Models for Offset-Free Model-Predictive Control" (Pannocchia & Rawlings,
 *      2003), AIChE Journal 49(2)
 * @see "Offset-free reference tracking with model predictive control" (Maeder, Borrelli &
 *      Morari, 2009), Automatica 45(9)
 * @see damp::MPC, damp::SteadyStateTarget, design::observer and design::kalman
 */
template<size_t NP, size_t NC, PlantModel P, typename Cost = detail::Unspelled, typename... Opts>
    requires(!damp::is_arithmetic_v<Cost>)
[[nodiscard]] constexpr auto mpc(const P& sys, const Cost& cost = Cost{}, const Opts&... opts) {
    return detail::mpc_spec_of<detail::Domain::plant, NP, NC>(sys, detail::plant_scalar_t<P>{0}, cost, opts...);
}

/**
 * @brief Designs a constrained linear MPC from a continuous plant and a continuous cost, its QP on
 *        the ZOH model at Ts and its weights per second.
 *
 * The QP is that of design::mpc(discretize(plant, Ts), …), with the cost in continuous time: the
 * weights are per second, like those of the sampled-data LQ designs (state_feedback(plant, Ts, …)).
 * Qy weights the output error integrated over each period, exactly under the held input, and a
 * TerminalCost's Qy the last period's; Ru weights the input's deviation integrated over the
 * period, and RΔu the input rate Δu/Ts, so a move costs Δuᵀ·RΔu·Δu / Ts. A terminal cost (the
 * default, and an InvariantSet's) is the cost-to-go of that period cost. The same weights at a
 * shorter Ts, with the horizons in steps rescaled to the same seconds, give nearly the same loop.
 *
 * The options are those of mpc(sys, cost, opts…) and mean the same. It is refused as the discrete
 * form is, and as below.
 *
 * @tparam NP Prediction horizon (steps, NP ≥ 1; 0 does not compile)
 * @tparam NC Control horizon (moves, 1 ≤ NC ≤ NP, else it does not compile; NC = NP with an InvariantSet)
 * @param plant The continuous plant, a StateSpace or a linearization that carries its operating point; C its outputs, D = 0 on those the QP weighs or bounds.
 * @param Ts The law's sample period, finite and positive [s].
 * @param cost The continuous cost, its weights per second.
 * @param opts The options, in any order, at most one of each kind.
 * @return The design, an @ref MPCResult at Ts; deploy it with `MPC law{res}`.
 *
 * @par Options
 * - `OutputLimits`: on the sampled form it holds at the samples.
 *
 * @par Errors
 * - `invalid_sample_time`: the plant is already discrete, or Ts is not finite and positive.
 * - `invalid_parameter`: an InputDelay or an OutputDelay that is negative, not finite or longer
 *   than its N·Ts.
 * - `bad_weights`: a weight that is not finite once the plant is sampled.
 * - `not_converged`: the plant does not discretize: the model overflows within one period.
 *
 * @par Algorithm
 * On the sampled form each period's integral is a quadratic form in the state, the input, the
 * disturbance and the reference, cross terms included, computed exactly by one Van Loan
 * exponential, as the sampled-data LQ designs discretize their cost. The cost is
 * @f[
 *   J = \sum_{k=0}^{NP-1} \int_{kT_s}^{(k+1)T_s} \lVert y(t) - y_{r,k} \rVert^2_{Q_y} dt + V_f
 *     + \sum_{k=0}^{NC-1} T_s \Bigl( \bigl\lVert \tfrac{\Delta u_k}{T_s} \bigr\rVert^2_{R_{\Delta u}}
 *     + \lVert u_k - u_{t,k} \rVert^2_{R_u} \Bigr) + \rho_\varepsilon\, \varepsilon^2,
 * @f]
 * with @f$ y(t) = C x(t) + D u_k @f$ under the held input, @f$ R_{\Delta u} @f$ on the rate
 * @f$ \Delta u/T_s @f$ (the Riemann sum of @f$ \int \dot u^\top R_{\Delta u} \dot u\, dt @f$) and
 * @f$ V_f @f$ the cost-to-go of this period cost from @f$ z_{NP} @f$, or with a TerminalCost none
 * and @f$ Q_{y,N} @f$ on the last period.
 *
 * @see "Computing Integrals Involving the Matrix Exponential" (Van Loan, 1978), IEEE TAC 23(3)
 * @see state_feedback(plant, Ts, …) for the same discretization of an LQ cost
 */
template<size_t NP, size_t NC, PlantModel P, typename Cost = detail::Unspelled, typename... Opts>
[[nodiscard]] constexpr auto mpc(const P& plant, damp::type_identity_t<detail::plant_scalar_t<P>> Ts, const Cost& cost = Cost{}, const Opts&... opts) {
    return detail::mpc_spec_of<detail::Domain::sampled, NP, NC>(plant, Ts, cost, opts...);
}

/**
 * @struct MPCHorizonSuggestion
 * @brief Advisory NP/NC horizon values from suggest_mpc_horizon()
 *
 * NP and NC are template parameters of mpc, so they cannot be
 * chosen at runtime — read the suggestion once at design time and plug the
 * numbers back in as template arguments. When the plant model is constexpr the
 * whole round trip is compile-time:
 *
 * @code
 * constexpr auto h = design::suggest_mpc_horizon(sys);
 * static_assert(h.success);
 * constexpr auto art = design::mpc<h.prediction_horizon, h.control_horizon>(sys, design::MPCCost{});
 * @endcode
 */
template<typename T = double>
struct MPCHorizonSuggestion {
    size_t prediction_horizon{0}; ///< Suggested NP
    size_t control_horizon{0};    ///< Suggested NC
    T      time_constant{};       ///< Dominant open-loop time constant τ [s] (pole-based overload)
    T      settling_time{};       ///< Settling-time target the horizon covers [s]
    bool   success{false};        ///< false: no usable dominant pole — use the settling-time overload
};

/**
 * @brief Suggest MPC horizons from an explicit settling-time target
 *
 * The prediction horizon covers the target settling time
 * (@f$ NP = \lceil t_s / T_s \rceil @f$, at least 2) and the control horizon is
 * the standard 20% of it (at least 2) — moves beyond that have little effect
 * on the first move but cost QP size. A very large NP suggests the controller
 * rate is faster than the plant needs; consider a slower MPC tick.
 *
 * @note Compare with the MPC Toolbox™ guidelines for choosing p and m.
 *
 * @param settling_time  Closed-loop settling-time target [s]
 * @param Ts             Controller sample time [s]
 * @return Advisory horizon values (success = false if inputs are non-positive)
 */
template<typename T>
[[nodiscard]] constexpr MPCHorizonSuggestion<T> suggest_mpc_horizon(T settling_time, T Ts) {
    MPCHorizonSuggestion<T> s{};
    if (!damp::finite_positive(settling_time) || !damp::finite_positive(Ts)) {
        return s;
    }
    const T steps = settling_time / Ts;
    // NP is a template argument: anything near size_t range is not a usable
    // suggestion, and the cast below would be UB past it.
    if (!(steps < static_cast<T>(damp::numeric_limits<size_t>::max() / 2))) {
        return s;
    }
    auto np = static_cast<size_t>(steps);
    if (static_cast<T>(np) < steps) {
        ++np;
    }
    s.prediction_horizon = (np < 2) ? 2 : np;
    const size_t nc = (s.prediction_horizon + 4) / 5; // ceil(NP/5) = 20%
    s.control_horizon = (nc < 2) ? 2 : nc;
    s.settling_time = settling_time;
    s.success = true;
    return s;
}

/**
 * @brief Suggest MPC horizons from the plant's dominant time constant
 *
 * Finds the slowest strictly stable discrete pole of A, converts it to a time
 * constant @f$ \tau = -T_s / \ln|\lambda| @f$, and sizes the horizon to cover
 * @f$ k \cdot \tau @f$ (default k = 4, the ~2% settling criterion) plus the dead time: the
 * steps before every input's move reaches an output, an input delay's delay states included, which
 * design::mpc needs the horizon to cover.
 *
 * Fails (success = false) when the plant has no strictly stable pole to read a
 * timescale from — pure integrator chains (e.g. the double integrator) and
 * unstable plants have no intrinsic settling time. Use the explicit
 * settling-time overload there with your closed-loop target.
 *
 * @param sys                    Discrete-time plant (Ts > 0)
 * @param settle_time_constants  Settling target in time constants (default 4 ≈ 2%)
 * @return Advisory horizon values
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr MPCHorizonSuggestion<T> suggest_mpc_horizon(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    T                                        settle_time_constants = T{4}
) {
    MPCHorizonSuggestion<T> s{};
    if (!damp::finite_positive(sys.Ts)) {
        return s;
    }

    const auto eig = mat::compute_eigenvalues(sys.A);
    //! An m-fold defective unit eigenvalue (an integrator chain) is computed only to
    //! O((eps·‖A‖)^(1/m)): a triple integrator's poles land 1e-6 off 1 in double, and reading
    //! them as a slow stable pole suggests an absurd NP. Their mean is accurate, so the m poles
    //! nearest 1 form an integrator cluster when they lie within 4·NX·(eps·‖A‖)^(1/m) of 1 and
    //! their mean within 4·NX·√(eps·‖A‖); the largest such m is skipped.
    const T                 rel = eps<T>() * sys.A.norm();
    damp::array<size_t, NX> order{};
    damp::array<T, NX>      dist{};
    for (size_t i = 0; i < NX; ++i) {
        order[i] = i;
        dist[i] = damp::abs(eig.values[i] - T{1});
    }
    for (size_t i = 1; i < NX; ++i) {
        for (size_t j = i; j > 0 && dist[order[j]] < dist[order[j - 1]]; --j) {
            damp::swap(order[j], order[j - 1]);
        }
    }
    size_t cluster = 0;
    if (rel > T{0}) {
        const T band_scale = T{4} * static_cast<T>(NX);
        for (size_t m = NX; m > 0 && cluster == 0; --m) {
            damp::complex<T> mean{};
            for (size_t k = 0; k < m; ++k) {
                mean += eig.values[order[k]];
            }
            mean = mean / static_cast<T>(m);
            const T spread = band_scale * damp::exp(damp::log(rel) / static_cast<T>(m));
            if (dist[order[m - 1]] <= spread && damp::abs(mean - T{1}) <= band_scale * damp::sqrt(rel)) {
                cluster = m;
            }
        }
    }
    damp::array<bool, NX> integrator{};
    for (size_t k = 0; k < cluster; ++k) {
        integrator[order[k]] = true;
    }

    T tau_max = T{0};
    for (size_t i = 0; i < NX; ++i) {
        const T mag = damp::abs(eig.values[i]);
        if (integrator[i] || !(mag > T{0}) || !(mag < T{1})) {
            continue; // integrators, unstable and deadbeat poles contribute no timescale
        }
        const T tau = -sys.Ts / damp::log(mag);
        tau_max = (tau > tau_max) ? tau : tau_max;
    }
    if (!(tau_max > T{0})) {
        return s; // no strictly stable pole — supply a settling-time target instead
    }

    size_t dead = 0; // steps before every input's move reaches an output; one that never does adds none
    for (const size_t k : detail::first_reaching_steps(sys.A, sys.B, sys.C, NX)) {
        dead = (k < NX && k > dead) ? k : dead;
    }
    s = suggest_mpc_horizon((settle_time_constants * tau_max) + (static_cast<T>(dead) * sys.Ts), sys.Ts);
    s.time_constant = tau_max;
    return s;
}

} // namespace design

/**
 * @ingroup discrete_controllers
 * @brief Constrained linear MPC (design::mpc): on the measured state, or on the outputs through a
 *        filter (a Kalman gain, placed or given), offset-free when it estimates a disturbance
 *
 * One runtime for every design::mpc, over its estimator, the last template parameter. The tick is
 * update(m) then control(r), or step(r, m) for both; @p r is the reference of the outputs the
 * target holds (held, or a Preview over the horizon), and m is what the design reads:
 *
 * - On the measured state (Estimator = NoEstimator), m is the plant's state x; a design with an
 *   InputDelay holds the delay states itself.
 * - With a filter (a KalmanNoise, ObserverPoles or an ObserverGain), m is the plant's outputs y,
 *   and the public member estimator, a FixedGainObserver with the filter's fixed gain
 *   (design::observer's), reconstructs the state state_estimate() reads. Without a disturbance
 *   model the QP is posed about the target of the reference, as on the measured state.
 * - With a filter and a disturbance model, the filter is on [x; d], holding
 *   deviations from the steady-state target under d̂, and the law is offset-free. update() clamps
 *   d̂ into MPCLimits::disturbance (a DisturbanceLimits among the design's options; unbounded by default), in d's units, as
 *   an LQG's: limits() reads it and set_limits() moves it at run time, with the QP's limits.
 *   disturbance_estimate() reads d̂.
 *
 * A design with a measured disturbance (ND > 0; through a filter, its inputs after u) takes d each
 * tick, after the reference and its feedforward: control(r, d) and step(r, d, m), and the next
 * predict moves a filter with it. One without has no d argument. Feedforward from a planned
 * trajectory (x_ref, u_ref) adds to the target, as on the LQ laws: control(r, x_ref, u_ref) and
 * step(r, x_ref, u_ref, m), or control(r, x_ref, u_ref, d) and step(r, x_ref, u_ref, d, m), the
 * reference and its feedforward first, then what was measured. A design with neither a
 * TrackedOutputs nor a disturbance model is a regulator (NH = 0), as LQR and LQG are, on the
 * measured state or through a filter: it takes no r, control() and step(m), control(d) and
 * step(d, m) about the steady state under d, and the feedforward forms without r; it stores no map
 * of r. A disturbance model holds the outputs it lists at r, every output when it lists none, so an
 * offset-free MPC always takes r.
 *
 * A design about an operating point (the linearization as the plant, or an OperatingPoint option)
 * runs in absolute units: the state or the readings, r, the command and the limits are the plant's
 * own, the QP's deviations from the point formed inside, and operating_point() reads the point.
 * set_operating_point(op) moves it, the limits kept absolute, where everything it moves is a
 * member: on the measured state, and with a filter on ::Tunable and ::Dense.
 *
 * What a design does not have is not there to call: the d forms need a measured disturbance,
 * state_estimate() a filter and disturbance_estimate() an estimated disturbance. estimator is a
 * member of every MPC, an empty NoEstimator with no storage on the measured state.
 *
 * The forms of control, step and track are StateFeedback's, spelled once (detail::TickForms). On a
 * law with one input (NU = 1) the command is a number, as a SISO law's: control and step return T,
 * and applied() and input_target() read one; u, u_ref and back_calculate's u_sat and u_ff take one.
 * With more inputs the command is a ColVec<NU, T>.
 *
 * back_calculate(u_sat) records what went out, predict() holds it as the base of the next move and
 * moves the filter with it. A failed design does not compile when constant-evaluated. While
 * another source drives the plant, track(u, r, m) takes the place of step(r, m), and so in each of
 * its forms, the regulator's track(u, m) too, u the input applied first: a filter predicts with u,
 * so d̂ learns the load the other source holds against, and the next move plans from u_prev = u,
 * so Rdu and, with an ActuatorRateLimits, the Δu box shape the moves away from it. No QP is solved
 * while tracking, and the solver's warm start is left as the last solve left it.
 *
 * @code
 * static constinit MPC law{kRes.as<float>()}; // design::mpc<NP, NC>(plant, w, TrackedOutputs{})
 * law.update(x);                              // the state, or the outputs y with a filter
 * u = law.control(r);
 * @endcode
 *
 * Spelled out, its default Solver is sized for a QP with the u rows alone (NC·NU + 1 decision
 * variables, 2·NC·NU + 1 rows): a design with an ActuatorRateLimits, an OutputLimits, a StateLimits
 * or an InvariantSet has more rows and needs its own, which `MPC law{res}` (and `Law<kRes, T>`)
 * deduces from the design (detail::mpc_default_solver).
 *
 * @note Compare with MATLAB®'s mpcmove(mpcobj, xc, ym, r, v).
 */
template<
    size_t NX,
    size_t NU,
    size_t NY,
    size_t NP,
    size_t NC,
    size_t ND = 0,
    typename T = float,
    typename Solver = design::WarmStartActiveSetSolver<(NC * NU) + 1, (2 * NC * NU) + 1, T>,
    size_t NT_max = 0,
    size_t NXC = 0,
    size_t NYC = 0,
    size_t NID = 0,
    size_t NH = NY,
    size_t NDU = 0,
    typename Estimator = NoEstimator,
    bool OP = false>
class MPC
    : private detail::MPCCore<NX, NU, NY, NP, NC, ND, T, Solver, NT_max, Estimator, NXC, NYC, NID, NH, NDU, OP>,
      public detail::TickForms<
          MPC<NX, NU, NY, NP, NC, ND, T, Solver, NT_max, NXC, NYC, NID, NH, NDU, Estimator, OP>,
          typename detail::MPCCore<NX, NU, NY, NP, NC, ND, T, Solver, NT_max, Estimator, NXC, NYC, NID, NH, NDU, OP>::TickShape> {
    using Core = detail::MPCCore<NX, NU, NY, NP, NC, ND, T, Solver, NT_max, Estimator, NXC, NYC, NID, NH, NDU, OP>;
    using Forms = detail::TickForms<MPC, typename Core::TickShape>; ///< The tick forms, shared with StateFeedback

public:
    using Reference = Core::Reference;       ///< r held over the horizon: a ColVec, one value per held output in braces, or a scalar for one; a tick takes a Preview of the NP steps in its place
    using Preview = Core::Preview;           ///< The reference at steps 1 … NP
    using InputPreview = Core::InputPreview; ///< The input target per move
    using InputTarget = Core::InputTarget;   ///< The input target: held, braced, scalar or per move

    static constexpr size_t NYM = Core::NYM; ///< The measurement m: the plant's state on the measured state, its outputs through a filter
    static constexpr size_t NM = ND;         ///< Measured-disturbance inputs (0: none); through a filter, its inputs after u
    static constexpr size_t NDE = Core::NDE; ///< Disturbance states the filter estimates (0: the measured state, or no disturbance model)
    static constexpr size_t NZ1 = Core::NZ1; ///< QP decision size (moves + slack)
    static constexpr size_t NI1 = Core::NI1; ///< QP constraint rows
    static_assert(NDE == 0 || NH > 0, "An MPC whose filter estimates a disturbance holds the outputs its disturbance model lists at r, every output when it lists none: it takes r.");

    constexpr MPC() = default;

    /** @brief From design::mpc: on the measured state, or with its filter (any noise inputs). A failed design is a compile error when constant-evaluated. The result is in the runtime's scalar: `MPC law{res.as<float>()};`. */
    template<typename Observer>
        requires(detail::mpc_estimator_traits<Estimator>::template built_from<Observer>)
    constexpr explicit MPC(const design::MPCResult<typename Core::Artifacts, Observer, typename Core::TargetResult, NID, NH, (OP ? NY : 0)>& result) : Core(result) {}

    /** @brief From that design with a specific solver instance (for stateful solver policies). */
    template<typename Observer>
        requires(detail::mpc_estimator_traits<Estimator>::template built_from<Observer>)
    constexpr MPC(const design::MPCResult<typename Core::Artifacts, Observer, typename Core::TargetResult, NID, NH, (OP ? NY : 0)>& result, const Solver& solver) : Core(result, solver) {}

    /** @brief The measurement update with `m`: the plant's state, held for the next control (a design with an InputDelay holds the delay states itself), or the outputs through the filter. */
    constexpr void update(const ColVec<NYM, T>& m) { Core::update(m); }

    using Forms::control;
    using Forms::step;
    using Forms::track;

    using Core::applied;
    using Core::back_calculate;
    using Core::clear_input_target;
    using Core::disturbance_estimate;
    using Core::estimator;
    using Core::input_target;
    using Core::input_target_preview;
    using Core::last_cost;
    using Core::last_iterations;
    using Core::last_slack;
    using Core::last_status;
    using Core::limits;
    using Core::operating_point;
    using Core::predict;
    using Core::qp_solver;
    using Core::reset;
    using Core::set_input_target;
    using Core::set_limits;
    using Core::set_operating_point;
    using Core::state_estimate;
    using Core::valid;

private:
    friend Forms;

    // The widest tick, which every form of detail::TickForms forwards to: FF whether the call gave a
    // trajectory. Without one the move is control(r, d)'s, which forms no feedforward.

    template<bool FF, typename R>
    [[nodiscard]] constexpr ColVec<NU, T> tick_control(const R& r, const ColVec<Core::NXP, T>& x_ref, const ColVec<NU, T>& u_ref, const ColVec<ND, T>& d) {
        if constexpr (FF) {
            return Core::control(Core::reference_of(r), x_ref, u_ref, d);
        } else {
            return Core::control(Core::reference_of(r), d);
        }
    }

    template<bool FF, typename R>
    [[nodiscard]] constexpr ColVec<NU, T> tick_step(const R& r, const ColVec<Core::NXP, T>& x_ref, const ColVec<NU, T>& u_ref, const ColVec<ND, T>& d, const ColVec<NYM, T>& m) {
        if constexpr (FF) {
            return Core::step(Core::reference_of(r), x_ref, u_ref, d, m);
        } else {
            return Core::step(Core::reference_of(r), d, m);
        }
    }

    template<bool FF, typename R>
    constexpr void tick_track(const ColVec<NU, T>& u, const R& r, const ColVec<Core::NXP, T>& x_ref, const ColVec<NU, T>& u_ref, const ColVec<ND, T>& d, const ColVec<NYM, T>& m) {
        Core::track(u, Core::reference_of(r), x_ref, u_ref, d, m);
    }
};

namespace detail {

/**
 * @brief The solver `MPC law{res}` runs a design's QP @p Artifacts on, in the scalar `T`: the
 *        warm-started active set of its sizes.
 */
template<typename Artifacts, typename T>
struct mpc_default_solver {
    using type = design::WarmStartActiveSetSolver<Artifacts::NZ1, Artifacts::NI1, T>; ///< The solver
};

/** @brief The measured-disturbance inputs of a design whose QP has @p NDQ disturbance channels: those its filter @p Kalman does not estimate, every one on the measured state. */
template<typename Observer, size_t NDQ, typename T>
inline constexpr size_t mpc_measured_disturbances = NDQ - mpc_estimator_traits<runtime_estimator_t<Observer, T>>::disturbances;

} // namespace detail

/**
 * @brief MPC law{res}: every size of design::mpc's result, its scalar and its filter: on the
 *        measured state, or through its filter's FixedGainObserver (on [x; d] with a disturbance model);
 *        with a MeasuredDisturbance the QP and the target have NDQ = ND̂ + ND disturbance channels.
 *
 * The guide names the artifacts' sizes as its own parameters, where mpc_runtime reads them
 * (MPCArtifacts::nx, …).
 */
template<size_t NXM, size_t NU, size_t NY, size_t NP, size_t NC, size_t NDQ, typename T, size_t NT, size_t NXC, size_t NYC, size_t NDU, typename Observer, typename Target, size_t NID, size_t NH, size_t NYP>
MPC(const design::MPCResult<design::MPCArtifacts<NXM, NU, NY, NP, NC, NDQ, T, NT, NXC, NYC, NDU>, Observer, Target, NID, NH, NYP>&) -> MPC<
    NXM,
    NU,
    NY,
    NP,
    NC,
    detail::mpc_measured_disturbances<Observer, NDQ, T>,
    T,
    typename detail::mpc_default_solver<design::MPCArtifacts<NXM, NU, NY, NP, NC, NDQ, T, NT, NXC, NYC, NDU>, T>::type,
    NT,
    NXC,
    NYC,
    NID,
    NH,
    NDU,
    detail::runtime_estimator_t<Observer, T>,
    (NYP > 0)>;

/** @brief MPC law{res, solver}: as MPC law{res}, with that solver. */
template<size_t NXM, size_t NU, size_t NY, size_t NP, size_t NC, size_t NDQ, typename T, size_t NT, size_t NXC, size_t NYC, size_t NDU, typename Observer, typename Target, size_t NID, size_t NH, size_t NYP, typename Solver>
MPC(const design::MPCResult<design::MPCArtifacts<NXM, NU, NY, NP, NC, NDQ, T, NT, NXC, NYC, NDU>, Observer, Target, NID, NH, NYP>&, const Solver&)
    -> MPC<NXM, NU, NY, NP, NC, detail::mpc_measured_disturbances<Observer, NDQ, T>, T, Solver, NT, NXC, NYC, NID, NH, NDU, detail::runtime_estimator_t<Observer, T>, (NYP > 0)>;

namespace detail {

/** @brief The runtime an MPC design runs as, in the scalar `T`: none for other results. */
template<typename R, typename T>
struct mpc_runtime {};

/** @brief design::mpc runs as MPC: on the measured state, or with its filter, on dense members or on the design's nonzeros (members, or constants of the type). */
template<typename Art, typename Observer, typename Target, size_t NID, size_t NH, size_t NYP, typename T>
struct mpc_runtime<design::MPCResult<Art, Observer, Target, NID, NH, NYP>, T> {
    /** @brief The design's MPC with the estimator @p Estimator. */
    template<typename Estimator>
    using with = MPC<
        Art::nx,
        Art::nu,
        Art::ny,
        Art::np,
        Art::nc,
        mpc_measured_disturbances<Observer, Art::nd, T>,
        T,
        typename mpc_default_solver<Art, T>::type,
        Art::nt_max,
        Art::nxc,
        Art::nyc,
        NID,
        NH,
        Art::ndu,
        Estimator,
        (NYP > 0)>;
    using type = with<runtime_estimator_t<Observer, T>>;                      ///< MPC, its filter's matrices dense members
    static constexpr bool filtered = !damp::is_same_v<Observer, NoEstimator>; ///< Whether it has a filter, which can run on the design's nonzeros
    template<const auto& Res>
    using masked = with<typename observer_runtime<Res, T, Observer>::masked>; ///< MPC with its filter on the design's nonzeros, as members
    template<const auto& Res>
    using on_constants = with<typename observer_runtime<Res, T, Observer>::on_constants>; ///< MPC with its filter on the design's nonzeros, as constants of the type
};

/**
 * @brief Law<kRes, T> of a `constexpr` MPC design with a filter, its base: the MPC with its filter on
 *        the design's nonzeros as constants of the type, its QP data members, and nothing assigned
 *        to it
 */
template<const auto& Res, typename Base, typename T>
struct ConstantMPCLaw : Base {
    /** @brief The design's law. */
    constexpr ConstantMPCLaw() : Base{Res.template as<T>()} {}

    /** @brief There is nothing to replace: the filter is in the type. */
    template<typename Other>
        requires(!damp::is_base_of_v<ConstantMPCLaw, damp::remove_cvref_t<Other>>)
    constexpr ConstantMPCLaw& operator=(const Other& other) {
        static_assert(sizeof(Other) == 0, "This Law<kRes, T> of an MPC holds its filter's matrices as constants of the type, so there is nothing to replace. Law<kRes, T>::Tunable holds them as members and retunes them through its estimator; a member a redesign assigns is Law<kRes, T>::Dense law{kRes.as<T>()};");
        static_cast<void>(other);
        return *this;
    }
};

/**
 * @brief Law<kRes, T>::Tunable of a `constexpr` MPC design with a filter: the MPC with its filter on
 *        the design's nonzeros as members, its QP data members, and nothing assigned to it
 */
template<const auto& Res, typename Base, typename T>
struct TunableMPCLaw : Base {
    /** @brief The design's law. */
    constexpr TunableMPCLaw() : Base{Res.template as<T>()} {}

    /** @brief Nothing replaces the design's filter structure: a retune is the estimator's set_gains(M) or set_gains(res). */
    template<typename Other>
        requires(!damp::is_same_v<damp::remove_cvref_t<Other>, TunableMPCLaw>)
    constexpr TunableMPCLaw& operator=(const Other& other) {
        static_assert(sizeof(Other) == 0, "This is Law<kRes, T>::Tunable of an MPC, its filter on the design's nonzeros: retune the filter with law.estimator.set_gains(M) or set_gains(res.observer). A member a redesign assigns is Law<kRes, T>::Dense law{kRes.as<T>()};");
        static_cast<void>(other);
        return *this;
    }
};

/** @brief An MPC design. */
template<const auto& Res, typename T>
concept mpc_design = requires { typename mpc_runtime<detail::design_t<Res>, T>::type; };

/** @brief An MPC design with a filter, which can run on the design's nonzeros. */
template<const auto& Res, typename T>
concept filtered_mpc_design = mpc_design<Res, T> && mpc_runtime<detail::design_t<Res>, T>::filtered;

} // namespace detail

/**
 * @brief Law<kRes, T> of a `constexpr` MPC design with a filter: the MPC with its filter on the
 *        nonzeros of the design's model and gain, as constants of the type
 *
 * The filter's products are masked by the design's zeros (detail::sparse_mul) and read its
 * nonzeros as constants. The QP's data is dense, and stays in members: set_limits rewrites it (the
 * QP's structure is #227). A failed design does not compile wherever the Law is declared, and
 * nothing is assigned to it. Beside it, `Law<kRes, T>::Tunable` holds the filter's nonzeros as
 * members, retuned through `law.estimator.set_gains(M)` and `law.estimator.set_gains(res.observer)`
 * within that structure, and `Law<kRes, T>::Dense` is the MPC with its filter on dense members,
 * which any design of the shape fits.
 */
template<const auto& Res, typename T>
    requires(detail::filtered_mpc_design<Res, T> && detail::constant_design<Res>)
struct Law<Res, T> : detail::ConstantMPCLaw<Res, typename detail::mpc_runtime<detail::design_t<Res>, T>::template on_constants<Res>, T> {
    using Tunable = detail::TunableMPCLaw<Res, typename detail::mpc_runtime<detail::design_t<Res>, T>::template masked<Res>, T>; ///< The same, the filter's nonzeros members, retuned through `law.estimator`
    using Dense = detail::mpc_runtime<detail::design_t<Res>, T>::type;                                                           ///< The MPC, its filter on dense members: the type of a member a redesign assigns
    static_assert(detail::constant_design_runs<Res.success, Res.status>());                                                      // a failed design does not compile: the error names its status

    using detail::ConstantMPCLaw<Res, typename detail::mpc_runtime<detail::design_t<Res>, T>::template on_constants<Res>, T>::operator=;
};

/**
 * @brief Law<kRes, T> of an MPC design made at start-up: refused where it is constructed, with a
 *        message that names `Law<kRes, T>::Dense`, the MPC it runs as
 *
 * It has no structure and no constants to fold (detail::StartUpLaw): deploy it as
 * `Law<kRes, T>::Dense law{kRes.as<T>()};`.
 */
template<const auto& Res, typename T>
    requires(detail::mpc_design<Res, T> && !detail::constant_design<Res>)
struct Law<Res, T> : detail::StartUpLaw<Res, typename detail::mpc_runtime<detail::design_t<Res>, T>::type> {};

/**
 * @brief Law<kRes, T> of a `constexpr` MPC design on the measured state: derived from its MPC on
 *        members, its ::Dense, which a runtime of the same shape assigned replaces. A failed design
 *        does not compile, as with a filter.
 *
 * Without a filter a `constexpr` design has no structure to fold: its QP data is dense, members
 * that set_limits rewrites, so its ::Tunable is this Law.
 */
template<const auto& Res, typename T>
    requires(detail::mpc_design<Res, T> && detail::constant_design<Res>)
struct Law<Res, T> : detail::mpc_runtime<detail::design_t<Res>, T>::type {
    using Dense = detail::mpc_runtime<detail::design_t<Res>, T>::type; ///< The runtime the design runs as: members
    using Tunable = Law;                                               ///< The Law itself: on the measured state its QP data are members, which set_limits rewrites
    static_assert(detail::member_law_runs<Res>());                     // a failed constexpr design does not compile: the error names its status

    /** @brief The design's law. */
    constexpr Law() : Dense{Res.template as<T>()} {}

    using Dense::operator=;
};

} // namespace damp
