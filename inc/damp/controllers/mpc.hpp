// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file mpc.hpp
 * @brief Designs and runs constrained linear MPC: a condensed QP (`design::mpc`) and the
 *        fixed-budget runtime `damp::MPC`, on the measured state or through a filter (Kalman,
 *        placed at ObserverPoles or given an ObserverGain), offset-free with a disturbance model,
 *        with a DARE terminal cost by default, an opt-in Gilbert–Tan positively invariant terminal
 *        set, and its unconstrained loop certified.
 *
 * Finite-horizon constrained control of a discrete-time plant
 * @f$ x_{k+1} = A x_k + B u_k + B_d d_k,\; y_k = C x_k @f$, where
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
 * on every output of the plant. The reference y_ref is on the outputs the steady-state target holds
 * (every output, or those a TrackedOutputs or a disturbance model lists): @f$ y_{r,k} @f$ is y_ref[k]
 * itself when the target holds every output, else the target's output for y_ref[k], the listed outputs
 * at y_ref[k] and the others where that steady state puts them. @f$ u_{t,k} @f$ is the target's input
 * for y_ref[k], the steady input that holds it, so Ru leaves no offset; an input target set at run time
 * (set_input_target) takes its place. The terminal term is by default
 * @f$ V_f = z_N^\top P z_N @f$, the cost-to-go of this stage cost itself: a DARE on
 * @f$ z = [x - x_t;\; u'_{prev} - u'_t] @f$ with the move as input, solved once at design time,
 * so it is a control Lyapunov function for the Δu form, and it holds the last output's weight
 * (@ref damp::design::DARECost "DARECost" spells it). @ref damp::design::InvariantSet "InvariantSet"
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
 * Soft constraints. A single slack @f$ \varepsilon \ge 0 @f$ relaxes
 * the output rows: @f$ y \le y_{max} + V\varepsilon @f$ with per-channel
 * softness coefficients V (`OutputLimits::softness`, default 1)
 * and penalty @f$ \rho_\varepsilon @f$ (`SlackWeight`). V = 0 makes
 * a row hard. Input and rate constraints are always hard (actuator physics), as MATLAB®'s are by
 * default.
 * This is MATLAB®'s equal-concern-for-relaxation scheme: one slack, so an
 * over-tight output limit degrades gracefully instead of making the QP
 * infeasible.
 *
 * Scaling. Per-channel scale factors are derived automatically from the
 * constraint ranges (max − min where both are finite, else 1) and applied
 * internally, so the QP conditioning does not depend on physical units. The
 * weights are carried onto the scaled signals with them, so the cost is on the
 * signals in their own units and a limit that does not bind leaves the law as it
 * was, as with MATLAB®'s default ScaleFactor of 1. The slack is in those units
 * too. Disturbances are not rescaled (unit scale).
 *
 * Weighting a state that is not an output: add it as an extra
 * (unmeasured) output row in C and weight that row in Qy — the toolbox-standard
 * recipe. On the measured state (no filter) the measurement is the state x and the
 * plant's C still names the outputs the QP weights: C = [1 0] on a position–velocity plant tracks
 * the position with a scalar y_ref and Qy, and C = I with TrackedOutputs{{0}} weights both states
 * while y_ref holds the position alone. There is deliberately no separate state weight
 * (MATLAB®'s linear MPC has none either).
 *
 * y_ref is the reference of the outputs the target holds. Feedforward from a planned trajectory adds
 * to the target, as on the LQ laws: control(y_ref, x_ref, u_ref) and step(y_ref, x_ref, u_ref, y) pose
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
 * solved each tick by the Goldfarb–Idnani active-set solver (controllers/qp_solvers.hpp)
 * under a hard iteration budget. Everything is fixed-size and allocation-free.
 *
 * Feedthrough is not supported: the outputs the QP weights or bounds must have @f$ D = 0 @f$
 * (synthesis fails otherwise). Offset-free tracking under plant/model mismatch or unmeasured
 * disturbances needs a disturbance model and an estimator (design::mpc with a filter, a KalmanNoise, ObserverPoles, or an ObserverGain, and a disturbance model); the velocity form alone rejects only what its integral action sees
 * through the measured state.
 *
 * Unbounded constraint entries use the `numeric_limits` sentinels
 * (`-max()`/`max()`, never infinity — the library builds with
 * -ffinite-math-only); sentinel rows cost nothing in the solver.
 *
 * @note Compare with MATLAB®'s mpc(plant, Ts, p, m, weights) + mpcmove, with
 *       Weights.OV/MV/MVRate/ECR, ManipulatedVariables Targets, measured
 *       disturbances via setmpcsignals, and the built-in estimator (setindist, setoutdist).
 * @see controllers/qp_solvers.hpp for the QP solver
 * @see design/invariant_set.hpp for the Gilbert–Tan terminal set
 * @see estimation/kalman.hpp for the estimator's design, and estimation/fixed_gain_observer.hpp for the
 *      observer that runs it
 * @see "Model Predictive Control: Theory and Practice: A Survey" (García, Prett & Morari, 1989),
 *      Automatica 25(3), https://doi.org/10.1016/0005-1098(89)90002-2
 * @see "Predictive Control with Constraints" (Maciejowski, 2002), ch. 2–3 (the condensed Δu formulation)
 *      and §3.4 (soft constraints)
 * @see "Model Predictive Control: Theory, Computation, and Design" (Rawlings, Mayne & Diehl, 2017), 2nd ed.
 * @see "Linear Systems with State and Control Constraints: The Theory and
 *      Application of Maximal Output Admissible Sets" (Gilbert & Tan, 1991)
 * @see "MPC for Tracking Piecewise Constant References for Constrained Linear Systems"
 *      (Limón, Alvarado, Alamo & Camacho, 2008), Automatica 44(9): the target-augmented set
 * @see "Computing Integrals Involving the Matrix Exponential" (Van Loan, 1978), IEEE TAC 23(3):
 *      the continuous-plant form's period integrals
 *
 * @code
 * // Double integrator, the state measured: track the position, |u| ≤ 0.5, |u̇| ≤ 2 /s (0.2 a tick).
 * constexpr double     kTs = 0.1; // [s]
 * constexpr StateSpace sys{
 *     .A = Matrix{{1.0, kTs}, {0.0, 1.0}},
 *     .B = Matrix{{0.005}, {0.1}},
 *     .C = Matrix{{1.0, 0.0}}, // the output the QP weights and y_ref holds: the position
 *     .Ts = kTs,
 * };
 * constexpr design::ActuatorLimits     limits{.lower = -0.5, .upper = 0.5};
 * constexpr design::ActuatorRateLimits moves{.lower = -2.0, .upper = 2.0}; // per second
 * // y_ref on every output; left out, a regulator: step(x)
 * constexpr auto kRes = design::mpc<15, 5>(sys, design::MPCCost{}, limits, moves, design::TrackedOutputs{});
 * // The position kept under 1.02, hard (the DARE terminal cost is the default, as above):
 * constexpr auto kCapped = design::mpc<15, 15>(
 *     sys, design::MPCCost{}, limits, moves, design::TrackedOutputs{},
 *     design::OutputLimits{.outputs = {0}, .upper = 1.02, .softness = {.upper = {0.0}}});
 *
 * // MATLAB®'s plain finite-horizon cost instead, the loop certified:
 * // design::mpc<15, 5>(sys, design::MPCCost{}, limits, design::TrackedOutputs{}, design::TerminalCost{})
 * static constinit MPC controller{kRes.as<float>()}; // a failed design does not compile
 * // each tick, x the measured state: u = controller.step(y_ref, x);
 * //            controller.back_calculate(u_applied); // when a stage after the law clamps it
 * // about a planned trajectory: u = controller.step(y_ref, x_ref, u_ref, x);
 *
 * // From the position reading alone, offset-free under an unmeasured load at the input:
 * constexpr auto kOffsetFree = design::mpc<15, 5>(sys, design::MPCCost{}, limits, design::TrackedOutputs{},
 *                                                 design::KalmanNoise{.Q = diag(1e-4, 1e-4), .R = 1e-4},
 *                                                 design::InputDisturbance{.walk = 1e-2});
 * static constinit MPC offset_free{kOffsetFree.as<float>()};
 * // each tick, y the position read: u = offset_free.step(y_ref, y);
 * @endcode
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/mpc_core.hpp"
#include "damp/controllers/detail/mpc_design.hpp"
#include "damp/controllers/detail/tick_forms.hpp"
#include "damp/controllers/mpc_shape.hpp"            // IWYU pragma: export
#include "damp/controllers/mpc_types.hpp"            // IWYU pragma: export
#include "damp/controllers/state_feedback_types.hpp" // IWYU pragma: export
#include "damp/design/actuator_limits.hpp"           // IWYU pragma: export
#include "damp/design/bryson_weights.hpp"            // IWYU pragma: export
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/disturbance.hpp" // IWYU pragma: export
#include "damp/design/margins.hpp"     // IWYU pragma: export
#include "damp/design/options.hpp"
#include "damp/design/plant_model.hpp"
#include "damp/design/qp.hpp"              // IWYU pragma: export
#include "damp/design/state_limits.hpp"    // IWYU pragma: export
#include "damp/design/tracked_outputs.hpp" // IWYU pragma: export
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/estimation/kalman.hpp"   // IWYU pragma: export
#include "damp/estimation/observer.hpp" // IWYU pragma: export
#include "damp/holds.hpp"               // IWYU pragma: export (MPCShape{…, .parts = Holds::point})
#include "damp/law.hpp"                 // IWYU pragma: export
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/eigen.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/toolbox/bounds.hpp" // IWYU pragma: export

namespace damp {

namespace design {

/**
 * @brief Designs a constrained linear MPC on a discrete plant, its cost weights per prediction
 *        step.
 *
 * Designs a model-predictive controller (MPC), which plans the moves `Δu` each tick by solving a
 * quadratic program (QP) within the limits on the plant. The plan covers a prediction horizon of
 * `NP` steps and a control horizon of `NC` moves: the template arguments of
 * `design::mpc<NP, NC>`. The limits on `u` and `Δu` are hard, and the limits on outputs and states
 * are soft by default. The options pick the kind of law: an MPC on the measured state, an MPC
 * through a filter (`KalmanNoise`, `ObserverPoles`, or `ObserverGain`), or an MPC with a filter and
 * a disturbance model, which holds `y_ref` without offset. Every kind deploys as `MPC`:
 * `Law<kRes, T>` or `MPC law{res}`.
 *
 * This form takes a discrete plant, and the cost's weights are per prediction step. The plant and
 * the cost are positional, and the options follow in any order, at most one of each kind. The cost
 * is an `MPCCost`, which names no size, or a `BrysonWeights`, its weights from a tolerance per
 * output and input: the design checks it against the plant, and bare braces do not compile. The plant is a `StateSpace`, or a `LinearizationResult`, which carries its operating
 * point. An `OperatingPoint` option names one for a `StateSpace`. On either form, the options say
 * what the law does and how it ticks:
 *
 * - No filter, `TrackedOutputs`, or `MeasuredDisturbance`: a regulator on the measured state, as an
 *   LQR is. It takes no `y_ref`: `control()`, `step(x)`.
 * - `TrackedOutputs{}`: every output is held at `y_ref`, `step(y_ref, x)`. With a list,
 *   `TrackedOutputs{{0}}`, the listed ones are.
 * - `MeasuredDisturbance{Bd}`: a regulator under a known disturbance, given each tick,
 *   `step(d, x)`.
 * - `KalmanNoise`: a regulator through a Kalman filter on the outputs, `step(y)`. With a
 *   `TrackedOutputs{}` too, `step(y_ref, y)`.
 * - `KalmanNoise` and a disturbance model: the filter estimates `[x; d]`, and the law holds `y_ref`
 *   without offset under a constant load.
 * - `KalmanNoise`, a disturbance model, and a `MeasuredDisturbance{Bd}`: the same, with the measured
 *   `d` given each tick and `d̂` estimating the rest.
 * - `ObserverPoles{…}`, `ObserverJordanPoles{…}`, or `ObserverGain{.M}` in place of the
 *   `KalmanNoise`: the same, with the filter's gain placed or given.
 *
 * The QP predicts and weights every output of the plant, the rows of `C`, and bounds the ones an
 * `OutputLimits` lists. `Qy` is `NY × NY`, and an `OutputLimits` index is a row of `C`. The outputs
 * it weights or bounds must have `D = 0`: feedthrough is not supported. To weight a state, make it
 * a row of `C`. On the measured state, `update(x)` takes the plant's state, and `C` only names the
 * outputs, `y = C·x`. With a filter, `C` and `D` are the measured outputs, from which the filter
 * estimates the state.
 *
 * The runtime poses the QP about the steady state `(x_t, u_t)` of the reference, the result's
 * steady-state target (`res.target`), as the LQ laws do. When the target holds every output, the
 * QP's reference at each step is `y_ref` itself. Otherwise it is that steady state's output, so an
 * output that `y_ref` does not cover settles where the target puts it, such as the lean at which
 * gravity balances a load. `Ru` weights the input's deviation from the target's input, so it leaves
 * no offset, and `set_input_target()` replaces that input. The target is an equilibrium, so this QP
 * is the same as one in absolute coordinates. Only the terminal cost and set are on the deviation
 * from the target.
 *
 * With neither a `TrackedOutputs` nor a disturbance model, the law is a regulator and takes no
 * `y_ref`: `control()`, `step(x)`, `control(d)`, `step(d, x)`. Its QP is posed about `x = 0`,
 * `u = 0`, or under a `MeasuredDisturbance` about the steady state that holds every output at 0.
 *
 * About an operating point, from a linearization or from an `OperatingPoint` option, the model is
 * the deviation from the point. The runtime forms the deviations itself, and everything the law
 * takes or reports is absolute: the state or the readings, `y_ref` and a `Preview`, the command,
 * the limits (the options, their getters, and `set_limits()`), the target, the input target, and
 * `back_calculate()`. A planned trajectory `(x_ref, u_ref)` is a difference from the target beside
 * `y_ref`, and absolute on a regulator. A regulator holds the point itself, and a disturbance model
 * estimates what the model about the point leaves out. A linearization that failed is refused with
 * its own status.
 *
 * After the `NC` moves the input is held, and a `HoldSteps` spreads the moves over the horizon. With a `TerminalCost`, each input's first move has to
 * reach a predicted output within `NP` steps, or the law would never use that input. A shorter
 * horizon is refused (`invalid_parameter`), such as `NP = 1` on a model with a one-sample delay. An
 * input with an `Ru` weight is exempt, since `Ru` steers it to its input target, as long as some
 * input reaches an output. The units of `x`, `u`, and `y` and the model's basis do not change the
 * test. The DARE terminal cost weights the state at `NP`, delay states included, so it sees past
 * the horizon and needs no such test. `suggest_mpc_horizon(sys)` counts the dead time into the
 * horizon it suggests.
 *
 * @code
 * // A double integrator sampled at kTs: x = [position, speed], y = the position
 * constexpr double     kTs = 0.1; // [s]
 * constexpr StateSpace sys{
 *     .A = Matrix{{1.0, kTs}, {0.0, 1.0}},
 *     .B = Matrix{{0.005}, {0.1}},
 *     .C = Matrix{{1.0, 0.0}},
 *     .Ts = kTs,
 * };
 * constexpr design::ActuatorLimits     limits{.lower = -0.5, .upper = 0.5};
 * constexpr design::ActuatorRateLimits moves{.lower = -2.0, .upper = 2.0}; // per second
 *
 * // On the measured state: the position held at y_ref, |u| ≤ 0.5 and |u̇| ≤ 2 /s, both hard
 * constexpr auto kRes = design::mpc<15, 5>(sys, design::MPCCost{}, limits, moves, design::TrackedOutputs{});
 * static constinit MPC controller{kRes.as<float>()}; // a failed design does not compile
 * // each tick, x the measured state: u = controller.step(y_ref, x);
 *
 * // From the position read alone, offset-free under a load at the input: a filter and a disturbance model
 * constexpr auto kOffsetFree = design::mpc<15, 5>(sys, design::MPCCost{}, limits, design::TrackedOutputs{},
 *                                                 design::KalmanNoise{.Q = diag(1e-4, 1e-4), .R = 1e-4},
 *                                                 design::InputDisturbance{.walk = 1e-2});
 * static constinit MPC offset_free{kOffsetFree.as<float>()};
 * // each tick, y the position read: u = offset_free.step(y_ref, y);
 * @endcode
 *
 * @tparam NP Prediction horizon in steps (NP ≥ 1; 0 does not compile)
 * @tparam NC Control horizon in moves (1 ≤ NC ≤ NP, else it does not compile; equal to NP with an InvariantSet)
 * @param sys Discrete plant: a `StateSpace`, or a linearization, which carries its operating point. `C` gives its outputs, with `D = 0` on those the QP weights or bounds.
 * @param cost Cost weights, per prediction step: an `MPCCost` or a `BrysonWeights`.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return An @ref MPCResult with the condensed QP, the filter, the target, and the limits the law starts with. Deploy it with `MPC law{res}` or `Law<kRes, T>`.
 *
 * @par Options
 * - `ActuatorLimits`: hard limits on `u` over the control horizon, as MATLAB®'s are by default.
 *   Left out, `u` is unbounded.
 * - `ActuatorRateLimits`: hard limits `Δu ∈ [lower, upper]·Ts` over the control horizon, so the
 *   plan is one a slew-limited actuator can follow, and a clamp on the move applied. The first move
 *   is from the held input `u_prev`. `set_limits()` changes them the same way.
 * - `KalmanNoise`: the law runs on a steady-state Kalman filter's estimate of the state, as
 *   `design::kalman` designs it with the same options, and takes the outputs, `update(y)`. With a
 *   disturbance model the filter estimates `d` too.
 * - `ObserverPoles`, `ObserverJordanPoles`: in place of a `KalmanNoise`, the same filter on the
 *   same model with its gain placed. List one error pole per plant state and per disturbance state.
 *   The delay states take theirs at 0. A disturbance model's `.walk` is not read, only checked for
 *   its size.
 * - `ObserverGain`: in place of a `KalmanNoise`, the same filter on the same model with its gain
 *   `M` given, one row per state of the filter's model and one column per reading. The design
 *   checks it as `design::observer` does: finite, with Schur stable error dynamics. A disturbance
 *   model's `.walk` is not read, only checked for its size.
 * - `InputDisturbance`, `OutputDisturbance`, `PlantDisturbance`, `CustomDisturbance`: with a
 *   filter, which it needs, the law holds `y_ref` without offset. This is the disturbance model of
 *   Muske and Badgwell, and of Pannocchia and Rawlings. The filter estimates `[x; d]`, and `d̂`
 *   enters the QP through `B_d` and `C_d`, so the predictions and the output limits carry it. Each
 *   tick the target holds the outputs in the model's `.outputs` at `y_ref` under `d̂`, or every
 *   output when it lists none. `Qy` and an `OutputLimits` still cover every output:
 *   `CustomDisturbance{.Bd = …, .outputs = {0}}` on a plant with four outputs weights all four,
 *   holds the first at a scalar `y_ref`, and pulls the others to the target's values. More held
 *   outputs than inputs do not compile, and neither does an empty list on a plant with more outputs
 *   than inputs. With as many as inputs the target must be unique (`singular` otherwise). More
 *   disturbance states than outputs do not compile, and the readings must detect the augmented model
 *   (`not_detectable` otherwise,
 *   with a `KalmanNoise`). They do not detect an output disturbance on a plant with a pole at
 *   `z = 1`: use an `InputDisturbance` there, as MATLAB® does on integrating plants.
 * - `MeasuredDisturbance`: a regulator ticks `control(d)` and `step(d, m)`. Beside a disturbance
 *   model, the channels of `d` follow the estimated ones in the QP and the target, `[d̂; d]`.
 * - `DisturbancePreview`: with a `MeasuredDisturbance`, which it needs, a tick also takes `d` at each of
 *   the `NP` periods of the horizon, `step(y_ref, d_ahead, m)`. It goes with every other option. Give it a
 *   move at every period, or a `HoldSteps`.
 * - `TrackedOutputs`: the outputs `y_ref` holds through the target, in the listed order.
 *   `TrackedOutputs{}` is every output, and `TrackedOutputs{{0}}` on a plant with four outputs
 *   takes a scalar `y_ref`. Without it or a disturbance model the law is a regulator and takes no
 *   `y_ref`. The QP still weights every output, and pulls the ones not listed toward `C·x*`. A list
 *   of every output has to be in the plant's order (`bad_index_lists` otherwise), since the
 *   runtime then reads `y_ref` as the QP's reference on each. With as many outputs as inputs the
 *   steady state must be unique. With fewer it is the minimum-norm one that holds every `y_ref`.
 *   The design is refused with `singular` when there is none. More outputs than inputs do not
 *   compile, since no steady state holds them all. A disturbance model beside it takes the offset
 *   off every tracked output, or off the ones in its own `.outputs`, and the others are then in
 *   feedforward alone.
 * - `OutputLimits`: limits on the listed outputs over the whole prediction horizon, soft by
 *   default. They are on the absolute outputs the QP predicts, as MATLAB®'s are on the plant's. A
 *   limit that should follow the reference (a speed window around the commanded speed) is moved at
 *   run time with `set_limits()`. With a disturbance model the predicted
 *   outputs carry `d̂` through `C_d`.
 * - `StateLimits`: limits on the listed predicted states over the whole prediction horizon, soft by
 *   default: a lean, a speed, or a temperature the law must keep within bounds without tracking it.
 *   A soft limit gives by its softness times `ε`, in the state's own units. They share the slack of
 *   the output limits and its price, a `SlackWeight`, and `set_limits()` moves them at
 *   run time. Beside an `InvariantSet`, whose rows do not cover the states,
 *   they do not compile.
 * - `CoupledLimits`: limits on combinations of the inputs, the moves, and the outputs, such as a budget
 *   that two actuators share. They are rows of the QP, hard where a row reads inputs and moves alone and
 *   soft where it reads an output, and `set_limits()` moves them at run time. They
 *   are on `u` as the command and `y` as the QP predicts it, with `d̂` through `C_d`. Beside an
 *   `InvariantSet`, whose rows do not cover them, they do not compile.
 * - `DisturbanceLimits`: clamps `d̂` before the target and the QP read it. `set_limits()` moves it
 *   at run time, with an `InvariantSet` too.
 * - `DARECost`, `InvariantSet`, `TerminalCost`: the terminal option, at most one. Left out, it is
 *   `DARECost{}`. That replaces the last step's output weight with the infinite-horizon cost-to-go
 *   of the Δu stage cost, from a DARE solved once at design time, and adds nothing to the tick. It
 *   needs `Rdu + Ru ≻ 0`, and weights that see every mode on the unit circle (`bad_weights`
 *   otherwise). For example, with `Ru = 0` they do not see an input combination that moves no
 *   weighted output at steady state. An `InvariantSet` adds that cost's terminal set as hard rows,
 *   in room for `NT_max` of them, and needs `NC = NP`, no `StateLimits`, and no `CoupledLimits`. A `TerminalCost` opts
 *   out, which is MATLAB®'s default: its `Qy` (`MPCCost::Qy` when left out) weights the last step
 *   and nothing is weighted past it, so the loop is stable only if the horizon covers its settling.
 *   With any of them, the design certifies the loop the law closes while no limit is active (see
 *   Algorithm).
 * - `QPIterations`: the QP's iteration budget each tick. Left out, it is ten times the sum of the
 *   moves, both ends of every limit over the horizon, the terminal rows, and two for the slack
 *   where there are output, state, or coupled limits. With an `IntegerInputs` it counts
 *   what the search visits, and is 16 relaxations for each integer move, or with every input an integer 256 nodes.
 * - `IntegerInputs`: the listed inputs take integer values, and each tick searches the integer plans, by a
 *   sphere decoder where every input is listed and by branch and bound where one is not. It goes with every other option but an `InvariantSet`, which does not compile
 *   beside it. The steady state of `y_ref` that the plan is posed about, and an operating point's `u`,
 *   need not be integers.
 * - `HoldSteps`: the periods each of the `NC` planned moves is held, `NP` together: a long horizon with
 *   few moves (move blocking). It goes with every other option. With an `InvariantSet`, which needs
 *   `NC = NP`, every hold is 1.
 * - `InputDelay`: the output cost is integrated exactly over each period, with the plant holding
 *   the older command until each input's switch. An MPC on the measured state takes the plant's
 *   state, `update(x)`, and holds the delay states itself, from the input `back_calculate()`
 *   recorded or else its own command. A filter carries them, as `design::kalman` with the same
 *   delay does. No decision can change the first outputs of the horizon, so a longer delay needs a
 *   longer `NP`.
 * - `OutputDelay`: the filter and the target are those of `design::observer` (`design::kalman` for
 *   a noise) on the same delays. The late readings' delay states are in the filter alone, and the
 *   QP's model and weights are the same as without the delay.
 * - `OperatingPoint`: the QP's rows are the limits less the point, each input delay state is at
 *   `u_op`, and the filter and the target carry the point, so the law works in absolute units.
 * - `InitialEstimate`: x̂₀ of the MPC's filter, which the law's `reset()` returns to, as
 *   `estimator.reset(x0)` takes it. Only an MPC with a filter spec takes it.
 * - `InnovationGate`: the largest normalized innovation squared of a reading that the MPC's filter takes, with a
 *   `KalmanNoise`. A reading past it is rejected: the law commands from the prediction, and `last_status()` says so.
 *
 * @par Errors
 * - `invalid_sample_time`: the plant is not discrete. For a continuous plant, call
 *   `mpc(plant, Ts, …)`.
 * - `bad_index_lists`: a `TrackedOutputs`, a disturbance model, an `OutputLimits`, or a
 *   `StateLimits` lists an index out of range or twice, a list of every output is not in the plant's
 *   order, or a disturbance model lists an output that the `TrackedOutputs` beside it does not. An
 *   `IntegerInputs` lists an input out of range or twice.
 * - `non_finite_model`: an entry of the plant, of `B_d`, or of `C_d` that is not finite.
 * - `bad_weights`: feedthrough on an output the QP weights or bounds, or that a `CoupledLimits` reads. A weight (an `MPCCost`'s, or the `Qy` of a `TerminalCost`)
 *   that is not finite, symmetric, and positive semidefinite, a tolerance of a `BrysonWeights` that is neither
 *   finite and positive nor +∞, or a `SlackWeight` that is not finite and positive. `Rdu + Ru` not positive definite under the DARE cost, or a mode on the unit
 *   circle that no weight sees. A negative or non-finite softness. A noise or a `.walk` that
 *   `design::kalman` refuses.
 * - `invalid_parameter`: an `ActuatorLimits`, `ActuatorRateLimits`, `OutputLimits`, `StateLimits`,
 *   `CoupledLimits`, or `DisturbanceLimits` that is not a box (an end that is not finite, or a lower
 *   end above its upper one). A matrix of a `CoupledLimits` with an entry that is not finite, or a row
 *   of it that is 0 in all three. Hard rows of a `CoupledLimits` on the inputs alone that no input inside
 *   the `ActuatorLimits` meets, one alone or all together. A limit that leaves an input of an `IntegerInputs` no integer, or a rate limit there
 *   that allows less than a step a tick. A `HoldSteps` with a hold of 0, or whose holds are not `NP`
 *   together. `QPIterations{0}`. An `InvariantSet::target_margin` outside `(0, 1)`. With a `TerminalCost`, an
 *   input with no `Ru` whose first move reaches no output within `NP` steps. A pole of
 *   `ObserverPoles` or an entry of an `ObserverGain` that is not finite. An operating point or an
 *   `InitialEstimate` with an entry that is not finite. An `InnovationGate::max_nis` that is not finite and positive.
 * - `singular`: the QP's Hessian is not positive definite, which `Rdu ≻ 0` or `Ru ≻ 0` rules out
 *   (`as<U>()` checks it again in the scalar `U`, and where it refuses the design, `Law<kRes, U>`
 *   does not compile). The target's steady state is not unique
 *   (`NZ = NU`), or none holds every `y_ref` (`NZ < NU`). `ObserverPoles` on a plant whose `C` is
 *   rank-deficient.
 * - `not_stabilizable`: the loop the law closes while no limit is active is not Schur stable. A
 *   mode on or outside the unit circle that the move cannot reach. An `ObserverGain` whose error
 *   dynamics are not Schur stable.
 * - `not_detectable`: the readings do not detect the disturbance model's augmented states, with a
 *   `KalmanNoise`.
 * - `not_placeable`: `ObserverPoles` whose placement fails, as it does when the readings do not
 *   detect a disturbance model's states, or that the gain misses by more than 5 % for rounding.
 * - `not_converged`: the terminal cost's DARE does not converge. The set of an `InvariantSet` does
 *   not fit its `NT_max` rows, is not closed within 32 iterations, or is empty. The target's
 *   least-squares solve does not converge. The eigenvalues of an `ObserverGain`'s error dynamics do
 *   not converge.
 * - `not_at_rest`: the plant is a linearization whose point is not an equilibrium of its model
 *   (`LinearizationResult::drift`). The QP's deviation model would rest at `x_op` under `u_op`,
 *   where the model moves.
 * - `output_offset`: the plant is a linearization without an `OperatingPoint` whose output at the
 *   origin, `h(0, 0)`, is not 0. The law, about no point, would take that offset for a deviation.
 * - `margins_not_met`: with a `Require`, the loop misses a margin it asks for (the result's `margins` say which); a
 *   `Require` field out of its domain is `invalid_parameter`.
 *
 * @par Algorithm
 * The QP is condensed on the model augmented with the held input and the disturbance, the state the
 * runtime solves from:
 * @f[
 *   \tilde A = \begin{bmatrix} A & B' & B_d \\ 0 & I & 0 \\ 0 & 0 & I \end{bmatrix},\quad
 *   \tilde B = \begin{bmatrix} B' \\ I \\ 0 \end{bmatrix},\quad
 *   \tilde C = [\,C' \;\; 0 \;\; 0\,],
 * @f]
 * where the primes denote the scaled `B` and `C`. The design scales each input and output by the
 * range of its limits, and each row of a `CoupledLimits` by its own: the upper end less the lower
 * where both are finite and 1 otherwise (and 1 on an input of an `IntegerInputs`), so the QP's
 * conditioning does not depend on the units. The weights are carried onto the scaled signals
 * with the scales, so the cost is on the signals in their own units, and a limit that does not bind
 * leaves the law as it was. The slack is in those units too, and a disturbance is not scaled. The
 * horizon cost condenses into
 * @f$ \tfrac{1}{2} \zeta^\top H \zeta + f^\top \zeta @f$ over @f$ \zeta = [Z; \varepsilon] @f$,
 * with @f$ Z = [\Delta u_0; \dots; \Delta u_{NC-1}] @f$ and
 * @f$ f = [F_x \tilde x_0 - F_r y'_r - F_{ut} u'_t;\; 0] @f$. The hard limits on `u` and `Δu` and
 * the limits on outputs, states, and combinations stack as two-sided rows, one per limit:
 * @f$ A_{con} \zeta @f$ between @f$ b_{lower} + B_{map}\tilde x_0 @f$ and
 * @f$ b_{upper} + B_{map}\tilde x_0 @f$, each end with its own softness on `ε`. After the `NC`
 * moves the input is held (`Δu = 0`), which the augmented model carries. With a `HoldSteps`, each move
 * enters the predictions at the period where the holds before it end. A `DisturbancePreview` adds to
 * `f` a map of `d`'s moves over the horizon, and to both bounds the free response to them, which the tick
 * simulates. Each tick the runtime
 * solves the QP with the Goldfarb–Idnani active-set solver under its iteration budget.
 * `MPC law{res, ADMMSolver{}}` names another solver.
 *
 * Without a terminal option, the last step's output weight is replaced by the cost-to-go of the
 * stage cost itself, @f$ V_f = z_N^\top P z_N @f$ on @f$ z = [x - x_t;\, u'_{prev} - u'_t] @f$,
 * from a DARE on the Δu form solved once at design time. An `InvariantSet` adds the maximal
 * positively invariant set of its terminal law, augmented with the constant target, as hard rows on
 * @f$ z_N @f$.
 *
 * The design certifies the loop. With no limit active the law is linear, `Δu′₀ = −K·z` plus the
 * terms of the reference and the disturbance. The design checks the poles of the loop it closes on
 * its model, `eig(A_z − B_z·K)` in the Δu form, as it checks a given gain's: each must be inside
 * the unit circle. The weights of a `TerminalCost` are tested first, as the DARE tests those of the
 * terminal cost: if they do not see a mode on the unit circle, the law would leave that mode where
 * it is, and the design is refused with `bad_weights`. With the DARE cost and `NC = NP`, the loop
 * is the terminal LQR's. The check also covers `NC < NP`, where the terminal cost's argument does
 * not hold, and a `TerminalCost`. With a filter, the loop checked is the law's, and the filter's
 * poles are certified by its own design (separation). The certificate does not cover a limit that
 * becomes active. An `InvariantSet` is what keeps the constrained loop stable and feasible.
 *
 * With a disturbance model, the filter's model is augmented with `ND` integrating disturbances,
 * @f[
 *   x_{k+1} = A x_k + B u_k + B_d d_k,\qquad d_{k+1} = d_k,\qquad
 *   y_k = C x_k + C_d d_k + D u_k ,
 * @f]
 * which the readings detect when they detect the plant's own states, @f$ (C, A) @f$, and
 * @f[
 *   \operatorname{rank} \begin{bmatrix} A - I & B_d \\ C & C_d \end{bmatrix} = NX + ND .
 * @f]
 * Each tick the steady-state target holds the outputs the model lists,
 * @f$ z = C_z x + C_{d,z} \hat d @f$, at `y_ref` under the estimate:
 * @f[
 *   \begin{bmatrix} A-I & B \\ C_z & 0 \end{bmatrix}
 *   \begin{bmatrix} x_t \\ u_t \end{bmatrix}
 *   =
 *   \begin{bmatrix} -B_d\hat d \\ y_{\mathrm{ref}} - C_{d,z}\hat d \end{bmatrix},
 * @f]
 * solved once at design time for unit `d` and `y_ref` (the result's `target`). The QP is posed in
 * deviations from @f$ (x_t, u_t) @f$. At a steady state of the closed loop the innovation is zero,
 * so the readings match the model with `d̂`, and `z = y_ref` whatever the true disturbance or model
 * error. The law then has no offset under constant disturbances and plant/model mismatch. The
 * filter holds deviations from the target, so the QP's gradient stays a sum of small terms however
 * far the plant is from zero (a temperature at 200 °C, a position in metres at micrometre
 * precision).
 *
 * @note Compare with MATLAB®'s `mpc(plant, Ts, p, m)`, with `p = NP` and `m = NC`, its built-in
 *       estimator (`setindist`, `setoutdist`, `getEstimator`) and `mpcmove(mpcobj, xc, ym, r)`.
 * @see "Predictive Control with Constraints" (Maciejowski, 2002), ch. 2–3: the condensed Δu
 *      formulation
 * @see "Disturbance modeling for offset-free linear model predictive control" (Muske &
 *      Badgwell, 2002), Journal of Process Control 12(5)
 * @see "Disturbance Models for Offset-Free Model-Predictive Control" (Pannocchia & Rawlings,
 *      2003), AIChE Journal 49(2)
 * @see "Offset-free reference tracking with model predictive control" (Maeder, Borrelli &
 *      Morari, 2009), Automatica 45(9)
 * @see damp::MPC, design::suggest_mpc_horizon(), design::observer(), design::kalman(), design::solve_qp()
 */
template<size_t NP, size_t NC, PlantModel P, typename Cost = detail::Unspelled, typename... Opts>
    requires(!damp::is_arithmetic_v<Cost>)
[[nodiscard]] constexpr auto mpc(const P& sys, const Cost& cost = Cost{}, const Opts&... opts) {
    return detail::required(detail::plant_of(sys), detail::mpc_spec_of<detail::Domain::plant, NP, NC>(sys, detail::plant_scalar_t<P>{0}, cost, opts...), opts...);
}

/**
 * @brief Designs a constrained linear MPC from a continuous plant and a continuous cost, its QP on
 *        the ZOH model at Ts and its weights per second.
 *
 * The QP is that of `design::mpc(discretize(plant, Ts), …)`, with the cost in continuous time, as
 * in the sampled-data LQ designs, `state_feedback(plant, Ts, …)`. `Qy` weights the output error
 * integrated over each period, exactly, under the held input, and the `Qy` of a `TerminalCost`
 * weights the last period's. `Ru` weights the input's deviation integrated over the period. `Rdu`
 * weights the input rate `Δu / Ts`, so a move costs `Δuᵀ·Rdu·Δu / Ts`. A DARE terminal cost (the
 * default, and that of an `InvariantSet`) is the cost-to-go of that period cost. The same weights
 * at a shorter `Ts`, with `NP` and `NC` rescaled to the same time in seconds, give nearly the same
 * loop.
 *
 * The options are those of `mpc(sys, cost, opts…)` and mean the same. The design is refused as the
 * discrete form is, and as below.
 *
 * @tparam NP Prediction horizon in steps (NP ≥ 1; 0 does not compile)
 * @tparam NC Control horizon in moves (1 ≤ NC ≤ NP, else it does not compile; equal to NP with an InvariantSet)
 * @param plant Continuous plant: a `StateSpace`, or a linearization, which carries its operating point. `C` gives its outputs, with `D = 0` on those the QP weights or bounds.
 * @param Ts Sample period of the law [s], finite and positive.
 * @param cost Continuous-time cost, its weights per second: an `MPCCost` or a `BrysonWeights`, whose `.du_max` is a rate.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return An @ref MPCResult at Ts. Deploy it with `MPC law{res}` or `Law<kRes, T>`.
 *
 * @par Options
 * - `OutputLimits`: holds at the samples. Nothing bounds the output between them.
 *
 * @par Errors
 * - `invalid_sample_time`: the plant is already discrete, or `Ts` is not finite and positive.
 * - `invalid_parameter`: an `InputDelay` or an `OutputDelay` that is negative, not finite, or longer
 *   than its `N·Ts`.
 * - `non_finite_model`: an entry of the plant that is not finite.
 * - `bad_weights`: a weight that is not finite once the plant is sampled.
 * - `not_converged`: the plant does not discretize, since the model overflows within one period.
 * - `margins_not_met`: with a `Require`, the loop misses a margin it asks for (the result's `margins` say which); a
 *   `Require` field out of its domain is `invalid_parameter`.
 *
 * @par Algorithm
 * Each period's integral is a quadratic form in the state, the input, the disturbance, and the
 * reference, cross terms included. One Van Loan exponential computes it exactly, as the
 * sampled-data LQ designs discretize their cost. The cost is
 * @f[
 *   J = \sum_{k=0}^{NP-1} \int_{kT_s}^{(k+1)T_s} \lVert y(t) - y_{r,k} \rVert^2_{Q_y} dt + V_f
 *     + \sum_{k=0}^{NC-1} T_s \Bigl( \bigl\lVert \tfrac{\Delta u_k}{T_s} \bigr\rVert^2_{R_{\Delta u}}
 *     + \lVert u_k - u_{t,k} \rVert^2_{R_u} \Bigr) + \rho_\varepsilon\, \varepsilon^2,
 * @f]
 * with @f$ y(t) = C x(t) + D u_k @f$ under the held input. @f$ R_{\Delta u} @f$ is on the rate
 * @f$ \Delta u/T_s @f$ (the Riemann sum of @f$ \int \dot u^\top R_{\Delta u} \dot u\, dt @f$).
 * @f$ V_f @f$ is the cost-to-go of this period cost from @f$ z_{NP} @f$. With a `TerminalCost`
 * there is no @f$ V_f @f$, and @f$ Q_{y,N} @f$ weights the last period.
 *
 * @see "Computing Integrals Involving the Matrix Exponential" (Van Loan, 1978), IEEE TAC 23(3)
 * @see state_feedback(plant, Ts, …) for the same discretization of an LQ cost
 */
template<size_t NP, size_t NC, PlantModel P, typename Cost = detail::Unspelled, typename... Opts>
[[nodiscard]] constexpr auto mpc(const P& plant, damp::type_identity_t<detail::plant_scalar_t<P>> Ts, const Cost& cost = Cost{}, const Opts&... opts) {
    return detail::required(detail::plant_of(plant), detail::mpc_spec_of<detail::Domain::sampled, NP, NC>(plant, Ts, cost, opts...), opts...);
}

/** @brief Refuses a call without its two horizons, `mpc(plant, …)` or `mpc<NP>(plant, …)`. */
template<size_t NP = 0, PlantModel P, typename Second = detail::Unspelled, typename Third = detail::Unspelled, typename... Opts>
constexpr auto mpc(const P& /*plant*/, const Second& /*Ts or cost*/ = Second{}, const Third& /*cost or option*/ = Third{}, const Opts&... /*opts*/) {
    static_assert(
        detail::mpc_horizons<NP, 0>,
        "design::mpc takes its horizons as template arguments: design::mpc<NP, NC>(plant, kTs, cost, opts...), NP steps of prediction and NC moves of control, "
        "1 <= NC <= NP. design::suggest_mpc_horizon gives a pair from the settling time."
    );
    return detail::Unspelled{};
}

/**
 * @struct MPCHorizonSuggestion
 * @brief Holds the horizons `suggest_mpc_horizon` suggests for an MPC.
 *
 * `NP` and `NC` are template arguments of `design::mpc`, so they are read once, at compile time,
 * from a `constexpr` suggestion:
 *
 * @code
 * constexpr auto h = design::suggest_mpc_horizon(sys);
 * static_assert(h.success);
 * constexpr auto kMpc = design::mpc<h.prediction_horizon, h.control_horizon>(sys, design::MPCCost{});
 * @endcode
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct MPCHorizonSuggestion {
    size_t prediction_horizon{0}; ///< Suggested prediction horizon NP [steps], at least 2
    size_t control_horizon{0};    ///< Suggested control horizon NC [moves], at least 2
    T      time_constant{};       ///< Slowest stable time constant τ of the plant [s]; 0 from a settling time you give
    T      settling_time{};       ///< Settling time the prediction horizon covers [s], the plant's dead time included
    bool   success{false};        ///< True when there is a suggestion; false leaves both horizons at 0
};

/**
 * @brief Suggests an MPC's horizons from the settling time you want of the closed loop.
 *
 * Suggests the prediction and control horizons, `NP` and `NC`, of a `design::mpc`. The prediction
 * horizon covers the settling time, and the control horizon is 20% of it. More moves than that
 * change the first move little, and make the QP larger. A `HoldSteps` spreads fewer moves over the same
 * horizon. A very large `NP` means that `Ts` is shorter than the plant needs: consider a slower tick.
 *
 * This form takes the settling time. It is the one for a plant with no settling time of its own,
 * such as a double integrator or an unstable plant.
 *
 * @code
 * constexpr double kTs = 0.01;
 * constexpr auto   h = design::suggest_mpc_horizon(0.5, kTs); // 0.5 s: NP = 50, NC = 10
 * static_assert(h.success);
 * constexpr auto kMpc = design::mpc<h.prediction_horizon, h.control_horizon>(sys, design::MPCCost{});
 * @endcode
 *
 * @param settling_time Settling time the closed loop should reach [s], finite and positive.
 * @param Ts Sample period of the controller [s], finite and positive.
 * @return An @ref MPCHorizonSuggestion. Its `success` is false when an argument is not finite and
 *         positive, or when `settling_time / Ts` is too large for a `size_t`.
 *
 * @par Algorithm
 * @f[
 *   NP = \max\!\left(\left\lceil \frac{t_s}{T_s} \right\rceil,\, 2\right),\qquad
 *   NC = \max\!\left(\left\lceil \frac{NP}{5} \right\rceil,\, 2\right) .
 * @f]
 *
 * @note Compare with MATLAB®'s Model Predictive Control Toolbox™ guidelines for choosing `p` and
 *       `m`.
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

namespace detail {

/**
 * @brief Which of the poles @p values form an integrator cluster, @p rel = ε·‖A‖ the roundoff of
 *        computing them
 *
 * An m-fold defective unit eigenvalue (an integrator chain) is computed only to O(rel^(1/m)): a
 * triple integrator's poles land 1e-6 off 1 in double, and reading them as a slow stable pole
 * suggests an absurd NP. Their mean is accurate, so the m poles nearest 1 form an integrator cluster
 * when they lie within 4·NX·rel^(1/m) of 1 and their mean within 4·NX·√rel; the largest such m is
 * the cluster.
 */
template<size_t NX, typename T>
[[nodiscard]] constexpr damp::array<bool, NX> integrator_poles(const damp::array<damp::complex<T>, NX>& values, T rel) {
    damp::array<size_t, NX> order{};
    damp::array<T, NX>      dist{};
    for (size_t i = 0; i < NX; ++i) {
        order[i] = i;
        dist[i] = damp::abs(values[i] - T{1});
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
                mean += values[order[k]];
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
    return integrator;
}

} // namespace detail

/**
 * @brief Suggests an MPC's horizons from the slowest stable time constant of a discrete plant.
 *
 * This form reads the settling time off the plant: `settle_time_constants` times its slowest stable
 * time constant, plus its dead time. The dead time is the steps before the move of every input has
 * reached an output, the delay states of an input delay included. An MPC with a `TerminalCost`
 * needs a horizon that covers it.
 *
 * A plant with no strictly stable pole has no settling time to read, such as a chain of integrators
 * or a plant whose poles are all unstable. The suggestion then fails: give the settling time you
 * want instead.
 *
 * @param sys Discrete plant.
 * @param settle_time_constants Time constants in the settling time. The default, 4, is settling to
 *                              about 2%.
 * @return An @ref MPCHorizonSuggestion. Its `success` is false when the plant is continuous, or has
 *         no strictly stable pole.
 *
 * @par Algorithm
 * A pole @f$\lambda@f$ of @f$A@f$ has the time constant @f$\tau = -T_s / \ln|\lambda|@f$. Poles at
 * the origin, on the unit circle, and outside it are left out, and so is a cluster of computed poles
 * that rounding has moved off @f$z = 1@f$.
 */
template<StateSpaceModel Sys>
[[nodiscard]] constexpr MPCHorizonSuggestion<typename Sys::scalar> suggest_mpc_horizon(
    const Sys&           sys,
    typename Sys::scalar settle_time_constants = 4
) {
    constexpr size_t NX = Sys::states;
    using T = Sys::scalar;
    MPCHorizonSuggestion<T> s{};
    if (!damp::finite_positive(sys.Ts)) {
        return s;
    }

    const auto eig = mat::eigenvalues(sys.A);
    const auto integrator = detail::integrator_poles(eig.values, eps<T>() * sys.A.norm());

    T tau_max = T{0};
    for (size_t i = 0; i < NX; ++i) {
        const T mag = damp::abs(eig.values[i]);
        if (integrator[i] || !(mag > T{0}) || !(mag < T{1})) {
            continue; // integrators, unstable, and deadbeat poles contribute no timescale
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

// An explicit MPC's design, defined in explicit_mpc.hpp, which MPC's constructor takes.
template<typename Mpc, typename Regions>
struct ExplicitMPCResult;

} // namespace design

/**
 * @ingroup discrete_controllers
 * @brief Runs a model-predictive controller on the measured state, or on an estimator's estimate of
 *        it.
 *
 * One type runs every design of `design::mpc`. Each tick solves the design's QP for the planned
 * moves and applies the first. `MPC law{res.as<float>()}` deduces the law from the result, and
 * `Law<kRes, float>` names it for a struct member.
 *
 * @code
 * // A double integrator, its state x = [position, speed] measured: the position held at y_ref
 * constexpr StateSpace plant{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
 * constexpr double kTs = 0.1; // [s]
 * constexpr auto kRes = design::mpc<15, 5>(
 *     plant, kTs, design::MPCCost{},
 *     design::ActuatorLimits{.lower = -0.5, .upper = 0.5},
 *     design::TrackedOutputs{});
 *
 * static constinit MPC law{kRes.as<float>()};
 *
 * // each tick, the position wanted y_ref and the state x read, both in float:
 * const float u = law.step(y_ref, x); // inside [−0.5, 0.5]
 * @endcode
 *
 * @par What it reads
 * - With no estimator, `update(m)` takes the plant's state x. With an `InputDelay`, the law holds
 *   the delay states itself.
 * - With an estimator (a `KalmanNoise`, `ObserverPoles`, or an `ObserverGain`), it takes the plant's
 *   outputs y. The member `estimator` is the `FixedGainObserver` that estimates the state, which
 *   `state_estimate()` reads.
 * - With an estimator and a disturbance model, the estimator is on `[x; d]`, and the law holds
 *   `y_ref` without offset. `disturbance_estimate()` reads d̂.
 *
 * What a design does not have is not there to call: the function does not compile.
 *
 * @par Tick order
 * `step()` is one tick: `predict()`, then `update(m)`, then `control()`, which solves the QP. To
 * write the command as soon as it is computed, call the parts yourself: `update(m)`, `control(…)`,
 * write the command, `back_calculate(u_sat)` where a stage after the law clamps it, then
 * `predict()`. `predict()` takes the input applied as the base of the next move, and moves the
 * estimator and the delay states with it.
 *
 * @par Arguments
 * The arguments go in one order: `y_ref`, then a planned trajectory `x_ref, u_ref`, then the
 * measured disturbance `d`, then the measurement `m`. `control()` takes the ones before `m`. They
 * are the forms of `StateFeedback`.
 *
 * With one input (`NU = 1`) the command is a number of type `T`, as on a SISO law, and so is what
 * `last_command()` and `input_target()` return. `u`, `u_ref`, `u_sat`, and `u_ff` take a number too. With
 * more inputs the command is a `ColVec<NU, T>`. The law names these types: `Command` is the command,
 * `State` is `x_ref`, a `ColVec` of the plant's states (`ModelState` with the delay states of an
 * `InputDelay` after them), and `Measurement` is `m`, the plant's state on a law that measures it,
 * else the readings `y` of its estimator.
 *
 * The declarations under Object functions name the types and sizes of the forms: `Command` is the
 * command, `T` or `ColVec<NU, T>`; `R` is `y_ref`, a `Reference` or a `Preview`; `X` is `x_ref`, a
 * `State` or a `ModelState`; `D` is the measured disturbance `d`, a `ColVec<NM, T>` or a
 * `MeasuredPreview`; `NM` is that of the measured disturbance `d`; and `NIn` is that of
 * the measurement `m`, the state on the measured state or the outputs through a filter (`NYM`).
 *
 * @par Reference
 * With `TrackedOutputs` or a disturbance model, the law takes `y_ref` and holds those outputs at
 * it. `y_ref` is one value per output, held over the horizon, or a `Preview`: the reference at each
 * of the `NP` steps ahead. The last one is held after the horizon: the terminal cost, and the rows of an
 * `InvariantSet`, are about its steady state. Without a list of outputs or a disturbance model, the law is
 * a regulator and takes no `y_ref`.
 *
 * `x_ref` and `u_ref` feed a planned trajectory forward. Beside `y_ref` they are a difference,
 * which adds to the target's steady state. On a regulator they are the trajectory itself. The plan
 * carries `x_ref` forward on the model, so it follows without lag a trajectory that the model
 * follows. The limits on outputs and states stay on the plant's own values.
 *
 * With an `InputDelay`, an `x_ref` of the plant's states takes `u_ref` as each delay state's
 * reference, which is exact at a steady state. An `x_ref` of the whole model gives each delay state
 * its own, so the law follows a moving trajectory exactly: the plant's states, then the inputs of
 * the last N ticks, `[x; v(k−1); …; v(k−N)]`, as `StateFeedforward` takes them and `OutputInverse`
 * returns them. The plan's own move, `u_ref` less `v(k−1)`, is then known, and `Rdu` weighs what the
 * command moves beyond it.
 *
 * With a `MeasuredDisturbance`, each tick takes d, holds it over the horizon, and gives it to the
 * estimator at the next `predict()`. With a `DisturbancePreview` among the design's options, a
 * tick also takes a `MeasuredPreview` in place of d: an array of `NP` values, where entry k acts
 * from sample k to sample k + 1, and entry 0 is the d of a tick without one. The last value is held after
 * the horizon, and the estimator takes entry 0.
 *
 * The two previews start one sample apart: `Preview` entry 0 is `y_ref` at sample 1, the first output a
 * move reaches, and `MeasuredPreview` entry 0 is d from sample 0, now. From one timeline with the present
 * at n, entry k of the first is r(n + k + 1), and of the second d(n + k). On a continuous plant, whose
 * cost is integrated over each period, entry k of both covers period k.
 *
 * @par Input target
 * `Ru` pulls each input toward the input that holds `y_ref`. `set_input_target(u)` sets another
 * target, such as a preferred valve opening or the cheaper of two actuators. `Ru` then trades it
 * against the outputs, so a target off the input that holds `y_ref` leaves an offset.
 * `clear_input_target()` returns to the default.
 *
 * @par Limits
 * The limits are the design's, and `set_limits()` changes them at run time. The ones on `u` and
 * `Δu` are hard, and the command is clamped into them whatever the solver returns. The ones on
 * outputs and states are soft by default. The ones on combinations (a `CoupledLimits`) are hard on
 * inputs and moves and soft with an output. A limit on d̂ (a `DisturbanceLimits`) is not in the QP:
 * `update()` clamps the estimate into it.
 *
 * `set_limits()` takes the options that the design takes, one or more of `ActuatorLimits`,
 * `ActuatorRateLimits`, `OutputLimits`, `StateLimits`, `CoupledLimits`, and `DisturbanceLimits`. The kinds left out stay as
 * they are, and an end left out of an option is unbounded. A getter for each kind returns the option in force. To move
 * one end, read the option, change it, and set it:
 * @code
 * auto lim = law.actuator_limits();
 * lim.upper[0] = 0.4f; // a weaker supply
 * if (!law.set_limits(lim)) {
 *     // refused, and nothing changed: the table below says when
 * }
 * @endcode
 *
 * The rows of the QP are the design's, and `set_limits()` moves their ends alone. The list of an `OutputLimits` or a `StateLimits`,
 * the matrices of a `CoupledLimits`, and the softness of each stay as designed: the getter returns them with the
 * ends, and `set_limits()` refuses an option with others. An option written anew therefore repeats the design's
 * softness where that is not the default.
 *
 * @par Operating point
 * A design on a linearization, or with an `OperatingPoint` option, runs in absolute units: the
 * state or the readings, `y_ref`, the command, the limits, and the input target are the plant's own.
 *
 * @par Handing over
 * While another source drives the plant (an operator, another law), call `track(u, …)` in place of
 * `step(…)`: the same arguments, after the input applied u. An estimator predicts with u, so d̂
 * learns the load that the other source holds against. The next move then starts from u, so `Rdu`
 * and an `ActuatorRateLimits` shape the moves away from it. `track()` solves no QP.
 *
 * @par A reading that is not finite
 * The law does not test its arguments: check readings, references, and reported inputs for NaN and ±Inf
 * before the tick (`damp::isfinite`). A filter does test its own reading. One it refuses costs the law
 * that reading alone: the filter predicts, the command comes from the prediction, and
 * `last_status()` is `UpdateStatus::refused` until the next reading it takes.
 *
 * @par A design that failed
 * A failed design does not compile when it is constant-evaluated. At run time it leaves `valid()`
 * false: `control()` holds the last input applied, and `last_qp_status()` is `Refused`.
 *
 * @par Solver
 * The law solves its QP with a `WarmStartActiveSetSolver`, which starts from the last tick's active
 * set, and `Law<kRes, T>` always does. `MPC law{res, ADMMSolver{}}` names another, without a size:
 *
 * | Solver | Pick it when |
 * | --- | --- |
 * | `WarmStartActiveSetSolver` | by default: exact, and cheapest where the active limits change little from tick to tick |
 * | `ActiveSetSolver` | a tick must keep nothing from the one before it, for example to check the default |
 * | `ADMMSolver` | every iteration must cost the same, and an answer to a set tolerance is accurate enough |
 * | `InteriorPointSolver` | many limits bind at once, or a tick that runs out of iterations must still come close to feasible |
 * | `PiecewiseAffineLaw` | a small problem must run with no iterations: `design::explicit_mpc` solves the QP offline, and `MPC law{ex}` looks up its command |
 *
 * With any of the others the law also holds both sides of every limit as rows of their own.
 *
 * A design with an `IntegerInputs` searches its integer plans with its own solver, and does not
 * compile with another. A tick starts from the factor of H, and keeps nothing else from the last one.
 *
 * The QP has `NZ1` variables, the `NC·NU` moves and one slack where there are output, state, or
 * coupled limits, and `NI1` two-sided rows: one for each input and move limit over the `NC` moves, one
 * for each listed output or state at each step of the horizon, one for each coupled limit at each move,
 * or at each step where it reads an output, and the terminal set's. An iteration of
 * the active set costs about `NZ1²` multiply-adds for its solves and `NI1·NZ1` to find a violated
 * row, and `QPIterations` caps the iterations: the budget sets a tick's worst case.
 *
 * A solve that runs out of iterations, or finds no solution, still gives a command, and
 * `last_qp_status()` reports it. With soft output and state limits, the default, the law applies
 * the last iterate: the plan under the limits it had taken in when it stopped. With a hard output
 * or state limit (a softness of 0), a hard `CoupledLimits`, or an `InvariantSet`, it applies that plan
 * only when it meets every row, and otherwise holds the input applied last. An input held past a hard
 * coupled limit moves onto it, as far as the limits on `Δu` allow in a tick. Either way the command is inside the
 * limits on `u` and `Δu`.
 *
 * A solver of your own is a type with the call `solver(H, f, A, b, max_iterations)` that returns a
 * `QPResult`. The law gives it the rows @f$ A x \le b @f$ as one-sided rows: the upper side
 * of each limit, then the lower side of each. It forms `A` once, when it is built, and only `f` and
 * `b` change from tick to tick. A solver that keeps state sized on the QP puts the class that holds
 * it in a member template `On<NV, NI, T>`, as `ADMMSolver` does: the law sizes it, and
 * `qp_solver()` reaches it.
 *
 * | Member | What it is | Present |
 * | --- | --- | --- |
 * | `update(m)` | the measurement update: holds the state x, or corrects the estimate with the outputs y | Always |
 * | `update(m, gate)` | the same with one reading behind an `InnovationGate` of its own, in place of the design's | An `InnovationGate` |
 * | `control(…)`, `step(…)` | the command u; one whole tick, which takes the measurement m last | in the forms below |
 * | `control()`, `step(m)` | the regulator | no `y_ref` and no measured d |
 * | `control(x_ref, u_ref)`, `step(x_ref, u_ref, m)` | the regulator about a planned trajectory, absolute about an operating point | no `y_ref` and no measured d |
 * | `control(y_ref)`, `step(y_ref, m)` | the law holding `y_ref`, held or a `Preview` | outputs held at `y_ref` (`NZ > 0`) |
 * | `control(y_ref, x_ref, u_ref)`, `step(y_ref, x_ref, u_ref, m)` | the same about a planned trajectory, a difference from the target's steady state | outputs held at `y_ref` |
 * | `control([y_ref,] [x_ref, u_ref,] d)`, `step([y_ref,] [x_ref, u_ref,] d, m)` | each form under the measured disturbance d | a `MeasuredDisturbance` (`NM > 0`), in place of the forms without d |
 * | d in any form | its value now, held over the horizon, or a `MeasuredPreview`: its value at each of the `NP` periods | a preview with a `DisturbancePreview` among the design's options |
 * | `x_ref` in any form | the plant's states, or the whole model's: the plant's, then the delay states | the whole model's with an `InputDelay` |
 * | `track(u, …)` | in place of each `step` while another source drives the plant: its arguments, after the input applied u | beside each `step` |
 * | `predict()` | the time update with the input applied, which becomes the base of the next move | Always |
 * | `back_calculate(u_sat, u_ff)` | records the input the plant received, where a stage after the law clamped the command or added the feedforward u_ff. The next move starts from it, or on an input of an `IntegerInputs` from the integer nearest it | Always |
 * | `last_command()` | the command of the last `control()` or `step()`, or the input the last `track()` handed over from; after a `back_calculate`, the input it reported, which the next `predict()` uses | Always |
 * | `saturated()` | whether the last command is at an end of its `ActuatorLimits`, or its move at an end of its `ActuatorRateLimits` | Always |
 * | `actuator_limits()` | the limits on `u` in force, as the design's option. On an input of an `IntegerInputs`, they are the integers inside those given | Always |
 * | `actuator_rate_limits()`, `output_limits()`, `state_limits()`, `coupled_limits()` | the limits of each other kind in force, as the design's option with its list, its rows, and its softness | the option among the design's |
 * | `disturbance_limits()` | the limits on d̂ in force | a disturbance model |
 * | `set_gains(res)` | installs another design of the same options, for a plant that changed (adaptive MPC). The limits in force, the last command, and the estimate stay | a design held in members (`::Tunable`, `::Dense`), and no explicit MPC |
 * | `set_limits(opts...)` | changes the limits given, and keeps the others. Refused as a whole (false, nothing changed) for an end that is NaN or ±Inf or a lower end above its upper one, for another list, matrix, or softness than the design's, for limits that leave an input of an `IntegerInputs` no integer or no whole step a tick, for a hard row of a `CoupledLimits` on inputs alone that no input inside their limits meets (each row alone), and with an `InvariantSet` for a limit on `u`, `Δu`, outputs, or states other than the one in force. A kind the design left out does not compile, but on `::Dense` those on `u` and d̂ do | Always |
 * | `sample_time()` | the sample time of the design | Always |
 * | `operating_point()` | the plant's point the law runs about: .x, .u and .y | a design about a point |
 * | `set_operating_point(op)` | moves that point and keeps the absolute limits and the memory. Refused for an entry that is not finite, and with an `InvariantSet` | a design about a point, except on a `Law<kRes, T>` with an estimator |
 * | `set_input_target(u)` | sets the input `Ru` pulls toward, held or one per move. Refused for an entry that is not finite | Always |
 * | `input_target()`, `input_target_preview()` | the input target of the first move; of each of the `NC` moves, over its hold with a `HoldSteps` | Always |
 * | `clear_input_target()` | undoes `set_input_target`: `Ru` pulls toward the target's input again | Always |
 * | `state_estimate()` | the estimate of the model's state, with the delay states of an `InputDelay` after the plant's | an estimator |
 * | `disturbance_estimate()` | the estimate d̂ of the disturbance | a disturbance model |
 * | `estimator` | the `FixedGainObserver` that estimates the state. Retune it with `estimator.set_gains(M)`, restart it with `estimator.reset(x0)` | an estimator; an empty `NoEstimator` otherwise |
 * | `qp_solver()` | the solver, with its warm start. `qp_solver().reset()` drops that. An explicit MPC's is its `PiecewiseAffineLaw`, read only | except on the `Law` of a design with no limits, which solves no QP, and with an `IntegerInputs` |
 * | `last_qp_status()` | how the last solve ended (`QPStatus`): `Success`; `MaxIterations`, the budget ran out; `Infeasible`; `Degenerate` or `NonFinite`, the numbers broke down; or `Refused`, a law with no design | Always |
 * | `last_status()` | what the filter did with the last reading (`UpdateStatus`): `ok`, `refused` where it was not finite, or `rejected` by an `InnovationGate` | an estimator |
 * | `last_iterations()` | the iterations of the last solve: with an `IntegerInputs`, the relaxations or the nodes of its search | Always |
 * | `last_cost()` | the QP's objective at the last solve | Always |
 * | `last_slack()` | how far the last solve relaxed the soft limits, 0 for not at all | Always |
 * | `reset()` | returns the input applied to 0, or to the operating point's u, clears what the last solve reported, and returns the estimate to its start: the design's InitialEstimate, else 0 or the operating point, d̂ to 0. `estimator.reset(x0)` restarts the estimate elsewhere | Always |
 * | `valid()` | whether the law has a design it runs | Always |
 *
 * @note Compare with MATLAB®'s `mpcmove(mpcobj, xc, ym, r, v)`.
 *
 * @tparam S         The sizes and parts (MPCShape): the plant's states, inputs, and outputs, the
 *                   horizons, the outputs held at y_ref, the disturbances, the input delay states,
 *                   the limits' counts, the terminal set's room, and Holds::point about an operating
 *                   point
 * @tparam T         Scalar type
 * @tparam Estimator The estimator: a FixedGainObserver, or NoEstimator on the measured state
 * @tparam Solver    QP solver, named without a size
 * @tparam Store     Where the design's data live: members (void), or on `Law<kRes, T>` constants of the type
 */
template<MPCShape S, typename T = float, typename Estimator = NoEstimator, typename Solver = WarmStartActiveSetSolver, typename Store = void>
class MPC
    : private detail::MPCCore<S, T, Estimator, Solver, Store>,
      public detail::TickForms<MPC<S, T, Estimator, Solver, Store>, typename detail::MPCCore<S, T, Estimator, Solver, Store>::TickShape> {
    using Core = detail::MPCCore<S, T, Estimator, Solver, Store>;
    using Forms = detail::TickForms<MPC, typename Core::TickShape>; ///< The tick forms, shared with StateFeedback

    // detail::MPCCore's comment says how the QP is posed and how a design about a point is formed.

public:
    /**
     * @brief Holds y_ref over the horizon: a ColVec, one value per held output in braces, or a
     *        scalar for one; a tick takes a Preview of the NP steps in its place.
     */
    using Reference = Core::Reference;

    /**
     * @brief Gives y_ref at steps 1 … NP. Entry 0 is y_ref at sample 1, the end of the period that
     *        a MeasuredPreview's entry 0 covers; on a continuous plant it is y_ref over that
     *        period.
     */
    using Preview = Core::Preview;

    /**
     * @brief Gives the measured disturbance at each period 0 … NP − 1 of the horizon, entry k
     *        acting from sample k to k + 1: what a tick takes in place of d on a design with a
     *        DisturbancePreview. Entry 0 acts from now on, a sample before a Preview's, which is
     *        y_ref at sample 1.
     */
    using MeasuredPreview = Core::MeasuredPreview;

    using InputPreview = Core::InputPreview; ///< The input target per move

    using InputTarget = Core::InputTarget; ///< The input target: held, braced, scalar, or per move

    static constexpr size_t NYM = Core::NYM; ///< The measurement m: the plant's state on the measured state, its outputs through a filter
    static constexpr size_t NM = Core::NM;   ///< Measured-disturbance inputs (0: none); through a filter, its inputs after u
    static constexpr size_t ND = Core::ND;   ///< Disturbance states the filter estimates (0: the measured state, or no disturbance model)
    static constexpr size_t NZ1 = Core::NZ1; ///< QP decision size: the moves, then the slack of an OutputLimits, a StateLimits, or a CoupledLimits
    static constexpr size_t NI1 = Core::NI1; ///< QP constraint rows, two-sided
    static_assert(
        ND == 0 || S.nz > 0,
        "An MPC whose filter estimates a disturbance holds the outputs its disturbance model lists at y_ref, every output when it lists none: it takes y_ref."
    );

    /** @brief Constructs a law with no design: `valid()` is false until a design is assigned. */
    constexpr MPC() = default;

    /**
     * @brief Runs a design of `design::mpc` in the runtime's scalar, `MPC law{res.as<float>()};`.
     *
     * A failed design does not compile when it is constant-evaluated.
     *
     * @param result The design, with its estimator and its limits.
     * @param solver The QP's solver, to name another than the default or to give one its settings.
     */
    template<typename Observer>
        requires(detail::mpc_estimator_traits<Estimator>::template built_from<Observer>)
    constexpr explicit MPC(
        const design::MPCResult<typename Core::Artifacts, Observer, typename Core::TargetResult>& result, const Solver& solver = Solver{}
    ) : Core(result, solver) {}

    /**
     * @brief Runs an explicit MPC (`design::explicit_mpc`): the design's law, its piecewise-affine
     *        table in the QP solver's place, `MPC law{ex};`.
     *
     * A failed explicit design leaves the law invalid, and does not compile when it is
     * constant-evaluated. A table that does not fit the law's room leaves it no region, and every
     * tick holds its input (QPStatus::Refused).
     */
    template<typename Observer, typename Regions>
        requires(detail::mpc_estimator_traits<Estimator>::template built_from<Observer> && Core::kExplicit)
    constexpr explicit MPC(const design::ExplicitMPCResult<design::MPCResult<typename Core::Artifacts, Observer, typename Core::TargetResult>, Regions>& result)
        : Core(with_regions_status(result), detail::explicit_policy<Solver>(result.regions)) {}

    /** @brief Takes the measurement @p m: the plant's state, or its outputs with an estimator. */
    constexpr void update(const ColVec<NYM, T>& m) { Core::update(m); }

    /** @brief Takes the reading @p m behind the gate @p gate, in place of the design's `InnovationGate`, on a design that took one. */
    constexpr void update(const ColVec<NYM, T>& m, const design::InnovationGate<T>& gate)
        requires(Core::kGated)
    {
        Core::update(m, gate);
    }

    using Forms::control;
    using Forms::step;
    using Forms::track;

    using Core::actuator_limits;
    using Core::actuator_rate_limits;
    using Core::back_calculate;
    using Core::clear_input_target;
    using Core::coupled_limits;
    using Core::disturbance_estimate;
    using Core::disturbance_limits;
    using Core::estimator;
    using Core::input_target;
    using Core::input_target_preview;
    using Core::last_command;
    using Core::last_cost;
    using Core::last_iterations;
    using Core::last_qp_status;
    using Core::last_slack;
    using Core::last_status;
    using Core::operating_point;
    using Core::output_limits;
    using Core::predict;
    using Core::qp_solver;
    using Core::reset;
    using Core::sample_time;
    using Core::saturated;

    /**
     * @brief Installs another design of `design::mpc` with the same options, in any scalar: adaptive MPC, on a
     *        plant linearized or identified again at run time.
     *
     * The design is the next model's, made by the call that designed the law in the first place. It brings the QP, the weights and the softness in it, the filter's
     * model and gain, and the operating point. The limits in force (`set_limits`), the last command, which the
     * next move starts from, and the estimate stay, as on every law's `set_gains(res)`. With a disturbance model
     * that is right where the plant changed with the model. Where the last model was wrong, d̂ holds what it left
     * out, and the filter takes that back over its own settling time. A law that is not `valid()` starts on the
     * design, its limits included.
     *
     * `Law<kRes, T>`, whose QP is a constant of the type, has no `set_gains`: use its `::Tunable` or its `::Dense`.
     * An explicit MPC has none, as its regions were solved for one model.
     *
     * `design::adaptive` makes the redesign for you, from the plant: `law.set_plant(plant)`.
     *
     * A design about an operating point takes one at rest. To linearize a plant along its motion, at a point that is
     * not, design about no point, and give the constant that the linearization leaves,
     * @f$ f(x_0, u_0) - A x_0 - B u_0 @f$, as the `.Bd` of a `MeasuredDisturbance` that each tick takes as 1.
     *
     * The design runs on the device, and much of its time goes into its own checks. Estimates for a Cortex-M4F at `-O2` in `float`, from an
     * emulator, with a `TerminalCost`, a limit on u, and one on its moves:
     *
     * | Design | Model | Executed | Flash | Stack |
     * | --- | --- | --- | --- | --- |
     * | on the measured state | 2 states, 10 steps, 3 moves | 0.10 million instructions | 49 kB | 4.6 kB |
     * | on the measured state | 4 states, 20 steps, 4 moves | 0.42 million | 44 kB | 9.3 kB |
     * | a Kalman filter and a disturbance model | 2 states, 10 steps, 3 moves | 0.20 million | 109 kB | 6.2 kB |
     * | a Kalman filter and a disturbance model | 4 states, 20 steps, 4 moves | 0.82 million | 110 kB | 13 kB |
     *
     * That is 1 to 9 ms at 168 MHz, where a tick of these laws takes about 0.1 ms or less. Where it does not fit in a period,
     * design in a background task, and hand the result to the tick.
     *
     * @param result The design, from `design::mpc`.
     * @return True when it is in force. False, with nothing changed, for a failed design, one for another
     *         `sample_time()` than a running law's, one that lists other outputs, states, or integer inputs, or
     *         limits other combinations (a `CoupledLimits`' rows), and one with an `InvariantSet` built for other
     *         limits than those in force.
     * @note One context owns a law: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename QP, typename Observer, typename Target>
        requires(Core::template takes_redesign<QP>)
    [[nodiscard]] constexpr bool set_gains(const design::MPCResult<QP, Observer, Target>& result) {
        if (!result.success) {
            return false; // before the conversion, which goes by the status
        }
        const auto& next = detail::design_for<MPC, T>(result);
        const auto  redesign = detail::redesign_on(*this, next);
        return (redesign == detail::Redesign::retunes) ? Core::take_redesign(next) : redesign == detail::Redesign::started;
    }

    using Core::set_input_target;
    using Core::set_limits;
    using Core::set_operating_point;
    using Core::state_estimate;
    using Core::state_limits;
    using Core::valid;

private:
    friend Forms;
    friend struct detail::Access; // the limits as it holds them, actuator_move(), regime(), take_regime(), refit_filter()

    using Core::actuator_move;
    using Core::holds_limit;
    using Core::limits;
    using Core::refit_filter;
    using Core::regime;
    using Core::take_limits;
    using Core::take_regime;

    /** @brief The online design of the explicit @p result, failed where the regions were not found. */
    template<typename Ex>
    [[nodiscard]] static constexpr auto with_regions_status(const Ex& result) {
        auto design = result.mpc;
        if (!result.success && design.success) {
            design.success = false;
            design.status = result.status;
        }
        return design;
    }

    // The widest tick, which every form of detail::TickForms forwards to: Given whether the call gave a
    // trajectory. Without one the move is control(y_ref, d)'s, which forms no feedforward.

    template<detail::Trajectory Given, typename X, typename R, size_t NUR, typename D>
    constexpr ColVec<S.nu, T> tick_control(const R& y_ref, const X& x_ref, const ColVec<NUR, T>& u_ref, const D& d) {
        if constexpr (Given == detail::Trajectory::given) {
            return Core::control(Core::reference_of(y_ref), x_ref, u_ref, d);
        } else {
            return Core::control(Core::reference_of(y_ref), d);
        }
    }

    template<detail::Trajectory Given, typename X, typename R, size_t NUR, typename D>
    constexpr ColVec<S.nu, T> tick_step(const R& y_ref, const X& x_ref, const ColVec<NUR, T>& u_ref, const D& d, const ColVec<NYM, T>& m) {
        if constexpr (Given == detail::Trajectory::given) {
            return Core::step(Core::reference_of(y_ref), x_ref, u_ref, d, m);
        } else {
            return Core::step(Core::reference_of(y_ref), d, m);
        }
    }

    template<detail::Trajectory Given, typename X, typename R, size_t NUR, typename D>
    constexpr void tick_track(
        const ColVec<S.nu, T>& u, const R& y_ref, const X& x_ref, const ColVec<NUR, T>& u_ref, const D& d, const ColVec<NYM, T>& m
    ) {
        if constexpr (Given == detail::Trajectory::given) {
            Core::track(u, Core::reference_of(y_ref), x_ref, u_ref, d, m);
        } else {
            Core::track(u, Core::reference_of(y_ref), d, m);
        }
    }
};

/**
 * @brief MPC law{res}: the shape of design::mpc's result, its scalar, and its filter: on the
 *        measured state, or through its filter's FixedGainObserver (on [x; d] with a disturbance
 *        model). The shape is the QP's (MPCArtifacts::shape), where its law_family reads it.
 */
template<MPCShape S, typename T, typename Observer, typename Target>
MPC(const design::MPCResult<design::MPCArtifacts<S, T>, Observer, Target>&) -> MPC<S, T, detail::runtime_estimator_t<Observer, T>>;

/** @brief MPC law{res, ADMMSolver{}}: as MPC law{res}, with that solver policy, which it sizes. */
template<MPCShape S, typename T, typename Observer, typename Target, typename Solver>
MPC(const design::MPCResult<design::MPCArtifacts<S, T>, Observer, Target>&, const Solver&) -> MPC<S, T, detail::runtime_estimator_t<Observer, T>, Solver>;

namespace detail {

/** @brief The shape of a `constexpr` MPC design's Law: every input bounded, or none where its ActuatorLimits is left out or bounds nothing (no u rows). */
template<const auto& Res>
inline constexpr MPCShape mpc_law_shape = with_bounded_inputs(Res.mpc.shape, bounds_anything(Res.limits.actuator) ? Res.mpc.shape.nu : 0);

/**
 * @brief design::mpc deploys as MPC. The Law holds the QP's data, its solver's factor, and the target's
 *        maps as constants of the type (MpcConstants), and ::Tunable as members. Both hold the limits in
 *        force as members, which set_limits rewrites, and the filter, when there is one, on the design's
 *        nonzeros: constants of the type on the Law, members on ::Tunable, retuned through
 *        `law.estimator.set_gains(M)` and `law.estimator.set_gains(res.estimator)`
 *
 * With an InvariantSet, which is built for the design's limits, the Law's limits are constants too. On
 * both, a `constexpr` design without an ActuatorLimits has no u rows and no clamp on u, as one
 * without a DisturbanceLimits has no box on d̂, and set_limits with either does not compile; ::Dense holds
 * both.
 */
template<typename Art, typename Observer, typename Target>
struct law_family<design::MPCResult<Art, Observer, Target>> {
    static constexpr bool refused_by_scalar = true; ///< `.as<T>()` refuses a QP whose Hessian does not factor in T, which no store of the filter's checks

    template<const auto& Res, typename T>
    using dense = MPC<Art::shape, T, runtime_estimator_t<Observer, T>>; ///< Its filter's matrices dense members, every limit's rows held

    /** @brief Its filter on the design's nonzeros, as members, and u rows only where the design bounds u. */
    template<const auto& Res, typename T>
    using tunable = MPC<mpc_law_shape<Res>, T, typename filter_on_design<Res, T, Observer, Storage::members>::type>;

    /** @brief The same, the design's data and its filter's nonzeros constants of the type. */
    template<const auto& Res, typename T>
    using constant = MPC<
        mpc_law_shape<Res>, T, typename filter_on_design<Res, T, Observer, Storage::constants>::type, WarmStartActiveSetSolver, MpcConstants<Res, T, tunable<Res, T>>>;
};

} // namespace detail

} // namespace damp
