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
 * @ref damp::design::InputLimits "InputLimits"), on @f$ \Delta u @f$ (hard, an
 * @ref damp::design::InputRateLimits "InputRateLimits", a rate per second times T_s: the QP carries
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
 * weights act on the scaled signals: Ru and RΔu on u divided by its InputLimits'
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
 * constexpr design::InputLimits     limits{.lower = {-0.5}, .upper = {0.5}};
 * constexpr design::InputRateLimits moves{.lower = {-2.0}, .upper = {2.0}}; // per second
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
 * constexpr auto of = design::mpc<15, 5>(plant, design::MPCCost{}, design::InputLimits{.lower = {-0.5}, .upper = {0.5}},
 *                                          design::KalmanNoise{.Q = Qn, .R = Rn}, design::InputDisturbance{.walk = Qd});
 * static constinit MPC offset_free{of.as<float>()};
 * // each tick: u = offset_free.step(ColVec<1, float>{r}, ColVec<1, float>{y});
 * @endcode
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/tick_forms.hpp"
#include "damp/controllers/law.hpp"                  // IWYU pragma: export
#include "damp/controllers/state_feedback_types.hpp" // IWYU pragma: export
#include "damp/design/detail/config.hpp"
#include "damp/design/disturbance.hpp"  // IWYU pragma: export
#include "damp/design/input_limits.hpp" // IWYU pragma: export
#include "damp/design/invariant_set.hpp"
#include "damp/design/options.hpp"
#include "damp/design/plant_model.hpp"
#include "damp/design/pole_placement.hpp"
#include "damp/design/qp.hpp" // IWYU pragma: export
#include "damp/design/riccati.hpp"
#include "damp/design/state_limits.hpp" // IWYU pragma: export
#include "damp/design/status.hpp"
#include "damp/design/steady_state_target.hpp" // IWYU pragma: export
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/estimation/kalman.hpp"   // IWYU pragma: export
#include "damp/estimation/observer.hpp" // IWYU pragma: export
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/block.hpp"
#include "damp/matrix/decomposition.hpp"
#include "damp/matrix/eigen.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/detail/delay_split.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/toolbox/bounds.hpp" // IWYU pragma: export

namespace damp {

namespace detail {

/** @brief The terminal ingredient a design::mpc call was given, as its result records it (internal: the options are DareCost, InvariantSet and TerminalCost). */
enum class MPCTerminal : uint8_t {
    dare_cost = 0, ///< No terminal option, or DareCost: V_f, the Δu stage cost's cost-to-go on z, no extra set
    invariant_set, ///< InvariantSet: that cost and the target-augmented invariant set
    weight,        ///< TerminalCost: the plain cost, the last step's output weighed, nothing past it
};

} // namespace detail

namespace design {

/**
 * @brief The terminal ingredient under the designs' own detail: design::mpc records it, and the
 *        runtime's set_limits reads it. mpc_box_bounds and MpcRows, which set_limits calls too,
 *        follow MPCArtifacts.
 *
 * filled_vector and scale_from_range (the sentinel and scaling machinery) live in design/qp.hpp's
 * detail, and convert_bounds and scaled_bound, which the runtimes call too, in damp::detail there;
 * copy_listed and indices_valid in design/options.hpp's detail.
 */
namespace detail {

using ::damp::detail::MPCTerminal;

} // namespace detail

/**
 * @struct MPCCost
 * @brief The cost of an MPC, design::mpc's spec: the weights on the output error, on each move and
 *        on the input's deviation from its target, and the penalty on the soft limits' slack.
 *
 * Each weight's type is its value's: a Matrix, a floating-point scalar for one output or input, or
 * left out, so the cost names no size and the design sizes it from the plant: Qy NY × NY on every
 * output, RΔu and Ru NU × NU on every input, another size refused at compile time. Left out, Qy and
 * RΔu are the identity and Ru zero, so `MPCCost{}` is the default cost on any plant, and
 * `MPCCost{.Qy = diag(20.0, 1.0), .Rdu = 1.6}` weighs two outputs and one input. A weight in
 * braces (`.Rdu = {1.6}`) carries no type and does not compile: write the scalar. The design
 * converts every weight to the plant's scalar.
 *
 * The weights' types are deduced by the aggregate's own deduction, which reads each field by name.
 * MPCCost has no deduction guide, as LQRCost has: a guide reads the fields in order, and any field
 * may be left out, so one could not tell `.Rdu = 0.1` from `.Qy = 0.1`. Inside a template, clang
 * deduces nothing from a weight set to a literal or a constant (llvm/llvm-project#114870), and the
 * call does not compile, with a message: name the types there, `MPCCost<double, double>{…}`.
 *
 * The weights act on the internally scaled signals: each channel divided by the range of its
 * limits (InputLimits, OutputLimits), or by 1 without one. Adding a limit, even one that never
 * binds, retunes the loop (#255).
 *
 * Their time base is the plant's. On a discrete plant they are per prediction step: Qy on each
 * sampled output, RΔu on each move, Ru on each move's input. From a continuous plant
 * (design::mpc(plant, Ts, …)) they are per second: Qy and Ru weight the output error and the
 * input deviation integrated over time, and RΔu the input rate Δu/Ts, so a change of Ts keeps
 * their meaning (see design::mpc).
 *
 * Every weight matrix is symmetric positive semidefinite: design::mpc refuses others with
 * bad_weights, as design::state_feedback does. The QP's Hessian must come out positive definite
 * (singular otherwise), which holds whenever RΔu ≻ 0 or Ru ≻ 0. The terminal cost, design::mpc's
 * default, needs RΔu + Ru positive definite (bad_weights otherwise); with a TerminalCost the
 * output weights may stand in for them, as long as the Hessian factors.
 *
 * Qy is on every output of the plant, the rows of C; a zero row and column leave an output out of
 * the cost. The last step is the terminal option's: the cost-to-go of this stage cost by default,
 * or a weight of its own (TerminalCost).
 *
 * Ru pulls each input toward the steady-state target's input u_t, the steady input that holds
 * the reference (under the estimated or measured disturbance), so it damps the input without an
 * offset. The runtime's set_input_target replaces u_t with an operating point of its own, and
 * clear_input_target returns to u_t; neither is part of the cost's design.
 *
 * @tparam TQy  The type of Qy, from its value: a Matrix or a scalar (Unset left out: the identity)
 * @tparam TRdu The type of Rdu, from its value (Unset left out: the identity)
 * @tparam TRu  The type of Ru, from its value (Unset left out: zero)
 * @tparam T    The type of ecr_weight
 * @note Compare with MATLAB®'s mpc object's Weights.OV, Weights.MVRate, Weights.MV and
 *       Weights.ECR.
 */
template<typename TQy = detail::Unset, typename TRdu = detail::Unset, typename TRu = detail::Unset, typename T = double>
struct MPCCost {
    using option_kind = kind::MPCCost; ///< Its kind: design::mpc's spec

    TQy  Qy{};                              ///< The weight on the output error, NY × NY or a scalar on one output, on every step the terminal option leaves to it: per step on a discrete plant, per second from a continuous one (left out: the identity)
    TRdu Rdu{};                             ///< The weight on each move Δu, NU × NU or a scalar on one input: per step on a discrete plant; from a continuous one, on the rate Δu/Ts, per second (left out: the identity)
    TRu  Ru{};                              ///< The weight on the input's deviation u − u_t from the target's input or the runtime's input target, NU × NU or a scalar on one input: per step, or per second from a continuous plant (left out: 0)
    T    ecr_weight{static_cast<T>(1.0e5)}; ///< The penalty ρ on the squared slack of the soft output and state limits, finite and positive (bad_weights otherwise); the same from a continuous plant, not rescaled (default 10⁵)

    /**
     * @brief Refuses a conversion to an MPCCost of other weight types, which only clang's deduction
     *        asks for: inside a template it deduces nothing from a weight set to a literal or a
     *        constant, and passes that MPCCost where the one its fields give was deduced
     */
    template<typename OQy, typename ORdu, typename ORu, typename OT>
    constexpr operator MPCCost<OQy, ORdu, ORu, OT>() const { // NOLINT(google-explicit-constructor): implicit, so clang's conversion reaches the message
        static_assert(
            sizeof(OQy) == 0,
            "Inside a template, clang deduces nothing from an MPCCost's weight set to a literal or a constant (llvm/llvm-project#114870): "
            "name the weights' types there, design::MPCCost<double, double>{.Qy = 1.0, .Rdu = 0.1} (design::detail::Unset for one left out before one given), "
            "or compute the weight in the template (diag(1.0, 2.0))."
        );
        return {};
    }
};

namespace detail {

/** @brief An MPCCost as the design reads it, sized to the plant and in its scalar (stage_cost_of). */
template<size_t NU, size_t NY, typename T>
struct MPCStageCost {
    Matrix<NY, NY, T> Qy = Matrix<NY, NY, T>::identity();  ///< Output tracking weight
    Matrix<NU, NU, T> Rdu = Matrix<NU, NU, T>::identity(); ///< Move weight on Δu
    Matrix<NU, NU, T> Ru{};                                ///< Input-deviation weight on u − u_t
    T                 ecr_weight{static_cast<T>(1.0e5)};   ///< Soft-constraint slack penalty ρ_ε
};

/** @brief Whether @p C is an MPCCost whose weights fit a plant of @p NU inputs and @p NY outputs: each NY × NY or NU × NU, a scalar for one, or left out. */
template<typename C, size_t NU, size_t NY>
inline constexpr bool mpc_cost_fits = false;

/** @brief An MPCCost: its weights' types, checked. */
template<typename TQy, typename TRdu, typename TRu, typename T, size_t NU, size_t NY>
inline constexpr bool mpc_cost_fits<MPCCost<TQy, TRdu, TRu, T>, NU, NY> = (is_unset<TQy> || SquareWeight<TQy, NY>) && (is_unset<TRdu> || SquareWeight<TRdu, NU>)
                                                                       && (is_unset<TRu> || SquareWeight<TRu, NU>) && damp::is_arithmetic_v<T>;

/** @brief An MPCCost's weights sized to the plant, in its scalar @p T: Qy and RΔu the identity and Ru zero where left out. */
template<size_t NU, size_t NY, typename T, typename TQy, typename TRdu, typename TRu, typename U>
[[nodiscard]] constexpr MPCStageCost<NU, NY, T> stage_cost_of(const MPCCost<TQy, TRdu, TRu, U>& cost) {
    return MPCStageCost<NU, NY, T>{
        .Qy = square_matrix<NY, T>(cost.Qy, Matrix<NY, NY, T>::identity()),
        .Rdu = square_matrix<NU, T>(cost.Rdu, Matrix<NU, NU, T>::identity()),
        .Ru = square_matrix<NU, T>(cost.Ru, Matrix<NU, NU, T>{}),
        .ecr_weight = static_cast<T>(cost.ecr_weight),
    };
}

} // namespace detail

/**
 * @struct OutputLimits
 * @brief Limits on the outputs it lists, over the whole prediction horizon, soft by default.
 *
 * lower and upper bound the NYC outputs listed in outputs over the whole prediction horizon, and
 * the QP carries rows for those alone. The indices are the plant's outputs, the rows of C the QP
 * predicts and Qy weights, as a TrackedOutputs' and a disturbance model's are.
 * `OutputLimits{.outputs = {1, 2}, .lower = {-0.4, -0.26}, .upper = {0.4, 0.26}}` bounds outputs 1
 * and 2 and leaves the others free; outputs is an array, so the limits take NYC from its list, and
 * an end left out is unbounded. Each listed output's scale factor is its range (max − min where
 * both are finite, else 1), and the weights act on the output divided by it. It lists one output
 * at least: OutputLimits<0> does not compile, and a design with no bounded output leaves it out.
 *
 * Soft by default (ECR coefficient 1): lower_ecr(i) is the softness of the lower(i) rows and
 * upper_ecr(i) that of the upper(i) rows. Set one to 0 to make that side hard. A larger ECR
 * relaxes that bound more readily relative to the others. One slack, its penalty
 * MPCCost::ecr_weight, relaxes every soft row, so an over-tight limit degrades the plan instead
 * of making the QP infeasible.
 *
 * A listed output left unbounded has its rows all the same, for set_limits to move at run time
 * (MPCLimits::output, in the order of outputs). An index past the plant's outputs or listed twice,
 * an end NaN or ±Inf, or a lower end above its upper one is refused with
 * DesignStatus::invalid_parameter, and a negative or non-finite ECR with DesignStatus::bad_weights.
 *
 * @note Compare with MATLAB®'s mpc object's OutputVariables Min and Max, with MinECR and MaxECR.
 */
template<size_t NYC, typename T = double>
struct OutputLimits {
    using option_kind = kind::OutputLimits; ///< Its kind of design option
    static constexpr size_t listed = NYC;   ///< The outputs it bounds
    static_assert(NYC > 0, "OutputLimits lists the outputs it bounds: .outputs = {i, ...}, at least one; leave it out for none.");

    // An array, so bare braces give NYC.
    size_t         outputs[NYC]{};                                                       ///< The plant's outputs it bounds, by index (rows of C), each once
    ColVec<NYC, T> lower = Matrix<NYC, 1, T>::constant(-damp::numeric_limits<T>::max()); ///< The lowest value of each listed output, soft through lower_ecr [units of y]; left out, unbounded
    ColVec<NYC, T> upper = Matrix<NYC, 1, T>::constant(damp::numeric_limits<T>::max());  ///< The highest value of each listed output, soft through upper_ecr [units of y]; left out, unbounded
    ColVec<NYC, T> lower_ecr{detail::filled_vector<NYC>(T{1})};                          ///< The softness of each lower limit, ≥ 0: 0 makes it hard (MATLAB®'s MinECR); left out, 1
    ColVec<NYC, T> upper_ecr{detail::filled_vector<NYC>(T{1})};                          ///< The softness of each upper limit, ≥ 0: 0 makes it hard (MATLAB®'s MaxECR); left out, 1
};

/**
 * @struct DareCost
 * @brief The default terminal cost: the cost-to-go of the MPC's own Δu stage cost, from a DARE.
 *
 * Leaving the terminal option out gives this cost, and `DareCost{}` spells it. A design takes at
 * most one terminal option: DareCost, InvariantSet or TerminalCost.
 *
 * The last step's output weight gives way to @f$ V_f = z_N^\top P z_N @f$ on
 * @f$ z = [x - x_t;\, u'_{prev} - u'_t] @f$, the cost-to-go of the MPC's own Δu stage cost: a DARE
 * on z with the move as input, so @f$ V_f @f$ is a control Lyapunov function of the Δu form. It
 * needs RΔu + Ru positive definite (bad_weights otherwise). Its stability argument rests on
 * shifting the last plan and appending the terminal move, which needs a free move at every step:
 * it holds with NC = NP, where the law with no limit active is the LQR of that stage cost. With
 * NC < NP the design's certificate of the loop stands in for it.
 *
 * On a discrete plant @f$ V_f @f$ takes the place of the last sampled output's weight; on a
 * continuous one every period keeps its output integral on Qy, the last included, and
 * @f$ V_f @f$ is the cost-to-go from @f$ z_{NP} @f$. It is solved once at design time, adds nothing
 * to the tick, and is cheap enough for constinit.
 */
struct DareCost {
    using option_kind = kind::Terminal; ///< Its kind of design option
    static constexpr size_t rows = 0;   ///< The terminal rows it keeps in the QP: none
};

/**
 * @struct TerminalCost
 * @brief The plain finite-horizon cost in place of the DARE terminal cost: the last step's output
 *        weighed by Qy, nothing past the horizon.
 *
 * It opts out of the terminal cost: the last predicted output (a discrete plant) or the last
 * period's output integral (a continuous one) is weighed by Qy. Qy is a scalar on a plant with one
 * output or an NY × NY Matrix (another size does not compile), symmetric positive semidefinite
 * (bad_weights otherwise). Left out, it is MPCCost::Qy, as on every other step: MATLAB®'s
 * default until `setterminal`. `TerminalCost{}`, `TerminalCost{.Qy = 10.0}`, and
 * `TerminalCost{.Qy = lqr.S}`, the hand-built terminal weight of an LQR on C = I.
 *
 * Nothing weighs the state left at step NP, so the loop is stable only if NP·Ts covers its
 * settling. The design certifies the loop it closes with no limit active, and refuses one that is
 * not Schur stable (not_stabilizable), and weights that leave a mode on the unit circle unseen
 * (bad_weights, as the DARE cost does). An input with no Ru whose first move reaches no output
 * within NP steps is refused (invalid_parameter), and so is a Hessian that does not factor
 * (singular): the move weight RΔu or the input weight Ru may be zero as long as the output
 * weights make it definite.
 *
 * @tparam TQ The type of Qy, from its value: a scalar or a Matrix (Unset left out, Qy then MPCCost::Qy)
 */
template<typename TQ = detail::Unset>
struct TerminalCost {
    using option_kind = kind::Terminal; ///< Its kind of design option
    static constexpr size_t rows = 0;   ///< The terminal rows it keeps in the QP: none

    TQ Qy{}; ///< The weight on the output error on the final step NP, or over the last period from a continuous plant, NY × NY or a scalar on one output (left out: MPCCost::Qy)
};

// Its one field's type, by a guide, so clang deduces it inside a template too (llvm/llvm-project#114870);
// a weight in braces deduces nothing, Unset, whose constructor says to write the value.

/** @brief TerminalCost{.Qy = q}: the weight's type is its value's. */
template<typename TQ = detail::Unset>
TerminalCost(TQ) -> TerminalCost<TQ>;

/**
 * @struct InvariantSet
 * @brief The DARE terminal cost and the maximal positively invariant set of its terminal law, as
 *        hard rows, in room for NT_max of them.
 *
 * DareCost's cost, and the set of its terminal law Δu′ = −K·z, augmented with the constant target
 * (MPC for tracking), as hard rows on the last state's z: one set valid for every target that
 * keeps target_margin of each half-range clear of its bounds (the InputLimits and the
 * OutputLimits), the target moving each row's offset at run time.
 * `InvariantSet<64>{.target_margin = 0.05}`. It is one of the terminal options, of which a design
 * takes at most one.
 *
 * NT_max is the room the QP keeps for the set's rows, and it is named because the facet count is
 * known only once the set is computed: a target-augmented set has more than a zero-target one (a
 * 2-state double integrator ~48), and one that does not fit is refused (not_converged). The
 * Gilbert–Tan iteration that computes it stops at 32 steps: a set it has not closed by then, or an
 * empty one, is refused the same way. Design it at initialization, since constant-evaluated it
 * exceeds GCC's default -fconstexpr-ops-limit.
 *
 * The set's rows are hard and the target is the steady state of r[0], so the QP is feasible only
 * from states that reach the set within NP steps for that target: a reference step outside that
 * region makes every tick Infeasible, and the runtime holds its input. Size NP for the reference
 * range.
 *
 * InvariantSet<0> does not compile, nor InvariantSet{} without a room, nor a design with NC < NP
 * (the shifted plan needs a free move at every step) or with a StateLimits, whose rows the set
 * does not cover. A margin outside (0, 1) is refused (invalid_parameter). The runtime's set_limits
 * refuses a change of the u, Δu and output limits, which the set was built for; the disturbance
 * limit of an MPC with a disturbance model still moves.
 *
 * @see "Linear Systems with State and Control Constraints: The Theory and Application of Maximal
 *      Output Admissible Sets" (Gilbert & Tan, 1991)
 * @see "MPC for Tracking Piecewise Constant References for Constrained Linear Systems" (Limón,
 *      Alvarado, Alamo & Camacho, 2008), Automatica 44(9): the target-augmented set
 */
template<size_t NT_max = 0, typename T = double>
struct InvariantSet {
    using option_kind = kind::Terminal;    ///< Its kind of design option
    static constexpr size_t rows = NT_max; ///< The terminal rows it keeps room for in the QP
    static_assert(
        NT_max > 0,
        "InvariantSet<N>{.target_margin = ...} names the room N the QP keeps for the terminal set's rows, at least its facet count "
        "(~48 on a 2-state double integrator): the count is known only once the set is computed."
    );

    T target_margin{static_cast<T>(0.05)}; ///< The fraction of each half-range of the input and output limits a tracked target keeps clear of its bounds, in (0, 1) (default 0.05)
};

/**
 * @brief The limits an MPC takes at run time (MATLAB®'s online constraints): u, Δu, the
 *        outputs its design's OutputLimits lists, the states its StateLimits lists and the
 *        disturbance estimate d̂, in physical units. A field left out is unbounded, and one the
 *        law does not have is empty.
 *
 * The softness (ECR), the terminal ingredient and the QP budget stay as designed. `auto l =
 * mpc.limits(); l.output.upper(0) = …; mpc.set_limits(l);` changes one, as on an LQ law
 * (StateFeedbackLimits, whose fields start and end the same way). output.lower(i) and
 * state.lower(i) are the bounds of the i-th output and state their option lists.
 *
 * @tparam NXC States with bounds (the design's StateLimits; 0: none, state empty)
 * @tparam NYC Outputs with bounds (the design's OutputLimits; 0: none, output empty)
 * @tparam ND  Disturbance states of the filter (0: none, disturbance empty; > 0 with a disturbance model)
 * @tparam NDU Inputs with a move limit: NU with an InputRateLimits among the design's options (0: none, input_rate empty)
 */
template<size_t NU, size_t NXC = 0, size_t NYC = 0, typename T = double, size_t ND = 0, size_t NDU = 0>
struct MPCLimits {
    Bounds<NU, T>  input{};       ///< Input bounds (InputLimits)
    Bounds<NDU, T> input_rate{};  ///< Bounds on u's rate, per second: Δu within them times Ts (InputRateLimits; NDU > 0)
    Bounds<NYC, T> output{};      ///< Bounds on the outputs the design's OutputLimits lists
    Bounds<NXC, T> state{};       ///< Bounds on the states the design's StateLimits lists
    Bounds<ND, T>  disturbance{}; ///< Limits on the disturbance estimate d̂, in d's units (ND > 0)

    /** @brief The limits in another scalar (an unbounded end stays one). */
    template<typename U>
    [[nodiscard]] constexpr MPCLimits<NU, NXC, NYC, U, ND, NDU> as() const {
        return {input.template as<U>(), input_rate.template as<U>(), output.template as<U>(), state.template as<U>(), disturbance.template as<U>()};
    }
};

namespace detail {

/**
 * @brief The constraints design::mpc's QP holds: its limits (MPCLimits, the disturbance's left
 *        to the runtime), the bounded outputs and states by index (NYC and NXC; 0: none) and the
 *        softness of their rows. The terminal ingredient and the QP budget are the design's
 *        arguments (MPCTerminalChoice, QPIterations), not limits.
 */
template<size_t NU, size_t NXC = 0, size_t NYC = 0, typename T = double, size_t NDU = 0>
struct MPCConstraintSet {
    MPCLimits<NU, NXC, NYC, T, 0, NDU> limits{};                                      ///< The boxes on u, Δu, the bounded outputs and the bounded states
    damp::array<size_t, NYC>           y_outputs{};                                   ///< The bounded outputs (OutputLimits::outputs)
    ColVec<NYC, T>                     y_lower_ecr{detail::filled_vector<NYC>(T{1})}; ///< Softness of the limits.output.lower rows
    ColVec<NYC, T>                     y_upper_ecr{detail::filled_vector<NYC>(T{1})}; ///< Softness of the limits.output.upper rows
    damp::array<size_t, NXC>           x_states{};                                    ///< The bounded states (StateLimits::states)
    ColVec<NXC, T>                     x_lower_ecr{detail::filled_vector<NXC>(T{1})}; ///< Softness of the limits.state.lower rows
    ColVec<NXC, T>                     x_upper_ecr{detail::filled_vector<NXC>(T{1})}; ///< Softness of the limits.state.upper rows

    /** @brief The constraints in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr MPCConstraintSet<NU, NXC, NYC, U, NDU> as() const {
        return {
            limits.template as<U>(),
            y_outputs,
            ColVec<NYC, U>{y_lower_ecr.template as<U>()},
            ColVec<NYC, U>{y_upper_ecr.template as<U>()},
            x_states,
            ColVec<NXC, U>{x_lower_ecr.template as<U>()},
            ColVec<NXC, U>{x_upper_ecr.template as<U>()},
        };
    }
};

/** @brief The terminal ingredient a design::mpc call gives: the DARE cost (none given, or DareCost), InvariantSet or TerminalCost, an InvariantSet's target margin and a TerminalCost's weight. */
template<size_t NY, typename T>
struct MPCTerminalChoice {
    MPCTerminal       kind{MPCTerminal::dare_cost};     ///< The terminal option given (none: the DARE cost)
    T                 target_margin{static_cast<T>(0)}; ///< InvariantSet::target_margin (an InvariantSet's)
    Matrix<NY, NY, T> Qy{};                             ///< The last step's output weight (a TerminalCost's; zero otherwise)
};

/** @brief The rows the terminal ingredient among @p Opts keeps in the QP: an InvariantSet's room, none for the DARE cost or a TerminalCost. */
template<typename... Opts>
inline constexpr size_t terminal_rows = [] {
    if constexpr (option_count<kind::Terminal, Opts...> == 0) {
        return size_t{0};
    } else {
        return option_t<kind::Terminal, void, Opts...>::rows;
    }
}();

/**
 * @brief The limits among @p opts that the QP reads, as the design's set on the plant's NU inputs
 *        in its scalar `T`: the InputLimits (none: unbounded), the InputRateLimits (none: no move
 *        rows), the OutputLimits (none: no bounded output) and the StateLimits (none: no bounded
 *        state).
 */
template<size_t NU, typename T, typename... Opts>
[[nodiscard]] constexpr auto constraint_set(const Opts&... opts) {
    constexpr size_t                       NXC = listed_by<kind::StateLimits, Opts...>;
    constexpr size_t                       NYC = listed_by<kind::OutputLimits, Opts...>;
    constexpr size_t                       NDU = rate_limited_inputs<NU, Opts...>;
    MPCConstraintSet<NU, NXC, NYC, T, NDU> out{};
    out.limits.input = input_limits_of<NU, T>(opts...);
    if constexpr (NDU > 0) {
        out.limits.input_rate = input_rate_limits_of<NU, T>(opts...);
    }
    if constexpr (NYC > 0) {
        const auto limits = the<kind::OutputLimits>(opts...);
        copy_listed(out.y_outputs, limits.outputs);
        out.limits.output = box_of<T>(limits.lower, limits.upper);
        out.y_lower_ecr = ColVec<NYC, T>{limits.lower_ecr.template as<T>()};
        out.y_upper_ecr = ColVec<NYC, T>{limits.upper_ecr.template as<T>()};
    }
    if constexpr (NXC > 0) {
        const auto limits = the<kind::StateLimits>(opts...);
        copy_listed(out.x_states, limits.states);
        out.limits.state = box_of<T>(limits.lower, limits.upper);
        out.x_lower_ecr = ColVec<NXC, T>{limits.lower_ecr.template as<T>()};
        out.x_upper_ecr = ColVec<NXC, T>{limits.upper_ecr.template as<T>()};
    }
    return out;
}

/** @brief Whether @p O is a TerminalCost. */
template<typename O>
inline constexpr bool is_terminal_cost = false;

/** @brief A TerminalCost, its weight of any type. */
template<typename TQ>
inline constexpr bool is_terminal_cost<TerminalCost<TQ>> = true;

/** @brief Whether a terminal option fits a plant with @p NY outputs: a TerminalCost's weight left out, a floating-point scalar on one output or an NY × NY Matrix; the others always. */
template<size_t NY, typename Terminal>
inline constexpr bool terminal_cost_fits = true;

/** @brief A TerminalCost: its weight left out, or NY × NY. */
template<size_t NY, typename TQ>
inline constexpr bool terminal_cost_fits<NY, TerminalCost<TQ>> = is_unset<TQ> || SquareWeight<TQ, NY>;

/**
 * @brief The terminal ingredient among @p opts in the scalar `T`: the DARE cost (DareCost, or
 *        none given), an InvariantSet and its margin, or a TerminalCost and its weight on the
 *        NY outputs (@p Qy, the stage's, when it names none).
 */
template<size_t NY, typename T, typename... Opts>
[[nodiscard]] constexpr MPCTerminalChoice<NY, T> terminal_choice(const Matrix<NY, NY, T>& Qy, const Opts&... opts) {
    using Terminal = option_t<kind::Terminal, DareCost, Opts...>;
    if constexpr (is_terminal_cost<Terminal> && terminal_cost_fits<NY, Terminal>) {
        return {.kind = MPCTerminal::weight, .Qy = square_matrix<NY, T>(the<kind::Terminal>(opts...).Qy, Qy)};
    } else if constexpr (is_terminal_cost<Terminal>) {
        (static_cast<void>(opts), ...);
        return {.kind = MPCTerminal::weight, .Qy = Qy}; // the size check_mpc_options refuses: no second error here
    } else if constexpr (Terminal::rows > 0) {
        static_cast<void>(Qy);
        return {.kind = MPCTerminal::invariant_set, .target_margin = static_cast<T>(the<kind::Terminal>(opts...).target_margin)};
    } else {
        static_cast<void>(Qy);
        (static_cast<void>(opts), ...);
        return {};
    }
}

/** @brief The QP budget among `opts`: QPIterations::budget, or none for the design's default. */
template<typename... Opts>
[[nodiscard]] constexpr damp::optional<size_t> qp_budget_of(const Opts&... opts) {
    if constexpr (option_count<kind::QPIterations, Opts...> > 0) {
        return the<kind::QPIterations>(opts...).budget;
    } else {
        (static_cast<void>(opts), ...);
        return damp::nullopt;
    }
}

} // namespace detail

/**
 * @struct MPCArtifacts
 * @brief Condensed-QP data produced by mpc() (MPCResult::mpc), consumed by damp::MPC
 *
 * Holds the dense QP in [Z; ε] (move increments + soft-constraint slack):
 * Hessian H, gradient maps (f = F_x·x̃0 − F_r·y'_r − F_ut·u'_t with
 * x̃0 = [x; u'_prev; d], y'_r the reference on the outputs at each step and u'_t the input
 * target at each move), the stacked constraint matrix A_con with its
 * state-dependent bounds (b = b_bound + B_map·x̃0), the per-channel scale
 * factors, and the physical clamping limits. Primes denote internally scaled
 * quantities. Use .as<float>() for embedded deployment (bound sentinels
 * convert safely).
 *
 * @tparam NX       States of the prediction model
 * @tparam NY       Outputs the QP predicts and weighs: every row of the plant's C
 * @tparam ND       Disturbance channels: the estimated disturbances, then the measured ones
 * @tparam NXC      States with bounds (the design's StateLimits; 0: none)
 * @tparam NYC      Outputs with bounds (the design's OutputLimits; 0: none)
 * @tparam NDU      Inputs with move bounds (the design's InputRateLimits: NU; 0: none, no Δu rows)
 */
template<size_t NX, size_t NU, size_t NY, size_t NP, size_t NC, size_t ND = 0, typename T = double, size_t NT_max = 0, size_t NXC = 0, size_t NYC = 0, size_t NDU = 0>
struct [[nodiscard]] MPCArtifacts {
    /** @brief The artifacts in another scalar: as<U>()'s type. */
    template<typename U>
    using as_t = MPCArtifacts<NX, NU, NY, NP, NC, ND, U, NT_max, NXC, NYC, NDU>;

    static_assert(NDU == 0 || NDU == NU, "A move limit bounds every input: an InputRateLimits on the plant's NU.");
    using scalar = T;                                                               ///< The scalar of its matrices
    static constexpr size_t nx = NX;                                                ///< States of the prediction model
    static constexpr size_t nu = NU;                                                ///< Inputs
    static constexpr size_t ny = NY;                                                ///< Outputs the QP predicts and weighs
    static constexpr size_t np = NP;                                                ///< Prediction horizon
    static constexpr size_t nc = NC;                                                ///< Control horizon
    static constexpr size_t nd = ND;                                                ///< Disturbance channels: the estimated ones, then the measured ones
    static constexpr size_t nt_max = NT_max;                                        ///< Terminal-set rows it has room for
    static constexpr size_t nxc = NXC;                                              ///< Bounded states
    static constexpr size_t nyc = NYC;                                              ///< Bounded outputs
    static constexpr size_t ndu = NDU;                                              ///< Inputs with a move limit
    static constexpr size_t NXA = NX + NU + ND;                                     ///< Augmented state size [x; u'_prev; d]
    static constexpr size_t NYS = NP * NY;                                          ///< Stacked outputs over the prediction horizon (the reference)
    static constexpr size_t NYCS = NP * NYC;                                        ///< Stacked bounded outputs over the prediction horizon
    static constexpr size_t NXS = NP * NXC;                                         ///< Stacked bounded states over the prediction horizon
    static constexpr size_t NZ = NC * NU;                                           ///< Move-increment decision variables
    static constexpr size_t NZR = NC * NDU;                                         ///< Bounded moves over the control horizon (0 without an InputRateLimits)
    static constexpr size_t NZ1 = NZ + 1;                                           ///< QP decision size (moves + slack ε)
    static constexpr size_t NI_box = (2 * NZR) + (2 * NZ) + (2 * NYCS) + (2 * NXS); ///< Rows before the terminal block: Δu (with an InputRateLimits), u, the bounded y, x
    static constexpr size_t NI = NI_box + NT_max;                                   ///< Box-constraint rows (+ terminal capacity)
    static constexpr size_t NI1 = NI + 1;                                           ///< QP constraint rows (+ ε ≥ 0)

    Matrix<NZ1, NZ1, T>                            H{};                                      ///< QP Hessian (positive definite)
    Matrix<NZ, NXA, T>                             F_x{};                                    ///< Gradient state map
    Matrix<NZ, NYS, T>                             F_r{};                                    ///< Gradient reference map, one scaled reference per prediction step (preview)
    Matrix<NZ, NZ, T>                              F_ut{};                                   ///< Gradient input-target map, one scaled target per move
    Matrix<NI1, NZ1, T>                            A_con{};                                  ///< Constraint rows: A_con·[Z;ε] ≤ b_bound + B_map·x̃0
    ColVec<NI1, T>                                 b_bound{};                                ///< Constant bound term (sentinel rows disabled)
    Matrix<NI1, NXA, T>                            B_map{};                                  ///< State-dependent bound term: each lower row the negation of its upper, ∓u'_prev on the u rows (the runtime forms each pair once)
    Matrix<NY, NX, T>                              C{};                                      ///< Output map of the prediction model (the target's output)
    Matrix<NY, ND, T>                              Cd{};                                     ///< The disturbance channels into the outputs (C_{d,z}; zero for measured ones)
    ColVec<NU, T>                                  scale_u{};                                ///< Input scale factors
    ColVec<NY, T>                                  scale_y{};                                ///< Output scale factors (1 on an output the OutputLimits does not list)
    ColVec<NXC, T>                                 scale_x{};                                ///< Scale factors of the bounded states
    detail::MPCConstraintSet<NU, NXC, NYC, T, NDU> constraints{};                            ///< The limits in force: the design's, or the last set_limits (the runtime's clamp)
    size_t                                         max_qp_iterations{};                      ///< Per-tick QP iteration budget
    Matrix<NX + NU, NX + NU, T>                    P{};                                      ///< Terminal cost on z = [x − x_t; u′_prev − u′_t] (zero with a TerminalCost)
    Matrix<NU, NX + NU, T>                         K_terminal{};                             ///< Terminal move law Δu′ = −K·z (zero with a TerminalCost)
    Matrix<NT_max, NX + NU, T>                     G_terminal{};                             ///< Terminal-set rows on z; first n_terminal used
    Matrix<NT_max, NY + NU, T>                     G_terminal_target{};                      ///< Their target terms: G·z + G_target·[y_t; u_t] ≤ h
    ColVec<NT_max, T>                              h_terminal{};                             ///< Terminal-set offsets
    size_t                                         n_terminal{0};                            ///< Live terminal-set rows
    detail::MPCTerminal                            terminal{detail::MPCTerminal::dare_cost}; ///< The terminal option it was given (internal: the DARE cost, InvariantSet or TerminalCost)
    DesignStatus                                   status{DesignStatus::not_converged};      ///< ok, or why the design failed
    bool                                           success{false};                           ///< status == DesignStatus::ok
    T                                              Ts{0};                                    ///< Sample time of the law [s]

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The artifacts in another scalar; refused (singular) when H does not factor in it. */
    template<typename U>
    [[nodiscard]] constexpr as_t<U> as() const {
        as_t<U> out{
            .H = H.template as<U>(),
            .F_x = F_x.template as<U>(),
            .F_r = F_r.template as<U>(),
            .F_ut = F_ut.template as<U>(),
            .A_con = A_con.template as<U>(),
            .b_bound = detail::convert_bounds<U>(b_bound),
            .B_map = B_map.template as<U>(),
            .C = C.template as<U>(),
            .Cd = Cd.template as<U>(),
            .scale_u = ColVec<NU, U>{scale_u.template as<U>()},
            .scale_y = ColVec<NY, U>{scale_y.template as<U>()},
            .scale_x = ColVec<NXC, U>{scale_x.template as<U>()},
            .constraints = constraints.template as<U>(),
            .max_qp_iterations = max_qp_iterations,
            .P = P.template as<U>(),
            .K_terminal = K_terminal.template as<U>(),
            .G_terminal = G_terminal.template as<U>(),
            .G_terminal_target = G_terminal_target.template as<U>(),
            .h_terminal = detail::convert_bounds<U>(h_terminal),
            .n_terminal = n_terminal,
            .terminal = terminal,
            .status = status,
            .success = success,
            .Ts = static_cast<U>(Ts),
        };
        //! The design certified chol(H) in its own scalar; a Hessian near 1/ε_U in condition can
        //! fail in U, and the runtime would then hold its input on every tick.
        if (out.success && !mat::cholesky(out.H)) {
            out.success = false;
            out.status = DesignStatus::singular;
        }
        return out;
    }
};

namespace detail {

/** @brief A weight matrix design::mpc accepts: finite, symmetric and positive semidefinite (as design::state_feedback's). */
template<size_t N, typename T>
[[nodiscard]] constexpr bool mpc_weight_valid(const Matrix<N, N, T>& W) {
    return mat::is_symmetric_or_hermitian(W) && is_psd(W);
}

/** @brief The weights and softness design::mpc accepts: PSD weights (a TerminalCost's @p Qy_last too), a finite positive ECR weight, finite ECR coefficients ≥ 0. */
template<size_t NU, size_t NY, typename T, size_t NYC, size_t NXC, size_t NDU>
[[nodiscard]] constexpr bool mpc_weights_valid(const MPCStageCost<NU, NY, T>& w, const Matrix<NY, NY, T>& Qy_last, const MPCConstraintSet<NU, NXC, NYC, T, NDU>& c) {
    const auto softness = [](T v) { return damp::isfinite(v) && v >= T{0}; };
    return mpc_weight_valid(w.Qy) && mpc_weight_valid(Qy_last) && mpc_weight_valid(w.Rdu) && mpc_weight_valid(w.Ru)
        && damp::isfinite(w.ecr_weight) && w.ecr_weight > T{0} && mat::all_of(c.y_lower_ecr, softness) && mat::all_of(c.y_upper_ecr, softness)
        && mat::all_of(c.x_lower_ecr, softness) && mat::all_of(c.x_upper_ecr, softness);
}

/**
 * @brief Whether the QP weighs output @p r (a nonzero row of Qy or of a TerminalCost's
 *        @p Qy_last) or bounds it (OutputLimits lists it). A NaN or ±Inf entry is nonzero, tested
 *        by its bits.
 */
template<size_t NU, size_t NY, typename T, size_t NYC, size_t NXC, size_t NDU>
[[nodiscard]] constexpr bool mpc_output_used(const MPCStageCost<NU, NY, T>& w, const Matrix<NY, NY, T>& Qy_last, const MPCConstraintSet<NU, NXC, NYC, T, NDU>& c, size_t r) {
    const auto nonzero = [](T v) { return !damp::isfinite(v) || v != T{0}; };
    bool       used = false;
    for (size_t j = 0; j < NY; ++j) {
        used = used || nonzero(w.Qy(r, j)) || nonzero(Qy_last(r, j));
    }
    for (size_t k = 0; k < NYC; ++k) {
        used = used || c.y_outputs[k] == r;
    }
    return used;
}

/** @brief The bounded states are the model's and the bounded outputs the plant's, each listed once, inside valid boxes. */
template<size_t NX, size_t NY, size_t NU, size_t NYC, typename T, size_t NXC, size_t NDU>
[[nodiscard]] constexpr bool mpc_signal_bounds_valid(const MPCConstraintSet<NU, NXC, NYC, T, NDU>& c) {
    return indices_valid<NX>(c.x_states) && c.limits.state.valid() && indices_valid<NY>(c.y_outputs) && c.limits.output.valid();
}

} // namespace detail

} // namespace design

namespace detail {

/**
 * @brief The first row of each block of the QP's box rows: Δu (with an InputRateLimits, NDU > 0;
 *        none without), then u over the control horizon, the bounded outputs and states over the
 *        prediction horizon, each block its upper rows then its lower ones.
 */
template<size_t NU, size_t NP, size_t NC, size_t NYC, size_t NXC, size_t NDU>
struct MpcRows {
    static constexpr size_t NZ = NC * NU;                 ///< Moves
    static constexpr size_t NZR = NC * NDU;               ///< Bounded moves (0 without an InputRateLimits)
    static constexpr size_t du_hi = 0;                    ///< Δu ≤ upper
    static constexpr size_t du_lo = NZR;                  ///< −Δu ≤ −lower
    static constexpr size_t u_hi = 2 * NZR;               ///< u ≤ upper
    static constexpr size_t u_lo = u_hi + NZ;             ///< −u ≤ −lower
    static constexpr size_t y_hi = u_lo + NZ;             ///< y ≤ upper
    static constexpr size_t y_lo = y_hi + (NP * NYC);     ///< −y ≤ −lower
    static constexpr size_t x_hi = y_lo + (NP * NYC);     ///< x ≤ upper
    static constexpr size_t x_lo = x_hi + (NP * NXC);     ///< −x ≤ −lower
    static constexpr size_t terminal = x_lo + (NP * NXC); ///< The terminal set's rows (NI_box)
};

/**
 * @brief Write the box rows of the QP's bound vector from @p lim with the design's scales: Δu (with
 *        an InputRateLimits, its rate per second times the design's Ts, move_bound)
 *        and u over the control horizon, the bounded outputs and states over the prediction horizon.
 *
 * Each distinct bound is scaled once, one division, and written to every row it bounds: a limit
 * on an input holds at each of the NC moves, one on an output or a state at each of the NP steps.
 */
template<size_t NX, size_t NU, size_t NY, size_t NP, size_t NC, size_t ND, typename T, size_t NT_max, size_t NXC, size_t NYC, size_t NDU, size_t NDE>
constexpr void mpc_box_bounds(design::MPCArtifacts<NX, NU, NY, NP, NC, ND, T, NT_max, NXC, NYC, NDU>& art, const design::MPCLimits<NU, NXC, NYC, T, NDE, NDU>& lim) {
    using R = MpcRows<NU, NP, NC, NYC, NXC, NDU>;
    for (size_t j = 0; j < NU; ++j) {
        const T su = art.scale_u(j);
        if constexpr (NDU > 0) {
            const T du_hi = scaled_bound(move_bound(lim.input_rate.upper(j), art.Ts), su);
            const T du_lo = scaled_bound(-move_bound(lim.input_rate.lower(j), art.Ts), su);
            for (size_t i = 0; i < NC; ++i) {
                art.b_bound(R::du_hi + (i * NU) + j) = du_hi;
                art.b_bound(R::du_lo + (i * NU) + j) = du_lo;
            }
        }
        const T u_hi = scaled_bound(lim.input.upper(j), su);
        const T u_lo = scaled_bound(-lim.input.lower(j), su);
        for (size_t i = 0; i < NC; ++i) {
            art.b_bound(R::u_hi + (i * NU) + j) = u_hi;
            art.b_bound(R::u_lo + (i * NU) + j) = u_lo;
        }
    }
    for (size_t j = 0; j < NYC; ++j) {
        const T sy = art.scale_y(art.constraints.y_outputs[j]);
        const T y_hi = scaled_bound(lim.output.upper(j), sy);
        const T y_lo = scaled_bound(-lim.output.lower(j), sy);
        for (size_t kb = 0; kb < NP; ++kb) {
            art.b_bound(R::y_hi + (kb * NYC) + j) = y_hi;
            art.b_bound(R::y_lo + (kb * NYC) + j) = y_lo;
        }
    }
    for (size_t j = 0; j < NXC; ++j) {
        const T sx = art.scale_x(j);
        const T x_hi = scaled_bound(lim.state.upper(j), sx);
        const T x_lo = scaled_bound(-lim.state.lower(j), sx);
        for (size_t kb = 0; kb < NP; ++kb) {
            art.b_bound(R::x_hi + (kb * NXC) + j) = x_hi;
            art.b_bound(R::x_lo + (kb * NXC) + j) = x_lo;
        }
    }
}

/**
 * @brief MPC limits @p lim about an operating point, in the QP's deviations from it: u less @p u_op,
 *        the outputs @p outputs lists less @p y_op there, the states @p states lists less @p x_op
 *        there (the law's model, u_op in each input delay state), each by bounds_less; Δu and d̂
 *        as they are (a move and d have no point). An index past the model, which the design
 *        refuses, reads no point. design::mpc's QP bounds and the runtime's set_limits.
 */
template<size_t NU, size_t NXC, size_t NYC, typename T, size_t ND, size_t NDU, size_t NXL, size_t NY>
[[nodiscard]] constexpr design::MPCLimits<NU, NXC, NYC, T, ND, NDU> mpc_limits_about(
    const design::MPCLimits<NU, NXC, NYC, T, ND, NDU>& lim,
    const damp::array<size_t, NYC>&                    outputs,
    const damp::array<size_t, NXC>&                    states,
    const ColVec<NXL, T>&                              x_op,
    const ColVec<NU, T>&                               u_op,
    const ColVec<NY, T>&                               y_op
) {
    ColVec<NYC, T> y_listed{};
    for (size_t k = 0; k < NYC; ++k) {
        y_listed(k) = (outputs[k] < NY) ? y_op(outputs[k]) : T{0};
    }
    ColVec<NXC, T> x_listed{};
    for (size_t k = 0; k < NXC; ++k) {
        x_listed(k) = (states[k] < NXL) ? x_op(states[k]) : T{0};
    }
    return {bounds_less(lim.input, u_op), lim.input_rate, bounds_less(lim.output, y_listed), bounds_less(lim.state, x_listed), lim.disturbance};
}

} // namespace detail

namespace design {

/** @brief The QP's box rows under the designs' own detail: design::mpc writes them as the runtime's set_limits does. */
namespace detail {

using ::damp::detail::mpc_box_bounds;
using ::damp::detail::mpc_limits_about;
using ::damp::detail::MpcRows;

template<size_t NP, size_t NC, size_t NXA, size_t NX, size_t NU, size_t NY, typename T>
struct MpcPred {
    static constexpr size_t NYS = NP * NY;
    static constexpr size_t NZ = NC * NU;
    Matrix<NYS, NXA, T>     Phi{};
    Matrix<NYS, NZ, T>      Gamma{};
    Matrix<NX, NXA, T>      Phi_x{};
    Matrix<NX, NZ, T>       Gamma_x{};
};

template<size_t NP, size_t NC, size_t NXA, size_t NX, size_t NU, size_t NY, typename T>
[[nodiscard]] constexpr MpcPred<NP, NC, NXA, NX, NU, NY, T> mpc_predictions(
    const Matrix<NXA, NXA, T>& Aa,
    const Matrix<NXA, NU, T>&  Ba,
    const Matrix<NY, NXA, T>&  Ca
) {
    MpcPred<NP, NC, NXA, NX, NU, NY, T> pred{};
    damp::array<Matrix<NY, NU, T>, NP>  CAB{};
    damp::array<Matrix<NX, NU, T>, NP>  EAB{};
    Matrix<NXA, NXA, T>                 Apow = Matrix<NXA, NXA, T>::identity();
    for (size_t m = 0; m < NP; ++m) {
        const auto ABa = Apow * Ba;
        CAB[m] = Ca * ABa;
        EAB[m] = ABa.template block<NX, NU>(0, 0);
        Apow = Apow * Aa;
        pred.Phi.template block<NY, NXA>(m * NY, 0) = Ca * Apow;
    }
    pred.Phi_x = Apow.template block<NX, NXA>(0, 0);
    for (size_t k = 1; k <= NP; ++k) {
        const size_t jmax = (k < NC) ? k : NC;
        for (size_t j = 0; j < jmax; ++j) {
            pred.Gamma.template block<NY, NU>((k - 1) * NY, j * NU) = CAB[k - 1 - j];
        }
    }
    for (size_t j = 0; j < NC; ++j) {
        pred.Gamma_x.template block<NX, NU>(0, j * NU) = EAB[NP - 1 - j];
    }
    return pred;
}

/** @brief Terminal dynamics on z = [e; v], e = x − x_t, v = u′_prev − u′_t, with the move Δu′ as input. */
template<size_t NX, size_t NU, typename T>
struct MpcTerminalModel {
    Matrix<NX + NU, NX + NU, T> A{}; ///< [A B′; 0 I]
    Matrix<NX + NU, NU, T>      B{}; ///< [B′; I]
};

template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr MpcTerminalModel<NX, NU, T> mpc_terminal_model(const Matrix<NX, NX, T>& A, const Matrix<NX, NU, T>& Bs) {
    MpcTerminalModel<NX, NU, T> m{};
    m.A.template block<NX, NX>(0, 0) = A;
    m.A.template block<NX, NU>(0, NX) = Bs;
    m.A.template block<NU, NU>(NX, NX) = Matrix<NU, NU, T>::identity();
    m.B.template block<NX, NU>(0, 0) = Bs;
    m.B.template block<NU, NU>(NX, 0) = Matrix<NU, NU, T>::identity();
    return m;
}

/**
 * @brief The output part of one stage's cost in the deviation from the target: a quadratic form
 *        eᵀ·Q_x·e + 2·eᵀ·N_xu·u′ + u′ᵀ·R_uu·u′ on the state e and the input u′ applied over it.
 */
template<size_t NX, size_t NU, typename T>
struct MpcStageCost {
    Matrix<NX, NX, T> Q_x{};  ///< On the state
    Matrix<NX, NU, T> N_xu{}; ///< State–input cross term
    Matrix<NU, NU, T> R_uu{}; ///< On the input
};

/**
 * @brief The stage cost on z = [e; v] with the move Δu′ as input, an LQ cost: Q on z, the cross
 *        term N and R on the move
 *
 * The stage cost is ℓ(e, u′) + Δᵀ·R_Δu·Δ + (v + Δ)ᵀ·R_u·(v + Δ), the applied input being
 * u′ = v + Δ, with ℓ the output cost of `stage`: (C′e)ᵀQ_y(C′e) on a discrete plant, the integral
 * over the period on a continuous one. So Q = [Q_x N_xu; N_xuᵀ R_uu + R_u], N = [N_xu; R_uu + R_u],
 * R = R_uu + R_Δu + R_u.
 */
template<size_t NX, size_t NU, typename T>
struct MpcMoveCost {
    Matrix<NX + NU, NX + NU, T> Q{}; ///< On z
    Matrix<NX + NU, NU, T>      N{}; ///< z–move cross term
    Matrix<NU, NU, T>           R{}; ///< On the move
};

/** @brief The stage cost of @p stage, R_Δu and R_u on z with the move as input (MpcMoveCost). */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr MpcMoveCost<NX, NU, T> mpc_move_cost(const MpcStageCost<NX, NU, T>& stage, const Matrix<NU, NU, T>& Rdu, const Matrix<NU, NU, T>& Ru) {
    const Matrix<NU, NU, T> Rv = stage.R_uu + Ru;
    MpcMoveCost<NX, NU, T>  out{.R = Rv + Rdu};
    out.Q.template block<NX, NX>(0, 0) = stage.Q_x;
    out.Q.template block<NX, NU>(0, NX) = stage.N_xu;
    out.Q.template block<NU, NX>(NX, 0) = stage.N_xu.transpose();
    out.Q.template block<NU, NU>(NX, NX) = Rv;
    out.N.template block<NX, NU>(0, 0) = stage.N_xu;
    out.N.template block<NU, NU>(NX, 0) = Rv;
    return out;
}

/**
 * @brief The terminal cost-to-go of the MPC's own stage cost: an LQR on z = [e; v] with input Δu′,
 *        on @p cost (mpc_move_cost)
 *
 * P is the exact infinite-horizon cost-to-go, so V_f = zᵀPz is a control Lyapunov function for the
 * stage cost, and K the terminal move law Δu′ = −K·z. Needs R_Δu + R_u positive definite.
 */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr DesignStatus mpc_dare_lqr(
    const Matrix<NX, NX, T>&      A,
    const Matrix<NX, NU, T>&      Bs,
    const MpcMoveCost<NX, NU, T>& cost,
    const Matrix<NU, NU, T>&      Rdu,
    const Matrix<NU, NU, T>&      Ru,
    Matrix<NX + NU, NX + NU, T>&  P,
    Matrix<NU, NX + NU, T>&       K
) {
    if (!mat::cholesky(Matrix<NU, NU, T>(Rdu + Ru))) {
        return DesignStatus::bad_weights; // R_Δu + R_u must be positive definite
    }
    const auto m = mpc_terminal_model(A, Bs);
    const auto lqr = discrete_lqr(m.A, m.B, cost.Q, cost.R, cost.N);
    if (lqr.status != DesignStatus::ok) {
        return lqr.status;
    }
    if (!lqr.is_stable()) {
        return DesignStatus::not_stabilizable;
    }
    P = lqr.S;
    K = lqr.K;
    return DesignStatus::ok;
}

template<size_t NG, size_t NX, typename T>
constexpr void mpc_push_box_row(
    Matrix<NG, NX, T>&   G0,
    ColVec<NG, T>&       h0,
    size_t&              n,
    const ColVec<NX, T>& a,
    T                    beta
) {
    if (bound_is_unbounded(beta) || n >= NG) {
        return;
    }
    for (size_t j = 0; j < NX; ++j) {
        G0(n, j) = a(j);
    }
    h0(n) = beta;
    ++n;
}

/**
 * @brief Rows of the target-augmented terminal set on w = [z; q], z = [e; v], q = [y_t; u_t]:
 * y = y_t + C·e, u = u_t + S_u·(v − K·z), Δu = −S_u·K·z (with an InputRateLimits, its rate times
 * @p Ts) inside their boxes, and the target q inside the boxes tightened by @p margin of each half-range (the
 * Gilbert–Tan condition that makes the set finitely determined with the constant target's unit
 * eigenvalue). The output rows are those of the bounded outputs (OutputLimits), in the order it
 * lists them.
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NYC, size_t NXC, size_t NDU, size_t NA = NX + NU + NY + NU, size_t NG = (4 * NYC) + (4 * NU) + (2 * NDU)>
constexpr void mpc_terminal_rows(
    const Matrix<NY, NX, T>&                      C,
    const Matrix<NU, NX + NU, T>&                 K,
    const ColVec<NU, T>&                          scale_u,
    const ColVec<NY, T>&                          scale_y,
    const MPCConstraintSet<NU, NXC, NYC, T, NDU>& c,
    T                                             target_margin,
    T                                             Ts,
    Matrix<NG, NA, T>&                            G0,
    ColVec<NG, T>&                                h0
) {
    constexpr size_t NZD = NX + NU;
    const auto&      lim = c.limits;
    h0 = filled_vector<NG>(unbounded_bound<T>());
    size_t     n = 0;
    const T    half = static_cast<T>(0.5) * target_margin;
    const auto push_pair = [&](const ColVec<NA, T>& a, T hi, T lo) {
        mpc_push_box_row(G0, h0, n, a, hi);
        mpc_push_box_row(G0, h0, n, ColVec<NA, T>(a * T{-1}), -lo);
    };
    for (size_t k = 0; k < NYC; ++k) {
        const size_t  i = c.y_outputs[k];
        ColVec<NA, T> a{};
        for (size_t j = 0; j < NX; ++j) {
            a(j) = C(i, j);
        }
        a(NZD + i) = T{1};
        push_pair(a, lim.output.upper(k), lim.output.lower(k));
        ColVec<NA, T> t{};
        t(NZD + i) = T{1};
        const T m = half * scale_y(i);
        push_pair(t, lim.output.upper(k) - m, lim.output.lower(k) + m);
    }
    for (size_t i = 0; i < NU; ++i) {
        ColVec<NA, T> a{};
        ColVec<NA, T> da{};
        for (size_t j = 0; j < NZD; ++j) {
            a(j) = -scale_u(i) * K(i, j);
            da(j) = -scale_u(i) * K(i, j);
        }
        a(NX + i) += scale_u(i);
        a(NZD + NY + i) = T{1};
        push_pair(a, lim.input.upper(i), lim.input.lower(i));
        if constexpr (NDU > 0) {
            push_pair(da, move_bound(lim.input_rate.upper(i), Ts), move_bound(lim.input_rate.lower(i), Ts));
        }
        ColVec<NA, T> t{};
        t(NZD + NY + i) = T{1};
        const T m = half * scale_u(i);
        push_pair(t, lim.input.upper(i) - m, lim.input.lower(i) + m);
    }
}

template<size_t NP, size_t NC, size_t ND, size_t NT_max, size_t NX, size_t NU, size_t NY, typename T, size_t NXC, size_t NYC, size_t NDU>
constexpr void mpc_stack_terminal_rows(
    MPCArtifacts<NX, NU, NY, NP, NC, ND, T, NT_max, NXC, NYC, NDU>& art,
    const Matrix<NX + NU, NX + NU + ND, T>&                         Phi_z,
    const Matrix<NX + NU, NC * NU, T>&                              Gamma_z
) {
    constexpr size_t NZ = NC * NU;
    constexpr size_t NXA = NX + NU + ND;
    constexpr size_t r_term = MPCArtifacts<NX, NU, NY, NP, NC, ND, T, NT_max, NXC, NYC, NDU>::NI_box;
    if constexpr (NT_max > 0) {
        art.A_con.template block<NT_max, NZ>(r_term, 0) = art.G_terminal * Gamma_z;
        art.B_map.template block<NT_max, NXA>(r_term, 0) = -(art.G_terminal * Phi_z);
        for (size_t i = 0; i < NT_max; ++i) {
            art.b_bound(r_term + i) = (i < art.n_terminal) ? art.h_terminal(i) : unbounded_bound<T>();
        }
    }
}

/**
 * @brief The continuous plant a design from it integrates its stage cost over: the dynamics, the
 *        outputs, the disturbance channel and the period. Off on a discrete plant.
 */
template<size_t NXP, size_t NU, size_t NY, size_t ND, typename T>
struct MpcContinuousCost {
    Matrix<NXP, NXP, T> A{};       ///< Continuous state matrix
    Matrix<NXP, NU, T>  B{};       ///< Continuous input matrix
    Matrix<NXP, ND, T>  Bd{};      ///< Continuous disturbance channel
    Matrix<NY, NXP, T>  C{};       ///< The outputs the cost is on
    Matrix<NY, NU, T>   D{};       ///< Their feedthrough
    T                   Ts{0};     ///< Period [s]
    bool                on{false}; ///< Whether the design is from the continuous plant

    damp::array<DelaySplit<T>, NU> inputs{}; ///< Each input's delay, d·Ts + τ (none: zero)
};

/**
 * @brief The output cost of one period, ∫ (y′(t) − r′)ᵀ·Q_y·(y′(t) − r′) dt over [0, Ts), as a
 *        quadratic form on s = [x; u′; d; r′] at the period's start (Van Loan)
 *
 * Over the period the input is held, u = S_u·u′; d and r′ are constant, y′ = S_y⁻¹·(C·x + D·u).
 * The reference and the disturbance are carried as constant states of the plant, so one Van Loan
 * exponential gives every cross term exactly: the state's
 * motion within the period under the held input, the disturbance, and the reference.
 *
 * @see "Computing Integrals Involving the Matrix Exponential" (Van Loan, 1978), IEEE TAC 23(3)
 */
template<size_t NXP, size_t NU, size_t NY, size_t ND, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<NXP + NU + ND + NY, NXP + NU + ND + NY, T>> mpc_period_cost(
    const MpcContinuousCost<NXP, NU, NY, ND, T>& plant,
    const Matrix<NY, NY, T>&                     Qy,
    const ColVec<NU, T>&                         scale_u,
    const ColVec<NY, T>&                         scale_y
) {
    constexpr size_t    NPS = NXP + ND + NY;     // p = [x; d; r′], d and r′ held
    constexpr size_t    NW = NPS + NU;           // w = [p; u], the Van Loan order
    constexpr size_t    NS = NXP + NU + ND + NY; // s = [x; u′; d; r′]
    Matrix<NPS, NPS, T> Ap{};
    Ap.template block<NXP, NXP>(0, 0) = plant.A;
    Ap.template block<NXP, ND>(0, NXP) = plant.Bd;
    Matrix<NPS, NU, T> Bp{};
    Bp.template block<NXP, NU>(0, 0) = plant.B;
    //! The scaled output error e = E·p + Ds·u: E = [S_y⁻¹C, 0, −I], Ds = S_y⁻¹D
    Matrix<NY, NPS, T> E{};
    Matrix<NY, NU, T>  Ds{};
    for (size_t i = 0; i < NY; ++i) {
        for (size_t j = 0; j < NXP; ++j) {
            E(i, j) = plant.C(i, j) / scale_y(i);
        }
        E(i, NXP + ND + i) = T{-1};
        for (size_t j = 0; j < NU; ++j) {
            Ds(i, j) = plant.D(i, j) / scale_y(i);
        }
    }
    const Matrix<NPS, NY, T>  EtQ = E.transpose() * Qy;
    const LQRCost<NPS, NU, T> integrand{.Q = EtQ * E, .R = Ds.transpose() * (Qy * Ds), .N = EtQ * Ds};
    Matrix<NW, NW, T>         Wp{};
    const auto                c_opt = discretize_lqr_cost(Ap, Bp, integrand.Q, integrand.R, plant.Ts, integrand.N);
    if (!c_opt) {
        return damp::nullopt;
    }
    const auto& c = *c_opt;
    Wp.template block<NPS, NPS>(0, 0) = c.Q;
    Wp.template block<NPS, NU>(0, NPS) = c.N;
    Wp.template block<NU, NPS>(NPS, 0) = c.N.transpose();
    Wp.template block<NU, NU>(NPS, NPS) = c.R;
    //! w = P·s: the QP's order [x; u′; d; r′], the input scaled, u = S_u·u′
    Matrix<NW, NS, T> P{};
    for (size_t j = 0; j < NXP; ++j) {
        P(j, j) = T{1};
    }
    for (size_t j = 0; j < ND; ++j) {
        P(NXP + j, NXP + NU + j) = T{1};
    }
    for (size_t j = 0; j < NY; ++j) {
        P(NXP + ND + j, NXP + NU + ND + j) = T{1};
    }
    for (size_t j = 0; j < NU; ++j) {
        P(NPS + j, NXP + j) = scale_u(j);
    }
    const Matrix<NS, NS, T> W = P.transpose() * (Wp * P);
    return (W + W.transpose()) * static_cast<T>(0.5);
}

/**
 * @brief mpc_period_cost on a plant whose input arrives late: the output cost of one period as a
 *        quadratic form on s = [z; u′; d; r′], z = [x; v(k−1); …; v(k−N)] the delayed model's state
 *
 * Within the period input j holds v_j(k − d_j − 1) until its switch at τ_j, then v_j(k − d_j), the
 * command u′ itself when d_j = 0 (discretize with an InputDelay). The switches cut the period
 * into stretches over which every input holds one value. Over each, Van Loan gives the exact
 * cost of [x; d; r′] from the stretch's start under the held value, and the exponential carries
 * the start to the next stretch. The start and the held values are linear maps of s, so the
 * stretches sum to a quadratic form on it, as delayed_cost does for the LQ designs.
 */
template<size_t NX, size_t NXP, size_t NU, size_t NY, size_t ND, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<NX + NU + ND + NY, NX + NU + ND + NY, T>> mpc_delayed_period_cost(
    const MpcContinuousCost<NXP, NU, NY, ND, T>& plant,
    const Matrix<NY, NY, T>&                     Qy,
    const ColVec<NU, T>&                         scale_u,
    const ColVec<NY, T>&                         scale_y
) {
    constexpr size_t    NPS = NXP + ND + NY;    // p = [x; d; r′], d and r′ held
    constexpr size_t    NW = NPS + NU;          // w = [p; v], v the input the plant holds
    constexpr size_t    NS = NX + NU + ND + NY; // s = [z; u′; d; r′]
    Matrix<NPS, NPS, T> Ap{};
    Ap.template block<NXP, NXP>(0, 0) = plant.A;
    Ap.template block<NXP, ND>(0, NXP) = plant.Bd;
    Matrix<NPS, NU, T> Bp{};
    Bp.template block<NXP, NU>(0, 0) = plant.B;
    Matrix<NY, NPS, T> E{};
    Matrix<NY, NU, T>  Ds{};
    for (size_t i = 0; i < NY; ++i) {
        for (size_t j = 0; j < NXP; ++j) {
            E(i, j) = plant.C(i, j) / scale_y(i);
        }
        E(i, NXP + ND + i) = T{-1};
        for (size_t j = 0; j < NU; ++j) {
            Ds(i, j) = plant.D(i, j) / scale_y(i);
        }
    }
    const Matrix<NPS, NY, T>  EtQ = E.transpose() * Qy;
    const Matrix<NPS, NPS, T> Qp = EtQ * E;
    const Matrix<NU, NU, T>   Rp = Ds.transpose() * (Qy * Ds);
    const Matrix<NPS, NU, T>  Np = EtQ * Ds;
    Matrix<NW, NW, T>         flow{}; // d/dt [p; v] = [Ap·p + Bp·v; 0]
    flow.template block<NPS, NPS>(0, 0) = Ap;
    flow.template block<NPS, NU>(0, NPS) = Bp;

    //! The stretches: 0, each switch once in time order, then Ts.
    damp::array<T, NU + 2> edge{};
    size_t                 cuts = 1;
    for (size_t j = 0; j < NU; ++j) {
        const T tau = plant.inputs[j].fraction;
        bool    seen = !(tau > T{0});
        for (size_t c = 1; c < cuts; ++c) {
            seen = seen || (edge[c] == tau);
        }
        if (!seen) {
            size_t c = cuts++;
            for (; c > 1 && edge[c - 1] > tau; --c) {
                edge[c] = edge[c - 1];
            }
            edge[c] = tau;
        }
    }
    edge[cuts] = plant.Ts;

    //! p at the period's start as a map of s: the plant's states of z, d and r′
    Matrix<NPS, NS, T> start{};
    for (size_t i = 0; i < NXP; ++i) {
        start(i, i) = T{1};
    }
    for (size_t j = 0; j < ND + NY; ++j) {
        start(NXP + j, NX + NU + j) = T{1};
    }
    Matrix<NS, NS, T> total{};
    for (size_t c = 0; c < cuts; ++c) {
        const T a = edge[c];
        const T h = edge[c + 1] - a;
        if (!(h > T{0})) {
            continue;
        }
        Matrix<NW, NS, T> M{}; // [p; v] at the stretch's start
        M.template block<NPS, NS>(0, 0) = start;
        for (size_t j = 0; j < NU; ++j) {
            const bool   before = plant.inputs[j].fraction > T{0} && a < plant.inputs[j].fraction;
            const size_t age = plant.inputs[j].whole + (before ? 1 : 0);
            if (age == 0) {
                M(NPS + j, NX + j) = scale_u(j); // the command itself, u = S_u·u′
            } else {
                M(NPS + j, NXP + ((age - 1) * NU) + j) = T{1}; // a delay state, in physical units
            }
        }
        const auto c_opt = discretize_lqr_cost(Ap, Bp, Qp, Rp, h, Np);
        const auto F = mat::expm(Matrix<NW, NW, T>(flow * h));
        if (!c_opt || !F) {
            return damp::nullopt;
        }
        Matrix<NW, NW, T> Wp{};
        Wp.template block<NPS, NPS>(0, 0) = c_opt->Q;
        Wp.template block<NPS, NU>(0, NPS) = c_opt->N;
        Wp.template block<NU, NPS>(NPS, 0) = c_opt->N.transpose();
        Wp.template block<NU, NU>(NPS, NPS) = c_opt->R;
        total = total + (M.transpose() * (Wp * M));
        start = Matrix<NPS, NW, T>(F->template block<NPS, NW>(0, 0)) * M; // p at the next stretch's start
    }
    return (total + total.transpose()) * static_cast<T>(0.5);
}

/** @brief The output cost of one period on the law's model of @p NX states: the plant's own (mpc_period_cost), or the delayed one when the model carries delay states. */
template<size_t NX, size_t NXP, size_t NU, size_t NY, size_t ND, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<NX + NU + ND + NY, NX + NU + ND + NY, T>> mpc_model_period_cost(
    const MpcContinuousCost<NXP, NU, NY, ND, T>& plant,
    const Matrix<NY, NY, T>&                     Qy,
    const ColVec<NU, T>&                         scale_u,
    const ColVec<NY, T>&                         scale_y
) {
    if constexpr (NX == NXP) {
        return mpc_period_cost(plant, Qy, scale_u, scale_y);
    } else {
        static_assert(NX > NXP && (NX - NXP) % NU == 0, "The law's model is the plant, then the delay states of its inputs.");
        return mpc_delayed_period_cost<NX>(plant, Qy, scale_u, scale_y);
    }
}

/** @brief The output part of the stage cost on the law's state and the scaled input (r′ = 0, d = 0), from a period cost on [x; u′; d; r′]. */
template<size_t NX, size_t NU, size_t NS, typename T>
[[nodiscard]] constexpr MpcStageCost<NX, NU, T> mpc_stage_of(const Matrix<NS, NS, T>& W) {
    return MpcStageCost<NX, NU, T>{
        .Q_x = W.template block<NX, NX>(0, 0),
        .N_xu = W.template block<NX, NU>(0, NX),
        .R_uu = W.template block<NU, NU>(NX, NX),
    };
}

/**
 * @brief The output cost of the horizon in the condensed QP: on the sampled outputs y′₁ … y′_NP
 *        (a discrete plant), or on the period integrals of a continuous one.
 *
 * Sets ½·the Hessian @p Hm and ½·the state gradient map @p Fx of the output cost, and art.F_r.
 * The continuous cost of period k is s_kᵀ·W·s_k on s_k = [q_k; r′_k], q_k = [x_k; u′_k; d] with
 * u′_k the input held over the period (the input rows of x̃_{k+1}). The last step, or period, is
 * a TerminalCost's: on its weight; with the DARE cost the terminal cost replaces a discrete
 * plant's last output and a continuous one's last period keeps Qy (the cost-to-go starts at NP).
 *
 * @return false if a period's exponential fails (a non-finite weight)
 */
template<size_t NP, size_t NC, size_t NXP, size_t NX, size_t NU, size_t NY, size_t ND, size_t NT_max, typename T, size_t NXC, size_t NYC, size_t NDU, size_t NXA = NX + NU + ND, size_t NZ = NC * NU>
[[nodiscard]] constexpr bool mpc_output_cost(
    MPCArtifacts<NX, NU, NY, NP, NC, ND, T, NT_max, NXC, NYC, NDU>& art,
    const MpcPred<NP, NC, NXA, NX, NU, NY, T>&                      pred,
    const Matrix<NXA, NXA, T>&                                      Aa,
    const Matrix<NXA, NU, T>&                                       Ba,
    const MPCStageCost<NU, NY, T>&                                  weights,
    const MpcContinuousCost<NXP, NU, NY, ND, T>&                    plant,
    const MPCTerminalChoice<NY, T>&                                 terminal,
    Matrix<NZ, NZ, T>&                                              Hm,
    Matrix<NZ, NXA, T>&                                             Fx
) {
    const bool dare_on = terminal.kind != MPCTerminal::weight;
    if (!plant.on) {
        const Matrix<NY, NY, T> Q_last = dare_on ? Matrix<NY, NY, T>{} : terminal.Qy;
        Matrix<NP * NY, NZ, T>  QG{};
        Matrix<NP * NY, NXA, T> QPhi{};
        for (size_t kb = 0; kb < NP; ++kb) {
            const Matrix<NY, NY, T>& Qk = (kb == NP - 1) ? Q_last : weights.Qy;
            QG.template block<NY, NZ>(kb * NY, 0) = Qk * pred.Gamma.template block<NY, NZ>(kb * NY, 0).to_matrix();
            QPhi.template block<NY, NXA>(kb * NY, 0) = Qk * pred.Phi.template block<NY, NXA>(kb * NY, 0).to_matrix();
        }
        Hm = pred.Gamma.transpose() * QG;
        Fx = pred.Gamma.transpose() * QPhi;
        art.F_r = T{2} * QG.transpose();
        return true;
    }
    const auto W_opt = mpc_model_period_cost<NX>(plant, weights.Qy, art.scale_u, art.scale_y);
    const auto W_last_opt = dare_on ? W_opt : mpc_model_period_cost<NX>(plant, terminal.Qy, art.scale_u, art.scale_y);
    if (!W_opt || !W_last_opt) {
        return false;
    }
    const auto&         W = *W_opt;
    const auto&         W_last = *W_last_opt;
    Matrix<NXA, NXA, T> Tx = Matrix<NXA, NXA, T>::identity(); // x̃_k = Tx·x̃₀ + TZ·Z
    Matrix<NXA, NZ, T>  TZ{};
    for (size_t k = 0; k < NP; ++k) {
        const Matrix<NXA, NXA, T> Tx1 = Aa * Tx;
        Matrix<NXA, NZ, T>        TZ1 = Aa * TZ;
        if (k < NC) {
            TZ1.template block<NXA, NU>(0, k * NU) = TZ1.template block<NXA, NU>(0, k * NU).to_matrix() + Ba;
        }
        //! q_k = Mq·x̃₀ + MZ·Z: the state and disturbance rows of x̃_k, the input rows of x̃_{k+1}
        Matrix<NXA, NXA, T> Mq = Tx;
        Matrix<NXA, NZ, T>  MZ = TZ;
        Mq.template block<NU, NXA>(NX, 0) = Tx1.template block<NU, NXA>(NX, 0);
        MZ.template block<NU, NZ>(NX, 0) = TZ1.template block<NU, NZ>(NX, 0);
        const auto&              Wk = (k == NP - 1) ? W_last : W;
        const Matrix<NZ, NXA, T> MZtW = MZ.transpose() * Wk.template block<NXA, NXA>(0, 0).to_matrix();
        Hm = Hm + (MZtW * MZ);
        Fx = Fx + (MZtW * Mq);
        art.F_r.template block<NZ, NY>(0, k * NY) = (MZ.transpose() * Wk.template block<NXA, NY>(0, NXA).to_matrix()) * T{-2};
        Tx = Tx1;
        TZ = TZ1;
    }
    return true;
}

/**
 * @brief The first step k at which each input's move reaches an output, or @p max_steps if it has
 *        not by then
 *
 * Output y's response to input j's move, k steps on, is (C A^k B)(y, j). Roundoff leaves a true zero
 * of it within about n·(k+1)·ε of (|C| |A|^k |B|)(y, j), so a response above 16 times that is a path.
 * The two scale together with the units of x, u and y, and a structural zero is exactly 0 in both,
 * so neither the units nor a dense basis of the same model changes the answer. Each input's column
 * is renormalized every step, so neither overflows on an unstable A.
 */
template<size_t NX, size_t NU, size_t NY, typename T>
[[nodiscard]] constexpr damp::array<size_t, NU> first_reaching_steps(const Matrix<NX, NX, T>& A, const Matrix<NX, NU, T>& B, const Matrix<NY, NX, T>& C, size_t max_steps) {
    damp::array<size_t, NU> first{};
    for (size_t j = 0; j < NU; ++j) {
        ColVec<NX, T> v{}; // A^k B's column j, then scaled
        ColVec<NX, T> w{}; // |A|^k |B|'s, scaled the same
        for (size_t i = 0; i < NX; ++i) {
            v(i) = B(i, j);
            w(i) = damp::abs(B(i, j));
        }
        first[j] = max_steps;
        for (size_t k = 0; k < max_steps && first[j] == max_steps; ++k) {
            const T tol = T{16} * static_cast<T>(NX * (k + 1)) * eps<T>();
            for (size_t y = 0; y < NY; ++y) {
                T response{0};
                T bound{0};
                for (size_t i = 0; i < NX; ++i) {
                    response += C(y, i) * v(i);
                    bound += damp::abs(C(y, i)) * w(i);
                }
                first[j] = (damp::abs(response) > tol * bound) ? k : first[j];
            }
            ColVec<NX, T> v_next{};
            ColVec<NX, T> w_next{};
            T             scale{0};
            for (size_t r = 0; r < NX; ++r) {
                for (size_t c = 0; c < NX; ++c) {
                    v_next(r) += A(r, c) * v(c);
                    w_next(r) += damp::abs(A(r, c)) * w(c);
                }
                scale = damp::max(scale, w_next(r));
            }
            if (!(scale > T{0})) {
                break; // A^k B is exactly 0 from here on
            }
            v = v_next / scale;
            w = w_next / scale;
        }
    }
    return first;
}

/**
 * @brief Whether the first move is used: every input with no Ru weight reaches a predicted output
 *        within NP steps, and some input does
 *
 * Only the first move is applied, so an input whose first move no output sees is never used: a
 * horizon no longer than the input delay, or than the plant's relative degree, leaves it at rest.
 * An Ru weight still steers its input to the input target, as long as some input reaches an output.
 */
template<size_t NP, size_t NXA, size_t NU, size_t NY, typename T>
[[nodiscard]] constexpr bool mpc_first_moves_reach_outputs(
    const Matrix<NXA, NXA, T>& A,
    const Matrix<NXA, NU, T>&  B,
    const Matrix<NY, NXA, T>&  C,
    const Matrix<NU, NU, T>&   Ru
) {
    const auto first = first_reaching_steps(A, B, C, NP);
    bool       any = false;
    for (size_t j = 0; j < NU; ++j) {
        const bool reaches = first[j] < NP;
        any = any || reaches;
        if (!reaches && !(Ru(j, j) > T{0})) {
            return false;
        }
    }
    return any;
}

/**
 * @brief The first move's gain while no row of the QP is active, scaled: Δu′₀ = −K·z on
 *        z = [x − x_t; u′_prev − u′_t], K the first NU rows of H_z⁻¹·F_x on z's columns; nullopt
 *        when H_z does not factor
 *
 * With no row active the QP's minimizer is linear in its data, Z* = −H_z⁻¹·f, f the gradient the
 * runtime builds about the steady-state target (x_t, u_t): the state and the held input as their
 * deviation from it, the disturbance channels at the target's own (zero), the reference and the
 * input target at each step as their deviation from the target's (zero for a held r and Ru's
 * default anchor). The first move is then −K·z alone. H_z is factored once, for the NU columns of
 * H_z⁻¹ the first move reads: H being symmetric, K = (H_z⁻¹·E)ᵀ·F_x with E the first NU columns
 * of I. The slack's row of H is decoupled, a positive ρ_ε, so this is the whole Hessian's test.
 */
template<size_t NX, size_t NU, size_t NY, size_t NP, size_t NC, size_t ND, typename T, size_t NT_max, size_t NXC, size_t NYC, size_t NDU>
[[nodiscard]] constexpr damp::optional<Matrix<NU, NX + NU, T>> mpc_first_move_gain(const MPCArtifacts<NX, NU, NY, NP, NC, ND, T, NT_max, NXC, NYC, NDU>& art) {
    constexpr size_t  NZ = NC * NU;
    Matrix<NZ, NU, T> E{};
    for (size_t j = 0; j < NU; ++j) {
        E(j, j) = T{1};
    }
    const auto first = mat::cholesky_solve(Matrix<NZ, NZ, T>(art.H.template block<NZ, NZ>(0, 0).to_matrix()), E);
    if (!first) {
        return damp::nullopt;
    }
    return Matrix<NU, NX + NU, T>(first->transpose() * Matrix<NZ, NX + NU, T>(art.F_x.template block<NZ, NX + NU>(0, 0).to_matrix()));
}

/**
 * @brief The certificate of the loop the law closes while no limit is active: ok when it is Schur
 *        stable on the law's model, else why not
 *
 * With no row of the QP active its minimizer is linear in its data, Z* = −H_z⁻¹·f, so the first
 * move is Δu′₀ = −K·z plus the reference's, the input target's and the disturbance's terms, with
 * K the first NU rows of H_z⁻¹·F_x on z = [x − x_t; u′_prev − u′_t] (mpc_first_move_gain). The
 * law then closes z⁺ = (A_z − B_z·K)·z on its model (mpc_terminal_model, the Δu form), the terms
 * that do not depend on z entering from outside it. Its poles are checked as a given gain's are (given_gain_on):
 * every entry finite and every pole inside the unit circle by more than the roundoff of computing
 * it (on_boundary_band, an LQ design's band), else not_stabilizable. This covers
 * what the terminal cost's argument does not, a TerminalCost or NC < NP; with the DARE cost and
 * NC = NP the law is the terminal LQR and the check confirms it. A filter's poles are its own
 * design's (separation): the loop checked is the law's on its model, the disturbance states
 * outside it.
 *
 * A pole on the unit circle in exact arithmetic is computed to either side of it, so |λ| < 1
 * alone would pass or refuse it by its rounding. The plain cost (@p plain, its stage cost
 * @p cost, what its weights see on any step) has one when a mode on the unit circle is one no
 * weight sees: the law never moves it (an input combination that moves no weighed output at
 * steady state, with Ru = 0). That is tested first, as a DARE tests its weights
 * (riccati_failure): a mode on or past the unit circle the move cannot reach is
 * not_stabilizable, one on it the cost does not see bad_weights, as the terminal cost's DARE
 * refuses the same weights.
 *
 * H_z is factored once, for K (mpc_first_move_gain); one that does not factor is refused
 * (singular).
 */
template<size_t NX, size_t NU, size_t NY, size_t NP, size_t NC, size_t ND, typename T, size_t NT_max, size_t NXC, size_t NYC, size_t NDU>
[[nodiscard]] constexpr DesignStatus mpc_unconstrained_loop(
    const MPCArtifacts<NX, NU, NY, NP, NC, ND, T, NT_max, NXC, NYC, NDU>& art,
    const Matrix<NX, NX, T>&                                              A,
    const Matrix<NX, NU, T>&                                              Bs,
    const MpcMoveCost<NX, NU, T>&                                         cost,
    bool                                                                  plain
) {
    const auto K = mpc_first_move_gain(art);
    if (!K) {
        return DesignStatus::singular;
    }
    const auto m = mpc_terminal_model(A, Bs);
    if (plain && mat::cholesky(cost.R)) { // with R singular the cross term does not fold: the poles alone
        const DesignStatus unseen = riccati_failure<true>(m.A, m.B, cost.Q, cost.R, cost.N, DesignStatus::ok);
        if (unseen != DesignStatus::ok) {
            return unseen;
        }
    }
    return given_gain_on(m.A, m.B, *K, art.Ts).status;
}

template<size_t NP, size_t NC, size_t ND, size_t NT_max = 0, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t NXP, size_t NYC, size_t NXC, size_t NDU>
[[nodiscard]] constexpr MPCArtifacts<NX, NU, NY, NP, NC, ND, T, NT_max, NXC, NYC, NDU> mpc_impl(
    const StateSpace<NX, NU, NY, T, NW, NV>&      sys,
    const Matrix<NX, ND, T>&                      Bd,
    const Matrix<NY, ND, T>&                      Cd,
    const MPCStageCost<NU, NY, T>&                weights,
    const MPCConstraintSet<NU, NXC, NYC, T, NDU>& constraints,
    const MPCTerminalChoice<NY, T>&               terminal,
    const damp::optional<size_t>&                 budget,
    const MpcContinuousCost<NXP, NU, NY, ND, T>&  plant
) {
    static_assert(NP >= 1, "Prediction horizon must be at least one step.");
    static_assert(NC >= 1 && NC <= NP, "Control horizon must satisfy 1 <= NC <= NP.");

    constexpr size_t NXA = NX + NU + ND;
    constexpr size_t NZ = NC * NU;
    constexpr size_t NZ1 = NZ + 1;
    constexpr size_t NXS = NP * NXC;

    using Art = MPCArtifacts<NX, NU, NY, NP, NC, ND, T, NT_max, NXC, NYC, NDU>;
    constexpr size_t NI = Art::NI;
    Art              art{};
    art.constraints = constraints;
    art.C = sys.C;
    art.Cd = Cd;
    art.Ts = sys.Ts;
    art.terminal = terminal.kind;
    art.max_qp_iterations = budget.value_or(10 * (NZ1 + NI + 1));
    for (size_t i = 0; i < NT_max; ++i) {
        art.h_terminal(i) = unbounded_bound<T>();
    }

    if (!(sys.Ts > T{0}) || !damp::isfinite(sys.Ts)) {
        return set_status(art, DesignStatus::invalid_sample_time);
    }
    for (size_t r = 0; r < NY; ++r) {
        for (size_t c = 0; c < NU; ++c) {
            if ((!damp::isfinite(sys.D(r, c)) || sys.D(r, c) != T{0}) && mpc_output_used(weights, terminal.Qy, constraints, r)) {
                return set_status(art, DesignStatus::bad_weights); // the prediction is y = C·x: no feedthrough (a NaN one either) on an output the QP weighs or bounds
            }
        }
    }
    if (!mpc_weights_valid(weights, terminal.Qy, constraints)) {
        return set_status(art, DesignStatus::bad_weights); // as design::state_feedback: indefinite, asymmetric or non-finite
    }
    const auto& lim = constraints.limits;
    if (!lim.input.valid() || !lim.input_rate.valid()) {
        return set_status(art, DesignStatus::invalid_parameter); // as set_limits: a NaN, infinite or inverted limit
    }
    if (!mpc_signal_bounds_valid<NX, NY>(constraints)) {
        return set_status(art, DesignStatus::invalid_parameter); // an index past the model's or listed twice, or a bad box
    }
    if (art.max_qp_iterations == 0) {
        return set_status(art, DesignStatus::invalid_parameter); // QPIterations{0}: not one active-set step
    }

    for (size_t j = 0; j < NU; ++j) {
        art.scale_u(j) = detail::scale_from_range(lim.input.lower(j), lim.input.upper(j));
    }
    for (size_t i = 0; i < NY; ++i) {
        art.scale_y(i) = T{1}; // an output no OutputLimits lists has no range
    }
    for (size_t k = 0; k < NYC; ++k) {
        art.scale_y(constraints.y_outputs[k]) = detail::scale_from_range(lim.output.lower(k), lim.output.upper(k));
    }
    for (size_t i = 0; i < NXC; ++i) {
        art.scale_x(i) = detail::scale_from_range(lim.state.lower(i), lim.state.upper(i));
    }

    Matrix<NX, NU, T> Bs{};
    for (size_t i = 0; i < NX; ++i) {
        for (size_t j = 0; j < NU; ++j) {
            Bs(i, j) = sys.B(i, j) * art.scale_u(j);
        }
    }
    Matrix<NY, NX, T> Cs{};
    for (size_t i = 0; i < NY; ++i) {
        for (size_t j = 0; j < NX; ++j) {
            Cs(i, j) = sys.C(i, j) / art.scale_y(i);
        }
    }

    Matrix<NXA, NXA, T> Aa{};
    Aa.template block<NX, NX>(0, 0) = sys.A;
    Aa.template block<NX, NU>(0, NX) = Bs;
    Aa.template block<NU, NU>(NX, NX) = Matrix<NU, NU, T>::identity();
    if constexpr (ND > 0) {
        Aa.template block<NX, ND>(0, NX + NU) = Bd;
        Aa.template block<ND, ND>(NX + NU, NX + NU) = Matrix<ND, ND, T>::identity();
    }
    Matrix<NXA, NU, T> Ba{};
    Ba.template block<NX, NU>(0, 0) = Bs;
    Ba.template block<NU, NU>(NX, 0) = Matrix<NU, NU, T>::identity();
    Matrix<NY, NXA, T> Ca{};
    Ca.template block<NY, NX>(0, 0) = Cs;
    if constexpr (ND > 0) {
        for (size_t i = 0; i < NY; ++i) { // the outputs carry an estimated output bias, so the output limits see it
            for (size_t j = 0; j < ND; ++j) {
                Ca(i, NX + NU + j) = Cd(i, j) / art.scale_y(i);
            }
        }
    }

    const auto pred = mpc_predictions<NP, NC, NXA, NX, NU, NY, T>(Aa, Ba, Ca);
    //! A terminal cost weights the state at NP, delay states included, so it sees past the horizon.
    const bool dare_on = terminal.kind != MPCTerminal::weight;
    if (!dare_on && !mpc_first_moves_reach_outputs<NP>(Aa, Ba, Ca, weights.Ru)) {
        return set_status(art, DesignStatus::invalid_parameter);
    }

    //! On a continuous plant the move and input weights are per second: R_Δu on the rate Δu/Ts, R_u over the period
    const Matrix<NU, NU, T> Rdu = plant.on ? Matrix<NU, NU, T>(weights.Rdu * (T{1} / plant.Ts)) : weights.Rdu;
    const Matrix<NU, NU, T> Ru = plant.on ? Matrix<NU, NU, T>(weights.Ru * plant.Ts) : weights.Ru;
    Matrix<NZ, NZ, T>       Hm{};
    Matrix<NZ, NXA, T>      Fx{};
    if (!mpc_output_cost(art, pred, Aa, Ba, weights, plant, terminal, Hm, Fx)) {
        return set_status(art, DesignStatus::bad_weights); // the plant was sampled: a non-finite weight
    }
    for (size_t i = 0; i < NC; ++i) {
        for (size_t j = 0; j < NC; ++j) {
            const size_t m = (i > j) ? i : j;
            Hm.template block<NU, NU>(i * NU, j * NU) += static_cast<T>(NC - m) * Ru;
        }
        Hm.template block<NU, NU>(i * NU, i * NU) += Rdu;
    }
    art.H.template block<NZ, NZ>(0, 0) = T{2} * Hm;
    art.H(NZ, NZ) = T{2} * weights.ecr_weight;

    for (size_t i = 0; i < NC; ++i) {
        Fx.template block<NU, NU>(i * NU, NX) += static_cast<T>(NC - i) * Ru;
        for (size_t j = i; j < NC; ++j) {
            art.F_ut.template block<NU, NU>(i * NU, j * NU) = T{2} * Ru;
        }
    }
    art.F_x = T{2} * Fx;

    //! z_N = [x_N − x_t; u′_{N−1} − u′_t] = Φ_z·x̃ + Γ_z·Z: the input rows select u′_prev and sum the moves.
    Matrix<NX + NU, NXA, T> Phi_z{};
    Matrix<NX + NU, NZ, T>  Gamma_z{};
    Phi_z.template block<NX, NXA>(0, 0) = pred.Phi_x;
    Phi_z.template block<NU, NU>(NX, NX) = Matrix<NU, NU, T>::identity();
    Gamma_z.template block<NX, NZ>(0, 0) = pred.Gamma_x;
    for (size_t j = 0; j < NC; ++j) {
        Gamma_z.template block<NU, NU>(NX, j * NU) = Matrix<NU, NU, T>::identity();
    }
    //! The stage cost on z: the terminal cost's, on Qy, or what the plain cost's weights see on any step, for its certificate
    const Matrix<NY, NY, T> Qy_stage = dare_on ? weights.Qy : Matrix<NY, NY, T>(weights.Qy + terminal.Qy);
    const auto              W_stage = plant.on ? mpc_model_period_cost<NX>(plant, Qy_stage, art.scale_u, art.scale_y) : damp::nullopt;
    if (plant.on && !W_stage) {
        return set_status(art, DesignStatus::bad_weights); // a non-finite weight
    }
    const auto stage = plant.on ? mpc_stage_of<NX, NU>(*W_stage) : MpcStageCost<NX, NU, T>{.Q_x = Cs.transpose() * (Qy_stage * Cs)};
    const auto move_cost = mpc_move_cost(stage, Rdu, Ru);
    if (dare_on) {
        const auto st = mpc_dare_lqr(sys.A, Bs, move_cost, Rdu, Ru, art.P, art.K_terminal);
        if (st != DesignStatus::ok) {
            return set_status(art, st);
        }
        const auto HP = Gamma_z.transpose() * (art.P * Gamma_z);
        const auto FP = Gamma_z.transpose() * (art.P * Phi_z);
        art.H.template block<NZ, NZ>(0, 0) = art.H.template block<NZ, NZ>(0, 0).to_matrix() + (T{2} * HP);
        art.F_x = art.F_x + (T{2} * FP);
    }

    using R = MpcRows<NU, NP, NC, NYC, NXC, NDU>;
    constexpr size_t r_u_hi = R::u_hi;
    constexpr size_t r_u_lo = R::u_lo;
    constexpr size_t r_y_hi = R::y_hi;
    constexpr size_t r_y_lo = R::y_lo;

    const auto I_u = Matrix<NU, NU, T>::identity();
    for (size_t i = 0; i < NC; ++i) {
        if constexpr (NDU > 0) {
            art.A_con.template block<NU, NU>(R::du_hi + (i * NU), i * NU) = I_u;
            art.A_con.template block<NU, NU>(R::du_lo + (i * NU), i * NU) = -I_u;
        }
        for (size_t j = 0; j <= i; ++j) {
            art.A_con.template block<NU, NU>(r_u_hi + (i * NU), j * NU) = I_u;
            art.A_con.template block<NU, NU>(r_u_lo + (i * NU), j * NU) = -I_u;
        }
        art.B_map.template block<NU, NU>(r_u_hi + (i * NU), NX) = -I_u;
        art.B_map.template block<NU, NU>(r_u_lo + (i * NU), NX) = I_u;
    }
    //! The bounded outputs over the horizon: their rows of the output prediction, step by step.
    for (size_t kb = 0; kb < NP; ++kb) {
        for (size_t j = 0; j < NYC; ++j) {
            const size_t hi = r_y_hi + (kb * NYC) + j;
            const size_t lo = r_y_lo + (kb * NYC) + j;
            const size_t row = (kb * NY) + constraints.y_outputs[j];
            for (size_t c = 0; c < NZ; ++c) {
                art.A_con(hi, c) = pred.Gamma(row, c);
                art.A_con(lo, c) = -pred.Gamma(row, c);
            }
            for (size_t c = 0; c < NXA; ++c) {
                art.B_map(hi, c) = -pred.Phi(row, c);
                art.B_map(lo, c) = pred.Phi(row, c);
            }
            art.A_con(hi, NZ) = -constraints.y_upper_ecr(j);
            art.A_con(lo, NZ) = -constraints.y_lower_ecr(j);
        }
    }
    if constexpr (NXC > 0) {
        //! The bounded states over the horizon, scaled: the state rows of the same prediction, x = S_x·Ã^k·x̃ + ….
        constexpr size_t    r_x_hi = R::x_hi;
        constexpr size_t    r_x_lo = R::x_lo;
        Matrix<NXC, NXA, T> Sx{};
        for (size_t i = 0; i < NXC; ++i) {
            Sx(i, constraints.x_states[i]) = T{1} / art.scale_x(i);
        }
        const auto xpred = mpc_predictions<NP, NC, NXA, NX, NU, NXC, T>(Aa, Ba, Sx);
        art.A_con.template block<NXS, NZ>(r_x_hi, 0) = xpred.Gamma;
        art.A_con.template block<NXS, NZ>(r_x_lo, 0) = -xpred.Gamma;
        art.B_map.template block<NXS, NXA>(r_x_hi, 0) = -xpred.Phi;
        art.B_map.template block<NXS, NXA>(r_x_lo, 0) = xpred.Phi;
        for (size_t kb = 0; kb < NP; ++kb) {
            for (size_t j = 0; j < NXC; ++j) {
                art.A_con(r_x_hi + (kb * NXC) + j, NZ) = -constraints.x_upper_ecr(j);
                art.A_con(r_x_lo + (kb * NXC) + j, NZ) = -constraints.x_lower_ecr(j);
            }
        }
    }
    detail::mpc_box_bounds(art, lim);

    if constexpr (NT_max > 0) {
        if (terminal.kind == MPCTerminal::invariant_set) {
            if (!damp::finite_positive(terminal.target_margin) || !(terminal.target_margin < T{1})) {
                return set_status(art, DesignStatus::invalid_parameter);
            }
            //! The set of w = [z; q] under w⁺ = blkdiag(A_z − B_z·K, I)·w: valid for every target
            //! q = [y_t; u_t] in the tightened boxes, the target entering each row's offset.
            constexpr size_t  NZD = NX + NU;
            constexpr size_t  NA = NZD + NY + NU;
            constexpr size_t  NG = (4 * NYC) + (4 * NU) + (2 * NDU);
            const auto        tm = mpc_terminal_model(sys.A, Bs);
            Matrix<NA, NA, T> A_w{};
            A_w.template block<NZD, NZD>(0, 0) = tm.A - (tm.B * art.K_terminal);
            A_w.template block<NY + NU, NY + NU>(NZD, NZD) = Matrix<NY + NU, NY + NU, T>::identity();
            Matrix<NG, NA, T> G0{};
            ColVec<NG, T>     h0{};
            mpc_terminal_rows<NX, NU, NY, T>(sys.C, art.K_terminal, art.scale_u, art.scale_y, constraints, terminal.target_margin, art.Ts, G0, h0);
            const auto inv = maximal_invariant_set<NT_max>(A_w, G0, h0);
            if (!inv.success) {
                return set_status(art, inv.status);
            }
            //! Keep the rows that constrain z; the rest bound the target alone (a design assumption).
            size_t kept = 0;
            for (size_t r = 0; r < inv.n_rows; ++r) {
                T zsum{0};
                for (size_t j = 0; j < NZD; ++j) {
                    zsum += damp::abs(inv.G(r, j));
                }
                if (!(zsum > T{0})) {
                    continue;
                }
                for (size_t j = 0; j < NZD; ++j) {
                    art.G_terminal(kept, j) = inv.G(r, j);
                }
                for (size_t j = 0; j < NY + NU; ++j) {
                    art.G_terminal_target(kept, j) = inv.G(r, NZD + j);
                }
                art.h_terminal(kept) = inv.h(r);
                ++kept;
            }
            art.n_terminal = kept;
        }
    }
    mpc_stack_terminal_rows(art, Phi_z, Gamma_z);
    art.A_con(NI, NZ) = T{-1};
    art.b_bound(NI) = T{0};
    return set_status(art, mpc_unconstrained_loop(art, sys.A, Bs, move_cost, !dare_on));
}

} // namespace detail

/**
 * @struct MPCResult
 * @brief An MPC design: the condensed QP, the estimator when there is one, the steady-state
 *        target the runtime poses the QP about, and the limits the law starts with; consumed by
 *        damp::MPC
 *
 * The runtime starts from `limits`, as an LQ law starts from StateFeedbackResult::limits: limits
 * edited on the result before it is deployed rewrite the QP's bounds as set_limits does, and ones
 * that are not boxes, or not the design's on a design with an InvariantSet, leave the law invalid
 * (and do not compile when constant-evaluated). mpc.constraints.limits is the QP's own copy.
 *
 * @tparam Law       The QP on the law's model, MPCArtifacts
 * @tparam Estimator design::observer's result with the design's options (an ObserverResult of the
 *                   filter spec's kind), or NoEstimator when the measurement is the state
 * @tparam Target    SteadyStateTargetResult on the estimator's model (the law's without one), on
 *                   the outputs it holds
 * @tparam NID       Delay states per input of a plant whose input arrives late (InputDelay), NID·NU
 *                   states of the law's model after the plant's (0: none): the measured-state
 *                   runtime holds them, a filter carries them
 * @tparam NH        Outputs the target holds at r, as a TrackedOutputs or the disturbance model lists
 *                   them, NY when it lists none (r then the QP's reference on each output); 0: a
 *                   regulator, which takes no r
 * @tparam NYP       The operating point's outputs, the plant's NY, for a design about one (0: none)
 *
 * About an operating point (a linearization as the plant, or an OperatingPoint option) the QP, the
 * filter and the target are the deviation model's, and the law works in absolute units: the QP's
 * rows are the limits less the point, while limits, the target (its offset) and the filter's
 * readings and estimate are absolute. operating_point holds the point and reference_map r's held
 * outputs, which the runtime's set_operating_point reads.
 */
template<typename Law, typename Estimator, typename Target, size_t NID = 0, size_t NH = 0, size_t NYP = 0>
struct [[nodiscard]] MPCResult {
    using T = Law::scalar;                                                                                ///< The scalar
    static constexpr size_t ND = detail::estimator_traits<detail::runtime_estimator_t<Estimator, T>>::ND; ///< Disturbance states the filter estimates (0: none)
    static constexpr bool   kPoint = NYP > 0;                                                             ///< The design runs about an operating point
    static constexpr size_t NXP = Law::nx - (NID * Law::nu);                                              ///< The plant's states: the law's model before its input delay states
    using Limits = MPCLimits<Law::nu, Law::nxc, Law::nyc, T, ND, Law::ndu>;                               ///< What limits holds, and the runtime's limits() returns
    using Point = detail::maybe<kPoint, OperatingPoint<NXP, Law::nu, NYP, T>, detail::OffSlot::mpc_point>;
    using PointMap = detail::maybe<kPoint && (NH > 0), Matrix<NH, NYP, T>, detail::OffSlot::mpc_point_map>;

    Law                             mpc{};                               ///< The condensed Δu QP on the law's model (MPCArtifacts), its rows built for the limits (less the operating point about one)
    [[no_unique_address]] Estimator observer{};                          ///< The filter, design::observer's result of the spec's kind (nothing on the measured state)
    Target                          target{};                            ///< The steady-state target's maps from the reference r and the disturbance d to (x_t, u_t), absolute about an operating point (its offset; the runtime takes the target's move from the point, and reads the maps alone)
    Limits                          limits{};                            ///< The limits the law starts with, its limits(): input, input_rate, output, state and disturbance, in physical units (unbounded on a refused design)
    bool                            success{false};                      ///< Whether the design succeeded: status == DesignStatus::ok
    DesignStatus                    status{DesignStatus::not_converged}; ///< ok, or why the design failed
    [[no_unique_address]] Point     operating_point{};                   ///< The point the model was linearized about (NYP > 0): the law works in absolute units about it
    [[no_unique_address]] PointMap  reference_map{};                     ///< r's map of y: the outputs the target holds (NYP > 0 and NH > 0), which moves the target's offset with the point

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The design in another scalar; refused when the QP's Hessian does not factor in it. */
    template<typename U>
    [[nodiscard]] constexpr auto as() const {
        const auto                                                                                                                       law = mpc.template as<U>();
        const DesignStatus                                                                                                               st = (status == DesignStatus::ok) ? law.status : status;
        MPCResult<typename Law::template as_t<U>, typename Estimator::template as_t<U>, typename Target::template as_t<U>, NID, NH, NYP> out{
            law, observer.template as<U>(), target.template as<U>(), limits.template as<U>(), st == DesignStatus::ok, st
        };
        if constexpr (kPoint) {
            out.operating_point = operating_point.template as<U>();
        }
        if constexpr (kPoint && NH > 0) {
            out.reference_map = reference_map.template as<U>();
        }
        return out;
    }

    /**
     * @brief The unconstrained receding-horizon law as a discrete controller block: state u_prev,
     *        inputs [r; d; x], output u
     *
     * While no row of the QP is active its minimizer is linear in its data, and the runtime poses
     * it about the steady-state target (x_t, u_t) of r and d: with r held over the horizon the
     * reference, the input target Ru pulls toward and the disturbance sit at the target's, so the
     * first move is the deviation's alone, @f$ \Delta u = -K_x (x - x_t) - K_u (u_{prev} - u_t) @f$
     * (K the first move's gain, design::detail::mpc_first_move_gain, in physical units). The target
     * is linear in r and d, @f$ x_t = T_{x,r} r + T_{x,d} d @f$ and @f$ u_t = T_{u,r} r + T_{u,d} d @f$
     * (the maps the result holds in @c target, x_t on the law's model), and the runtime applies
     * @f$ u = u_{prev} + \Delta u @f$ and holds it as the next @f$ u_{prev} @f$:
     * @f[
     *   A_c = I - K_u,\quad
     *   B_c = [K_x T_{x,r} + K_u T_{u,r}\;\;\; K_x T_{x,d} + K_u T_{u,d}\;\;\; -K_x],\quad
     *   C_c = A_c,\quad D_c = B_c .
     * @f]
     * The terminal cost (the default, and an InvariantSet's) and Ru are posed about the target, and
     * its maps carry their pull toward it: the block is the runtime's law for every terminal option,
     * with or without Ru, and closed around the plant its DC gain holds the target's outputs at r.
     *
     * The inputs are the tick's, in its order: r on the NH outputs the target holds (none for a
     * regulator), d the disturbance channels [d̂; d], the estimate of a disturbance model's states
     * (the disturbance_estimate() of an MPC with a disturbance model) then a MeasuredDisturbance's
     * inputs (none without either), and x the state of the law's model the QP is solved from: the
     * plant's state with an InputDelay's delay states after it (on the measured state, the delayed
     * model's state), or the filter's estimate of it (state_estimate()). Close it around a plant
     * that reports [0; d; x] (r and a measured d entering through the first rows) for the loop's
     * poles, margins and DC gain; through a filter, x and d̂ are the filter's (the observer's model
     * and gain, outside this block). The block is the law with no limit active, r held (no
     * Preview), Ru toward the target's input (no set_input_target) and no planned trajectory
     * (x_ref, u_ref): its poles are those design::mpc certified. A failed design gives the zero
     * block. About an operating point it is the law in deviations from it: u − u_op from
     * [r − y_op; d; x − x_op].
     *
     * @note Compare with MATLAB®'s ss(mpcobj): the controller while no constraint is active, here
     *       without its estimator.
     *
     * @return StateSpace with NU states (u_prev), NH + ND + NX inputs ([r; d; x]: the held outputs'
     *         references, the disturbance channels, the law's model), NU outputs (u)
     */
    [[nodiscard]] constexpr StateSpace<Law::nu, NH + Law::nd + Law::nx, Law::nu, T> to_ss() const {
        constexpr size_t           NXL = Law::nx;
        constexpr size_t           NU = Law::nu;
        constexpr size_t           NDQ = Law::nd;
        constexpr size_t           NIN = NH + NDQ + NXL;
        constexpr size_t           NXT = damp::remove_cvref_t<decltype(target.target_d)>::rows() - NU; // the target's model: the law's, then a late reading's delay states
        StateSpace<NU, NIN, NU, T> out{.Ts = mpc.Ts};
        if (!success) {
            return out;
        }
        const auto K = detail::mpc_first_move_gain(mpc);
        if (!K) {
            return out;
        }
        //! Back to physical units: Δu = S_u·Δu′ on z = [x − x_t; S_u⁻¹(u_prev − u_t)].
        Matrix<NU, NXL, T> Kx{};
        Matrix<NU, NU, T>  Ku{};
        for (size_t i = 0; i < NU; ++i) {
            const T su = mpc.scale_u(i);
            for (size_t j = 0; j < NXL; ++j) {
                Kx(i, j) = su * (*K)(i, j);
            }
            for (size_t j = 0; j < NU; ++j) {
                Ku(i, j) = (su * (*K)(i, NXL + j)) / mpc.scale_u(j);
            }
        }
        //! −K_x·(x − x_t) − K_u·(u_prev − u_t): the target's maps under K_x and K_u are the gains of what moves it.
        const auto pulled = [&](const auto& map) {
            constexpr size_t NM = damp::remove_cvref_t<decltype(map)>::cols();
            return Matrix<NU, NM, T>((Kx * map.template block<NXL, NM>(0, 0).to_matrix()) + (Ku * map.template block<NU, NM>(NXT, 0).to_matrix()));
        };
        out.A = Matrix<NU, NU, T>::identity() - Ku;
        if constexpr (NH > 0) {
            out.B.template block<NU, NH>(0, 0) = pulled(target.target_r);
        }
        if constexpr (NDQ > 0) {
            out.B.template block<NU, NDQ>(0, NH) = pulled(target.target_d);
        }
        out.B.template block<NU, NXL>(0, NH + NDQ) = -Kx;
        out.C = out.A;
        out.D = out.B;
        return out;
    }
};

namespace detail {

/**
 * @brief @p out with the limits its law starts with: its QP's, and @p disturbance on d̂ (a
 *        DisturbanceLimits; unbounded without one); a refused design ships none, and one whose
 *        disturbance limits are not a box is refused with DesignStatus::invalid_parameter
 */
template<typename Result, size_t ND, typename T>
[[nodiscard]] constexpr Result with_mpc_limits(Result out, const Bounds<ND, T>& disturbance) {
    if (out.success) {
        if (!disturbance.valid()) {
            return refused<Result>(DesignStatus::invalid_parameter); // an end NaN or ±Inf, or a lower end above its upper one
        }
        const auto& c = out.mpc.constraints.limits;
        out.limits = typename Result::Limits{c.input, c.input_rate, c.output, c.state, disturbance};
    }
    return out;
}

/**
 * @brief The options design::mpc takes after the weights: one filter spec at most, and r held one
 *        way at most, by a target (TrackedOutputs) or an estimated d (a disturbance model). A
 *        Handover is an LQ law's: check_mpc_options refuses it with its own message.
 */
using mpc_options = option_set<
    kind::InputLimits, kind::InputRateLimits, one_of<kind::KalmanNoise, kind::ObserverPoles, kind::ObserverGain>, one_of<kind::TrackedOutputs, kind::Disturbance>, kind::MeasuredDisturbance,
    kind::OutputLimits, kind::StateLimits, kind::DisturbanceLimits, kind::Terminal, kind::QPIterations, kind::InputDelay, kind::OutputDelay, kind::OperatingPoint>;

/**
 * @brief The compile-time check of a design::mpc<NP, NC> call's trailing options on a plant with
 *        NU inputs and NY outputs: a kind it does not take, one given twice, two filter specs and
 *        a TrackedOutputs beside a disturbance model are refused (mpc_options), with a
 *        message naming the spelling for the limits, the held outputs, the terminal ingredient
 *        and the QP budget, and so is an InvariantSet with NC < NP or with a StateLimits, a
 *        TerminalCost whose weight is not NY × NY, and a target that holds more outputs than NU
 *        (a regulator's under a measured d: every output).
 */
template<size_t NP, size_t NC, size_t NU, size_t NY, typename... Opts>
constexpr void check_mpc_options() {
    constexpr bool kHandover = option_count<kind::Handover, Opts...> > 0;
    static_assert(
        !kHandover,
        "Handover is an LQ law's: an offset added outside the QP would break its constraints. An MPC hands over from the input track() holds, the base of its first move."
    );
    if constexpr (!kHandover) {
        mpc_options::check<Opts...>(); // a kind it does not take, a kind given twice, two filters, r held two ways
    }
    check_held_outputs<NU, NY, 0, Opts...>(); // the target's: at most NU held
    constexpr bool kSet = option_count<kind::Terminal, Opts...> == 1 && terminal_rows<Opts...> > 0;
    static_assert(
        !kSet || NC == NP,
        "An InvariantSet needs a free move at every step for the shifted plan: mpc<NP, NP>, or leave it out for the DARE terminal cost alone."
    );
    static_assert(
        !kSet || option_count<kind::StateLimits, Opts...> == 0,
        "An InvariantSet's rows do not cover a StateLimits: bound an output that reads the state with OutputLimits{...}, or leave it out for the DARE terminal cost alone."
    );
    static_assert(
        terminal_cost_fits<NY, option_t<kind::Terminal, DareCost, Opts...>>,
        "TerminalCost::Qy weighs every output of the plant on the last step, NY x NY: a Matrix, or a scalar on one output (left out: MPCCost::Qy)."
    );
}

/** @brief Whether a design::mpc call has an estimator: a KalmanNoise, ObserverPoles or an ObserverGain among its options. */
template<typename... Opts>
inline constexpr bool mpc_estimated = (FilterSpec<Opts> || ...);

/** @brief The first status that is not ok among @p statuses, else ok. */
template<typename... S>
[[nodiscard]] constexpr DesignStatus first_failure(S... statuses) {
    DesignStatus out = DesignStatus::ok;
    ((out = (out == DesignStatus::ok) ? statuses : out), ...);
    return out;
}

/**
 * @brief The continuous stage cost of a design from @p sys at `Ts`: the plant, its outputs and the
 *        disturbance's continuous channel @p Bd_c; off on a discrete plant (@p D plant).
 */
template<Domain D, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t ND>
[[nodiscard]] constexpr MpcContinuousCost<NX, NU, NY, ND, T> mpc_continuous_cost(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    const Matrix<NX, ND, T>&                 Bd_c,
    T                                        Ts,
    const damp::array<DelaySplit<T>, NU>&    inputs = {}
) {
    MpcContinuousCost<NX, NU, NY, ND, T> out{};
    if constexpr (D == Domain::sampled) {
        out = MpcContinuousCost<NX, NU, NY, ND, T>{.A = sys.A, .B = sys.B, .Bd = Bd_c, .C = sys.C, .D = sys.D, .Ts = Ts, .on = true, .inputs = inputs};
    } else {
        static_cast<void>(sys);
        static_cast<void>(Bd_c);
        static_cast<void>(Ts);
        static_cast<void>(inputs);
    }
    return out;
}

/** @brief Each input's delay as discretize split it, d·Ts + τ: none without an InputDelay. */
template<size_t NU, typename T, typename Delay>
[[nodiscard]] constexpr damp::array<DelaySplit<T>, NU> input_delays_of(const Delay& delay, T Ts) {
    if constexpr (OptionOf<Delay, kind::InputDelay>) {
        const auto split = channel_delay_splits<NU>(delay.seconds, Ts, input_delay_states<Delay>);
        return split ? *split : damp::array<DelaySplit<T>, NU>{}; // sampled_model refused a delay discretize does not take
    } else {
        static_cast<void>(delay);
        static_cast<void>(Ts);
        return {};
    }
}

/**
 * @brief Whether the runtime can read r on the outputs @p aim holds: fewer than every output, every
 *        output with no list, or a list of all NY in the plant's order. With every output held
 *        the runtime takes r itself as the QP's reference on each output, so a full list in
 *        another order is refused (DesignStatus::bad_weights).
 */
template<size_t NY, typename Aim>
[[nodiscard]] constexpr bool in_output_order(const Aim& aim) {
    const auto list = listed_outputs(aim);
    if constexpr (outputs_listed<Aim> == NY) {
        for (size_t i = 0; i < NY; ++i) {
            if (list[i] != i) {
                return false;
            }
        }
    } else {
        static_cast<void>(list);
    }
    return true;
}

/**
 * @brief The constraints @p c about the operating point @p point, on a law's model of @p NXL states
 *        (@p NID input delay states per input, each at u_op): the QP's rows in deviations from it
 *        (mpc_limits_about), as a design on deviations by hand would take them. Themselves without
 *        a point.
 */
template<size_t NXL, size_t NID, size_t NU, size_t NXC, size_t NYC, typename T, size_t NDU, typename Point>
[[nodiscard]] constexpr MPCConstraintSet<NU, NXC, NYC, T, NDU> constraints_about(const MPCConstraintSet<NU, NXC, NYC, T, NDU>& c, const Point& point) {
    if constexpr (has_point<Point>) {
        MPCConstraintSet<NU, NXC, NYC, T, NDU> out = c;
        out.limits = mpc_limits_about(c.limits, c.y_outputs, c.x_states, filter_point<NXL, NU, NID>(point).x, point.u, point.y);
        return out;
    } else {
        static_cast<void>(point);
        return c;
    }
}

/**
 * @brief @p out, an MPC design on the deviation model, about the operating point @p point: its QP's
 *        limits absolute again (@p limits, the call's), its filter carrying the point
 *        (with_operating_point), its target the offset that makes it absolute (target_at_point,
 *        r's map @p held), the point and r's map recorded; refused with invalid_parameter for a
 *        point that is not finite. @p out itself without a point.
 */
template<size_t NID, typename Result, typename Point, size_t NH, size_t NY, typename T, typename Limits>
constexpr void place_at_point(Result& out, const Point& point, const Matrix<NH, NY, T>& held, const Limits& limits) {
    if constexpr (has_point<Point>) {
        out.mpc.constraints.limits = limits; // absolute, as the runtime reads and sets them
        out.operating_point = point;
        if constexpr (NH > 0) {
            out.reference_map = held;
        }
        if (out.success && !point_finite(point)) {
            out = refused<Result>(DesignStatus::invalid_parameter);
        }
    } else {
        static_cast<void>(out);
        static_cast<void>(point);
        static_cast<void>(held);
        static_cast<void>(limits);
    }
}

/** @brief r's map of y for the outputs a target under @p Aim holds (held_selector), none for a regulator. */
template<size_t NY, typename T, typename Aim>
[[nodiscard]] constexpr Matrix<reference_outputs<Aim, NY>, NY, T> held_map_of(const Aim& aim) {
    if constexpr (reference_outputs<Aim, NY> > 0) {
        return held_selector<NY, T>(aim);
    } else {
        static_cast<void>(aim);
        return {};
    }
}

/** @brief A target design @p target about @p point (target_at_point, r's map @p held), itself without one. */
template<size_t NID, typename Target, typename Point, size_t NH, size_t NY, typename T>
[[nodiscard]] constexpr auto target_at(const Target& target, const Point& point, const Matrix<NH, NY, T>& held) {
    if constexpr (has_point<Point>) {
        return target_at_point<NID>(target, held, point);
    } else {
        static_cast<void>(point);
        static_cast<void>(held);
        return target;
    }
}

/** @brief A filter design @p filter about @p point (with_operating_point), itself without one. */
template<size_t NID, typename Filter, typename Point>
[[nodiscard]] constexpr auto filter_at(const Filter& filter, const Point& point) {
    if constexpr (has_point<Point>) {
        return with_operating_point<NID>(filter, point);
    } else {
        static_cast<void>(point);
        return filter;
    }
}

/**
 * @brief The MPC on the measured state: the measurement is x, the QP on the plant's model and its
 *        outputs C·x with the measured-disturbance channel, and the target of
 *        design::detail::steady_state_target with the same options (held_target): on the outputs a
 *        TrackedOutputs @p held lists, else a regulator's (Absent), under the measured d.
 */
template<
    Domain D, size_t NP, size_t NC, size_t NT_max, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t NYC, size_t NXC, size_t NDU, size_t NM, typename Held,
    typename Point = NoPoint, typename Delay = NoDelay>
[[nodiscard]] constexpr auto mpc_measured(
    const StateSpace<NX, NU, NY, T, NW, NV>&      sys,
    T                                             Ts,
    const MPCStageCost<NU, NY, T>&                weights,
    const MPCConstraintSet<NU, NXC, NYC, T, NDU>& constraints,
    const MPCTerminalChoice<NY, T>&               terminal,
    const damp::optional<size_t>&                 budget,
    const MeasuredDisturbance<NX, NM, T>&         measured,
    const Held&                                   held,
    const Point&                                  point = Point{},
    const Delay&                                  delay = Delay{}
) {
    constexpr size_t NXL = NX + (input_delay_states<Delay> * NU); // the plant, then the delay states
    constexpr size_t NID = input_delay_states<Delay>;
    using Law = MPCArtifacts<NXL, NU, NY, NP, NC, NM, T, NT_max, NXC, NYC, NDU>;
    using Target = decltype(target_at<NID>(damp::declval<held_target_t<Held, NX, NU, NY, NW, Delay, NM, T>>(), point, held_map_of<NY, T>(held)));
    using Result = MPCResult<Law, NoEstimator, Target, NID, reference_outputs<Held, NY>, point_outputs<Point>>; // the runtime holds the delay states
    const auto m = sampled_model(sys, Ts, D, delay);
    if (m.status != DesignStatus::ok) {
        return refused<Result>(m.status);
    }
    //! d on the plant's states, ZOH'd with a continuous one; none on the delay states
    const auto Bd = measured_channel<D>(sys, Ts, measured, delay);
    if (!Bd) {
        return refused<Result>(DesignStatus::bad_weights); // a non-finite B_d
    }
    Result     out{};
    const auto cost = mpc_continuous_cost<D>(sys, measured.Bd, Ts, input_delays_of<NU>(delay, Ts));
    const auto map = held_map_of<NY, T>(held);
    out.mpc = mpc_impl<NP, NC, NM, NT_max>(m.law, *Bd, Matrix<NY, NM, T>{}, weights, constraints_about<NXL, NID>(constraints, point), terminal, budget, cost); // about a point, on the deviations
    out.target = target_at<NID>(held_target<D>(sys, Ts, held, delay, *Bd), point, map);
    out = set_status(out, first_failure(out.mpc.status, out.target.status, in_output_order<NY>(held) ? DesignStatus::ok : DesignStatus::bad_weights));
    place_at_point<NID>(out, point, map, constraints.limits);
    return with_mpc_limits(out, Bounds<0, T>{});
}

/**
 * @brief The MPC through an estimator: the filter of @p filter (a KalmanNoise, ObserverPoles'
 *        PlacedPoles or an ObserverGain's gain: design::observer's with the same options,
 *        filter_design), the QP on the law's model and every output with the disturbance
 *        channel, and the target of design::detail::steady_state_target: under the disturbance model,
 *        holding the outputs it lists, else on the outputs a TrackedOutputs @p held lists, else a
 *        regulator's. A @p measured disturbance (NM > 0) is the filter's known input after u, and
 *        the QP's and the target's channels after the estimated ones: [d̂; d], so d̂ estimates
 *        what d does not account for. d̂ runs within @p disturbance_limits (a DisturbanceLimits;
 *        Unset for none).
 */
template<
    Domain D, size_t NP, size_t NC, size_t NT_max, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Filter, typename Spec,
    typename Held, size_t NYC, size_t NXC, size_t NDU, size_t NM, typename Point = NoPoint, typename Delay = NoDelay, typename DisturbanceBox = Unset>
[[nodiscard]] constexpr auto mpc_estimated_design(
    const StateSpace<NX, NU, NY, T, NW, NV>&      sys,
    T                                             Ts,
    const MPCStageCost<NU, NY, T>&                weights,
    const MPCConstraintSet<NU, NXC, NYC, T, NDU>& constraints,
    const MPCTerminalChoice<NY, T>&               terminal,
    const damp::optional<size_t>&                 budget,
    const Filter&                                 filter,
    const Spec&                                   spec,
    const Held&                                   held,
    const MeasuredDisturbance<NX, NM, T>&         measured,
    const Point&                                  point = Point{},
    const Delay&                                  delay = Delay{},
    const DisturbanceBox&                         disturbance_limits = DisturbanceBox{}
) {
    constexpr size_t ND = disturbance_states<Spec, NU, NY, NW>; // the disturbance model's, its walk checked by check_disturbance
    constexpr size_t NID = input_delay_states<Delay>;
    constexpr size_t NXL = NX + (NID * NU); // the QP's: the plant, then the input's delay states (the filter's has the late readings' after them)
    const auto&      in = input_delay_of(delay);
    const auto       Bm = measured_channel<D>(sys, Ts, measured, delay);                                                   // on the filter's model
    const auto       kf = filter_at<NID>(with_measured_inputs(filter_design<D>(sys, Ts, filter, spec, delay), Bm), point); // its readings and inputs absolute about a point
    const auto       aim = target_spec_of(spec, held);
    const auto       map = held_map_of<NY, T>(aim);
    using Aim = damp::remove_cvref_t<decltype(aim)>;
    using Target = decltype(target_at<NID>(damp::declval<held_target_t<Aim, NX, NU, NY, NW, Delay, NM, T>>(), point, map));
    using Law = MPCArtifacts<NXL, NU, NY, NP, NC, ND + NM, T, NT_max, NXC, NYC, NDU>;
    using Result = MPCResult<Law, damp::remove_cvref_t<decltype(kf)>, Target, NID, reference_outputs<Aim, NY>, point_outputs<Point>>; // the filter carries the delay states
    Result     out{.observer = kf};
    const auto m = sampled_model(sys, Ts, D, in);
    if (m.status != DesignStatus::ok || !Bm) {
        return set_status(out, first_failure(kf.status, m.status, Bm ? DesignStatus::ok : DesignStatus::bad_weights)); // a delay refused, a non-finite B_d
    }
    //! The QP predicts and weighs every output of the law's model (and bounds the ones an OutputLimits lists), the estimate riding B_d and C_d, then the measured d riding its channel
    const auto         channels = disturbance_channels(spec, sys, m.law, Ts);
    const auto         cost = mpc_continuous_cost<D>(sys, side_by_side(channels.Bd_c, measured.Bd), Ts, input_delays_of<NU>(in, Ts));
    const auto         about = constraints_about<NXL, NID>(constraints, point); // about a point, on the deviations
    Matrix<NXL, ND, T> Bd{};
    if constexpr (ND > 0) {
        Bd = channels.Bd.template block<NXL, ND>(0, 0);
    }
    if constexpr (NM == 0) {
        out.mpc = mpc_impl<NP, NC, ND, NT_max>(m.law, Bd, channels.Cd, weights, about, terminal, budget, cost);
    } else {
        const Matrix<NXL, NM, T> Bm_law = Bm->template block<NXL, NM>(0, 0); // the law's model: before the late readings' delay states
        out.mpc = mpc_impl<NP, NC, ND + NM, NT_max>(m.law, side_by_side(Bd, Bm_law), side_by_side(channels.Cd, Matrix<NY, NM, T>{}), weights, about, terminal, budget, cost);
    }
    //! On the filter's model: under d̂ with a disturbance model, and d; a late reading's delay states hold the steady output
    out.target = target_at<NID>(held_target<D>(sys, Ts, aim, delay, *Bm), point, map);
    out = set_status(out, first_failure(kf.status, out.target.status, out.mpc.status, in_output_order<NY>(aim) ? DesignStatus::ok : DesignStatus::bad_weights));
    place_at_point<NID>(out, point, map, constraints.limits);
    return with_mpc_limits(out, disturbance_limits_of<ND, T>(disturbance_limits));
}

/**
 * @brief design::mpc in the plant's time domain (@p D plant) or sampled at @p Ts, once the options
 *        pass check_mpc_options: the options sorted by kind, the QP's room for terminal rows the
 *        InvariantSet's (none without one), about the operating point @p point (point_of's: an
 *        OperatingPoint, or NoPoint).
 */
template<Domain D, size_t NP, size_t NC, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Point, typename... Opts>
[[nodiscard]] constexpr auto mpc_with(const StateSpace<NX, NU, NY, T, NW, NV>& sys, T Ts, const MPCStageCost<NU, NY, T>& weights, const Point& point, const Opts&... opts) {
    constexpr bool kEstimated = mpc_estimated<Opts...>;
    constexpr bool kKalman = option_count<kind::KalmanNoise, Opts...> > 0; // a Kalman filter reads a disturbance model's walk
    constexpr bool kModelFits = check_delays<D, Opts...>() && check_filtered<kEstimated, Opts...>() && check_disturbance<NX, NU, NY, T, NW, NV, kKalman, Opts...>();
    using FilterOption = option_t<kind::ObserverGain, option_t<kind::ObserverPoles, Unset, Opts...>, Opts...>;
    constexpr bool   kFilterCount = filter_spec_sized<FilterOption, NX, NU, NY, NW, Opts...>; // ObserverPoles' count, an ObserverGain's size
    constexpr size_t NT_max = terminal_rows<Opts...>;
    const auto       constraints = constraint_set<NU, T>(opts...);
    const auto       terminal = terminal_choice(weights.Qy, opts...);
    const auto       budget = qp_budget_of(opts...);
    const auto       held = option<kind::TrackedOutputs>(detail::Absent{}, opts...); // none: a regulator
    const auto       measured = measured_of<NX, T>(opts...);
    const auto       disturbance_limits = option<kind::DisturbanceLimits>(Unset{}, opts...); // the filter's d̂, sized by its disturbance model
    if constexpr (!kModelFits || !kFilterCount) {
        if constexpr (kModelFits) {
            static_cast<void>(check_filter_spec_size<FilterOption, NX, NU, NY, NW, Opts...>());
        }
        static_cast<void>(point);
        return mpc_measured<D, NP, NC, NT_max>(sys, Ts, weights, constraints, terminal, budget, measured, held); // the message says why: nothing further
    } else if constexpr (kEstimated) {
        return mpc_estimated_design<D, NP, NC, NT_max>(
            noise_model(sys), Ts, weights, constraints, terminal, budget, filter_spec_of<NX, NU, NY, T, NW, NV>(opts...),
            option<kind::Disturbance>(detail::Absent{}, opts...), held, measured, point, delays_of(opts...), disturbance_limits
        );
    } else {
        static_cast<void>(disturbance_limits_of<0, T>(disturbance_limits)); // none without a disturbance model: one given does not compile
        return mpc_measured<D, NP, NC, NT_max>(sys, Ts, weights, constraints, terminal, budget, measured, held, point, option<kind::InputDelay>(NoDelay{}, opts...));
    }
}

/** @brief The kinds design::mpc's spec takes: an MPCCost, by its type. */
using mpc_spec = spec_set<kind::MPCCost>;

/**
 * @brief design::mpc's two forms, once the cost in its slot is read: an MPCCost whose weights fit
 *        the plant, sized and in its scalar (stage_cost_of). Anything else there, bare braces
 *        included, does not compile (mpc_spec), nor does a weight of another size.
 */
template<Domain D, size_t NP, size_t NC, PlantModel P, typename Cost, typename... Opts>
[[nodiscard]] constexpr auto mpc_spec_of(const P& plant, plant_scalar_t<P> Ts, const Cost& cost, const Opts&... opts) {
    using T = plant_scalar_t<P>;
    constexpr size_t NU = plant_inputs<P>;
    constexpr size_t NY = plant_outputs<P>;
    check_mpc_options<NP, NC, NU, NY, Opts...>();
    const auto& sys = plant_of(plant);
    const auto  point = [&] {
        if constexpr (check_point<P, Opts...>()) {
            return point_of(plant, opts...);
        } else {
            return NoPoint{}; // the message says why: no point, no second error
        }
    }();
    const auto refuse_model = [&](auto out) {
        if (const DesignStatus model = model_status(plant); model != DesignStatus::ok) {
            return refused<decltype(out)>(model); // a linearization that failed: refused as any failed design
        }
        return out;
    };
    if constexpr (!mpc_spec::check<Cost>()) {
        static_cast<void>(cost);
        return refuse_model(mpc_with<D, NP, NC>(sys, Ts, MPCStageCost<NU, NY, T>{}, point, opts...)); // the message says why: the default cost, no second error
    } else {
        constexpr bool kFits = mpc_cost_fits<Cost, NU, NY>;
        static_assert(
            kFits,
            "MPCCost weighs every output and input of the plant: .Qy NY x NY, .Rdu and .Ru NU x NU, each a Matrix, a floating-point scalar for one, or left out "
            "(Qy and Rdu the identity, Ru zero), and .ecr_weight a number."
        );
        if constexpr (kFits) {
            return refuse_model(mpc_with<D, NP, NC>(sys, Ts, stage_cost_of<NU, NY, T>(cost), point, opts...));
        } else {
            return refuse_model(mpc_with<D, NP, NC>(sys, Ts, MPCStageCost<NU, NY, T>{}, point, opts...)); // the message says why
        }
    }
}

} // namespace detail

/**
 * @brief A constrained linear MPC on a discrete plant: the condensed Δu QP, its weights a cost per
 *        prediction step.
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
 * the command, the limits (InputLimits, OutputLimits and StateLimits, and limits() and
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
 * constexpr design::InputLimits     limits{.lower = {-0.5}, .upper = {0.5}};
 * constexpr design::InputRateLimits moves{.lower = {-2.0}, .upper = {2.0}}; // per second
 * constexpr auto art = design::mpc<15, 5>(sys, design::MPCCost{}, limits, moves, design::TrackedOutputs{}); // sys discrete, Ts = 0.1
 * static constinit MPC controller{art.as<float>()}; // a failed design does not compile
 * // each tick: u = controller.step(ColVec<1, float>{r}, x); controller.back_calculate(u_applied);
 * @endcode
 *
 * @tparam NP Prediction horizon (steps, NP ≥ 1; 0 does not compile)
 * @tparam NC Control horizon (moves, 1 ≤ NC ≤ NP, else it does not compile; NC = NP with an InvariantSet)
 * @param sys The plant, a StateSpace or a linearization that carries its operating point; C its outputs, D = 0 on those the QP weighs or bounds: discrete, or continuous with `Ts`.
 * @param cost The cost MPCCost{.Qy, .Rdu, .Ru, .ecr_weight}, its weights on every output and input of the plant: per prediction step, or with `Ts` per second (left out: Qy = I, RΔu = I, Ru = 0).
 * @param opts The options, in any order, at most one of each kind.
 * @return The design, an @ref MPCResult, with the condensed QP, the filter, the target and the limits the law starts with; deploy it with `MPC law{res}`.
 *
 * @par Options
 * - `InputLimits`: hard rows on u over the control horizon, as MATLAB®'s are by default; left out,
 *   u is unbounded. The weights act on u scaled by this range, so a limit retunes the loop, even
 *   one that never binds (#255).
 * - `InputRateLimits`: hard rows Δu ∈ [lower, upper]·Ts over the control horizon, so the plan is
 *   one a slew-limited actuator can make, and a clamp on the applied move; set_limits rewrites the
 *   rows the same way (MPCLimits::input_rate). The QP carries its 2·NC·NU rows on Δu only with
 *   one: left out, the moves are shaped by MPCCost::Rdu alone. One left unbounded keeps the rows
 *   and the clamp, for set_limits to move at run time. Where the held input sits outside the
 *   InputLimits (after a limit change), the two boxes do not meet and the InputLimits win: the
 *   command is their end nearest the move's box. The held input is 0 after construction and
 *   reset(), until back_calculate records another.
 * - `KalmanNoise`: the law runs on a steady-state Kalman filter's estimate of the state from the
 *   measured outputs C and D (design::kalman's with the same options) and takes the outputs,
 *   update(y); with a disturbance model the filter estimates d too. The noise picks the law, and
 *   deduces its sizes from its fields: a matrix gives its own, a scalar is 1 × 1. With a
 *   disturbance model the filter also reads the model's .walk: a model without one does not
 *   compile, and one that is not positive definite is refused with bad_weights.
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
 *   (design::kalman's for a KalmanNoise, which reads the model's .walk, the random walk of d: how
 *   fast the estimate may move against the measurement noise). The estimate rides the QP's
 *   disturbance channels B_d and C_d, so the predictions and the output limits carry it. The model
 *   chooses where d enters: InputDisturbance (B_d = B, C_d = D, one per input: a load or an
 *   actuator bias, the usual choice, detectable on an integrating plant), OutputDisturbance
 *   (B_d = 0, C_d = I, a bias on each reading, MATLAB®'s default), PlantDisturbance (B_d = G,
 *   C_d = H), or a CustomDisturbance{.Bd, .Cd}, B_d and C_d given (a force on a load that an
 *   accelerometer also feels). Each tick the target holds the outputs the model's .outputs lists at
 *   r under d̂, every output when it lists none, as an LQG with a disturbance model does; r is on
 *   those outputs, while the weights and an OutputLimits are on every output, so
 *   CustomDisturbance{.Bd = …, .outputs = {0}} on a plant with four readings weighs all four and
 *   holds the first at a scalar r, the others at the target's. Offset-free tracking of every listed
 *   output needs NZ ≤ NU and a steady state that reaches any r: with NZ = NU the target is unique
 *   or the design is refused (singular), and more listed outputs than inputs, or no list on a plant
 *   with more outputs than inputs, does not compile. The augment must be detectable (so ND ≤ NY;
 *   see Algorithm), or the design is refused (not_detectable): an output disturbance on a plant
 *   with a pole at z = 1 is not, which is why MATLAB® falls back to input disturbances on
 *   integrating plants. Without a filter a disturbance model does not compile.
 * - `MeasuredDisturbance`: a disturbance input measured each tick. The target is the steady state
 *   under it, the result's target (`res.target`), and the QP is posed about that target
 *   and holds d over its horizon. The runtime takes d after the reference and its feedforward,
 *   control(r, d), step(r, d, m), control(r, x_ref, u_ref, d) and step(r, x_ref, u_ref, d, m), and
 *   a regulator's control(d) and step(d, m), about the steady state that holds every output at 0
 *   under d. With a filter it is the filter's known input after u, its model's B being [B, B_m],
 *   design::kalman's with it, and the next predict moves the filter with it. Beside a disturbance
 *   model it is the QP's and the target's channels after the estimated ones, [d̂; d]: the target
 *   holds the listed outputs at r under both, and since the readings no longer carry the part of a
 *   load d accounts for, d̂ estimates only the rest. With an InputDelay, d enters the plant, not
 *   the delay states.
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
 *   set_limits (MPCLimits::output). Qy acts on each listed output divided by its range, so a limit
 *   retunes the loop (#255). With a disturbance model the predicted outputs carry d̂ through C_d.
 * - `StateLimits`: rows on the predicted states it lists over the whole prediction horizon: a
 *   lean, a speed or a temperature the law must keep within without tracking it. They share the
 *   output limits' slack, its penalty ρ MPCCost::ecr_weight, and set_limits moves them at run
 *   time (MPCLimits::state). An InvariantSet, whose rows do not cover the states, does not compile
 *   beside it.
 * - `DisturbanceLimits`: with a disturbance model, the filter's d̂ is clamped into them
 *   after each update, before the target and the QP read d̂. The filter's gain is the same without
 *   them, and set_limits moves them at run time (MPCLimits::disturbance), with an InvariantSet
 *   too. Without a disturbance model it does not compile.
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
 * - `InputDelay`: on the sampled form only, the plant's input arrives θ late. The model is
 *   discretize(plant, Ts, design::InputDelay<N>{θ}): the plant, then the delay states v(k−1) … v(k−N), the
 *   commands still on their way. The cost and the noise are the plant's, as without the delay;
 *   the output cost is integrated exactly over each period, the plant holding the older command
 *   until each input's switch. A measured-state MPC takes the plant's state, update(x), and holds
 *   the delay states itself from the input back_calculate recorded (else its command); a filter
 *   carries them, as design::kalman with the same delay does. The first outputs of the horizon are
 *   ones no decision can change, so a longer delay wants a longer NP. A delay on a discrete plant
 *   does not compile, as it is sampled with the plant; a discrete model with the delay built in is
 *   designed on like any plant, its delay states then part of the measured state and its noise
 *   inputs named.
 * - `OutputDelay`: on the sampled form with a filter (a KalmanNoise, ObserverPoles or an
 *   ObserverGain), the reading arrives θ late. The filter and the target are design::observer's
 *   (design::kalman's for a noise) and the steady-state target on the same delays, the late
 *   readings' delay states the filter's alone; the QP's model and its weights are as without it.
 *   Without a filter it does not compile.
 * - `OperatingPoint`: the point a StateSpace plant was linearized about, its fields left out filled
 *   (x and u zero, y the model's C·x + D·u there). The QP's rows are the limits less it, each
 *   input delay state at u_op, and the filter and the target carry it, so the law works in
 *   absolute units. Beside a linearization, which carries its own point, it does not compile.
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
 * - `invalid_parameter`: an InputLimits, InputRateLimits, OutputLimits, StateLimits or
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
 * @brief A constrained linear MPC from a continuous plant and a continuous cost: the QP on its ZOH
 *        model at Ts, its weights per second.
 *
 * The QP is that of design::mpc(discretize(plant, Ts), …), with the cost in continuous time: the
 * weights are per second, like those of the sampled-data LQ designs (state_feedback(plant, Ts, …)).
 * Qy weights the output error integrated over each period, exactly under the held input, and a
 * TerminalCost's Qy the last period's; Ru weights the input's deviation integrated over the
 * period, and RΔu the input rate Δu/Ts, so a move costs Δuᵀ·RΔu·Δu / Ts. A terminal cost (the
 * default, and an InvariantSet's) is the cost-to-go of that period cost. The same weights at a
 * shorter Ts, with the horizons in steps rescaled to the same seconds, give nearly the same loop.
 *
 * The options are those of mpc(sys, cost, opts…) and mean the same; InputDelay and OutputDelay
 * are taken on this form only. It is refused as the discrete form is, and as below.
 *
 * @tparam NP Prediction horizon (steps, NP ≥ 1; 0 does not compile)
 * @tparam NC Control horizon (moves, 1 ≤ NC ≤ NP, else it does not compile; NC = NP with an InvariantSet)
 * @param plant The plant, a StateSpace or a linearization that carries its operating point; C its outputs, D = 0 on those the QP weighs or bounds: discrete, or continuous with `Ts`.
 * @param Ts The law's sample period, finite and positive [s].
 * @param cost The cost MPCCost{.Qy, .Rdu, .Ru, .ecr_weight}, its weights on every output and input of the plant: per prediction step, or with `Ts` per second (left out: Qy = I, RΔu = I, Ru = 0).
 * @param opts The options, in any order, at most one of each kind.
 * @return The design, an @ref MPCResult at Ts; deploy it with `MPC law{res}`.
 *
 * @par Options
 * - `KalmanNoise`: on the sampled form the estimator is continuous in, discrete out,
 *   design::kalman(plant, Ts, noise, …)'s: the process and disturbance noise are densities,
 *   discretized exactly over the period (Van Loan), and the measurement noise is the variance of
 *   one reading.
 * - `MeasuredDisturbance`: on the sampled form its B_d is continuous, ZOH'd with the plant (d held
 *   over the period).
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

namespace detail {

/** @brief Whether @p Design is a filter design of these sizes and scalar, with any noise inputs and any kind of gain spec, about a point exactly where @p Point. */
template<typename Design, size_t NXK, size_t NU, size_t NY, typename T, size_t ND, bool Point>
inline constexpr bool is_filter_design = false;

/** @brief A design::observer result on NXK states, NU inputs, NY readings and ND disturbance states, any kind, about a point where the filter runs about one. */
template<size_t NXK, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t ND, typename Spec, bool OP, bool Point>
inline constexpr bool is_filter_design<design::ObserverResult<NXK, NU, NY, T, NW, NV, ND, Spec, OP>, NXK, NU, NY, T, ND, Point> = (OP == Point);

/** @brief The estimator a runtime MPC holds: none (the measurement is the state). */
template<typename Estimator>
struct mpc_estimator_traits {
    static constexpr bool   estimated = false;           ///< Whether there is a filter
    static constexpr size_t states = 0;                  ///< NXK: the filter's states
    static constexpr size_t inputs = 0;                  ///< Its inputs: u, then a measured disturbance's
    static constexpr size_t outputs = 0;                 ///< NY: the readings it takes
    static constexpr size_t disturbances = 0;            ///< ND: its disturbance states
    static constexpr bool   disturbance_limited = false; ///< Whether the law holds a box on d̂: none without a filter
    static constexpr bool   point = false;               ///< Whether the filter runs about an operating point: none without one

    /** @brief The design results it is built from: none. */
    template<typename Design>
    static constexpr bool built_from = damp::is_same_v<Design, NoEstimator>;
};

/** @brief A FixedGainObserver: its sizes, and the design::observer results it runs (any noise inputs, any kind). */
template<size_t NXK, size_t NU, size_t NY, typename T, size_t ND, typename Store>
struct mpc_estimator_traits<FixedGainObserver<NXK, NU, NY, T, ND, Store>> {
    static constexpr bool   estimated = true;                                 ///< Whether there is a filter
    static constexpr size_t states = NXK;                                     ///< NXK: the filter's states
    static constexpr size_t inputs = NU;                                      ///< Its inputs: u, then a measured disturbance's
    static constexpr size_t outputs = NY;                                     ///< NY: the readings it takes
    static constexpr size_t disturbances = ND;                                ///< ND: its disturbance states
    static constexpr bool   disturbance_limited = Store::disturbance_limited; ///< Whether the law holds a box on d̂: the runtime's, or a `constexpr` design's DisturbanceLimits
    static constexpr bool   point = Store::point;                             ///< Whether the filter runs about an operating point

    /** @brief The design results it is built from: design::observer's, of its sizes and scalar, about a point where the filter runs about one. */
    template<typename Design>
    static constexpr bool built_from = is_filter_design<Design, NXK, NU, NY, T, ND, Store::point>;
};

/** @brief No measured state: the estimator holds the state. */
struct NoMeasuredState {};

/**
 * @brief Runtime constrained MPC controller (fixed per-tick iteration budget)
 *
 * Each tick solves the condensed QP from design::mpc() at the state the command will meet and
 * applies the first move: u = u_prev + Δu₀. The applied command is always clamped to the u box,
 * and with an InputRateLimits to the Δu box, its rate times T_s, whenever the held input lies inside the u box, so even
 * a budget-exhausted or failed solve never emits an out-of-range actuator command (the QP's
 * intermediate iterates are dual, not primal, feasible). The held input is 0 after construction and
 * reset(), so the first move is from 0 unless back_calculate recorded another.
 *
 * A solve that does not converge. last_status() is the only report of it: the tick returns a
 * command either way. A MaxIterations or Degenerate iterate is applied when the outputs are soft
 * (the default). It is the active set's minimizer over the limits it had taken in when it
 * stopped: the plan of a QP with the others left out, whose first move the boxes then clamp.
 * Holding the input instead is the worse fallback on a loop that has to move. On a double
 * integrator brought back from outside its soft limits (NP = 30, NC = 10) with a budget of 12
 * iterations where a tick needs up to 17, the applied iterates settle the loop at 1.4 times the
 * converged Σy², and holding leaves the input where the last solved tick put it: the output
 * runs away. If any output or state ECR is 0 or a terminal set is present, the iterate is applied only
 * when it is primal feasible; otherwise the tick holds the last applied input, as Infeasible
 * does. Holding the input does not make the predicted outputs or a terminal set feasible, and
 * a hard limit the plan rides at full input can read Infeasible in single precision, the
 * rounded state lying past what the input can still reach (2 of 300 ticks braking onto a hard
 * ceiling).
 *
 * The soft-constraint
 * slack actually used is reported by last_slack(). @p r is the reference for the outputs the
 * target holds (held, or a Preview): the cost is ‖y − y_r‖²_Qy on every output, y_r the target's
 * output for r when the target holds fewer than all of them, plus move and input-target terms.
 * The input target is the target's input for r at each move, unless set_input_target set one. A
 * planned trajectory (x_ref, u_ref) adds to the target, as on the LQ laws: the feedforward forms
 * of control and step (see the file comment).
 *
 * One tick is @ref step(): @ref predict holds the input the plant received over [k−1, k)
 * (the base of the next Δu) and runs the estimator's time update, @ref update takes the
 * measurement m_k, and @ref control solves for u_k. The three are public, for the low-latency
 * order update → control → write the output → back_calculate → predict (the trailing predict is
 * the next sample's time update). When a downstream stage can
 * clamp or override the command, @ref back_calculate records the input that went out, so the
 * next move and the estimator start from it; without it predict holds the last command.
 *
 * - No estimator (Estimator = NoEstimator): the measurement is the plant state x; the outputs
 *   are C·x.
 * - FixedGainObserver (the filter's fixed gain, design::observer's): the measurement is the plant's outputs; the
 *   observer reconstructs the state.
 *   With a disturbance model the estimator holds deviations from the steady-state target,
 *   re-anchored each tick on the reference now (SteadyStateTarget), and the law is offset-free.
 *   update clamps d̂ into MPCLimits::disturbance (unbounded by default), so a load past it (a wall the
 *   plant is held against) does not wind d̂ and the target up.
 *   Without one the QP is posed about the target of the reference without a disturbance.
 *   A measured disturbance is the filter's known input after u: control records it and the next
 *   predict holds it over the period with the input, and the target and the QP's channels are
 *   [d̂; d], so d̂ estimates only what d does not account for.
 *
 * @tparam NX        Plant states
 * @tparam NY        Outputs: the QP's weights and predictions, every row of the plant's C
 * @tparam ND        Measured-disturbance inputs (0: none); through a filter, its inputs after u
 * @tparam Solver    QP solver policy: the one MPC takes (MPC law{res} deduces the warm-started
 *                   Goldfarb–Idnani active set sized to the design's QP, detail::mpc_default_solver)
 * @tparam NT_max    Terminal-set rows: the room of the design's InvariantSet<NT_max> (0: none)
 * @tparam Estimator FixedGainObserver, or NoEstimator for the measured state; it holds the
 *                   disturbance when there is one
 * @tparam NXC       States with bounds (the design's StateLimits; 0: none)
 * @tparam NYC       Outputs with bounds (the design's OutputLimits; 0: none)
 * @tparam NID       Delay states per input of an InputDelay (0: none): the law holds them on a
 *                   measured state, the filter carries them
 * @tparam NH        Outputs the target holds at r, listed by a TrackedOutputs or the disturbance
 *                   model; NY: every output, r the QP's reference on each; 0: a regulator, no r,
 *                   the QP about the steady state under d (x = 0, u = 0 without one), with no
 *                   map of r stored
 * @tparam NDU       Inputs with move limits (the design's InputRateLimits: NU; 0: none, no Δu rows)
 * @tparam OP        Whether the design runs about an operating point (false: none, and no storage)
 *
 * About an operating point the QP works in deviations from it, as design::mpc built it, and every
 * boundary is absolute: the measured state, the filter's readings and estimate, r and a Preview,
 * the target, the held input, back_calculate, track, the input target, the limits and the
 * command. The bounds are the limits less the point (mpc_limits_about). The held input starts at
 * u_op, and on a measured state with an InputDelay the delay states too.
 *
 * Nothing on the tick's path is formed absolute and then taken back to a deviation, which would
 * round it at the point's size (at x_op = 4096 in float, 2.4e-4 every tick):
 * - Each absolute value the law takes comes less the point once, the difference formed before
 *   anything small meets it (detail::formed, which -fassociative-math cannot regroup): the
 *   measured state (law_state), r and a Preview (reference_at), a regulator's planned trajectory
 *   (planned_state, planned_input), the held input and an input target (less_point_u).
 * - A filter's estimate is read as the deviation it stores (at_command()), never as
 *   state_estimate() less the point.
 * - The target is its move from the point, target_d·d + target_r·(r − r_op)
 *   (SteadyStateTarget::shift), never target_r·r + offset less the point.
 * - With a disturbance model the filter takes its anchor absolute and holds it rounded at the
 *   point's size; the QP is posed about the target itself, and the rounding rides in the filter's
 *   reference-point motion (anchor_about_point).
 * So the law about a point is the law on deviations by hand to the rounding of its command.
 *
 * @note Compare with MATLAB®'s mpcmove(mpcobj, xc, ym, r, v).
 * @see design::mpc
 */
template<
    size_t NX, size_t NU, size_t NY, size_t NP, size_t NC, size_t ND, typename T, typename Solver, size_t NT_max, typename Estimator, size_t NXC = 0, size_t NYC = 0,
    size_t NID = 0, size_t NH = 0, size_t NDU = 0, bool OP = false>
    requires damp::is_floating_point_v<T>
class MPCCore {
    using Traits = detail::mpc_estimator_traits<Estimator>;

public:
    static constexpr bool   estimated = Traits::estimated;                  ///< Whether a filter reconstructs the state
    static constexpr size_t NDE = Traits::disturbances;                     ///< Estimated disturbance states (0: not offset-free)
    static constexpr size_t NXM = NX;                                       ///< States of the prediction model
    static constexpr size_t NXP = NX - (NID * NU);                          ///< The plant's states: the model's before its delay states, a reference point x_ref's
    static constexpr size_t NYM = estimated ? Traits::outputs : NXP;        ///< Measured outputs (the plant's state without an estimator; the law holds its delay states)
    static constexpr size_t NXE = estimated ? (Traits::states - NDE) : NXM; ///< States of the estimator's model before the disturbance
    static_assert(damp::is_same_v<Estimator, NoEstimator> || estimated, "The estimator is a FixedGainObserver, or NoEstimator for the measured state.");
    static_assert(!estimated || Traits::inputs == NU + ND, "The filter takes the inputs, then the measured disturbance: FixedGainObserver<NXK, NU + ND, …> of design::mpc with a MeasuredDisturbance.");
    static_assert(!estimated || NXE >= NXM, "The filter's model holds the law's, the delay states of late readings after it.");

    static constexpr size_t NREF = NH;                     ///< References r: one per output the target holds (0: a regulator)
    static constexpr bool   kTarget = (NH + NDE + ND) > 0; ///< A steady-state target to store: of r, or under a disturbance
    static constexpr bool   kPoint = OP;                   ///< The design runs about an operating point
    static_assert(NH <= NY, "The target holds at most every output: NH ≤ NY.");
    static_assert(!estimated || Traits::point == OP, "The filter runs about the operating point exactly when the MPC does: let it deduce, MPC law{res}, or name Law<kRes, T>.");

    using Artifacts = design::MPCArtifacts<NXM, NU, NY, NP, NC, NDE + ND, T, NT_max, NXC, NYC, NDU>;           ///< The QP: its disturbance channels [d̂; d]
    using TargetResult = design::SteadyStateTargetResult<NXE, NU, NDE + ND, NREF, T, OP>;                      ///< The target per unit [d̂; d] and r, its offset about a point
    static constexpr bool kDisturbanceLimit = (NDE > 0) && Traits::disturbance_limited;                        ///< d̂'s box is held: the runtime's, or a `constexpr` design's DisturbanceLimits
    using DisturbanceLim = detail::maybe<kDisturbanceLimit, Bounds<NDE, T>, detail::OffSlot::disturbance_lim>; ///< d̂'s box, where held
    using Limits = design::MPCLimits<NU, NXC, NYC, T, NDE, NDU>;                                               ///< What limits() returns and set_limits() takes

    /** @brief The filter and its anchor, as the LQ laws' estimator: restart it with estimator.reset(x0, d0) (no storage on the measured state). */
    [[no_unique_address]] Estimator estimator{};
    /** @brief A design it is built from: the QP and the target, and @p Kalman, the estimator's design (NoEstimator without one). */
    template<typename Observer>
    using ResultWith = design::MPCResult<Artifacts, Observer, TargetResult, NID, NH, (OP ? NY : 0)>;
    static constexpr size_t NXA = Artifacts::NXA;
    static constexpr size_t NZ = Artifacts::NZ;
    static constexpr size_t NZ1 = Artifacts::NZ1;
    static constexpr size_t NI1 = Artifacts::NI1;
    static constexpr size_t NYS = Artifacts::NYS;
    /** @brief The reference over the prediction horizon, one value per step for the outputs the target holds (MATLAB's `ref` with preview). */
    using Preview = damp::array<ColVec<NREF, T>, NP>;

    /** @brief The input target over the control horizon, one value per move (MATLAB's `mv.target` with preview). */
    using InputPreview = damp::array<ColVec<NU, T>, NC>;

    constexpr MPCCore() = default;

    /**
     * @brief From the design, starting from its limits (MPCResult::limits). A failed design, or
     *        limits on the result that the law cannot take (set_limits'), leave the law invalid,
     *        and are a compile error when constant-evaluated (`static constinit MPC law{art};`).
     */
    template<typename Observer>
        requires(Traits::template built_from<Observer>)
    constexpr explicit MPCCore(const ResultWith<Observer>& result)
        : estimator(make_estimator(result.observer)), point_(point_of(result)), art(artifacts_of(result, point_)), move_(move_of(art)), target_(target_of(result.target)), y_r_(held_map(art, target_)), inv_scale_u_(reciprocals(art.scale_u)), inv_scale_y_(output_reciprocals(art)), F_r_held_(held_gradient(art)) {
        refuse_unusable(result);
        take_disturbance_limits(result.limits.disturbance);
        start_memory();
        prepare_solver();
    }

    /** @brief Construct with a specific solver instance (for stateful solver policies) */
    template<typename Observer>
        requires(Traits::template built_from<Observer>)
    constexpr MPCCore(const ResultWith<Observer>& result, const Solver& solver)
        : estimator(make_estimator(result.observer)), point_(point_of(result)), art(artifacts_of(result, point_)), move_(move_of(art)), qp_solver_(solver), target_(target_of(result.target)), y_r_(held_map(art, target_)), inv_scale_u_(reciprocals(art.scale_u)), inv_scale_y_(output_reciprocals(art)), F_r_held_(held_gradient(art)) {
        refuse_unusable(result);
        take_disturbance_limits(result.limits.disturbance);
        start_memory();
        prepare_solver();
    }

    /**
     * @brief A reference held over the prediction horizon: one value per output the target holds
     *
     * On the outputs the target holds, in their order: every output, or those a TrackedOutputs or
     * the disturbance model lists. Built implicitly from a ColVec<NREF>, from one value per output
     * in braces (`control({0.3, 0.0})`) or from the scalar of a single one. Every tick takes it, or
     * a Preview in its place (the reference at each of steps 1 … NP): the type says which, so a
     * held reference's tick forms no preview. From a continuous plant r[k] is the reference over
     * period k, [k·Ts, (k+1)·Ts) (the cost integrates each period), so r[0] covers the period
     * starting now. With a preview the plan sees a setpoint change before it happens and starts
     * moving ahead of it; a trajectory generator hands in its next NP points each tick (repeat the
     * last known value to fill). Output references, not state references.
     */
    struct Reference {
        ColVec<NREF, T> value{}; ///< The output reference, the same at every step of the horizon

        constexpr Reference(const ColVec<NREF, T>& held_value) : value(held_value) {} // NOLINT(google-explicit-constructor)

        /** @brief A reference on one output from its scalar (as ColVec<1>'s). */
        constexpr Reference(T held_value) // NOLINT(google-explicit-constructor)
            requires(NREF == 1)
            : value(ColVec<NREF, T>{held_value}) {}

        /** @brief One value per output, braced at the call (`control({0.3, 0.0})`). */
        template<typename... V>
            requires(NREF > 1 && sizeof...(V) == NREF && (damp::convertible_to<V, T> && ...))
        constexpr Reference(V... held_values) // NOLINT(google-explicit-constructor)
            : value(ColVec<NREF, T>{static_cast<T>(held_values)...}) {}
    };

    /** @brief What the ticks take, the forms of detail::TickForms: r a Reference or what converts to one (held), or a Preview. */
    using TickShape = detail::TickShape<T, NU, NXP, ND, NYM, (NH > 0), Reference, Preview>;

    /** @brief The reference @p r as a tick runs on it: the Preview itself, or the held value (a ColVec<NREF>). */
    template<typename R>
    [[nodiscard]] static constexpr decltype(auto) reference_of(const R& r) {
        if constexpr (damp::is_same_v<R, Preview>) {
            return (r);
        } else {
            return ColVec<NREF, T>(Reference(r).value);
        }
    }

    /**
     * @brief An input target over the control horizon, weighted by Ru in place of the target's
     *        input: held (a ColVec<NU>, one value per input in braces, or the scalar of a single
     *        input) or per move (an InputPreview, MATLAB's mv.target with preview).
     */

    struct InputTarget {
        InputPreview u{}; ///< The target at moves 0 … NC − 1

        constexpr InputTarget(const ColVec<NU, T>& held_value) : u(held_target(held_value)) {} // NOLINT(google-explicit-constructor)
        constexpr InputTarget(const InputPreview& preview) : u(preview) {}                     // NOLINT(google-explicit-constructor)

        /** @brief A single input's target from its scalar, held over the NC moves. */
        constexpr InputTarget(T held_value) // NOLINT(google-explicit-constructor)
            requires(NU == 1)
            : u(held_target(ColVec<NU, T>{held_value})) {}

        /** @brief One value per input, braced at the call (`set_input_target({0.1, 0.2})`), held over the NC moves. */
        template<typename... V>
            requires(NU > 1 && sizeof...(V) == NU && (damp::convertible_to<V, T> && ...))
        constexpr InputTarget(V... held_values) // NOLINT(google-explicit-constructor)
            : u(held_target(ColVec<NU, T>{static_cast<T>(held_values)...})) {}
    };

    /**
     * @brief Time update with the input the plant received over the last period (back_calculate's,
     *        else the last command): the base of the next Δu and the estimator's predict.
     */
    constexpr void predict() {
        if constexpr (estimated && ND > 0) {
            estimator.predict(detail::stacked(applied_.applied, measured_)); // the measured d the last control took, held over the period
        } else if constexpr (estimated) {
            estimator.predict(applied_.applied);
        } else if constexpr (NID > 0) {
            //! The delay states [v(k−1); …; v(k−NID)] move a period on: the input the plant just received is the newest.
            for (size_t b = NID - 1; b > 0; --b) {
                for (size_t j = 0; j < NU; ++j) {
                    x_(NYM + (b * NU) + j) = x_(NYM + ((b - 1) * NU) + j);
                }
            }
            for (size_t j = 0; j < NU; ++j) {
                x_(NYM + j) = applied_.applied(j);
            }
        }
    }

    /**
     * @brief Measurement update with `y`: the plant's outputs through the filter, or the plant
     *        state itself without an estimator.
     */
    constexpr void update(const ColVec<NYM, T>& y) {
        if constexpr (estimated) {
            estimator.update(y);
            if constexpr (kDisturbanceLimit) {
                estimator.limit_disturbance(disturbance_lim_);
            }
        } else if constexpr (NID == 0) {
            x_ = y;
        } else {
            for (size_t i = 0; i < NYM; ++i) {
                x_(i) = y(i); // the plant's state; the delay states are the law's own
            }
        }
    }

    /**
     * @brief The control move at the current state: u = u_prev + Δu₀
     *
     * The law alone: it solves from the held input and records the command, but does not hold
     * it; @ref predict does, with the input the plant actually received. The QP is posed about
     * the steady-state target of the reference now, r[0]: under the estimated disturbance when
     * the design is offset-free (re-anchoring the estimator on it), under the measured one
     * otherwise. Each step's reference on the outputs is r there, or the target's output for it
     * when the target holds fewer than every output, and each move's input target the target's
     * input for r there, unless set_input_target set one. An input delay of d periods does not
     * shift the preview: r[j] is the reference of step j + 1 as given, and the moves reach the
     * outputs from step d + 1, so the plan starts d periods ahead of a change the preview shows
     * (the first d steps are already decided by the inputs on their way).
     *
     * @param r  Reference on the outputs the target holds: held (ColVec<NREF>), or a Preview
     * @param d  Measured disturbance, held over the horizon (ND > 0; nothing otherwise)
     * @return Input command u (clamped to the configured u and Δu boxes)
     */
    template<typename Ref>
    [[nodiscard]] constexpr ColVec<NU, T> control(const Ref& r, const ColVec<ND, T>& d) {
        hold_measured(d);
        if constexpr (NDE > 0 && OP) {
            const auto& ahead = reference_at(r);                                                              // about the point: r less its value there
            return record(point_anchored_impl(ahead, first_of(ahead), ColVec<NXE, T>{}, ColVec<NU, T>{}, d)); // under [d̂; d]
        } else if constexpr (NDE > 0 && ND > 0) {
            target_.anchor(estimator, first_of(r), ColVec<NXE, T>{}, ColVec<NU, T>{}, d); // under [d̂; d]
            return record(anchored_impl(r, d));
        } else if constexpr (NDE > 0) {
            target_.anchor(estimator, first_of(r));
            const auto x_dev = detail::leading<NXM>(estimator.at_command());
            const auto x_a = detail::leading<NXM>(estimator.anchor_state());
            const auto d_a = estimator.anchor_disturbance();
            return record(control_impl(r, ColVec<NXM, T>(x_dev + x_a), d_a, ColVec<NDE, T>{}, x_a, estimator.anchor_input(), x_dev));
        } else {
            const auto&          ahead = reference_at(r); // about the point: r less its value there
            const ColVec<NXM, T> x = law_state();
            const auto           t = steady(first_of(ahead), d); // the steady state under the measured d
            const auto           x_t = detail::leading<NXM>(t.x);
            return record(control_impl(ahead, x, d, ColVec<ND, T>{}, x_t, t.u, ColVec<NXM, T>(x - x_t)));
        }
    }

    /**
     * @brief The control move about the planned trajectory (@p x_ref, @p u_ref), which adds to the
     *        target for `r`: feedforward, as the LQ laws' control(r, x_ref, u_ref).
     *
     * The QP is posed about (x_t + x_ref, u_t + u_ref), each delay state at u_ref (on a filter,
     * the late readings' at 0, as the LQ laws pad them). A regulator (NH = 0) takes the trajectory
     * absolute, as the LQ laws do without r: about an operating point the QP is posed about
     * (x_ref, u_ref) themselves, under a measured d with the steady state's move under it added
     * (SteadyStateTarget::shift); without a point that is the same. The plan measures the state from that
     * point and carries it on the model over the horizon, so a trajectory the model follows (a ramp
     * in position at the speed x_ref names, under the input u_ref that holds it) is tracked without
     * lag; through a filter the anchor carries the point's motion into the next predict. Each step's
     * reference on the outputs moves by C·x_ref, a Preview still moving each step's target; Ru
     * pulls toward u_t + u_ref, unless set_input_target set an input target. The output and state
     * limits stay absolute: the QP predicts the plant's outputs and states, not their deviation
     * from x_ref. One the reference should carry is moved at run time (set_limits). Without
     * feedforward the move is control(r, d)'s, at no cost.
     *
     * @param r     Reference on the outputs the target holds: held (ColVec<NREF>), or a Preview
     * @param x_ref The planned state now, on the plant's states (the delay states take u_ref); the plan carries it on the model
     * @param u_ref The planned input, held over the horizon
     * @param d     Measured disturbance, held over the horizon (ND > 0; nothing otherwise)
     * @return Input command u (clamped to the configured u and Δu boxes)
     */
    template<typename Ref>
    [[nodiscard]] constexpr ColVec<NU, T> control(const Ref& r, const ColVec<NXP, T>& x_ref, const ColVec<NU, T>& u_ref, const ColVec<ND, T>& d) {
        const ColVec<NXM, T> ref = planned_state(x_ref, u_ref); // beside r a difference from the target; a regulator's, absolute, less the point
        const auto&          about = reference_at(r);           // about the point: r less its value there
        const auto&          ahead = fed_reference(about, ref);
        hold_measured(d);
        if constexpr (NDE > 0 && OP) {
            return record(point_anchored_impl(ahead, first_of(about), detail::on_filter_model<NXE>(ref), u_ref, d)); // under [d̂; d]
        } else if constexpr (NDE > 0 && ND > 0) {
            target_.anchor(estimator, first_of(r), detail::on_filter_model<NXE>(ref), u_ref, d); // under [d̂; d]
            return record(anchored_impl(ahead, d));
        } else if constexpr (NDE > 0) {
            target_.anchor(estimator, first_of(r), detail::on_filter_model<NXE>(ref), u_ref);
            const auto x_dev = detail::leading<NXM>(estimator.at_command());
            const auto x_a = detail::leading<NXM>(estimator.anchor_state());
            const auto d_a = estimator.anchor_disturbance();
            return record(control_impl(ahead, ColVec<NXM, T>(x_dev + x_a), d_a, ColVec<NDE, T>{}, x_a, estimator.anchor_input(), x_dev));
        } else {
            const auto&          u_plan = planned_input(u_ref);
            const ColVec<NXM, T> x = law_state();
            const auto           t = steady(first_of(about), d); // the target's move with r and d (a regulator's: with d alone), the trajectory added to it
            const auto           x_a = ColVec<NXM, T>(detail::leading<NXM>(t.x) + ref);
            return record(control_impl(ahead, x, d, ColVec<ND, T>{}, x_a, ColVec<NU, T>(t.u + u_plan), ColVec<NXM, T>(x - x_a)));
        }
    }

    /**
     * @brief Record the input the plant received, @p u_sat (after any downstream clamp or
     *        override, with any feedforward @p u_ff added outside the law): the next @ref predict
     *        holds it as the base of the next Δu and gives it to the estimator.
     *
     * The next move plans the total input from u_sat and returns the law's share, the planned
     * total less u_ff: adding u_ff back outside the law applies the plan, and the total lies in
     * the u box. Also seeds the held input for a bumpless takeover from another controller:
     * record the input that controller applied, and the next step moves from it.
     */
    constexpr void back_calculate(const ColVec<NU, T>& u_sat, const ColVec<NU, T>& u_ff = ColVec<NU, T>{}) { applied_.record(u_sat, u_ff); }

    /**
     * @brief One tick: predict(), update(y), then the move.
     * @param r Reference on the outputs the target holds: held (ColVec<NREF>), or a Preview
     * @param d Measured disturbance, held over the horizon (ND > 0; nothing otherwise)
     * @param y The measurement: the plant's outputs with an estimator, the state without
     * @return Input command u (clamped to the configured u and Δu boxes)
     */
    template<typename Ref>
    [[nodiscard]] constexpr ColVec<NU, T> step(const Ref& r, const ColVec<ND, T>& d, const ColVec<NYM, T>& y) {
        predict();
        update(y);
        return control(r, d);
    }

    /** @brief One tick: predict(), update(@p y), then control(@p r, @p x_ref, @p u_ref, @p d), the feedforward form. */
    template<typename Ref>
    [[nodiscard]] constexpr ColVec<NU, T> step(const Ref& r, const ColVec<NXP, T>& x_ref, const ColVec<NU, T>& u_ref, const ColVec<ND, T>& d, const ColVec<NYM, T>& y) {
        predict();
        update(y);
        return control(r, x_ref, u_ref, d);
    }

    /**
     * @brief In place of step(@p r, @p d, @p y) while another source drives the plant: predict(),
     *        update(@p y), then @p u, the input applied now, held for the next predict as the base
     *        of the next move.
     *
     * The filter is anchored on the target for @p r and takes @p d at its next predict, as control
     * would, so d̂ keeps learning the load; the delay states hold u. The first step after a track
     * plans from u_prev = u: Rdu and, with an InputRateLimits, the Δu box shape the moves away from
     * it, and the first command is u when the plan at this state holds it. A u outside the u box is
     * held as the plant received it, for the filter: the QP's u rows pull the plan back inside, and
     * the safety clamp returns a command in the box whatever the solve. No QP is solved while
     * tracking: the solver's warm start stays as the last solve left it (a cached factor of H and
     * that solve's active set, a hint that costs iterations, never correctness), and last_status()
     * and the input target are the last control's. qp_solver().reset() drops the
     * hint, and the factor with it.
     */
    template<typename Ref>
    constexpr void track(const ColVec<NU, T>& u, const Ref& r, const ColVec<ND, T>& d, const ColVec<NYM, T>& y) {
        track(u, r, ColVec<NXP, T>{}, ColVec<NU, T>{}, d, y);
    }

    /** @brief In place of step(@p r, @p x_ref, @p u_ref, @p d, @p y), the feedforward form: track(@p u, @p r, @p d, @p y) with the filter anchored about the planned point. */
    template<typename Ref>
    constexpr void track(const ColVec<NU, T>& u, const Ref& r, const ColVec<NXP, T>& x_ref, const ColVec<NU, T>& u_ref, const ColVec<ND, T>& d, const ColVec<NYM, T>& y) {
        predict();
        update(y);
        hold_measured(d);
        if constexpr (NDE > 0) {
            const auto ref = detail::on_filter_model<NXE>(detail::on_law_model<NID>(x_ref, u_ref));
            if constexpr (OP) {
                static_cast<void>(anchor_about_point(reference_at(first_of(r)), ref, u_ref, d)); // under [d̂; d], r less its value at the point
            } else if constexpr (ND > 0) {
                target_.anchor(estimator, first_of(r), ref, u_ref, d); // under [d̂; d]
            } else {
                target_.anchor(estimator, first_of(r), ref, u_ref);
            }
        } else {
            static_cast<void>(r);
        }
        applied_.record(u, ColVec<NU, T>{});
    }

    /** @brief Reset the controller memory (the held input returns to zero, to u_op about an operating point); a state estimate is left in place. */
    constexpr void reset() {
        applied_ = detail::AppliedRecord<NU, T>{};
        if constexpr (estimated && ND > 0) {
            measured_ = ColVec<ND, T>{};
        }
        if constexpr (estimated) {
            estimator.reset();
        } else if constexpr (NID > 0) {
            x_ = MeasuredState{}; // no input on its way, as the held input
        }
        if constexpr (OP) {
            applied_.emit(point_.u); // the held input at u_op: the deviation law's 0
            if constexpr (!estimated && NID > 0) {
                x_ = point_.x; // the delay states at u_op, the plant at the point with them, as without a point they are 0
            }
        }
        last_status_ = design::QPStatus::Success;
        last_iterations_ = 0;
        last_slack_ = T{0};
        last_cost_ = T{0};
    }

    /**
     * @brief Set the input target Ru pulls toward, in place of the target's input (physical units):
     *        held, or per move over the control horizon (InputTarget), until clear_input_target.
     *
     * An operating point of the application's (a preferred valve opening, the cheaper of two
     * actuators): Ru then trades it against the outputs, and an input target off the steady
     * input that holds r leaves an offset.
     */
    constexpr void set_input_target(const InputTarget& u_target) {
        u_target_ = u_target.u;
        follow_target_ = false;
    }

    /** @brief Undo set_input_target: from the next control Ru pulls toward the target's input again, the default. */
    constexpr void clear_input_target() { follow_target_ = true; }


    /**
     * @brief Change the limits on u, Δu, the outputs and states the design bounds (its OutputLimits and StateLimits; MATLAB®'s online constraints) and the disturbance estimate d̂ (design::MPCLimits)
     *
     * The QP keeps its Hessian, constraint matrix, scaling and softness; the bound vector and the
     * fallback clamp take the new limits from the next control, and the next update clamps d̂
     * into disturbance. Refused (false, limits unchanged) when an end is NaN or ±Inf or a
     * lower end is above its upper one, on a design with a terminal invariant set, which was
     * built for the design's u, Δu, output and state limits, when one of those is not the one in
     * force, and on a `constexpr` design's Law and ::Tunable for a disturbance limit that bounds
     * something where the design gave no DisturbanceLimits: they hold no clamp for it.
     * @note One context owns a law: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_limits(const Limits& lim) {
        if (!lim.disturbance.valid() || (NDE > 0 && !kDisturbanceLimit && detail::bounds_anything(lim.disturbance)) || !take_limits(art, lim, point_)) {
            return false;
        }
        move_ = move_of(art);
        take_disturbance_limits(lim.disturbance);
        return true;
    }

    /**
     * @brief The operating point the law runs about, the plant's: x_op on its states, u_op and y_op
     *        (a design that took one)
     */
    [[nodiscard]] constexpr design::OperatingPoint<NXP, NU, NY, T> operating_point() const
        requires OP
    {
        return {detail::leading<NXP>(point_.x), point_.u, point_.y};
    }

    /**
     * @brief Move the operating point to @p op (any scalar), the plant's, keeping the QP, the
     *        filter's gain and the target's maps: the law then runs about @p op as design::mpc would
     *        have posed it there on the same deviation model
     *
     * The QP's rows become the limits in force less the new point, so the limits stay absolute; a
     * target moves with it (its steady state is its move from the point, SteadyStateTarget::shift,
     * with r less its value at the new point), and a filter's point too, its estimate kept where it
     * is (FixedGainObserver::set_operating_point). The held input, and on a measured state the
     * delay states, are absolute and stay. A field left out is 0 (x and u), as on the LQ laws; a
     * law that reads the point's y (one with a filter, a reference or an OutputLimits) does not
     * compile without it.
     *
     * Refused (false, nothing changed) for an entry that is not finite, and on a design with a
     * terminal invariant set, which was built about the design's point. Absent on a `constexpr`
     * design's Law<kRes, T> with a filter, whose filter's point is a constant of the type, and on a
     * law whose design took no point.
     * @note One context owns a law: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<size_t GX, size_t GU, size_t GY, typename U>
        requires(OP && (!estimated || requires(Estimator& e, const design::OperatingPoint<NXE, NU + ND, NY, T>& p) { e.set_operating_point(p); }))
    [[nodiscard]] constexpr bool set_operating_point(const design::OperatingPoint<GX, GU, GY, U>& op) {
        static_assert((GX == 0 || GX == NXP) && (GU == 0 || GU == NU) && (GY == 0 || GY == NY), "The point is the plant's: .x one entry per state, .u one per input, .y one per output.");
        static_assert(GY == NY || !kPointOutput, "This law reads the point's y (its filter's readings, r in y's units, or its output limits): give .y, as linearize's point holds it.");
        design::OperatingPoint<NXP, NU, NY, T> p{};
        if constexpr (GX > 0) {
            p.x = op.x.template as<T>();
        }
        if constexpr (GU > 0) {
            p.u = op.u.template as<T>();
        }
        if constexpr (GY == NY) {
            p.y = op.y.template as<T>();
        }
        if (!detail::point_finite(p) || art.terminal == detail::MPCTerminal::invariant_set) {
            return false;
        }
        if constexpr (estimated) {
            if (!estimator.set_operating_point(detail::filter_point<NXE, NU + ND, NID>(p))) {
                return false;
            }
        }
        place_point(point_, p);
        detail::mpc_box_bounds(art, about_point(art.constraints.limits, art, point_));
        return true;
    }

    /** @brief The limits in force (the design's, or the last set_limits). */
    [[nodiscard]] constexpr Limits limits() const {
        const auto& c = art.constraints.limits;
        if constexpr (kDisturbanceLimit) {
            return {c.input, c.input_rate, c.output, c.state, disturbance_lim_};
        } else {
            return {c.input, c.input_rate, c.output, c.state, Bounds<NDE, T>{}};
        }
    }

    /** @brief Access the solver policy (stateful solvers expose warm-start caches here) */
    [[nodiscard]] constexpr Solver&       qp_solver() { return qp_solver_; }
    [[nodiscard]] constexpr const Solver& qp_solver() const { return qp_solver_; }

    /** @brief The input applied this period, which the next predict holds as the base of the next Δu: the last command, or back_calculate's after it; a number on a law with one input, as the command. */
    [[nodiscard]] constexpr decltype(auto) applied() const { return detail::held_command(applied_.applied); }
    /** @brief The input target of the first move (physical units): the one set_input_target set, else the target's input the last control used (zero before it, u_op about an operating point); a number on a law with one input. */
    [[nodiscard]] constexpr decltype(auto) input_target() const { return detail::held_command(u_target_[0]); }
    /** @brief The input target of every move over the control horizon, as input_target(). */
    [[nodiscard]] constexpr const InputPreview& input_target_preview() const { return u_target_; }
    /** @brief The status of the last QP solve, or Refused for a tick on a law that is not valid(). */
    [[nodiscard]] constexpr design::QPStatus last_status() const { return last_status_; }
    /** @brief False when default-constructed (no design) and when built from a failed design: control holds the last input, last_status() Refused. */
    [[nodiscard]] constexpr bool valid() const { return art.success; }
    /** @brief The iterations of the last QP solve. */
    [[nodiscard]] constexpr size_t last_iterations() const { return last_iterations_; }
    /** @brief Soft-constraint slack ε from the last solve (0 = no output bound was relaxed) */
    [[nodiscard]] constexpr T last_slack() const { return last_slack_; }
    /** @brief QP objective ½ζᵀHζ + fᵀζ from the last solve (for a Lyapunov / monotonicity check) */
    [[nodiscard]] constexpr T last_cost() const { return last_cost_; }

    /** @brief The filter's estimate of the law's model state, absolute (with an InputDelay, its delay states too). */
    [[nodiscard]] constexpr ColVec<NX, T> state_estimate() const
        requires(estimated)
    {
        return detail::leading<NX>(estimator.state_estimate());
    }

    /** @brief The estimated disturbance d̂ (what the integrating model has absorbed). */
    [[nodiscard]] constexpr ColVec<NDE, T> disturbance_estimate() const
        requires(NDE > 0)
    {
        return estimator.disturbance_estimate();
    }

    /**
     * @brief NP copies of one reference: the held-setpoint case of a preview. Built by copy-construction
     * (no element assignment), so it is a constant expression for a constinit controller.
     */
    [[nodiscard]] static constexpr Preview held(const ColVec<NREF, T>& r) {
        return [&]<size_t... I>(damp::index_sequence<I...>) { return Preview{{(static_cast<void>(I), r)...}}; }(damp::make_index_sequence<NP>{});
    }

    /** @brief NC copies of one input target. */
    [[nodiscard]] static constexpr InputPreview held_target(const ColVec<NU, T>& u) {
        return [&]<size_t... I>(damp::index_sequence<I...>) { return InputPreview{{(static_cast<void>(I), u)...}}; }(damp::make_index_sequence<NC>{});
    }

    /** @brief A regulator's reference (NH = 0): none, held. */
    [[nodiscard]] static constexpr ColVec<NREF, T> no_reference()
        requires(NH == 0)
    {
        return ColVec<NREF, T>{};
    }

private:
    using TargetR = detail::maybe<(NREF > 0), Matrix<NXE + NU, NREF, T>, detail::OffSlot::mpc_target_r>;
    using Target = detail::maybe<kTarget, SteadyStateTarget<NXE, NU, NDE + ND, NREF, T, Matrix<NXE + NU, NDE + ND, T>, TargetR>, detail::OffSlot::mpc_target>; ///< The target's maps: about a point the law takes its move from the point (shift), and holds no offset

    /** @brief r at the operating point: the outputs it holds as a map of y, and that map of y_op, which a reference comes to the QP less. */
    struct HeldReference {
        Matrix<NREF, NY, T> map{}; ///< r's held outputs, as a map of y
        ColVec<NREF, T>     r{};   ///< r at the point, map·y_op (point_reference)
    };

    /** @brief The operating point as the law holds it: x_op on the law's model (u_op in each input delay state), u_op, y_op, and r at the point. */
    struct HeldPoint {
        using Reference = detail::maybe<(NREF > 0), HeldReference, detail::OffSlot::mpc_point_map>;
        ColVec<NXM, T>                  x{};   ///< x_op on the law's model
        ColVec<NU, T>                   u{};   ///< u_op
        ColVec<NY, T>                   y{};   ///< y_op
        [[no_unique_address]] Reference ref{}; ///< r at the point (a target with r)
    };
    using Point = detail::maybe<OP, HeldPoint, detail::OffSlot::mpc_point>; ///< The operating point, where the design took one

    static constexpr bool kPointOutput = estimated || NH > 0 || NYC > 0; ///< The law reads the point's y: its filter's readings, r in y's units, the rows of an OutputLimits

    /** @brief A design's point as the law holds it (nothing without one). */
    template<typename Observer>
    [[nodiscard]] static constexpr Point point_of(const ResultWith<Observer>& result) {
        if constexpr (OP) {
            HeldPoint p{};
            if constexpr (NREF > 0) {
                p.ref.map = result.reference_map;
            }
            place_point(p, result.operating_point);
            return p;
        } else {
            static_cast<void>(result);
            return Point{};
        }
    }

    /** @brief The plant's point @p op into @p p: on the law's model (filter_point), and r's value there through the map @p p holds (point_reference). */
    static constexpr void place_point(HeldPoint& p, const design::OperatingPoint<NXP, NU, NY, T>& op) {
        p.x = detail::filter_point<NXM, NU, NID>(op).x;
        p.u = op.u;
        p.y = op.y;
        if constexpr (NREF > 0) {
            p.ref.r = detail::point_reference<NID>(p.ref.map, op, Matrix<0, NXM, T>{}, Matrix<0, NU, T>{});
        }
    }

    /** @brief The absolute limits @p lim as the QP @p a's rows read them about the point @p p: less the point (mpc_limits_about), themselves without one. */
    template<size_t ND_>
    [[nodiscard]] static constexpr design::MPCLimits<NU, NXC, NYC, T, ND_, NDU> about_point(const design::MPCLimits<NU, NXC, NYC, T, ND_, NDU>& lim, const Artifacts& a, const Point& p) {
        if constexpr (OP) {
            return detail::mpc_limits_about(lim, a.constraints.y_outputs, a.constraints.x_states, p.x, p.u, p.y);
        } else {
            static_cast<void>(a);
            static_cast<void>(p);
            return lim;
        }
    }

    /** @brief About an operating point, the law's memory as it starts: the held input, the input target and on a measured state each input delay state at u_op (the deviation law's 0). */
    constexpr void start_memory() {
        if constexpr (OP) {
            applied_.emit(point_.u);
            u_target_ = held_target(point_.u);
            if constexpr (!estimated) {
                x_ = point_.x; // the plant at the point until the first update, the inputs on their way at u_op
            }
        }
    }

    using MeasuredState = damp::conditional_t<estimated, detail::NoMeasuredState, ColVec<NX, T>>;
    using HeldMap = detail::maybe<(NH > 0 && NH < NY), Matrix<NY, NREF, T>, detail::OffSlot::held_outputs>;
    using HeldMeasured = detail::maybe<(estimated && ND > 0), ColVec<ND, T>, detail::OffSlot::held_measured>;
    using InputMove = detail::maybe<(NDU > 0), Bounds<NDU, T>, detail::OffSlot::input_rate>;                         ///< The fallback clamp's box on Δu (none without an InputRateLimits)
    using InvScaleY = detail::maybe<(NH > 0), ColVec<NY, T>, detail::OffSlot::mpc_output_scales>;                    ///< 1/s_y, where a reference is scaled (NH > 0)
    using HeldGradient = detail::maybe<(NH > 0 && NH == NY), Matrix<NZ, NY, T>, detail::OffSlot::mpc_held_gradient>; ///< F_r,held, where every output is held

    /** @brief 1/@p s entry by entry, 0 where a scale is not finite and positive (a failed design's). */
    template<size_t N>
    [[nodiscard]] static constexpr ColVec<N, T> reciprocals(const ColVec<N, T>& s) {
        ColVec<N, T> out{};
        for (size_t i = 0; i < N; ++i) {
            out(i) = damp::finite_positive(s(i)) ? (T{1} / s(i)) : T{0};
        }
        return out;
    }

    /** @brief The reciprocals of the output scales of the QP @p a, where a reference is scaled (NH > 0). */
    [[nodiscard]] static constexpr InvScaleY output_reciprocals(const Artifacts& a) {
        if constexpr (NH > 0) {
            return reciprocals(a.scale_y);
        } else {
            static_cast<void>(a);
            return InvScaleY{};
        }
    }

    /**
     * @brief F_r,held = Σ_k F_r[:, k·NY … k·NY + NY − 1] of the QP @p a (NH = NY): a reference held
     *        over the horizon moves the gradient by F_r,held·(r − y_t)/s_y, one NZ × NY product
     *        where F_r's is NZ × NP·NY. Formed where the law is built, on the law that holds every
     *        output only; a law with fewer held forms no reference term for a held r at all.
     */
    [[nodiscard]] static constexpr HeldGradient held_gradient(const Artifacts& a) {
        if constexpr (NH > 0 && NH == NY) {
            Matrix<NZ, NY, T> m{};
            for (size_t z = 0; z < NZ; ++z) {
                for (size_t i = 0; i < NY; ++i) {
                    T sum{0};
                    for (size_t kb = 0; kb < NP; ++kb) {
                        sum += a.F_r(z, (kb * NY) + i);
                    }
                    m(z, i) = sum;
                }
            }
            return m;
        } else {
            static_cast<void>(a);
            return HeldGradient{};
        }
    }

    /** @brief The fallback clamp's box on Δu for the QP `a`: its limits' rate per second times its T_s, formed with the limits (none without an InputRateLimits). */
    [[nodiscard]] static constexpr InputMove move_of(const Artifacts& a) {
        if constexpr (NDU > 0) {
            return detail::move_box(a.constraints.limits.input_rate, a.Ts);
        } else {
            static_cast<void>(a);
            return InputMove{};
        }
    }

    /** @brief Keep the measured disturbance @p d for the filter's next predict (nothing on the measured state, which has no filter to move). */
    constexpr void hold_measured(const ColVec<ND, T>& d) {
        if constexpr (estimated && ND > 0) {
            measured_ = d;
        } else {
            static_cast<void>(d);
        }
    }

    /** @brief The QP about the anchor the target just set under [d̂; @p d]: the estimated channels at d̂'s anchor, the measured at @p d (NDE > 0, ND > 0). */
    template<typename Ref>
    constexpr ColVec<NU, T> anchored_impl(const Ref& ahead, const ColVec<ND, T>& d)
        requires(NDE > 0 && ND > 0)
    {
        const auto x_dev = detail::leading<NXM>(estimator.at_command());
        const auto x_a = detail::leading<NXM>(estimator.anchor_state());
        const auto dq = detail::stacked(estimator.anchor_disturbance(), d);
        return control_impl(ahead, ColVec<NXM, T>(x_dev + x_a), dq, ColVec<NDE + ND, T>{}, x_a, detail::leading<NU>(estimator.anchor_input()), x_dev);
    }

    /**
     * @brief About an operating point, the filter anchored on the target for @p r0 (r less its
     *        value at the point) about the planned (@p x_ref, @p u_ref) under [d̂; @p d], then the QP
     *        about it: the estimated channels at d̂'s anchor, the measured at @p d (NDE > 0).
     *        @p ahead is the reference the QP reads.
     *
     * The QP is posed about the target's move from the point (anchor_about_point), in deviations
     * from the point: the state is the filter's deviation from its own anchor plus that anchor
     * about the point, and the deviation from the target adds the anchor less the target. The
     * filter holds its anchor rounded at x_op's resolution, and the QP's target is not rounded
     * with it.
     */
    template<typename Ref>
    constexpr ColVec<NU, T> point_anchored_impl(const Ref& ahead, const ColVec<NREF, T>& r0, const ColVec<NXE, T>& x_ref, const ColVec<NU, T>& u_ref, const ColVec<ND, T>& d)
        requires(NDE > 0 && OP)
    {
        const auto            a = anchor_about_point(r0, x_ref, u_ref, d);
        const auto            x_dev = detail::leading<NXM>(estimator.at_command());
        const auto            x_a = detail::leading<NXM>(a.held);
        const auto            x_t = detail::leading<NXM>(a.target.x);
        ColVec<NDE + ND, T>   dq{};
        const ColVec<NDE, T>& d_a = estimator.anchor_disturbance();
        for (size_t j = 0; j < NDE; ++j) {
            dq(j) = d_a(j);
        }
        for (size_t j = 0; j < ND; ++j) {
            dq(NDE + j) = d(j);
        }
        return control_impl(ahead, ColVec<NXM, T>(x_dev + x_a), dq, ColVec<NDE + ND, T>{}, x_t, a.target.u, ColVec<NXM, T>(x_dev + ColVec<NXM, T>(x_a - x_t)));
    }

    /** @brief A filter's anchor about an operating point: the target the QP is posed about, and the anchor as the filter holds it. */
    struct PointAnchor {
        TargetPoint<NXE, NU, T> target{}; ///< The target about the point, x_ref and u_ref added
        ColVec<NXE, T>          held{};   ///< The filter's anchor about the point: the target rounded at x_op's resolution
    };

    /**
     * @brief About an operating point, the filter's anchor moved to the target for @p r0 (r less
     *        its value at the point) about (@p x_ref, @p u_ref) under [d̂; @p d]
     *
     * The target is its move from the point, target_d·[d̂; d] + target_r·(r − r_op)
     * (SteadyStateTarget::shift): no x_op in the sum, which would round the move at x_op's
     * resolution. The filter takes its anchor absolute and holds it less its own point, so it
     * holds the target rounded at x_op's resolution: x_a = (x_t + x_op) − x_op, each step formed
     * (detail::formed), as the filter forms it from the value handed over. That anchor is not a
     * steady state of the model, by the rounding e = x_a − x_t (and u_a − u_t). The filter carries
     * a reference point's motion A x* + B u* − x* into its next predict, so e rides with x_ref and
     * u_ref: its deviation then moves as the model's does about the anchor it holds, and its
     * estimate is the one a filter anchored on the target itself would keep.
     *
     * @return The target about the point, and the anchor the filter holds
     */
    [[nodiscard]] constexpr PointAnchor anchor_about_point(const ColVec<NREF, T>& r0, const ColVec<NXE, T>& x_ref, const ColVec<NU, T>& u_ref, const ColVec<ND, T>& d)
        requires(NDE > 0 && OP)
    {
        const auto  op = estimator.operating_point(); // on the filter's model: x_op, and [u_op; 0] with a measured d
        PointAnchor a{};
        if constexpr (ND > 0) {
            a.target = target_.shift(r0, detail::stacked(estimator.disturbance_estimate(), d));
        } else {
            a.target = target_.shift(r0, estimator.disturbance_estimate());
        }
        a.target.x += x_ref;
        a.target.u += u_ref;
        ColVec<NU + ND, T> u_t{};
        ColVec<NU + ND, T> u_plan{};
        for (size_t j = 0; j < NU; ++j) {
            u_t(j) = a.target.u(j);
            u_plan(j) = u_ref(j);
        }
        for (size_t j = 0; j < ND; ++j) {
            u_t(NU + j) = d(j); // the filter's anchor input is [u_a; d]
        }
        const ColVec<NXE, T>     x_abs = detail::formed(ColVec<NXE, T>(a.target.x + op.x));
        const ColVec<NU + ND, T> u_abs = detail::formed(ColVec<NU + ND, T>(u_t + op.u));
        a.held = detail::formed(ColVec<NXE, T>(x_abs - op.x));
        const ColVec<NU + ND, T> u_held = detail::formed(ColVec<NU + ND, T>(u_abs - op.u));
        estimator.anchor(x_abs, u_abs, ColVec<NXE, T>(x_ref + ColVec<NXE, T>(a.held - a.target.x)), ColVec<NU + ND, T>(u_plan + ColVec<NU + ND, T>(u_held - u_t)));
        return a;
    }

    /** @brief The estimator from its design; nothing on the measured state. */
    template<typename Observer>
    [[nodiscard]] static constexpr Estimator make_estimator(const Observer& design) {
        if constexpr (requires { Estimator(design); }) {
            return Estimator(design);
        } else {
            static_cast<void>(design); // nothing to build: no filter, or its matrices are constants of its type
            return Estimator{};
        }
    }

    /** @brief The QP of a design, refused with the design when its filter or target was: valid() is false and control holds its input. */
    template<typename Observer>
    [[nodiscard]] static constexpr Artifacts artifacts_of(const ResultWith<Observer>& result, const Point& p) {
        Artifacts a = result.mpc;
        if (!result.success && a.success) {
            a.success = false;
            a.status = result.status;
        }
        if (a.success && !take_limits(a, result.limits, p)) {
            a.success = false; // limits edited on the result into ones the law cannot take
            a.status = design::DesignStatus::invalid_parameter;
        }
        return a;
    }

    /**
     * @brief The solver's caches of the QP, formed where the law is built (WarmStartActiveSetSolver::
     *        prepare): a law built at compile time does not factor H or read A on its first tick.
     */
    constexpr void prepare_solver() {
        if (art.success) {
            detail::prepare_tick_qp(qp_solver_, art.H, art.A_con);
        }
    }

    /** @brief A design the law does not run (failed, or its limits refused) does not compile when constant-evaluated. */
    template<typename Observer>
    constexpr void refuse_unusable(const ResultWith<Observer>& result) const {
        if (!art.success && damp::is_constant_evaluated()) {
            refuse_failed_design(result.success ? art.status : result.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
    }

    /**
     * @brief @p lim's u, Δu, output and state limits into the QP of @p a (its bound rows, less the
     *        point @p p about one, and its clamp), as set_limits takes them: false, nothing changed,
     *        for one that is not a box, or that is not the design's on a design with an invariant
     *        set, which was built for them.
     */
    template<size_t ND_>
    [[nodiscard]] static constexpr bool take_limits(Artifacts& a, const design::MPCLimits<NU, NXC, NYC, T, ND_, NDU>& lim, const Point& p) {
        if (!lim.input.valid() || !lim.input_rate.valid() || !lim.output.valid() || !lim.state.valid()) {
            return false;
        }
        auto&      c = a.constraints.limits;
        const auto same = [](const auto& x, const auto& y) { return x.lower == y.lower && x.upper == y.upper; }; // both boxes: their ends are numbers
        const bool unchanged = same(lim.input, c.input) && same(lim.input_rate, c.input_rate) && same(lim.output, c.output) && same(lim.state, c.state);
        if (unchanged) {
            return true;
        }
        if (a.terminal == detail::MPCTerminal::invariant_set) {
            return false; // the set's
        }
        detail::mpc_box_bounds(a, about_point(lim, a, p));
        c.input = lim.input;
        c.input_rate = lim.input_rate;
        c.output = lim.output;
        c.state = lim.state;
        return true;
    }

    /** @brief The runtime target from its design, refused only by this constructor; nothing for a regulator without a disturbance. */
    [[nodiscard]] static constexpr Target target_of(const TargetResult& design) {
        Target t{};
        if constexpr (kTarget) {
            t.target_d = design.target_d;
            if constexpr (NREF > 0) {
                t.target_r = design.target_r;
            }
        } else {
            static_cast<void>(design);
        }
        return t;
    }

    /**
     * @brief The steady state for @p r0 under the measured `d`, about the operating point: the
     *        target's move from the point with r less its value there (reference_at) and d
     *        (SteadyStateTarget::shift), or for a regulator without a disturbance x = 0, u = 0, the
     *        point itself. Without a point, the target's steady state.
     *
     * The absolute target, target_r·r + offset, is never formed: it would round the move at x_op's
     * resolution before the law's state is taken off it.
     */
    [[nodiscard]] constexpr TargetPoint<NXE, NU, T> steady(const ColVec<NREF, T>& r0, const ColVec<ND, T>& d) const {
        if constexpr (kTarget && OP) {
            return target_.shift(r0, d);
        } else if constexpr (kTarget) {
            return target_.equilibrium(r0, d);
        } else {
            static_cast<void>(r0);
            static_cast<void>(d);
            return TargetPoint<NXE, NU, T>{};
        }
    }

    /**
     * @brief The reference @p r about the operating point, held or a Preview: less its value at the
     *        point (point_reference), each difference formed before the QP's small terms meet it
     *        (detail::formed); @p r itself, no copy, without a point.
     *
     * `(r − r_op) − y_t` is free to become `r − (r_op + y_t)` under -fassociative-math, which rounds
     * the target's output y_t at r_op's resolution.
     */
    template<typename Ref>
    [[nodiscard]] constexpr decltype(auto) reference_at(const Ref& r) const {
        if constexpr (OP && NREF > 0 && damp::is_same_v<Ref, Preview>) {
            Preview out{};
            for (size_t kb = 0; kb < NP; ++kb) {
                out[kb] = detail::formed(detail::minus_column(r[kb], point_.ref.r));
            }
            return out;
        } else if constexpr (OP && NREF > 0) {
            return detail::formed(detail::minus_column(r, point_.ref.r));
        } else {
            return (r);
        }
    }

    /**
     * @brief A planned trajectory's state on the law's model, each delay state at @p u_ref, as the
     *        QP reads it: beside r a difference from the target, as given; a regulator's (NH = 0) is
     *        absolute, and about an operating point comes less x_op, formed first.
     */
    [[nodiscard]] constexpr ColVec<NXM, T> planned_state(const ColVec<NXP, T>& x_ref, const ColVec<NU, T>& u_ref) const {
        if constexpr (OP && NH == 0) {
            return detail::formed(detail::minus_column(detail::on_law_model<NID>(x_ref, u_ref), point_.x));
        } else {
            return detail::on_law_model<NID>(x_ref, u_ref);
        }
    }

    /** @brief A planned trajectory's input beside planned_state(): a regulator's about an operating point less u_op, @p u_ref itself (no copy) otherwise. */
    [[nodiscard]] constexpr decltype(auto) planned_input(const ColVec<NU, T>& u_ref) const {
        if constexpr (OP && NH == 0) {
            return less_point_u(u_ref);
        } else {
            return (u_ref);
        }
    }

    /**
     * @brief The target's outputs per unit reference, C·Nₓ (0 < NH < NY): a step of the preview
     *        moves the QP's reference on every output by it, the held outputs by the step of r.
     */
    [[nodiscard]] static constexpr HeldMap held_map(const Artifacts& a, const Target& t) {
        if constexpr (NH > 0 && NH < NY) {
            Matrix<NY, NREF, T> m{};
            for (size_t i = 0; i < NY; ++i) {
                for (size_t j = 0; j < NREF; ++j) {
                    T sum{0};
                    for (size_t k = 0; k < NXM; ++k) {
                        sum += a.C(i, k) * t.target_r(k, j);
                    }
                    m(i, j) = sum;
                }
            }
            return m;
        } else {
            static_cast<void>(a);
            static_cast<void>(t);
            return HeldMap{};
        }
    }


    /**
     * @brief The reference a feedforward's QP reads: every output held, each step's reference moved
     *        by C·@p ref, the outputs of the reference point (a held one stays held); with fewer
     *        held, @p r itself, since each step's reference is the target's output, which moves
     *        with the target (a regulator's, none, the anchor's outputs).
     */
    template<typename Ref>
    [[nodiscard]] constexpr decltype(auto) fed_reference(const Ref& r, const ColVec<NXM, T>& ref) const {
        if constexpr (NH == NY) {
            const ColVec<NY, T> y_ref = art.C * ref;
            Ref                 out = r;
            if constexpr (damp::is_same_v<Ref, Preview>) {
                for (size_t kb = 0; kb < NP; ++kb) {
                    out[kb] += y_ref;
                }
            } else {
                out += y_ref;
            }
            return out;
        } else {
            static_cast<void>(ref);
            return (r); // a reference to the caller's, not a copy
        }
    }

    /** @brief The reference now, r[0]: a held reference's value, or a preview's first step. */
    template<typename Ref>
    [[nodiscard]] static constexpr const ColVec<NREF, T>& first_of(const Ref& r) {
        if constexpr (damp::is_same_v<Ref, Preview>) {
            return r[0];
        } else {
            return r;
        }
    }

    /**
     * @brief The law's state the command decided now acts on, about the operating point: the
     *        filter's stored deviation (at_command()), or the measurement less x_op, formed first.
     *        Without a point, the estimate or the measurement.
     *
     * A filter's estimate is never taken to absolute units and back: x_op + δx̂ rounds δx̂ at
     * x_op's resolution, every tick, before the QP reads it.
     */
    [[nodiscard]] constexpr ColVec<NXM, T> law_state() const {
        if constexpr (estimated && OP) {
            return detail::leading<NXM>(estimator.at_command()); // no disturbance model on this path: no anchor, the stored deviation from the point
        } else if constexpr (estimated) {
            return detail::leading<NXM>(estimator.state_estimate()); // no disturbance model on this path: no anchor, the stored state
        } else if constexpr (OP) {
            return detail::formed(detail::minus_column(x_, point_.x));
        } else {
            return x_;
        }
    }

    /** @brief d̂'s box @p lim, where held (built, then moved in: see StateFeedbackCore::set_limits). */
    constexpr void take_disturbance_limits(const Bounds<NDE, T>& lim) {
        if constexpr (kDisturbanceLimit) {
            disturbance_lim_ = Bounds<NDE, T>(lim);
        } else {
            static_cast<void>(lim);
        }
    }

    /** @brief The command @p u, the input applied until a back_calculate says otherwise. */
    [[nodiscard]] constexpr ColVec<NU, T> record(const ColVec<NU, T>& u) {
        applied_.emit(u);
        return u;
    }

    /**
     * @brief The QP about the target (x_t, u_t): @p x the state for the bounds,
     *        @p x_dev = x − x_t for the gradient, @p dq the disturbance channels (absolute), the
     *        estimated then the measured, and @p dq_dev their deviation from the target's (zero:
     *        the target holds under both). @p r is held (a ColVec<NREF>) or a Preview, by its type.
     *
     * About an operating point @p x, @p x_t, @p u_t and @p r come as deviations from it, each
     * formed by its caller from what the law took absolute (law_state, steady, reference_at), and
     * the held input comes less u_op here. No absolute state or target is formed on the way.
     */
    template<typename Ref>
    constexpr ColVec<NU, T> control_impl(
        const Ref&                 r,
        const ColVec<NXM, T>&      x,
        const ColVec<NDE + ND, T>& dq,
        const ColVec<NDE + ND, T>& dq_dev,
        const ColVec<NXM, T>&      x_t,
        const ColVec<NU, T>&       u_t,
        const ColVec<NXM, T>&      x_dev
    ) {
        constexpr size_t NDQ = NDE + ND;
        // A failed (or default) design has zero scale factors: hold the last input.
        if (!art.success) {
            last_status_ = design::QPStatus::Refused;
            return ColVec<NU, T>(applied_.applied - applied_.feedforward);
        }

        // x̃0 = [x; u'_prev; d] for the bounds, and its deviation from the target for the gradient.
        ColVec<NXA, T> xa{detail::unfilled};
        ColVec<NXA, T> xa_dev{detail::unfilled};
        for (size_t i = 0; i < NXM; ++i) {
            xa(i) = x(i);
            xa_dev(i) = x_dev(i);
        }
        const auto& u_prev = less_point_u(applied_.applied); // about an operating point the QP's x̃0 is the deviation from it: u'_prev − u'_op
        for (size_t j = 0; j < NU; ++j) {
            xa(NXM + j) = u_prev(j) * inv_scale_u_(j);
            xa_dev(NXM + j) = (u_prev(j) - u_t(j)) * inv_scale_u_(j);
        }
        for (size_t j = 0; j < NDQ; ++j) {
            xa(NXM + NU + j) = dq(j);
            xa_dev(NXM + NU + j) = dq_dev(j);
        }

        ColVec<NY, T> y_t = art.C * x_t; // the target's output (its deviation from y_op about a point), with any estimated output bias
        if constexpr (NDQ > 0) {
            y_t = y_t + (art.Cd * dq);
        }
        const ColVec<NZ, T> f_z = gradient(r, xa_dev, y_t, u_t);
        ColVec<NZ1, T>      f{};
        for (size_t i = 0; i < NZ; ++i) {
            f(i) = f_z(i);
        }
        const ColVec<NI1, T> b = bounds(xa, xa_dev, y_t, u_t); // the terminal set's target about the point

        // The default WarmStartActiveSetSolver caches chol(H) across ticks and
        // seeds each solve with the previous active set; the artifacts' QP
        // matrices are constant by construction, so its cache contract holds.
        const auto qp = detail::solve_tick_qp(qp_solver_, art.H, f, art.A_con, b, art.max_qp_iterations);
        last_status_ = qp.status;
        last_iterations_ = qp.iterations;
        last_slack_ = qp.x(NZ);
        last_cost_ = qp.objective;

        bool take = qp.status == design::QPStatus::Success;
        if (!take && (qp.status == design::QPStatus::MaxIterations || qp.status == design::QPStatus::Degenerate)) {
            take = !hard_output_or_terminal() || qp_primal_feasible(qp.x, b);
        }
        ColVec<NU, T> du{};
        if (take) {
            for (size_t j = 0; j < NU; ++j) {
                du(j) = qp.x(j) * art.scale_u(j); // back to physical units
            }
        }

        // Safety clamp: guarantees box feasibility of the applied command. The plan is the total
        // input; a feedforward recorded with it is added outside the law, so the command is the
        // law's share.
        if constexpr (NDU > 0) {
            du = move_.saturate(du); // the rate over the design's Ts, formed with the limits
        }
        return ColVec<NU, T>(art.constraints.limits.input.saturate(applied_.applied + du) - applied_.feedforward);
    }

    /**
     * @brief An absolute input @p u (the held input, an input target, a regulator's u_ref) less the
     *        operating point's u_op, formed before the target's input meets it (detail::formed):
     *        the QP's input about one, @p u itself (no copy) without.
     */
    [[nodiscard]] constexpr decltype(auto) less_point_u(const ColVec<NU, T>& u) const {
        if constexpr (OP) {
            return detail::formed(detail::minus_column(u, point_.u));
        } else {
            return (u);
        }
    }

    /**
     * @brief Entry @p j of the input target set for move @p jm, as the QP reads it: about an
     *        operating point less u_op, the difference formed before the target's input meets it
     *        (less_point_u); the entry itself without a point.
     */
    [[nodiscard]] constexpr T set_target(size_t jm, size_t j) const {
        if constexpr (OP) {
            return less_point_u(u_target_[jm])(j);
        } else {
            return u_target_[jm](j);
        }
    }

    /** @brief The target's input @p u_t as input_target() reports it: u_op added about an operating point, @p u_t itself (no copy) without. */
    [[nodiscard]] constexpr decltype(auto) input_target_of(const ColVec<NU, T>& u_t) const {
        if constexpr (OP) {
            return detail::plus_column(u_t, point_.u);
        } else {
            return (u_t);
        }
    }

    /** @brief The QP's input @p v on input @p j as input_target() reports it: u_op added about an operating point, @p v itself without. */
    [[nodiscard]] constexpr T point_plus_u(T v, size_t j) const {
        if constexpr (OP) {
            return v + point_.u(j);
        } else {
            static_cast<void>(j);
            return v;
        }
    }

    /**
     * @brief The QP's gradient on the moves, f = F_x·x̃0_dev − F_r·r'_dev − F_ut·u'_t,dev, from the
     *        target's output @p y_t and input @p u_t
     *
     * Scaled deviations: the reference at every prediction step from the target's output, the
     * input target at every move from u_t. The target is an equilibrium of the prediction model,
     * so its own free response contributes nothing and this f is the absolute form's in exact
     * arithmetic, without its difference of two large terms in float.
     *
     * A held reference (@p r a ColVec<NREF>) is the same at every step, so its term is folded
     * where the law is built. With every output held, r'_dev repeats (r − y_t)/s_y at each of the
     * NP steps, and F_r·r'_dev is F_r,held·(r − y_t)/s_y, F_r,held the sum of F_r's NP blocks of
     * columns: one NZ × NY product for the NZ × NP·NY one. With fewer held, or none, each step's
     * reference is the target's output for r there, y_t itself: r'_dev is 0, and so is the input
     * target's deviation while Ru follows the target, so neither product is formed. A Preview
     * forms both.
     */
    template<typename Ref>
    [[nodiscard]] constexpr ColVec<NZ, T> gradient(const Ref& r, const ColVec<NXA, T>& xa_dev, const ColVec<NY, T>& y_t, const ColVec<NU, T>& u_t) {
        constexpr bool kHeld = !damp::is_same_v<Ref, Preview>;
        ColVec<NZ, T>  f_z = art.F_x * xa_dev;
        if constexpr (kHeld && NH > 0 && NH == NY) {
            ColVec<NY, T> r_dev{detail::unfilled};
            for (size_t i = 0; i < NY; ++i) {
                r_dev(i) = (r(i) - y_t(i)) * inv_scale_y_(i);
            }
            f_z = f_z - (F_r_held_ * r_dev);
        } else if constexpr (!kHeld && NH > 0) {
            ColVec<NYS, T> r_dev{detail::unfilled};
            for (size_t kb = 0; kb < NP; ++kb) {
                if constexpr (NH == NY) {
                    for (size_t i = 0; i < NY; ++i) {
                        r_dev((kb * NY) + i) = (r[kb](i) - y_t(i)) * inv_scale_y_(i);
                    }
                } else {
                    //! The target's output for r[kb]: y_t moved by C·Nₓ·(r[kb] − r[0]), the held outputs at r[kb], the others where it puts them
                    const ColVec<NY, T> dy = y_r_ * ColVec<NREF, T>(r[kb] - r[0]);
                    for (size_t i = 0; i < NY; ++i) {
                        r_dev((kb * NY) + i) = dy(i) * inv_scale_y_(i);
                    }
                }
            }
            f_z = f_z - (art.F_r * r_dev);
        } else {
            static_cast<void>(r); // a regulator, or fewer outputs held than read: each step's reference is y_t
            static_cast<void>(y_t);
        }
        //! Ru's anchor at each move: the target's input for r there (u_t moved by Nᵤ·(r[jm] − r[0])), or the input target set
        if (follow_target_ && (kHeld || NREF == 0)) {
            for (size_t jm = 0; jm < NC; ++jm) {
                u_target_[jm] = input_target_of(u_t); // the target's input at every move: no deviation to weigh
            }
            return f_z;
        }
        ColVec<NZ, T> ut_dev{detail::unfilled};
        for (size_t jm = 0; jm < NC; ++jm) {
            for (size_t j = 0; j < NU; ++j) {
                if (follow_target_) {
                    T du{0};
                    if constexpr (!kHeld && NREF > 0) {
                        for (size_t c = 0; c < NREF; ++c) {
                            du += target_.target_r(NXE + j, c) * (r[jm](c) - r[0](c));
                        }
                    }
                    u_target_[jm](j) = point_plus_u(u_t(j) + du, j);
                    ut_dev((jm * NU) + j) = du * inv_scale_u_(j);
                } else {
                    ut_dev((jm * NU) + j) = (set_target(jm, j) - u_t(j)) * inv_scale_u_(j);
                }
            }
        }
        return ColVec<NZ, T>(f_z - (art.F_ut * ut_dev));
    }

    /**
     * @brief The QP's bounds b = b_bound + B_map·x̃0, each pair of rows formed once
     *
     * design::mpc writes every limit as a pair of rows, its lower row the negation of its upper in
     * A_con (but for the slack's column) and in B_map: the output and state rows' state term is
     * formed once for both, and the input rows' is ∓u'_prev, B_map's ±1 there, read directly. The
     * move rows and the slack's row have no state term. The terminal set's rows read @p xa_dev
     * and the target's output @p y_t and input @p u_t; the others read @p xa. About an operating
     * point every one is the deviation from it: the QP's rows are the limits less the point.
     */
    [[nodiscard]] constexpr ColVec<NI1, T> bounds(const ColVec<NXA, T>& xa, const ColVec<NXA, T>& xa_dev, const ColVec<NY, T>& y_t, const ColVec<NU, T>& u_t) const {
        using R = MpcRows<NU, NP, NC, NYC, NXC, NDU>;
        ColVec<NI1, T> b{detail::unfilled};
        for (size_t i = 0; i < R::u_hi; ++i) {
            b(i) = shifted_bound(art.b_bound(i), T{0}); // Δu: no state term
        }
        for (size_t m = 0; m < NC; ++m) {
            for (size_t j = 0; j < NU; ++j) {
                const size_t hi = R::u_hi + (m * NU) + j;
                const size_t lo = R::u_lo + (m * NU) + j;
                b(hi) = shifted_bound(art.b_bound(hi), -xa(NXM + j)); // u ≤ upper: Σ Δu ≤ upper − u'_prev
                b(lo) = shifted_bound(art.b_bound(lo), xa(NXM + j));
            }
        }
        pair_bounds<R::y_hi, NP * NYC>(b, xa);
        pair_bounds<R::x_hi, NP * NXC>(b, xa);
        constexpr size_t r_term = Artifacts::NI_box;
        for (size_t row = r_term; row < r_term + NT_max; ++row) {
            T sh{0};
            for (size_t c = 0; c < NXA; ++c) {
                sh += art.B_map(row, c) * xa_dev(c);
            }
            b(row) = shifted_bound(art.b_bound(row), sh);
        }
        b(Artifacts::NI) = art.b_bound(Artifacts::NI); // ε ≥ 0
        if constexpr (NT_max > 0) {
            //! Terminal rows are G·z_N + G_target·q ≤ h: the target q = [y_t; u_t] moves each offset.
            ColVec<NY + NU, T> q{};
            for (size_t i = 0; i < NY; ++i) {
                q(i) = y_t(i);
            }
            for (size_t j = 0; j < NU; ++j) {
                q(NY + j) = u_t(j);
            }
            const ColVec<NT_max, T> tq = art.G_terminal_target * q;
            for (size_t row = 0; row < art.n_terminal; ++row) {
                b(r_term + row) -= tq(row);
            }
        } else {
            static_cast<void>(y_t);
            static_cast<void>(u_t);
        }
        return b;
    }

    /** @brief The @p count pairs of rows from @p first (upper) and first + count (lower): the upper row's state term B_map·x̃0 once, its negation the lower's. */
    template<size_t first, size_t count>
    constexpr void pair_bounds(ColVec<NI1, T>& b, const ColVec<NXA, T>& xa) const {
        for (size_t i = 0; i < count; ++i) {
            const size_t hi = first + i;
            const size_t lo = first + count + i;
            T            sh{0};
            for (size_t c = 0; c < NXA; ++c) {
                sh += art.B_map(hi, c) * xa(c);
            }
            b(hi) = shifted_bound(art.b_bound(hi), sh);
            b(lo) = shifted_bound(art.b_bound(lo), -sh);
        }
    }

    /** @brief A row's bound moved by the state term @p sh, or the unbounded sentinel for a row its limit leaves out. */
    [[nodiscard]] static constexpr T shifted_bound(T bound, T sh) {
        constexpr T sentinel = design::unbounded_bound<T>();
        return (bound >= sentinel / T{4}) ? sentinel : bound + sh;
    }

    [[nodiscard]] constexpr bool hard_output_or_terminal() const {
        if (art.n_terminal > 0) {
            return true;
        }
        for (size_t i = 0; i < NYC; ++i) {
            if (art.constraints.y_lower_ecr(i) == T{0} || art.constraints.y_upper_ecr(i) == T{0}) {
                return true;
            }
        }
        for (size_t i = 0; i < NXC; ++i) {
            if (art.constraints.x_lower_ecr(i) == T{0} || art.constraints.x_upper_ecr(i) == T{0}) {
                return true;
            }
        }
        return false;
    }

    /** @brief True when A_con z ≤ b on every enabled (non-sentinel) row. */
    [[nodiscard]] constexpr bool qp_primal_feasible(const ColVec<Artifacts::NZ1, T>& z, const ColVec<Artifacts::NI1, T>& b) const {
        constexpr T skip = design::unbounded_bound<T>() / T{4};
        constexpr T c = T{32};
        const T     e = eps<T>();
        for (size_t i = 0; i < Artifacts::NI1; ++i) {
            if (!(b(i) < skip)) {
                continue;
            }
            T az = T{0};
            T s = damp::abs(b(i));
            for (size_t j = 0; j < Artifacts::NZ1; ++j) {
                const T term = art.A_con(i, j) * z(j);
                az += term;
                s += damp::abs(term);
            }
            if (az > b(i) + (c * e * s)) {
                return false;
            }
        }
        return true;
    }

    [[no_unique_address]] DisturbanceLim disturbance_lim_{}; ///< Limits on the disturbance estimate d̂, in d's units: update clamps it, as an LQG's (NDE > 0; default unbounded)
    [[no_unique_address]] Point          point_{};           ///< The operating point the QP's deviations are about (a design that took one): members, as the QP's data are
    Artifacts                            art{};
    [[no_unique_address]] InputMove      move_{}; ///< The fallback clamp's box on Δu: the limits' rate times T_s, formed where they are set (NDU > 0)
    Solver                               qp_solver_{};
    [[no_unique_address]] MeasuredState  x_{};                 ///< The last measured state (no storage with an estimator)
    [[no_unique_address]] Target         target_{};            ///< The maps to the steady-state target (none for a regulator without a disturbance)
    [[no_unique_address]] HeldMap        y_r_{};               ///< The target's outputs per unit reference (0 < NH < NY)
    ColVec<NU, T>                        inv_scale_u_{};       ///< 1/s_u: the inputs into the QP's scaled units, formed where the law is built
    [[no_unique_address]] InvScaleY      inv_scale_y_{};       ///< 1/s_y: the references into the QP's scaled units (NH > 0)
    [[no_unique_address]] HeldGradient   F_r_held_{};          ///< F_r's NP blocks of columns summed: a held reference's gradient term (NH = NY)
    [[no_unique_address]] HeldMeasured   measured_{};          ///< The measured disturbance the last control took, for the filter's next predict (with a filter and ND > 0)
    detail::AppliedRecord<NU, T>         applied_{};           ///< The held input (the base of Δu)
    InputPreview                         u_target_{};          ///< The input target of each move: the target's input the last control used, or the one set
    bool                                 follow_target_{true}; ///< Whether Ru pulls toward the target's input (no set_input_target since clear_input_target)
    design::QPStatus                     last_status_{design::QPStatus::Success};
    size_t                               last_iterations_{0};
    T                                    last_slack_{0};
    T                                    last_cost_{0};
};

} // namespace detail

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
 * so Rdu and, with an InputRateLimits, the Δu box shape the moves away from it. No QP is solved
 * while tracking, and the solver's warm start is left as the last solve left it.
 *
 * @code
 * static constinit MPC law{kRes.as<float>()}; // design::mpc<NP, NC>(plant, w, TrackedOutputs{})
 * law.update(x);                              // the state, or the outputs y with a filter
 * u = law.control(r);
 * @endcode
 *
 * Spelled out, its default Solver is sized for a QP with the u rows alone (NC·NU + 1 decision
 * variables, 2·NC·NU + 1 rows): a design with an InputRateLimits, an OutputLimits, a StateLimits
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
