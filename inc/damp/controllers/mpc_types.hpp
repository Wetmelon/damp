// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file mpc_types.hpp
 * @brief The types of an MPC design: what it is given (MPCCost, OutputLimits, and the terminal
 *        options DareCost, TerminalCost and InvariantSet), the limits its law takes at run time
 *        (MPCLimits), and what it hands its runtime (MPCArtifacts, MPCResult)
 *
 * The design is design::mpc and the runtime MPC (mpc.hpp), over detail/mpc_design.hpp and
 * detail/mpc_core.hpp. The QP's box rows, which the design writes and the runtime's set_limits
 * rewrites, follow MPCArtifacts here.
 */

#include "damp/backend.hpp"
#include "damp/controllers/law.hpp"
#include "damp/controllers/state_feedback_types.hpp"
#include "damp/design/detail/config.hpp"
#include "damp/design/options.hpp"
#include "damp/design/qp_types.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/matrix/block.hpp"
#include "damp/matrix/decomposition.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/systems/detail/law_block.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/toolbox/bounds.hpp"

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
 * filled_vector and scale_from_range (the sentinel and scaling machinery) live in design/qp_types.hpp's
 * detail, and convert_bounds and scaled_bound, which the runtimes call too, in damp::detail there;
 * copy_listed and indices_valid in design/options.hpp's detail.
 */
namespace detail {

using ::damp::detail::MPCTerminal;

} // namespace detail

/**
 * @struct MPCCost
 * @brief Weighs an MPC's output error, each move and the input's distance from its target, and
 *        prices the soft limits' slack.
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
 * The weights are on the signals in their own units, Qy per unit of y squared and RΔu and Ru per
 * unit of u squared, whatever the limits: while no limit binds, the law is the same with one and
 * without. A weight on a signal as a fraction of its range s is divided by s².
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
    T    ecr_weight{static_cast<T>(1.0e5)}; ///< The penalty ρ on the squared slack of the soft output and state limits, a violation v of one costing ρ·(v/ECR)², v in the signal's units: finite and positive (bad_weights otherwise); the same from a continuous plant, not rescaled (default 10⁵)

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

/**
 * @struct OutputLimits
 * @brief Bounds the listed outputs over the whole prediction horizon, soft by default.
 *
 * lower and upper bound the NYC outputs listed in outputs over the whole prediction horizon, and
 * the QP carries rows for those alone. The indices are the plant's outputs, the rows of C the QP
 * predicts and Qy weights, as a TrackedOutputs' and a disturbance model's are.
 * `OutputLimits{.outputs = {1, 2}, .lower = {-0.4, -0.26}, .upper = {0.4, 0.26}}` bounds outputs 1
 * and 2 and leaves the others free; outputs is an array, so the limits take NYC from its list, and
 * an end left out is unbounded. It lists one output
 * at least: OutputLimits<0> does not compile, and a design with no bounded output leaves it out.
 *
 * Soft by default (ECR coefficient 1): lower_ecr(i) is the softness of the lower(i) rows and
 * upper_ecr(i) that of the upper(i) rows. Set one to 0 to make that side hard. A larger ECR
 * relaxes that bound more readily relative to the others. One slack ε, its penalty
 * MPCCost::ecr_weight, relaxes every soft row, so an over-tight limit degrades the plan instead
 * of making the QP infeasible. A row gives by ECR·ε in the output's own units. Where outputs of
 * very different sizes share the slack (a speed in rpm beside an angle in rad), give the larger one
 * an ECR about its range over the other's: in single precision a row whose ECR over its range is
 * below about 10⁻⁴ of the largest one's hardly reaches the slack and can end a solve Infeasible or
 * Degenerate.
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
 * @brief Ends the MPC's horizon with the cost-to-go of its own Δu stage cost, from a DARE (the
 *        default).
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
 * @brief Ends the MPC's horizon with the plain finite-horizon cost, the last step's output weighed
 *        by Qy and nothing past it.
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
 * @brief Ends the MPC's horizon with the DARE terminal cost and its terminal law's maximal
 *        invariant set as hard rows, in room for NT_max of them.
 *
 * DareCost's cost, and the set of its terminal law Δu′ = −K·z, augmented with the constant target
 * (MPC for tracking), as hard rows on the last state's z: one set valid for every target that
 * keeps target_margin of each half-range clear of its bounds (the ActuatorLimits and the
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
 * The set's rows are hard and the target is the steady state of y_ref[0], so the QP is feasible only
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
 * @tparam NDU Inputs with a move limit: NU with an ActuatorRateLimits among the design's options (0: none, actuator_rate empty)
 */
template<size_t NU, size_t NXC = 0, size_t NYC = 0, typename T = double, size_t ND = 0, size_t NDU = 0>
struct MPCLimits {
    Bounds<NU, T>  actuator{};      ///< Bounds on the command (ActuatorLimits)
    Bounds<NDU, T> actuator_rate{}; ///< Bounds on u's rate, per second: Δu within them times Ts (ActuatorRateLimits; NDU > 0)
    Bounds<NYC, T> output{};        ///< Bounds on the outputs the design's OutputLimits lists
    Bounds<NXC, T> state{};         ///< Bounds on the states the design's StateLimits lists
    Bounds<ND, T>  disturbance{};   ///< Limits on the disturbance estimate d̂, in d's units (ND > 0)

    /** @brief The limits in another scalar (an unbounded end stays one). */
    template<typename U>
    [[nodiscard]] constexpr MPCLimits<NU, NXC, NYC, U, ND, NDU> as() const {
        return detail::convert<T, U>(*this);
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
        return detail::convert<T, U>(*this);
    }
};

} // namespace detail

/**
 * @struct MPCArtifacts
 * @brief Condensed-QP data produced by mpc() (MPCResult::mpc), consumed by damp::MPC
 *
 * Holds the dense QP in [Z; ε] (move increments, then the soft rows' slack, ε there only with an
 * OutputLimits or a StateLimits):
 * Hessian H, gradient maps (f = F_x·x̃0 − F_r·y'_r − F_ut·u'_t with
 * x̃0 = [x; u'_prev; d], y'_r the reference on the outputs at each step and u'_t the input
 * target at each move), the stacked two-sided constraint rows A_con with their
 * state-dependent bounds (both ends b_bound + B_map·x̃0, one row per limit), the per-channel scale
 * factors, and the physical clamping limits. Primes denote internally scaled
 * quantities. Use .as<float>() for embedded deployment (bound sentinels
 * convert safely).
 *
 * @tparam NX       States of the prediction model
 * @tparam NY       Outputs the QP predicts and weighs: every row of the plant's C
 * @tparam ND       Disturbance channels: the estimated disturbances, then the measured ones
 * @tparam NXC      States with bounds (the design's StateLimits; 0: none)
 * @tparam NYC      Outputs with bounds (the design's OutputLimits; 0: none)
 * @tparam NDU      Inputs with move bounds (the design's ActuatorRateLimits: NU; 0: none, no Δu rows)
 * @tparam NUC      Inputs with bounds (NU: a design's; 0: none, no u rows, what a `constexpr`
 *                  design without an ActuatorLimits deploys as Law<kRes, T> on)
 */
template<size_t NX, size_t NU, size_t NY, size_t NP, size_t NC, size_t ND = 0, typename T = double, size_t NT_max = 0, size_t NXC = 0, size_t NYC = 0, size_t NDU = 0, size_t NUC = NU>
struct [[nodiscard]] MPCArtifacts {
    /** @brief The artifacts in another scalar: as<U>()'s type. */
    template<typename U>
    using as_t = MPCArtifacts<NX, NU, NY, NP, NC, ND, U, NT_max, NXC, NYC, NDU, NUC>;

    static_assert(NUC == 0 || NUC == NU, "An ActuatorLimits bounds every input, an end left out unbounded: the plant's NU, or none.");
    static_assert(NDU == 0 || NDU == NU, "A move limit bounds every input: an ActuatorRateLimits on the plant's NU.");
    using scalar = T;                                        ///< The scalar of its matrices
    static constexpr size_t nx = NX;                         ///< States of the prediction model
    static constexpr size_t nu = NU;                         ///< Inputs
    static constexpr size_t ny = NY;                         ///< Outputs the QP predicts and weighs
    static constexpr size_t np = NP;                         ///< Prediction horizon
    static constexpr size_t nc = NC;                         ///< Control horizon
    static constexpr size_t nd = ND;                         ///< Disturbance channels: the estimated ones, then the measured ones
    static constexpr size_t nt_max = NT_max;                 ///< Terminal-set rows it has room for
    static constexpr size_t nxc = NXC;                       ///< Bounded states
    static constexpr size_t nyc = NYC;                       ///< Bounded outputs
    static constexpr size_t ndu = NDU;                       ///< Inputs with a move limit
    static constexpr size_t NXA = NX + NU + ND;              ///< Augmented state size [x; u'_prev; d]
    static constexpr size_t NYS = NP * NY;                   ///< Stacked outputs over the prediction horizon (the reference)
    static constexpr size_t NYCS = NP * NYC;                 ///< Stacked bounded outputs over the prediction horizon
    static constexpr size_t NXS = NP * NXC;                  ///< Stacked bounded states over the prediction horizon
    static constexpr size_t NZ = NC * NU;                    ///< Move-increment decision variables
    static constexpr size_t NZR = NC * NDU;                  ///< Bounded moves over the control horizon (0 without an ActuatorRateLimits)
    static constexpr size_t NZU = NC * NUC;                  ///< Bounded inputs over the control horizon
    static constexpr size_t NS = (NYC + NXC > 0) ? 1 : 0;    ///< Slack ε of the soft rows: one with an OutputLimits or a StateLimits, none without
    static constexpr size_t NZ1 = NZ + NS;                   ///< QP decision size (moves, then the slack ε)
    static constexpr size_t NI_box = NZR + NZU + NYCS + NXS; ///< Two-sided rows before the terminal block: Δu (with an ActuatorRateLimits), u, the bounded y, x
    static constexpr size_t NI = NI_box + NT_max;            ///< The limits' rows (+ terminal capacity)
    static constexpr size_t NI1 = NI + NS;                   ///< QP constraint rows, each two-sided (+ ε ≥ 0 with the slack)
    static constexpr size_t NIX = NYCS + NXS + NT_max;       ///< Rows whose bounds read the state through B_map: the bounded y and x, the terminal block

    Matrix<NZ1, NZ1, T>                             H{};                                      ///< QP Hessian (positive definite)
    Matrix<NZ, NXA, T>                              F_x{};                                    ///< Gradient state map
    Matrix<NZ, NYS, T>                              F_r{};                                    ///< Gradient reference map, one scaled reference per prediction step (preview)
    Matrix<NZ, NZ, T>                               F_ut{};                                   ///< Gradient input-target map, one scaled target per move
    TwoSidedRows<NZ1, NI1, T>                       A_con{};                                  ///< Constraint rows on [Z;ε], each limit one two-sided row with a softness per side
    Bounds<NI1, T>                                  b_bound{};                                ///< Constant term of the rows' bounds (an unbounded end a sentinel)
    Matrix<NIX, NXA, T>                             B_map{};                                  ///< State term of both bounds, B_map·x̃0, on the last NIX limit rows; the u rows' is −u'_prev and the Δu rows have none
    Matrix<NY, NX, T>                               C{};                                      ///< Output map of the prediction model (the target's output)
    Matrix<NY, ND, T>                               Cd{};                                     ///< The disturbance channels into the outputs (C_{d,z}; zero for measured ones)
    ColVec<NU, T>                                   scale_u{};                                ///< Input scale factors
    ColVec<NY, T>                                   scale_y{};                                ///< Output scale factors (1 on an output the OutputLimits does not list)
    ColVec<NXC, T>                                  scale_x{};                                ///< Scale factors of the bounded states
    T                                               scale_slack{1};                           ///< The slack's scale factor: ε is this times the QP's
    detail::MPCConstraintSet<NUC, NXC, NYC, T, NDU> constraints{};                            ///< The limits in force: the design's, or the last set_limits (the runtime's clamp)
    size_t                                          max_qp_iterations{};                      ///< Per-tick QP iteration budget
    Matrix<NX + NU, NX + NU, T>                     P{};                                      ///< Terminal cost on z = [x − x_t; u′_prev − u′_t] (zero with a TerminalCost)
    Matrix<NU, NX + NU, T>                          K_terminal{};                             ///< Terminal move law Δu′ = −K·z (zero with a TerminalCost)
    Matrix<NT_max, NX + NU, T>                      G_terminal{};                             ///< Terminal-set rows on z; first n_terminal used
    Matrix<NT_max, NY + NU, T>                      G_terminal_target{};                      ///< Their target terms: G·z + G_target·[y_t; u_t] ≤ h
    ColVec<NT_max, T>                               h_terminal{};                             ///< Terminal-set offsets
    size_t                                          n_terminal{0};                            ///< Live terminal-set rows
    detail::MPCTerminal                             terminal{detail::MPCTerminal::dare_cost}; ///< The terminal option it was given (internal: the DARE cost, InvariantSet or TerminalCost)
    DesignStatus                                    status{DesignStatus::not_converged};      ///< ok, or why the design failed
    bool                                            success{false};                           ///< status == DesignStatus::ok
    T                                               Ts{0};                                    ///< Sample time of the law [s]

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The artifacts in another scalar; refused (singular) when H does not factor in it. */
    template<typename U>
    [[nodiscard]] constexpr as_t<U> as() const {
        static_assert(detail::member_count<MPCArtifacts> == 25, "MPCArtifacts: a member added here needs a line in as<U>()");
        as_t<U> out{
            .H = H.template as<U>(),
            .F_x = F_x.template as<U>(),
            .F_r = F_r.template as<U>(),
            .F_ut = F_ut.template as<U>(),
            .A_con = A_con.template as<U>(),
            .b_bound = b_bound.template as<U>(),
            .B_map = B_map.template as<U>(),
            .C = C.template as<U>(),
            .Cd = Cd.template as<U>(),
            .scale_u = ColVec<NU, U>{scale_u.template as<U>()},
            .scale_y = ColVec<NY, U>{scale_y.template as<U>()},
            .scale_x = ColVec<NXC, U>{scale_x.template as<U>()},
            .scale_slack = static_cast<U>(scale_slack),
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

} // namespace design

namespace detail {

/**
 * @brief The first row of each block of the QP's box rows, two-sided: Δu (with an
 *        ActuatorRateLimits, NDU > 0; none without), then u over the control horizon, the bounded
 *        outputs and states over the prediction horizon. @p NUC is the inputs with u rows
 *        (MPCArtifacts).
 */
template<size_t NUC, size_t NP, size_t NC, size_t NYC, size_t NXC, size_t NDU>
struct MpcRows {
    static constexpr size_t du = 0;                    ///< Δu
    static constexpr size_t u = NC * NDU;              ///< u
    static constexpr size_t y = u + (NC * NUC);        ///< The bounded outputs: B_map's first row
    static constexpr size_t x = y + (NP * NYC);        ///< The bounded states
    static constexpr size_t terminal = x + (NP * NXC); ///< The terminal set's rows (NI_box)
};

/**
 * @brief Write the box rows of the QP's bounds from @p lim with the design's scales: Δu (with
 *        an ActuatorRateLimits, its rate per second times the design's Ts, move_bound)
 *        and u over the control horizon, the bounded outputs and states over the prediction horizon.
 *
 * Each distinct bound is scaled once, one division, and written to every row it bounds: a limit
 * on an input holds at each of the NC moves, one on an output or a state at each of the NP steps.
 */
template<size_t NX, size_t NU, size_t NY, size_t NP, size_t NC, size_t ND, typename T, size_t NT_max, size_t NXC, size_t NYC, size_t NDU, size_t NUC, size_t NDE>
constexpr void mpc_box_bounds(design::MPCArtifacts<NX, NU, NY, NP, NC, ND, T, NT_max, NXC, NYC, NDU, NUC>& art, const design::MPCLimits<NU, NXC, NYC, T, NDE, NDU>& lim) {
    using R = MpcRows<NUC, NP, NC, NYC, NXC, NDU>;
    for (size_t j = 0; j < NU; ++j) {
        const T su = art.scale_u(j);
        if constexpr (NDU > 0) {
            const T hi = scaled_bound(move_bound(lim.actuator_rate.upper(j), art.Ts), su);
            const T lo = scaled_bound(move_bound(lim.actuator_rate.lower(j), art.Ts), su);
            for (size_t i = 0; i < NC; ++i) {
                art.b_bound.upper(R::du + (i * NU) + j) = hi;
                art.b_bound.lower(R::du + (i * NU) + j) = lo;
            }
        }
        if constexpr (NUC > 0) {
            const T hi = scaled_bound(lim.actuator.upper(j), su);
            const T lo = scaled_bound(lim.actuator.lower(j), su);
            for (size_t i = 0; i < NC; ++i) {
                art.b_bound.upper(R::u + (i * NU) + j) = hi;
                art.b_bound.lower(R::u + (i * NU) + j) = lo;
            }
        }
    }
    for (size_t j = 0; j < NYC; ++j) {
        const T sy = art.scale_y(art.constraints.y_outputs[j]);
        const T hi = scaled_bound(lim.output.upper(j), sy);
        const T lo = scaled_bound(lim.output.lower(j), sy);
        for (size_t kb = 0; kb < NP; ++kb) {
            art.b_bound.upper(R::y + (kb * NYC) + j) = hi;
            art.b_bound.lower(R::y + (kb * NYC) + j) = lo;
        }
    }
    for (size_t j = 0; j < NXC; ++j) {
        const T sx = art.scale_x(j);
        const T hi = scaled_bound(lim.state.upper(j), sx);
        const T lo = scaled_bound(lim.state.lower(j), sx);
        for (size_t kb = 0; kb < NP; ++kb) {
            art.b_bound.upper(R::x + (kb * NXC) + j) = hi;
            art.b_bound.lower(R::x + (kb * NXC) + j) = lo;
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
    return {bounds_less(lim.actuator, u_op), lim.actuator_rate, bounds_less(lim.output, y_listed), bounds_less(lim.state, x_listed), lim.disturbance};
}

} // namespace detail

namespace design {

/** @brief The QP's box rows under the designs' own detail: design::mpc writes them as the runtime's set_limits does. */
namespace detail {

using ::damp::detail::mpc_box_bounds;
using ::damp::detail::mpc_limits_about;
using ::damp::detail::MpcRows;

/**
 * @brief The first move's gain while no row of the QP is active, scaled: Δu′₀ = −K·z on
 *        z = [x − x_t; u′_prev − u′_t], K the first NU rows of H_z⁻¹·F_x on z's columns; nullopt
 *        when H_z does not factor
 *
 * With no row active the QP's minimizer is linear in its data, Z* = −H_z⁻¹·f, f the gradient the
 * runtime builds about the steady-state target (x_t, u_t): the state and the held input as their
 * deviation from it, the disturbance channels at the target's own (zero), the reference and the
 * input target at each step as their deviation from the target's (zero for a held y_ref and Ru's
 * default anchor). The first move is then −K·z alone. H_z is factored once, for the NU columns of
 * H_z⁻¹ the first move reads: H being symmetric, K = (H_z⁻¹·E)ᵀ·F_x with E the first NU columns
 * of I. The slack's row of H is decoupled, a positive ρ_ε, so this is the whole Hessian's test.
 */
template<size_t NX, size_t NU, size_t NY, size_t NP, size_t NC, size_t ND, typename T, size_t NT_max, size_t NXC, size_t NYC, size_t NDU, size_t NUC>
[[nodiscard]] constexpr damp::optional<Matrix<NU, NX + NU, T>> mpc_first_move_gain(const MPCArtifacts<NX, NU, NY, NP, NC, ND, T, NT_max, NXC, NYC, NDU, NUC>& art) {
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
 * @tparam NH        Outputs the target holds at y_ref, as a TrackedOutputs or the disturbance model lists
 *                   them, NY when it lists none (y_ref then the QP's reference on each output); 0: a
 *                   regulator, which takes no y_ref
 * @tparam NYP       The operating point's outputs, the plant's NY, for a design about one (0: none)
 *
 * About an operating point (a linearization as the plant, or an OperatingPoint option) the QP, the
 * filter and the target are the deviation model's, and the law works in absolute units: the QP's
 * rows are the limits less the point, while limits, the target (its offset) and the filter's
 * readings and estimate are absolute. operating_point holds the point and reference_map y_ref's held
 * outputs, which the runtime's set_operating_point reads.
 */
template<typename Law, typename Estimator, typename Target, size_t NID = 0, size_t NH = 0, size_t NYP = 0>
struct [[nodiscard]] MPCResult {
    using T = Law::scalar;                                                                                             ///< The scalar
    static constexpr size_t ND = detail::estimator_traits<detail::runtime_estimator_t<Estimator, T>>::ND;              ///< Disturbance states the filter estimates (0: none)
    static constexpr bool   kPoint = NYP > 0;                                                                          ///< The design runs about an operating point
    static constexpr size_t NXP = Law::nx - (NID * Law::nu);                                                           ///< The plant's states: the law's model before its input delay states
    static constexpr bool   kEstimated = detail::estimator_traits<detail::runtime_estimator_t<Estimator, T>>::present; ///< A filter estimates the state
    static constexpr size_t kReferences = NH;                                                                          ///< The references y_ref: the held outputs (0: a regulator)
    using Limits = MPCLimits<Law::nu, Law::nxc, Law::nyc, T, ND, Law::ndu>;                                            ///< What limits holds, and the runtime's limits() returns
    using Point = detail::maybe<kPoint, OperatingPoint<NXP, Law::nu, NYP, T>, detail::OffSlot::mpc_point>;
    using PointMap = detail::maybe<kPoint && (NH > 0), Matrix<NH, NYP, T>, detail::OffSlot::mpc_point_map>;

    Law                             mpc{};                               ///< The condensed Δu QP on the law's model (MPCArtifacts), its rows built for the limits (less the operating point about one)
    [[no_unique_address]] Estimator observer{};                          ///< The filter, design::observer's result of the spec's kind (nothing on the measured state)
    Target                          target{};                            ///< The steady-state target's maps from the reference y_ref and the disturbance d to (x_t, u_t), absolute about an operating point (its offset; the runtime takes the target's move from the point, and reads the maps alone)
    Limits                          limits{};                            ///< The limits the law starts with, its limits(): input, actuator_rate, output, state and disturbance, in physical units (unbounded on a refused design)
    bool                            success{false};                      ///< Whether the design succeeded: status == DesignStatus::ok
    DesignStatus                    status{DesignStatus::not_converged}; ///< ok, or why the design failed
    [[no_unique_address]] Point     operating_point{};                   ///< The point the model was linearized about (NYP > 0): the law works in absolute units about it
    [[no_unique_address]] PointMap  reference_map{};                     ///< y_ref's map of y: the outputs the target holds (NYP > 0 and NH > 0), which moves the target's offset with the point

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The design in another scalar; refused when the QP's Hessian does not factor in it. */
    template<typename U>
    [[nodiscard]] constexpr auto as() const {
        static_assert(detail::member_count<MPCResult> == 8, "MPCResult: a member added here needs a line in as<U>()");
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
     *        inputs [y_ref; d; x], output u
     *
     * While no row of the QP is active its minimizer is linear in its data, and the runtime poses
     * it about the steady-state target (x_t, u_t) of y_ref and d: with y_ref held over the horizon the
     * reference, the input target Ru pulls toward and the disturbance sit at the target's, so the
     * first move is the deviation's alone, @f$ \Delta u = -K_x (x - x_t) - K_u (u_{prev} - u_t) @f$
     * (K the first move's gain, design::detail::mpc_first_move_gain, in physical units). The target
     * is linear in y_ref and d, @f$ x_t = T_{x,r} y_{\mathrm{ref}} + T_{x,d} d @f$ and @f$ u_t = T_{u,r} y_{\mathrm{ref}} + T_{u,d} d @f$
     * (the maps the result holds in @c target, x_t on the law's model), and the runtime applies
     * @f$ u = u_{prev} + \Delta u @f$ and holds it as the next @f$ u_{prev} @f$:
     * @f[
     *   A_c = I - K_u,\quad
     *   B_c = [K_x T_{x,r} + K_u T_{u,r}\;\;\; K_x T_{x,d} + K_u T_{u,d}\;\;\; -K_x],\quad
     *   C_c = A_c,\quad D_c = B_c .
     * @f]
     * The terminal cost (the default, and an InvariantSet's) and Ru are posed about the target, and
     * its maps carry their pull toward it: the block is the runtime's law for every terminal option,
     * with or without Ru, and closed around the plant its DC gain holds the target's outputs at y_ref.
     *
     * The inputs are the tick's, in its order: y_ref on the NH outputs the target holds (none for a
     * regulator), d the disturbance channels [d̂; d], the estimate of a disturbance model's states
     * (the disturbance_estimate() of an MPC with a disturbance model) then a MeasuredDisturbance's
     * inputs (none without either), and x the state of the law's model the QP is solved from: the
     * plant's state with an InputDelay's delay states after it (on the measured state, the delayed
     * model's state), or the filter's estimate of it (state_estimate()). Close it around a plant
     * that reports [0; d; x] (y_ref and a measured d entering through the first rows) for the loop's
     * poles, margins and DC gain; through a filter, x and d̂ are the filter's (the observer's model
     * and gain, outside this block). The block is the law with no limit active, y_ref held (no
     * Preview), Ru toward the target's input (no set_input_target) and no planned trajectory
     * (x_ref, u_ref): its poles are those design::mpc certified. A failed design gives the zero
     * block. About an operating point it is the law in deviations from it: u − u_op from
     * [y_ref − y_op; d; x − x_op].
     *
     * @note Compare with MATLAB®'s ss(mpcobj): the controller while no constraint is active, here
     *       without its estimator.
     *
     * @return StateSpace with NU states (u_prev), NH + ND + NX inputs ([y_ref; d; x]: the held outputs'
     *         references, the disturbance channels, the law's model), NU outputs (u)
     */
    [[nodiscard]] constexpr StateSpace<Law::nu, NH + Law::nd + Law::nx, Law::nu, T> unconstrained_law() const {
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
            out.B.template block<NU, NH>(0, 0) = pulled(target.target_y_ref);
        }
        if constexpr (NDQ > 0) {
            out.B.template block<NU, NDQ>(0, NH) = pulled(target.target_d);
        }
        out.B.template block<NU, NXL>(0, NH + NDQ) = -Kx;
        out.C = out.A;
        out.D = out.B;
        return out;
    }

    /**
     * @brief The unconstrained law as a discrete state-space block from [y_ref; y] to u, what
     *        design::close_loop and the margins close on the plant
     *
     * The law of @ref unconstrained_law at a measured d of 0, exact while no constraint binds. On the
     * measured state y is the state x of the law's model, an InputDelay's delay states after the
     * plant's, and the block's state is u_prev. With a filter y is the plant's outputs, and the block
     * runs the filter as the tick does (predict with the last command, update, then the law): its state
     * is x̂(k|k) − M·y on the filter's model, then u_prev. A failed design is the zero system.
     *
     * @return StateSpace with NH references then what the law reads as inputs, and NU outputs (u)
     */
    [[nodiscard]] constexpr auto to_state_space() const {
        constexpr size_t  NXL = Law::nx;
        constexpr size_t  NU = Law::nu;
        const auto        law = unconstrained_law();
        Matrix<NU, NH, T> F{};
        if constexpr (NH > 0) {
            F = law.B.template block<NU, NH>(0, 0).to_matrix();
        }
        const Matrix<NU, NXL, T> Gx = law.B.template block<NU, NXL>(0, NH + Law::nd).to_matrix();
        if constexpr (!kEstimated) {
            StateSpace<NU, NH + NXL, NU, T> out{.A = law.A, .C = law.C, .Ts = law.Ts};
            if constexpr (NH > 0) {
                out.B.template block<NU, NH>(0, 0) = F;
            }
            out.B.template block<NU, NXL>(0, NH) = Gx;
            out.D = out.B;
            return out;
        } else {
            const auto        sys = detail::commanded_model<NU>(observer.sys);
            constexpr size_t  NF = damp::remove_cvref_t<decltype(sys.A)>::rows();
            constexpr size_t  NY = damp::remove_cvref_t<decltype(sys.C)>::rows();
            Matrix<NU, NF, T> G{}; // on [x; late readings; d̂]
            G.template block<NU, NXL>(0, 0) = Gx;
            if constexpr (ND > 0) {
                G.template block<NU, ND>(0, NF - ND) = law.B.template block<NU, ND>(0, NH).to_matrix();
            }
            return detail::estimator_law<NY>(detail::current_estimator(sys.A, sys.B, sys.C, sys.D, observer.M, law.Ts), G, F, law.A);
        }
    }
};

} // namespace design

namespace detail {

/**
 * @brief An MPC design without the QP's u rows, for the Law of a `constexpr` design that bounds no
 *        input (design_for). A design whose u limits bound anything is refused
 *        (DesignStatus::invalid_parameter): the rows would leave with the limit.
 */
template<
    size_t NX, size_t NU, size_t NY, size_t NP, size_t NC, size_t ND, typename T, size_t NT_max, size_t NXC, size_t NYC, size_t NDU, typename Estimator, typename Target, size_t NID,
    size_t NH, size_t NYP>
struct WithoutUnboundedRows<design::MPCResult<design::MPCArtifacts<NX, NU, NY, NP, NC, ND, T, NT_max, NXC, NYC, NDU, NU>, Estimator, Target, NID, NH, NYP>> {
    using Full = design::MPCArtifacts<NX, NU, NY, NP, NC, ND, T, NT_max, NXC, NYC, NDU, NU>;   ///< The design's QP
    using Rowless = design::MPCArtifacts<NX, NU, NY, NP, NC, ND, T, NT_max, NXC, NYC, NDU, 0>; ///< The same without its u rows
    using Design = design::MPCResult<Full, Estimator, Target, NID, NH, NYP>;                   ///< The design
    using Result = design::MPCResult<Rowless, Estimator, Target, NID, NH, NYP>;                ///< The design without the u rows

    /** @brief The design @p res without its u rows. */
    [[nodiscard]] static constexpr Result of(const Design& res) {
        static_assert(member_count<Design> == 8, "MPCResult: a member added here needs a line in WithoutUnboundedRows");
        const bool           bounded = bounds_anything(res.limits.actuator);
        const bool           ok = res.success && !bounded;
        design::DesignStatus status = (res.success && bounded) ? design::DesignStatus::invalid_parameter : res.status;
        Result               out{rows_of(res.mpc), res.observer, res.target, res.limits, ok, status, res.operating_point, res.reference_map};
        if (!ok && out.mpc.success) {
            out.mpc.success = false;
            out.mpc.status = status;
        }
        return out;
    }

private:
    /** @brief The QP @p art without its u rows. */
    [[nodiscard]] static constexpr Rowless rows_of(const Full& art) {
        static_assert(member_count<Full> == 25, "MPCArtifacts: a member added here needs a line in WithoutUnboundedRows");
        Rowless out{
            .H = art.H,
            .F_x = art.F_x,
            .F_r = art.F_r,
            .F_ut = art.F_ut,
            .B_map = art.B_map,
            .C = art.C,
            .Cd = art.Cd,
            .scale_u = art.scale_u,
            .scale_y = art.scale_y,
            .scale_x = art.scale_x,
            .scale_slack = art.scale_slack,
            .constraints = {
                .limits = {.actuator_rate = art.constraints.limits.actuator_rate, .output = art.constraints.limits.output, .state = art.constraints.limits.state},
                .y_outputs = art.constraints.y_outputs,
                .y_lower_ecr = art.constraints.y_lower_ecr,
                .y_upper_ecr = art.constraints.y_upper_ecr,
                .x_states = art.constraints.x_states,
                .x_lower_ecr = art.constraints.x_lower_ecr,
                .x_upper_ecr = art.constraints.x_upper_ecr,
            },
            .max_qp_iterations = art.max_qp_iterations,
            .P = art.P,
            .K_terminal = art.K_terminal,
            .G_terminal = art.G_terminal,
            .G_terminal_target = art.G_terminal_target,
            .h_terminal = art.h_terminal,
            .n_terminal = art.n_terminal,
            .terminal = art.terminal,
            .status = art.status,
            .success = art.success,
            .Ts = art.Ts,
        };
        for (size_t row = 0; row < Rowless::NI1; ++row) {
            const size_t from = (row < Full::NZR) ? row : (row + Full::NZU); // Δu's rows, then those after u's
            for (size_t c = 0; c < Full::NZ1; ++c) {
                out.A_con.A(row, c) = art.A_con.A(from, c);
            }
            out.A_con.lower_offset(row) = art.A_con.lower_offset(from);
            out.b_bound.lower(row) = art.b_bound.lower(from);
            out.b_bound.upper(row) = art.b_bound.upper(from);
        }
        return out;
    }
};

} // namespace detail

} // namespace damp
