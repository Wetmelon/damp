// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/controllers/mpc.hpp"

/**
 * @file mpc_core.hpp
 * @brief The runtime behind MPC: detail::MPCCore, which poses the design's condensed QP at the
 *        state the command will meet, solves it on a fixed budget and applies its first move, on
 *        the measured state or through a filter
 *
 * The file comment its documentation points to, with the forms of the tick, is mpc.hpp's.
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/active_set.hpp"
#include "damp/controllers/detail/branch_and_bound.hpp"
#include "damp/controllers/detail/integer_values.hpp"
#include "damp/controllers/detail/lq_parts.hpp"
#include "damp/controllers/detail/qp_store.hpp"
#include "damp/controllers/detail/sphere_decoder.hpp"
#include "damp/controllers/detail/steady_state_target.hpp"
#include "damp/controllers/detail/tick_forms.hpp"
#include "damp/controllers/mpc_shape.hpp"
#include "damp/controllers/mpc_types.hpp"
#include "damp/controllers/qp_solvers.hpp"
#include "damp/controllers/state_feedback_types.hpp"
#include "damp/design/qp_types.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/access.hpp"
#include "damp/detail/law.hpp"
#include "damp/detail/parts.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/estimation/kalman_filter.hpp"
#include "damp/estimation/update_status.hpp"
#include "damp/holds.hpp"
#include "damp/law.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/block.hpp"
#include "damp/matrix/const_matrix.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/systems/detail/point_plant.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {

namespace detail {

/**
 * @brief Whether @p Design is a filter design of the states, inputs, readings, and disturbance states
 *        of the shape @p F and of the scalar @p T, with any noise inputs and any kind of gain spec,
 *        about a point exactly where @p Parts holds Holds::point.
 */
template<typename Design, ObserverShape F, typename T, Holds Parts>
inline constexpr bool is_filter_design = false;

/** @brief A design::observer result of those sizes, any kind, about a point where the filter runs about one. */
template<ObserverShape S, typename T, typename Spec, FilterParts Init, ObserverShape F, Holds Parts>
inline constexpr bool is_filter_design<design::ObserverResult<S, T, Spec, Init>, F, T, Parts> = S.nx == F.nx && S.nu == F.nu && S.ny == F.ny && S.nd == F.nd
                                                                                             && (S.about_point() == has(Parts, Holds::point));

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
template<ObserverShape S, typename T, typename StoreKind>
struct mpc_estimator_traits<FixedGainObserver<S, T, StoreKind>> {
    using Store = FixedGainObserver<S, T, StoreKind>::Store; ///< Where the filter keeps its model and gain

    static constexpr size_t NXK = S.nx; ///< The filter's states
    static constexpr size_t NU = S.nu;  ///< Its inputs
    static constexpr size_t NY = S.ny;  ///< The readings it takes
    static constexpr size_t ND = S.nd;  ///< Its disturbance states

    static constexpr bool   estimated = true;                                 ///< Whether there is a filter
    static constexpr size_t states = NXK;                                     ///< NXK: the filter's states
    static constexpr size_t inputs = NU;                                      ///< Its inputs: u, then a measured disturbance's
    static constexpr size_t outputs = NY;                                     ///< NY: the readings it takes
    static constexpr size_t disturbances = ND;                                ///< ND: its disturbance states
    static constexpr bool   disturbance_limited = Store::disturbance_limited; ///< Whether the law holds a box on d̂: the runtime's, or a `constexpr` design's DisturbanceLimits
    static constexpr bool   point = Store::point;                             ///< Whether the filter runs about an operating point

    /** @brief The design results it is built from: design::observer's, of its sizes and scalar, about a point where the filter runs about one. */
    template<typename Design>
    static constexpr bool built_from = is_filter_design<Design, S, T, part_if(Store::point, Holds::point)>;
};

/** @brief No measured state: the estimator holds the state. */
struct NoMeasuredState {};

/** @brief An MPC's QP without rows: the first move's gain, a @p Gain on its store, and the last tick's gradient for last_cost(). */
template<typename Gain, size_t NMOVES, typename T>
struct FreeMove {
    [[no_unique_address]] Gain gain{}; ///< Δu per unit gradient
    ColVec<NMOVES, T>          f{};    ///< The last gradient
};

/**
 * @brief Where an explicit MPC's solver @p Solver holds its table: a member (HeldValue) for a
 *        piecewise-affine law named as the solver (PiecewiseAffineLaw), or a constant of the type
 *        for a `constexpr` design's Law, which names it TypeConstant<kTable>
 */
template<typename Solver>
struct explicit_table_slot {
    using type = HeldValue<Solver>; ///< A member
    using Table = Solver;           ///< The table
};

/** @brief A `constexpr` design's table, a constant of the type. */
template<const auto& V>
struct explicit_table_slot<TypeConstant<V>> {
    using type = TypeConstant<V>;                    ///< The type's
    using Table = damp::remove_cvref_t<decltype(V)>; ///< The table
};

/**
 * @brief Whether @p Solver is a piecewise-affine law of NTH parameters (PiecewiseAffineLaw, design::explicit_mpc's),
 *        held or a constant of the type, which an MPC evaluates at θ in place of solving its QP
 */
template<typename Solver, size_t NTH, typename T>
concept piecewise_affine_solver = requires(const typename explicit_table_slot<Solver>::Table& s, const ColVec<NTH, T>& theta) {
    requires explicit_table_slot<Solver>::Table::parameters == NTH;
    s.evaluate(theta);
};

/** @brief An explicit MPC's QP: its piecewise-affine law, a member or a constant of the type, which nothing prepares. */
template<typename Solver>
struct ExplicitMove {
    using Slot = explicit_table_slot<Solver>::type; ///< Where the table is held

    [[no_unique_address]] Slot table{}; ///< The regions and their maps

    constexpr ExplicitMove() = default;

    /** @brief Holds @p law, or nothing where the table is the type's. */
    constexpr explicit ExplicitMove(const Solver& law) {
        if constexpr (Slot::constant) {
            static_cast<void>(law);
        } else {
            table.set(law);
        }
    }
};

/** @brief The solver @p Solver of an explicit MPC's law from the design's table @p regions: in its room (PiecewiseAffineLaw::fitted), or none where the table is the type's. */
template<typename Solver, typename Regions>
[[nodiscard]] constexpr Solver explicit_policy(const Regions& regions) {
    if constexpr (explicit_table_slot<Solver>::type::constant) {
        static_cast<void>(regions);
        return Solver{};
    } else {
        return Solver::fitted(regions);
    }
}

/** @brief y_ref at an MPC's operating point: the outputs it holds as a map of y, and that map of y_op, which a reference comes to the QP less. */
template<size_t NY, size_t NREF, typename T>
struct MpcPointReference {
    Matrix<NREF, NY, T> map{};   ///< y_ref's held outputs, as a map of y
    ColVec<NREF, T>     y_ref{}; ///< y_ref at the point, map·y_op (point_reference)
};

/** @brief The operating point as an MPC holds it: x_op on the law's model (u_op in each input delay state), u_op, y_op, and y_ref at the point. */
template<size_t NXL, size_t NU, size_t NY, size_t NREF, typename T>
struct MpcPoint {
    using Reference = maybe<(NREF > 0), MpcPointReference<NY, NREF, T>, LqSlot::mpc_point_map>;
    ColVec<NXL, T>                  x{};   ///< x_op on the law's model
    ColVec<NU, T>                   u{};   ///< u_op
    ColVec<NY, T>                   y{};   ///< y_op
    [[no_unique_address]] Reference ref{}; ///< y_ref at the point (a target with y_ref)
};

/** @brief Whether a value an MPC takes of its design can change at run time: a limit unless an InvariantSet or an explicit law was built for it, or the operating point of a law whose filter has none in its type. */
enum class Changes : uint8_t {
    never,       ///< The design's: a `constexpr` design's Law holds it as a constant of the type
    at_run_time, ///< A set_limits or a set_operating_point writes it: a member on every law
};

/** @brief Where an MPC holds what it takes of its design, in members: its ::Dense, and on the design's rows its ::Tunable. */
template<typename T>
struct MpcMembers {
    static constexpr bool constant = false; ///< Members: set_limits, set_operating_point, and a table's switch rewrite them

    template<typename Artifacts, Changes>
    using QpData = MemberQp<Artifacts>; ///< The QP
    template<typename Policy, size_t NV, size_t NI>
    using Active = TickSolver<Policy, NV, NI, T>; ///< Its solver
    template<typename Solver>
    using Integer = HeldValue<Solver>; ///< Its branch and bound's factor
    template<size_t NU, size_t NMOVES>
    using Gain = Matrix<NU, NMOVES, T>; ///< The first move's gain of a QP without rows

    template<size_t R, size_t C>
    using TargetD = Matrix<R, C, T>; ///< The target per unit [d̂; d]
    template<size_t R, size_t C>
    using TargetR = Matrix<R, C, T>; ///< The target per unit y_ref
    template<size_t R, size_t C>
    using HeldMap = Matrix<R, C, T>; ///< The target's outputs per unit y_ref

    template<typename V, Changes>
    using Point = HeldValue<V>; ///< The operating point
    template<typename V, Changes>
    using Move = HeldValue<V>; ///< The box on Δu
    template<typename V>
    using InvScaleU = HeldValue<V>; ///< 1/s_u
    template<typename V>
    using InvScaleY = HeldValue<V>; ///< 1/s_y
};

/** @brief Names the type @p Q, which mpc_qp() returns. */
template<typename Q>
struct QpOf {
    using type = Q; ///< The type
};

/** @brief What solves the QP of an MPC of the shape @p S with integer inputs: a sphere decoder where every input is one, a branch and bound where others are not. */
template<MPCShape S, typename T, typename Artifacts = design::MPCArtifacts<S, T>>
using integer_solver_t = damp::conditional_t<
    S.nui == S.nu, SphereDecoder<Artifacts::NZ1, Artifacts::NI1, S.nc * S.nu, T>, IntegerSolver<Artifacts::NZ1, Artifacts::NI1, S.nc * S.nui, T>>;

/** @brief The type of the QP an MPC's tick solves, from its store @p Slots: a gain without rows, an explicit MPC's piecewise-affine law, the branch and bound with some integer inputs, the sphere decoder with every input one, or the solver policy, sized. */
template<MPCShape S, typename T, typename Solver, typename Slots>
consteval auto mpc_qp() {
    using Artifacts = design::MPCArtifacts<S, T>;
    constexpr size_t NV = Artifacts::NZ1;
    constexpr size_t NI = Artifacts::NI1;
    if constexpr (NI == 0 && S.nui == 0) {
        return QpOf<FreeMove<typename Slots::template Gain<S.nu, NV>, NV, T>>{};
    } else if constexpr (piecewise_affine_solver<Solver, S.nxl() + S.nu + S.ndm() + S.nz, T>) {
        return QpOf<ExplicitMove<Solver>>{};
    } else if constexpr (S.nui > 0) {
        return QpOf<typename Slots::template Integer<integer_solver_t<S, T>>>{};
    } else {
        return QpOf<typename Slots::template Active<Solver, NV, NI>>{};
    }
}

/** @brief A member that starts at the constant @p V: a value of a `constexpr` design that its Law changes at run time. */
template<const auto& V>
struct StartedValue : HeldValue<damp::remove_cvref_t<decltype(V)>> {
    using Held = HeldValue<damp::remove_cvref_t<decltype(V)>>; ///< The member

    using Held::Held;

    /** @brief The design's value. */
    constexpr StartedValue() : Held(V) {}
};

/** @brief A value out of its slot: HeldValue's, or @p slot itself where it holds none (Off) or is the value. */
template<typename Slot>
[[nodiscard]] constexpr auto slot_value(const Slot& slot) {
    if constexpr (requires { slot.value(); }) {
        return slot.value();
    } else {
        return slot;
    }
}

/** @brief The map @p m, or where a design has none (Off) one of a single 0, which no law holds: what a constant that names a map needs. */
template<typename T, typename M>
[[nodiscard]] consteval auto map_or_none(const M& m) {
    if constexpr (requires { m.rows(); }) {
        return m;
    } else {
        static_cast<void>(m);
        return Matrix<1, 1, T>{};
    }
}

/** @brief The target @p t itself, whose maps a constant names, or where a design has none (Off) one without a map. */
template<typename Target>
[[nodiscard]] consteval decltype(auto) target_maps_of(const Target& t) {
    if constexpr (requires { t.target_d; }) {
        return (t); // by reference: g++ for Arm prints a -Wpsabi note for a small one returned by value (#829)
    } else {
        struct NoMaps {
            Target target_d{};     // Off: no map
            Target target_y_ref{}; // the same
        };
        static_cast<void>(t);
        return NoMaps{};
    }
}

/** @brief The first move's gain of the QP @p qp without rows; @p qp itself, no map, for one with rows. */
template<typename QP>
[[nodiscard]] consteval auto free_gain_of(const QP& qp) {
    if constexpr (requires { qp.gain; }) {
        return qp.gain;
    } else {
        return Off<LqSlot::mpc_target>{};
    }
}

/** @brief The factor of @p H, a design's, which factors; zero for the H of no design. */
template<size_t NV, typename T>
[[nodiscard]] consteval HessianFactor<NV, T> factor_or_zero(const Matrix<NV, NV, T>& H) {
    const auto factor = factor_hessian(H);
    return factor ? *factor : HessianFactor<NV, T>{};
}

/**
 * @brief What the runtime @p Live takes of the design @p Res in @p T (MPCCore::Regime). Of a design that
 *        the Law refuses, one that failed or that T does not hold, it is no design's, so that the
 *        Law's message is the error.
 */
template<const auto& Res, typename T, typename Live>
[[nodiscard]] consteval auto mpc_regime() {
    if constexpr (Res.success && converted_status<Res, T>() == design::DesignStatus::ok) {
        return Access::regime(Live(design_for<Live, T>(Res)));
    } else {
        return Access::regime(Live{});
    }
}

/**
 * @brief The design of a `constexpr` MPC's Law as constants of the type: what its runtime on members,
 *        @p Live, takes of the design @p Res in @p T, with its solver prepared (MPCCore::Regime)
 *
 * The maps of the target and the references, and the gain of a QP without rows, are ConstMatrix, whose
 * nonzeros fold into the tick. The QP's own matrices are dense and read in loops, so they are one table in flash.
 */
template<const auto& Res, typename T, typename Live>
struct MpcConstants {
    static constexpr bool constant = true; ///< The type's: a set_limits or a set_operating_point writes the members beside them

    static constexpr auto kDesign = mpc_regime<Res, T, Live>(); ///< The whole, which the constants below are taken from: no tick reads it

    // the QP and its solver
    static constexpr auto kQp = kDesign.art;                                                                                                ///< The QP's data
    static constexpr auto kFactor = factor_or_zero(kQp.H);                                                                                  ///< The factor of H
    static constexpr auto kRows = QPRows<decltype(kDesign.art)::NI1, T>::of(two_sided(kQp.A_con, Bounds<decltype(kDesign.art)::NI1, T>{})); ///< The norms of the rows
    static constexpr auto kInteger = slot_value(kDesign.qp);                                                                                ///< What the search for integer plans keeps: IntegerSolver, or SphereDecoder
    static constexpr auto kGain = map_or_none<T>(free_gain_of(kDesign.qp));                                                                 ///< The first move's gain of a QP without rows

    template<typename, Changes C>
    using QpData = damp::conditional_t<C == Changes::never, FixedQp<kQp>, ConstantQp<kQp>>;
    template<typename, size_t NV, size_t NI>
    using Active = TickSolver<PreparedActiveSet<kFactor, kRows>, NV, NI, T>;
    template<typename>
    using Integer = TypeConstant<kInteger>;
    template<size_t, size_t>
    using Gain = ConstMatrix<kGain>;

    // the target
    static constexpr auto kTarget = target_maps_of(kDesign.target);        ///< Its maps
    static constexpr auto kTargetD = map_or_none<T>(kTarget.target_d);     ///< The target per unit [d̂; d]
    static constexpr auto kTargetR = map_or_none<T>(kTarget.target_y_ref); ///< The target per unit y_ref
    static constexpr auto kHeldMap = map_or_none<T>(kDesign.y_r);          ///< The target's outputs per unit y_ref

    template<size_t, size_t>
    using TargetD = ConstMatrix<kTargetD>;
    template<size_t, size_t>
    using TargetR = ConstMatrix<kTargetR>;
    template<size_t, size_t>
    using HeldMap = ConstMatrix<kHeldMap>;

    // the scales, the box on Δu, and the operating point
    static constexpr auto kInvScaleU = slot_value(kDesign.inv_scale_u);                    ///< 1/s_u
    static constexpr auto kInvScaleY = slot_value(kDesign.inv_scale_y);                    ///< 1/s_y
    static constexpr auto kMove = mpc_move_box(kQp, kQp.constraints.limits.actuator_rate); ///< The box on Δu
    static constexpr auto kPoint = slot_value(kDesign.point);                              ///< The operating point

    template<typename>
    using InvScaleU = TypeConstant<kInvScaleU>;
    template<typename>
    using InvScaleY = TypeConstant<kInvScaleY>;
    template<typename V, Changes C>
    using Move = damp::conditional_t<C == Changes::never, TypeConstant<kMove>, StartedValue<kMove>>;
    template<typename V, Changes C>
    using Point = damp::conditional_t<C == Changes::never, TypeConstant<kPoint>, StartedValue<kPoint>>;
};

/** @brief Whether an MPC of the shape @p S runs on the solver policy @p Solver: with integer inputs only on the default's name, in whose place the search for integer plans runs. */
template<MPCShape S, typename Solver>
inline constexpr bool solves_integer_inputs = S.nui == 0 || damp::is_same_v<Solver, WarmStartActiveSetSolver>;

/** @brief Whether an MPC of the shape @p S takes its measured disturbance over the horizon: its design has a DisturbancePreview. */
template<MPCShape S>
inline constexpr bool takes_disturbance_preview = S.nmp > 0;

/**
 * @brief Runtime constrained MPC controller (fixed per-tick iteration budget)
 *
 * Each tick solves the condensed QP from design::mpc() at the state the command will meet and
 * applies the first move: u = u_prev + Δu₀. The applied command is always clamped to the u box, and
 * with an ActuatorRateLimits to the Δu box, its rate times T_s, whenever the held input lies inside
 * the u box, so even a budget-exhausted or failed solve never emits an out-of-range actuator command
 * (the QP's intermediate iterates are dual, not primal, feasible). The held input is 0 after
 * construction and reset(), so the first move is from 0 unless back_calculate recorded another.
 *
 * A solve may stop before it converges, and last_qp_status() is the only report of it: the tick
 * returns a command either way. A MaxIterations, Degenerate or Infeasible iterate is applied when the
 * outputs are soft (the default) and no coupled limit is hard. It is the active set's minimizer over
 * the limits it had taken in when it stopped: the plan of a QP with the others left out, whose first move the boxes then clamp.
 * With every output and state row soft the QP always has a solution, so there Infeasible is single
 * precision's, of a row that hardly reaches the slack (design::OutputLimits). Holding the input
 * instead is the worse fallback on a loop that has to move. On a double integrator brought back from
 * outside its soft limits (NP = 30, NC = 10) with a budget of 12 iterations where a tick needs up to
 * 17, the applied iterates settle the loop at 1.4 times the converged Σy², and holding leaves the
 * input where the last solved tick put it: the output runs away. If any output, state, or coupled softness is
 * 0 or a terminal set is present, the iterate is applied only when it is primal feasible; otherwise
 * the tick holds the last applied input, moved onto the hard coupled limits it is past
 * (onto_coupled_limits). Holding the input does not make the predicted outputs or a
 * terminal set feasible, and a hard limit the plan rides at full input can read Infeasible in single
 * precision, the rounded state lying past what the input can still reach (2 of 300 ticks braking
 * onto a hard ceiling).
 *
 * With integer inputs (an IntegerInputs) the QP is a mixed-integer one, which detail::IntegerSolver
 * searches on the factor of H it keeps, and detail::SphereDecoder where every input is one. Its variables are the moves, so an integer plan needs an integer
 * to move from: held_input() is the input applied, rounded on those inputs, and the command is that
 * integer plus an integer move, clamped into limits that are integers, exact in the scalar. About an
 * operating point u_op need not be an integer: the QP's held input and u rows are deviations from it,
 * and the moves between two absolute integers are integers.
 *
 * The soft-constraint slack actually used is reported by last_slack(). @p y_ref is the reference for
 * the outputs the target holds (held, or a Preview): the cost is ‖y − y_r‖²_Qy on every output, y_r
 * the target's output for y_ref when the target holds fewer than all of them, plus move and
 * input-target terms. The input target is the target's input for y_ref at each move, unless
 * set_input_target set one. A planned trajectory (x_ref, u_ref) adds to the target, as on the LQ
 * laws: the feedforward forms of control and step (see mpc.hpp's file comment).
 *
 * One tick is @ref step(): @ref predict holds the input the plant received over [k−1, k) (the base of
 * the next Δu) and runs the estimator's time update, @ref update takes the measurement m_k, and
 * @ref control solves for u_k. The three are public, for the low-latency order update → control →
 * write the output → back_calculate → predict (the trailing predict is the next sample's time
 * update). When a downstream stage can clamp or override the command, @ref back_calculate records
 * the input that went out, so the next move and the estimator start from it; without it predict
 * holds the last command.
 *
 * - No estimator (Estimator = NoEstimator): the measurement is the plant state x; the outputs
 *   are C·x.
 * - FixedGainObserver (the filter's fixed gain, design::observer's): the measurement is the plant's
 *   outputs; the observer reconstructs the state. With a disturbance model the estimator holds
 *   deviations from the steady-state target, re-anchored each tick on the reference now
 *   (SteadyStateTarget), and the law is offset-free. update clamps d̂ into its DisturbanceLimits
 *   (unbounded by default), so a load past it (a wall the plant is held against) does not wind d̂
 *   and the target up. Without one the QP is posed about the target of the reference without a
 *   disturbance. A measured disturbance is the filter's known input after u: control records it and
 *   the next predict holds it over the period with the input, and the target and the QP's channels
 *   are [d̂; d], so d̂ estimates only what d does not account for.
 *
 * @tparam S         The sizes and parts (MPCShape): its NZ outputs the target holds at y_ref, listed by
 *                   a TrackedOutputs or the disturbance model (NY: every output, y_ref the QP's
 *                   reference on each; 0: a regulator, no y_ref, the QP about the steady state under d,
 *                   x = 0 and u = 0 without one, with no map of y_ref stored), its NUC inputs with
 *                   limits (NU, or 0 on a `constexpr` design's Law<kRes, T> and ::Tunable without an
 *                   ActuatorLimits, which hold no u rows and no clamp on u), and Holds::point about an
 *                   operating point (Holds::none: no point, and no storage)
 * @tparam T         Scalar type
 * @tparam Estimator FixedGainObserver, or NoEstimator for the measured state; it holds the
 *                   disturbance when there is one
 * @tparam Solver    QP solver policy, named without a size (WarmStartActiveSetSolver): sized here on
 *                   the design's QP (detail::TickSolver)
 * @tparam Store     Where the design's data live: members (void: MpcMembers), or constants of the type on
 *                   the Law of a `constexpr` design (MpcConstants)
 *
 * About an operating point the QP works in deviations from it, as design::mpc built it, and every
 * boundary is absolute: the measured state, the filter's readings and estimate, y_ref and a Preview,
 * the target, the held input, back_calculate, track, the input target, the limits and the
 * command. The bounds are the limits less the point (mpc_limits_about). The held input starts at
 * u_op, and on a measured state with an InputDelay the delay states too.
 *
 * Nothing on the tick's path is formed absolute and then taken back to a deviation, which would
 * round it at the point's size (at x_op = 4096 in float, 2.4e-4 every tick):
 * - Each absolute value the law takes comes less the point once, the difference formed before
 *   anything small meets it (detail::formed, which -fassociative-math cannot regroup): the
 *   measured state (law_state), y_ref and a Preview (reference_at), a regulator's planned trajectory
 *   (planned_state, planned_input), the held input and an input target (less_point_u).
 * - A filter's estimate is read as the deviation it stores (at_command()), never as
 *   state_estimate() less the point.
 * - The target is its move from the point, target_d·d + target_y_ref·(y_ref − y_op)
 *   (SteadyStateTarget::shift), never target_y_ref·y_ref + offset less the point.
 * - With a disturbance model the filter's anchor is that move from the point too, handed over as
 *   it is (SteadyStateTarget::anchor_shift), and the QP is posed about it.
 * So the law about a point is the law on deviations by hand to the rounding of its command.
 *
 * @note Compare with MATLAB®'s mpcmove(mpcobj, xc, ym, r, v).
 * @see design::mpc
 */
template<MPCShape S, typename T, typename Estimator, typename Solver, typename Store = void>
    requires damp::is_floating_point_v<T>
class MPCCore {
    using Traits = detail::mpc_estimator_traits<Estimator>;

public:
    // the shape's sizes, by the names the body reads
    static constexpr size_t NX = S.nx;         ///< The plant's states, a reference point x_ref's
    static constexpr size_t NU = S.nu;         ///< Inputs
    static constexpr size_t NY = S.ny;         ///< Outputs: the QP's weights and predictions, every row of the plant's C
    static constexpr size_t NP = S.np;         ///< Prediction horizon
    static constexpr size_t NC = S.nc;         ///< Control horizon
    static constexpr size_t NZ = S.nz;         ///< Outputs the target holds at y_ref (0: a regulator)
    static constexpr size_t NM = S.nm;         ///< Measured-disturbance inputs (0: none); through a filter, its inputs after u
    static constexpr size_t NID = S.nid;       ///< Delay states per input of an InputDelay (0: none): the law holds them on a measured state, the filter carries them
    static constexpr size_t NUC = S.nuc;       ///< Inputs with limits: NU, or 0 on a `constexpr` design's Law and ::Tunable without an ActuatorLimits
    static constexpr size_t NDU = S.ndu;       ///< Inputs with move limits (an ActuatorRateLimits: NU; 0: none, no Δu rows)
    static constexpr size_t NYC = S.nyc;       ///< Outputs with bounds (an OutputLimits; 0: none)
    static constexpr size_t NXC = S.nxc;       ///< States with bounds (a StateLimits; 0: none)
    static constexpr size_t NCL = S.ncl;       ///< Limits on combinations of signals (a CoupledLimits; 0: none)
    static constexpr size_t NUI = S.nui;       ///< Inputs that take integer values (an IntegerInputs; 0: none)
    static constexpr size_t NT_max = S.nt_max; ///< Terminal-set rows: the room of the design's InvariantSet<NT_max> (0: none)

    // the filter, and the sizes of the model and the measurement
    static constexpr bool   estimated = Traits::estimated;                 ///< Whether a filter reconstructs the state
    static constexpr size_t ND = Traits::disturbances;                     ///< Disturbance states the filter estimates (0: not offset-free)
    static constexpr size_t NDM = S.ndm();                                 ///< Disturbance channels [d̂; d] of the QP and the target
    static constexpr size_t NXL = S.nxl();                                 ///< States of the prediction model: the plant's, then its input delay states
    static constexpr size_t NYM = estimated ? Traits::outputs : NX;        ///< Measured outputs (the plant's state without an estimator; the law holds its delay states)
    static constexpr size_t NXE = estimated ? (Traits::states - ND) : NXL; ///< States of the estimator's model before the disturbance
    static_assert(damp::is_same_v<Estimator, NoEstimator> || estimated, "The estimator is a FixedGainObserver, or NoEstimator for the measured state.");
    static_assert(ND == S.nd, "The shape's nd is the filter's disturbance states: MPCShape{…, .nd = ND} with FixedGainObserver<ObserverShape{…, .nd = ND}>.");
    static_assert(
        !estimated || Traits::inputs == NU + NM,
        "The filter takes the inputs, then the measured disturbance: FixedGainObserver<ObserverShape{.nx = NXK, .nu = NU + NM, …}> of design::mpc with a MeasuredDisturbance."
    );
    static_assert(!estimated || NXE >= NXL, "The filter's model holds the law's, the delay states of late readings after it.");

    // what the law has
    static constexpr size_t NREF = NZ;                           ///< References y_ref: one per output the target holds (0: a regulator)
    static constexpr bool   kTarget = (NZ + NDM) > 0;            ///< A steady-state target to store: of y_ref, or under a disturbance
    static constexpr bool   kPoint = S.about_point();            ///< The design runs about an operating point
    static constexpr bool   kSomeHeld = NZ > 0 && NZ < NY;       ///< The target holds some outputs, not all: y_r gives the QP's reference on every one
    static constexpr bool   kHeldMeasured = estimated && NM > 0; ///< The filter's next predict holds the measured disturbance the last control took

    /** @brief The design took an InnovationGate: its filter holds what the NIS takes, and every reading passes the gate. */
    static constexpr bool kGated = estimated && requires(Estimator& filter, const ColVec<NYM, T>& y, const design::InnovationGate<T>& gate) { filter.update(y, gate); };

    /** @brief d̂'s box is held: the runtime's, or a `constexpr` design's DisturbanceLimits. */
    static constexpr bool kDisturbanceLimit = (ND > 0) && Traits::disturbance_limited;
    static_assert(NZ <= NY, "The target holds at most every output: NZ ≤ NY.");
    static_assert(!estimated || Traits::point == kPoint, "The filter runs about the operating point exactly when the MPC does: let it deduce, MPC law{res}, or name Law<kRes, T>.");

    // the design it runs, and its limits
    /** @brief The QP: its disturbance channels [d̂; d]. */
    using Artifacts = design::MPCArtifacts<S, T>;

    /** @brief The target per unit [d̂; d] and y_ref, its offset about a point. */
    using TargetResult = detail::SteadyStateTargetResult<NXE, NU, NDM, NREF, T, detail::part_if(kPoint, detail::TargetParts::point)>;

    /** @brief d̂'s box, where held. */
    using DisturbanceLim = detail::maybe<kDisturbanceLimit, Bounds<ND, T>, detail::LqSlot::disturbance_lim>;

    using Limits = detail::MPCLimits<detail::mpc_limits_shape<S>, T>; ///< The limits as the law holds them

    /** @brief A design it is built from: the QP and the target, and @p Observer, the estimator's design (NoEstimator without one). */
    template<typename Observer>
    using ResultWith = design::MPCResult<Artifacts, Observer, TargetResult>;

    // the QP's sizes, and the tick's solver
    static constexpr size_t NXA = Artifacts::NXA;
    static constexpr size_t NMOVES = Artifacts::NMOVES;
    static constexpr size_t NZ1 = Artifacts::NZ1;
    static constexpr size_t NI1 = Artifacts::NI1;
    static constexpr size_t NYS = Artifacts::NYS;
    static constexpr bool   kInteger = NUI > 0;            ///< Some moves are integers: a search for integer plans solves the QP
    static constexpr bool   kAllInteger = NUI == NU;       ///< Every move is: the search is a sphere decoder, which needs no room of its own
    static constexpr bool   kFree = NI1 == 0 && !kInteger; ///< The QP has no rows (a `constexpr` design without a limit, on its Law): its first move is a gain on the gradient, and nothing solves

    /** @brief The solver is an explicit MPC's piecewise-affine law (design::explicit_mpc): a lookup in θ = [x; u_prev; d; y_ref] in place of the QP. */
    static constexpr bool kExplicit = detail::piecewise_affine_solver<Solver, NXL + NU + NDM + NREF, T>;

    /** @brief The limits stay the design's: an InvariantSet was built for them, and an explicit law's regions were solved for them. */
    static constexpr bool kLimitsFixed = kExplicit || NT_max > 0;

    static_assert(
        detail::solves_integer_inputs<S, Solver>,
        "A law with IntegerInputs searches the integer plans with its own solver, and takes no other: MPC law{res}, or Law<kRes, T>."
    );

    // what the ticks take
    /** @brief The reference over the prediction horizon, one value per step for the outputs the target holds (MATLAB's `ref` with preview). */
    using Preview = damp::array<ColVec<NREF, T>, NP>;

    /** @brief The input target over the control horizon, one value per move (MATLAB's `mv.target` with preview). */
    using InputPreview = damp::array<ColVec<NU, T>, NC>;

    /** @brief The measured disturbance over the prediction horizon, one value per period, the first acting now (MATLAB's `md` with preview). */
    using MeasuredPreview = damp::array<ColVec<NM, T>, NP>;

    /** @brief Whether a tick's d is a MeasuredPreview, its type @p D. */
    template<typename D>
    static constexpr bool kDisturbanceAhead = NM > 0 && damp::is_same_v<D, MeasuredPreview>;

    /**
     * @brief A reference held over the prediction horizon: one value per output the target holds
     *
     * On the outputs the target holds, in their order: every output, or those a TrackedOutputs or
     * the disturbance model lists. Built implicitly from a ColVec<NREF>, from one value per output
     * in braces (`control({0.3, 0.0})`) or from the scalar of a single one. Every tick takes it, or
     * a Preview in its place (the reference at each of steps 1 … NP): the type says which, so a
     * held reference's tick forms no preview. From a continuous plant y_ref[k] is the reference over
     * period k, [k·Ts, (k+1)·Ts) (the cost integrates each period), so y_ref[0] covers the period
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

    /** @brief What the ticks take, the forms of detail::TickForms: y_ref a Reference or what converts to one (held), or a Preview; d its value now, or a MeasuredPreview. */
    using TickShape = detail::TickShape<T, NU, NX, NXL, NM, NYM, detail::part_if(NZ > 0, detail::TickParts::reference), Reference, Preview, MeasuredPreview>;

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

private:
    // the slots that hold the design: members, or on a `constexpr` design's Law constants of the type (MpcMembers, MpcConstants)
    using Slots = damp::conditional_t<damp::is_same_v<Store, void>, detail::MpcMembers<T>, Store>;

    static constexpr detail::Changes kLimits = kLimitsFixed ? detail::Changes::never : detail::Changes::at_run_time; ///< Whether set_limits writes the limits

    using QP = decltype(detail::mpc_qp<S, T, Solver, Slots>())::type; ///< The tick's QP: on the solver policy, sized, the search with integer inputs, the piecewise-affine law, or the gain
    using QpData = Slots::template QpData<Artifacts, kLimits>;        ///< The QP's data, and the bounds and limits in force

    using TargetD = Slots::template TargetD<NXE + NU, NDM>;
    using TargetR = detail::maybe<(NREF > 0), typename Slots::template TargetR<NXE + NU, NREF>, detail::LqSlot::mpc_target_r>;

    /** @brief The target's maps: about a point the law takes its move from the point (shift), and holds no offset. */
    using Target = detail::maybe<
        kTarget, detail::SteadyStateTarget<NXE, NU, NDM, NREF, T, TargetD, TargetR, detail::TargetParts::none, ColVec<NXE + NU, T>>, detail::LqSlot::mpc_target>;

    using HeldPoint = detail::MpcPoint<NXL, NU, NY, NREF, T>;
    using Point = detail::maybe<kPoint, typename Slots::template Point<HeldPoint, estimated ? detail::Changes::never : kLimits>, detail::LqSlot::mpc_point>; ///< The operating point, where the design took one

    /** @brief The law reads the point's y: its filter's readings, y_ref in y's units, the rows of an OutputLimits, and those of a CoupledLimits with an output. */
    static constexpr bool kPointOutput = estimated || NZ > 0 || NYC > 0 || S.nclp > NP;

    using MeasuredState = damp::conditional_t<estimated, detail::NoMeasuredState, ColVec<NXL, T>>;
    using HeldMap = detail::maybe<kSomeHeld, typename Slots::template HeldMap<NY, NREF>, detail::LqSlot::held_outputs>;
    using Search = detail::maybe<(kInteger && !kAllInteger), detail::IntegerSearch<NZ1, NI1, NC * NUI, T>, detail::LqSlot::mpc_search>; ///< The branch and bound's room (none without integer inputs, or with every input one)
    using HeldMeasured = detail::maybe<kHeldMeasured, ColVec<NM, T>, detail::LqSlot::held_measured>;
    using ActuatorMove = detail::maybe<(NDU > 0), typename Slots::template Move<Bounds<NDU, T>, kLimits>, detail::LqSlot::actuator_rate>; ///< The fallback clamp's box on Δu (none without an ActuatorRateLimits)
    using MoveCut = detail::maybe<(NDU > 0), bool, detail::LqSlot::move_cut>;                                                             ///< Whether the last move was at an end of the move limit (none without an ActuatorRateLimits)
    using InvScaleU = Slots::template InvScaleU<ColVec<NU, T>>;                                                                           ///< 1/s_u
    using InvScaleY = detail::maybe<(NZ > 0), typename Slots::template InvScaleY<ColVec<NY, T>>, detail::LqSlot::mpc_output_scales>;      ///< 1/s_y, where a reference is scaled (NZ > 0)

    // ---- members ------------------------------------------------------------------------

public:
    /** @brief The filter and its anchor, as the LQ laws' estimator: restart it with estimator.reset(x0, d0) (no storage on the measured state). */
    [[no_unique_address]] Estimator estimator{};

private:
    [[no_unique_address]] DisturbanceLim disturbance_lim_{};                 ///< Limits on the disturbance estimate d̂, in d's units: update clamps it, as an LQG's (ND > 0; default unbounded)
    [[no_unique_address]] Point          point_{};                           ///< The operating point the QP's deviations are about (a design that took one)
    [[no_unique_address]] QpData         art_{};                             ///< The design's QP: its data and scales, and the bounds and limits in force
    [[no_unique_address]] ActuatorMove   move_{};                            ///< The fallback clamp's box on Δu: the limits' rate times T_s, formed where they are set (NDU > 0)
    QP                                   qp_{};                              ///< The QP's solver, and the rows in the form it takes
    [[no_unique_address]] Search         search_{};                          ///< The room its branch and bound works in: no value of a tick's is kept (integer inputs beside others)
    [[no_unique_address]] MeasuredState  x_{};                               ///< The last measured state (no storage with an estimator)
    [[no_unique_address]] Target         target_{};                          ///< The maps to the steady-state target (none for a regulator without a disturbance)
    [[no_unique_address]] HeldMap        y_r_{};                             ///< The target's outputs per unit reference (0 < NZ < NY)
    [[no_unique_address]] InvScaleU      inv_scale_u_{};                     ///< 1/s_u: the inputs into the QP's scaled units, formed where the law is built
    [[no_unique_address]] InvScaleY      inv_scale_y_{};                     ///< 1/s_y: the references into the QP's scaled units (NZ > 0)
    [[no_unique_address]] HeldMeasured   measured_{};                        ///< The measured disturbance the last control took, for the filter's next predict (with a filter and NM > 0)
    detail::AppliedRecord<NU, T>         applied_{};                         ///< The held input (the base of Δu)
    InputPreview                         u_target_{};                        ///< The input target of each move: the target's input the last control used, or the one set
    bool                                 follow_target_{true};               ///< Whether Ru pulls toward the target's input (no set_input_target since clear_input_target)
    [[no_unique_address]] MoveCut        move_cut_{};                        ///< The last command's move was at an end of the limit on Δu, on an input: saturated() (NDU > 0)
    QPStatus                             last_qp_status_{QPStatus::Success}; ///< The last solve's status
    size_t                               last_iterations_{0};                ///< The last solve's iterations
    T                                    last_slack_{0};                     ///< The slack ε of the last solve (last_slack())
    T                                    last_cost_{0};                      ///< The last solve's objective (last_cost())

public:
    // ---- constructors -------------------------------------------------------------------

    constexpr MPCCore() = default;

    /**
     * @brief From the design, starting from its limits (MPCResult::limits). A failed design, or
     *        limits on the result that the law cannot take (set_limits'), leave the law invalid,
     *        and are a compile error when constant-evaluated (`static constinit MPC law{art};`).
     *        @p policy is the QP's solver, for one with settings.
     */
    template<typename Observer>
        requires(Traits::template built_from<Observer> && !Slots::constant)
    constexpr explicit MPCCore(const ResultWith<Observer>& result, const Solver& policy = Solver{})
        : estimator(make_estimator(result.estimator)),
          point_(point_of(result)),
          art_(artifacts_of(result, point_)),
          move_(move_of(art(), art_.limits())),
          qp_(make_qp(policy)),
          y_r_(held_map(art(), take_target(result.target))),
          inv_scale_u_(reciprocals(art().scale_u)),
          inv_scale_y_(output_reciprocals(art())) {
        refuse_unusable(result);
        take_disturbance_limits(result.limits.disturbance);
        start_memory();
        prepare_solver();
    }

    /** @brief The Law of a `constexpr` design, @p result in the law's scalar: its type holds the design (MpcConstants), and this builds the filter and the memory. */
    template<typename Observer>
        requires(Traits::template built_from<Observer> && Slots::constant)
    constexpr explicit MPCCore(const ResultWith<Observer>& result, const Solver& /*policy*/ = Solver{})
        : estimator(make_estimator(result.estimator)) {
        take_disturbance_limits(result.limits.disturbance);
        start_memory();
    }

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Time update with the input the plant received over the last period (back_calculate's,
     *        else the last command): the base of the next Δu and the estimator's predict.
     */
    constexpr void predict() {
        if constexpr (estimated) {
            estimator.predict(filter_input());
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
     *        state itself without an estimator. The filter refuses a reading that is not finite, and keeps
     *        its prediction.
     */
    constexpr void update(const ColVec<NYM, T>& y) {
        if constexpr (estimated) {
            estimator.update(y);
            limit_estimate();
        } else if constexpr (NID == 0) {
            x_ = y;
        } else {
            for (size_t i = 0; i < NYM; ++i) {
                x_(i) = y(i); // the plant's state; the delay states are the law's own
            }
        }
    }

    /**
     * @brief update(@p y) behind the gate @p gate in place of the design's InnovationGate: a reading past it is
     *        rejected, and the law plans from the filter's prediction, as after one it refuses
     */
    constexpr void update(const ColVec<NYM, T>& y, const design::InnovationGate<T>& gate)
        requires(kGated)
    {
        estimator.update(y, gate);
        limit_estimate();
    }

    /**
     * @brief The control move at the current state: u = u_prev + Δu₀
     *
     * The law alone: it solves from the held input and records the command, but does not hold
     * it; @ref predict does, with the input the plant actually received. The QP is posed about
     * the steady-state target of the reference now, y_ref[0]: under the estimated disturbance when
     * the design is offset-free (re-anchoring the estimator on it), under the measured one
     * otherwise. Each step's reference on the outputs is y_ref there, or the target's output for it
     * when the target holds fewer than every output, and each move's input target the target's
     * input for y_ref there, unless set_input_target set one. The terminal cost and an InvariantSet's
     * rows are about the steady state of the last, y_ref[NP − 1], which is held after the horizon. An input delay of d periods does not
     * shift the preview: y_ref[j] is the reference of step j + 1 as given, and the moves reach the
     * outputs from step d + 1, so the plan starts d periods ahead of a change the preview shows
     * (the first d steps are already decided by the inputs on their way).
     *
     * A MeasuredPreview in place of @p d is posed about the steady state of its first value, the one
     * acting now, which the filter takes too. Its moves from it add to the gradient and to the bounds
     * (MPCDisturbancePreview), and to each move's input target: so a preview of one value is the tick on it.
     *
     * @param y_ref  Reference on the outputs the target holds: held (ColVec<NREF>), or a Preview
     * @param d_ahead Measured disturbance (NM > 0; nothing otherwise): held over the horizon (ColVec<NM>), or a MeasuredPreview
     * @return Input command u (clamped to the configured u and Δu boxes)
     */
    template<typename Ref, typename D>
    constexpr ColVec<NU, T> control(const Ref& y_ref, const D& d_ahead) {
        const ColVec<NM, T>& d = disturbance_now(d_ahead);
        hold_measured(d);
        if constexpr (ND > 0 && kPoint) {
            const auto& ahead = reference_at(y_ref);                                                                // about the point: y_ref less its value there
            return record(point_anchored_impl(ahead, first_of(ahead), ColVec<NXE, T>{}, ColVec<NU, T>{}, d_ahead)); // under [d̂; d]
        } else if constexpr (ND > 0 && NM > 0) {
            target_.anchor(estimator, first_of(y_ref), ColVec<NXE, T>{}, ColVec<NU, T>{}, d); // under [d̂; d]
            return record(anchored_impl(y_ref, d_ahead));
        } else if constexpr (ND > 0) {
            target_.anchor(estimator, first_of(y_ref));
            const auto x_dev = detail::leading<NXL>(detail::Access::at_command(estimator));
            const auto x_a = detail::leading<NXL>(estimator.anchor_state());
            const auto d_a = estimator.anchor_disturbance();
            return record(control_impl(y_ref, ColVec<NXL, T>(x_dev + x_a), d_a, ColVec<ND, T>{}, x_a, estimator.anchor_input(), x_dev, d_ahead));
        } else {
            const auto&          ahead = reference_at(y_ref); // about the point: y_ref less its value there
            const ColVec<NXL, T> x = law_state();
            const auto           t = steady(first_of(ahead), d); // the steady state under the measured d
            const auto           x_t = detail::leading<NXL>(t.x);
            return record(control_impl(ahead, x, d, ColVec<NM, T>{}, x_t, t.u, ColVec<NXL, T>(x - x_t), d_ahead));
        }
    }

    /**
     * @brief The control move about the planned trajectory (@p x_ref, @p u_ref), which adds to the
     *        target for `y_ref`: feedforward, as the LQ laws' control(y_ref, x_ref, u_ref).
     *
     * The QP is posed about (x_t + x_ref, u_t + u_ref), each delay state at u_ref (on a filter,
     * the late readings' at 0, as the LQ laws pad them). A regulator (NZ = 0) takes the trajectory
     * absolute, as the LQ laws do without y_ref: about an operating point the QP is posed about
     * (x_ref, u_ref) themselves, under a measured d with the steady state's move under it added
     * (SteadyStateTarget::shift); without a point that is the same. The plan measures the state from that
     * point and carries it on the model over the horizon, so a trajectory the model follows (a ramp
     * in position at the speed x_ref names, under the input u_ref that holds it) is tracked without
     * lag; through a filter the anchor carries the point's motion into the next predict. Each step's
     * reference on the outputs is that point's, moved by C·x_ref, a Preview still moving each step's target; Ru
     * pulls toward u_t + u_ref, unless set_input_target set an input target. The output and state
     * limits stay absolute: the QP predicts the plant's outputs and states, not their deviation
     * from x_ref. One the reference should carry is moved at run time (set_limits). Without
     * feedforward the move is control(y_ref, d)'s, at no cost.
     *
     * @param y_ref     Reference on the outputs the target holds: held (ColVec<NREF>), or a Preview
     * @param x_ref The planned state now, on the plant's states (the delay states take u_ref) or on the law's whole model; the plan carries it on the model
     * @param u_ref The planned input, held over the horizon
     * @param d_ahead Measured disturbance (NM > 0; nothing otherwise): held over the horizon (ColVec<NM>), or a MeasuredPreview
     * @return Input command u (clamped to the configured u and Δu boxes)
     */
    template<typename Ref, size_t NXR, typename D>
    constexpr ColVec<NU, T> control(const Ref& y_ref, const ColVec<NXR, T>& x_ref, const ColVec<NU, T>& u_ref, const D& d_ahead) {
        static_assert(
            !(kExplicit && sizeof(Ref) > 0),
            "An explicit MPC's regions are solved about the target of a held reference: its law takes no planned trajectory (x_ref, u_ref). Run the online MPC for one."
        );
        const ColVec<NXL, T> ref = planned_state(x_ref, u_ref); // beside y_ref a difference from the target; a regulator's, absolute, less the point
        const auto&          ahead = reference_at(y_ref);       // about the point: y_ref less its value there
        const auto           du_ref = planned_move(x_ref, u_ref);
        const ColVec<NM, T>& d = disturbance_now(d_ahead);
        hold_measured(d);
        if constexpr (ND > 0 && kPoint) {
            return record(point_anchored_impl(ahead, first_of(ahead), detail::on_filter_model<NXE>(ref), u_ref, d_ahead, du_ref)); // under [d̂; d]
        } else if constexpr (ND > 0 && NM > 0) {
            target_.anchor(estimator, first_of(y_ref), detail::on_filter_model<NXE>(ref), u_ref, d); // under [d̂; d]
            return record(anchored_impl(ahead, d_ahead, du_ref));
        } else if constexpr (ND > 0) {
            target_.anchor(estimator, first_of(y_ref), detail::on_filter_model<NXE>(ref), u_ref);
            const auto x_dev = detail::leading<NXL>(detail::Access::at_command(estimator));
            const auto x_a = detail::leading<NXL>(estimator.anchor_state());
            const auto d_a = estimator.anchor_disturbance();
            return record(control_impl(ahead, ColVec<NXL, T>(x_dev + x_a), d_a, ColVec<ND, T>{}, x_a, estimator.anchor_input(), x_dev, d_ahead, du_ref));
        } else {
            const auto&          u_plan = planned_input(u_ref);
            const ColVec<NXL, T> x = law_state();
            const auto           t = steady(first_of(ahead), d); // the target's move with y_ref and d (a regulator's: with d alone), the trajectory added to it
            const auto           x_a = ColVec<NXL, T>(detail::leading<NXL>(t.x) + ref);
            return record(control_impl(ahead, x, d, ColVec<NM, T>{}, x_a, ColVec<NU, T>(t.u + u_plan), ColVec<NXL, T>(x - x_a), d_ahead, du_ref));
        }
    }

    /**
     * @brief Record the input the plant received, @p u_sat (after any downstream clamp or
     *        override, with any feedforward @p u_ff added outside the law): the next @ref predict
     *        holds it as the base of the next Δu and gives it to the estimator.
     *
     * The next move plans the total input from u_sat and returns the law's share, the planned
     * total less u_ff: adding u_ff back outside the law applies the plan, and the total lies in
     * the u box. Also seeds the held input for a bumpless transfer from another controller:
     * record the input that controller applied, and the next step moves from it.
     */
    constexpr void back_calculate(const ColVec<NU, T>& u_sat, const ColVec<NU, T>& u_ff = ColVec<NU, T>{}) {
        if constexpr (NDU > 0) { // last_command() reads the report from here: another input's move is not the plan's
            for (size_t j = 0; j < NU; ++j) {
                const T tol = T{4} * eps<T>() * (damp::abs(u_sat(j)) + damp::abs(u_ff(j)));
                move_cut_ = move_cut_ && damp::abs((u_sat(j) - u_ff(j)) - (applied_.applied(j) - applied_.feedforward(j))) <= tol;
            }
        }
        applied_.record(u_sat, u_ff);
    }

    /**
     * @brief One tick: predict(), update(y), then the move.
     * @param y_ref Reference on the outputs the target holds: held (ColVec<NREF>), or a Preview
     * @param d Measured disturbance (NM > 0; nothing otherwise): held over the horizon (ColVec<NM>), or a MeasuredPreview
     * @param y The measurement: the plant's outputs with an estimator, the state without
     * @return Input command u (clamped to the configured u and Δu boxes)
     */
    template<typename Ref, typename D>
    constexpr ColVec<NU, T> step(const Ref& y_ref, const D& d, const ColVec<NYM, T>& y) {
        predict();
        update(y);
        return control(y_ref, d);
    }

    /** @brief One tick: predict(), update(@p y), then control(@p y_ref, @p x_ref, @p u_ref, @p d), the feedforward form. */
    template<typename Ref, size_t NXR, typename D>
    constexpr ColVec<NU, T> step(const Ref& y_ref, const ColVec<NXR, T>& x_ref, const ColVec<NU, T>& u_ref, const D& d, const ColVec<NYM, T>& y) {
        predict();
        update(y);
        return control(y_ref, x_ref, u_ref, d);
    }

    /**
     * @brief In place of step(@p y_ref, @p d, @p y) while another source drives the plant: predict(),
     *        update(@p y), then @p u, the input applied now, held for the next predict as the base
     *        of the next move.
     *
     * The filter is anchored on the target for @p y_ref and takes @p d at its next predict, as control
     * would, so d̂ keeps learning the load; the delay states hold u. The first step after a track
     * plans from u_prev = u: Rdu and, with an ActuatorRateLimits, the Δu box shape the moves away from
     * it, and the first command is u when the plan at this state holds it. A u outside the u box is
     * held as the plant received it, for the filter: the QP's u rows pull the plan back inside, and
     * the safety clamp returns a command in the box whatever the solve. No QP is solved while
     * tracking: the solver's warm start stays as the last solve left it (a cached factor of H and
     * that solve's active set, a hint that costs iterations, never correctness), and last_qp_status()
     * and the input target are the last control's. qp_solver().reset() drops the
     * hint, and the factor with it.
     */
    template<typename Ref, typename D>
    constexpr void track(const ColVec<NU, T>& u, const Ref& y_ref, const D& d, const ColVec<NYM, T>& y) {
        track(u, y_ref, ColVec<NX, T>{}, ColVec<NU, T>{}, d, y);
    }

    /** @brief In place of step(@p y_ref, @p x_ref, @p u_ref, @p d, @p y), the feedforward form: track(@p u, @p y_ref, @p d, @p y) with the filter anchored about the planned point. Of a MeasuredPreview it reads the first value. */
    template<typename Ref, size_t NXR, typename D>
    constexpr void track(const ColVec<NU, T>& u, const Ref& y_ref, const ColVec<NXR, T>& x_ref, const ColVec<NU, T>& u_ref, const D& d_ahead, const ColVec<NYM, T>& y) {
        const ColVec<NM, T>& d = disturbance_now(d_ahead);
        predict();
        update(y);
        hold_measured(d);
        if constexpr (ND > 0) {
            anchor_filter(first_of(y_ref), detail::on_filter_model<NXE>(planned_state(x_ref, u_ref)), u_ref, d);
        } else {
            static_cast<void>(y_ref);
            static_cast<void>(x_ref);
            static_cast<void>(u_ref);
        }
        applied_.record(u, ColVec<NU, T>{});
        if constexpr (NDU > 0) {
            move_cut_ = false; // u is another source's
        }
    }

    // ---- references and input target ----------------------------------------------------

    /** @brief The reference @p y_ref as a tick runs on it: the Preview itself, or the held value (a ColVec<NREF>). */
    template<typename R>
    [[nodiscard]] static constexpr decltype(auto) reference_of(const R& y_ref) {
        if constexpr (damp::is_same_v<R, Preview>) {
            return (y_ref);
        } else {
            return ColVec<NREF, T>(Reference(y_ref).value);
        }
    }

    /**
     * @brief NP copies of one reference: the held-setpoint case of a preview. Built by copy-construction
     * (no element assignment), so it is a constant expression for a constinit controller.
     */
    [[nodiscard]] static constexpr Preview held(const ColVec<NREF, T>& y_ref) {
        return [&]<size_t... I>(damp::index_sequence<I...>) { return Preview{{(static_cast<void>(I), y_ref)...}}; }(damp::make_index_sequence<NP>{});
    }

    /** @brief NC copies of one input target. */
    [[nodiscard]] static constexpr InputPreview held_target(const ColVec<NU, T>& u) {
        return [&]<size_t... I>(damp::index_sequence<I...>) { return InputPreview{{(static_cast<void>(I), u)...}}; }(damp::make_index_sequence<NC>{});
    }

    /**
     * @brief Set the input target Ru pulls toward, in place of the target's input (physical units):
     *        held, or per move over the control horizon (InputTarget), until clear_input_target.
     *
     * An operating point of the application's (a preferred valve opening, the cheaper of two
     * actuators): Ru then trades it against the outputs, and an input target off the steady
     * input that holds y_ref leaves an offset.
     *
     * Refused (false, the target in force kept) for an entry that is not finite.
     */
    [[nodiscard]] constexpr bool set_input_target(const InputTarget& u_target) {
        if constexpr (kExplicit) {
            static_cast<void>(u_target);
            return false; // the regions are solved with Ru toward the target's input
        }
        for (const auto& u : u_target.u) {
            if (!mat::all_of(u, [](T v) { return damp::isfinite(v); })) {
                return false;
            }
        }
        u_target_ = u_target.u;
        follow_target_ = false;
        return true;
    }

    /** @brief Undo set_input_target: from the next control Ru pulls toward the target's input again, the default. */
    constexpr void clear_input_target() { follow_target_ = true; }

    // ---- limits -------------------------------------------------------------------------

    /** @brief Whether the law has rows or a clamp for a limit of the option kind @p Kind: those its design gave, and on a runtime that is not a `constexpr` design's Law those on u and d̂ too. */
    template<typename Kind>
    static constexpr bool holds_limit = (damp::is_same_v<Kind, design::kind::ActuatorLimits> && NUC > 0) || (damp::is_same_v<Kind, design::kind::ActuatorRateLimits> && NDU > 0)
                                     || (damp::is_same_v<Kind, design::kind::OutputLimits> && NYC > 0) || (damp::is_same_v<Kind, design::kind::StateLimits> && NXC > 0)
                                     || (damp::is_same_v<Kind, design::kind::CoupledLimits> && NCL > 0) || (damp::is_same_v<Kind, design::kind::DisturbanceLimits> && kDisturbanceLimit);

    /** @brief The limits on the command in force; unbounded on a law without an ActuatorLimits. */
    [[nodiscard]] constexpr design::ActuatorLimits<NU, T> actuator_limits() const { return detail::limit_option<design::ActuatorLimits<NU, T>>(limits()); }

    /** @brief The limits on the command's rate in force, per second. */
    [[nodiscard]] constexpr design::ActuatorRateLimits<NU, T> actuator_rate_limits() const
        requires(NDU > 0)
    {
        return detail::limit_option<design::ActuatorRateLimits<NU, T>>(limits());
    }

    /** @brief The limits on the outputs in force, with the design's list and softness. */
    [[nodiscard]] constexpr auto output_limits() const
        requires(NYC > 0)
    {
        using Option = design::OutputLimits<NYC, T>;
        return detail::listed_option<Option>(limits(), &Option::outputs, art().constraints.y_outputs, art().constraints.y_softness);
    }

    /** @brief The limits on the states in force, with the design's list and softness. */
    [[nodiscard]] constexpr auto state_limits() const
        requires(NXC > 0)
    {
        using Option = design::StateLimits<NXC, T>;
        return detail::listed_option<Option>(limits(), &Option::states, art().constraints.x_states, art().constraints.x_softness);
    }

    /** @brief The limits on the combinations in force, with the design's rows and softness: Edu per second, to rounding. */
    [[nodiscard]] constexpr auto coupled_limits() const
        requires(NCL > 0)
    {
        auto o = detail::limit_option<design::CoupledLimits<NCL, Matrix<NCL, NU, T>, Matrix<NCL, NU, T>, Matrix<NCL, NY, T>, T>>(limits());
        o.Eu = art().coupling.Eu;
        o.Edu = art().coupling.Edu * art().Ts; // held per step
        o.Ey = art().coupling.Ey;
        o.softness = art().coupling.softness;
        return o;
    }

    /** @brief The limits on the disturbance estimate d̂ in force; unbounded on a law without a DisturbanceLimits. */
    [[nodiscard]] constexpr design::DisturbanceLimits<ND, T> disturbance_limits() const
        requires(ND > 0)
    {
        return detail::limit_option<design::DisturbanceLimits<ND, T>>(limits());
    }

    /**
     * @brief Change the limits of the design's kinds given in @p opts (MATLAB®'s online constraints), and
     *        keep the others
     *
     * The QP keeps its Hessian, constraint matrix, scaling and softness; the bound vector and the
     * fallback clamp take the new limits from the next control, and the next update clamps d̂
     * into its own. On an integer input a limit on u becomes the integers inside it, and one on
     * Δu the whole steps. Refused (false, limits unchanged) when an end is NaN or ±Inf or a
     * lower end is above its upper one, for another list, softness, or coupled row than the design's
     * (same_rows), for an integer input's with no integer in it or whose rate allows
     * less than a step a tick, for a hard coupled limit on the inputs alone that no input inside their
     * limits meets (each row alone: rows that conflict with one another, which the design refuses, are
     * taken here), and on a design with a terminal invariant set, which was
     * built for the design's u, Δu, output, and state limits, when one of those is not the one in
     * force. A kind the law has no rows and no clamp for (holds_limit) does not compile.
     * @note One context owns a law: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename... Opts>
        requires(sizeof...(Opts) > 0)
    [[nodiscard]] constexpr bool set_limits(const Opts&... opts) {
        return detail::set_limit_options<detail::mpc_limit_kinds>(*this, opts...);
    }

    /** @brief The limits in force as the law holds them: the design's, or the last set_limits' (detail::Access). */
    [[nodiscard]] constexpr Limits limits() const {
        const auto& c = art_.limits();
        if constexpr (kDisturbanceLimit) {
            return {actuator_box(c), c.actuator_rate, c.output, c.state, c.coupled, disturbance_lim_};
        } else {
            return {actuator_box(c), c.actuator_rate, c.output, c.state, c.coupled, Bounds<ND, T>{}};
        }
    }

    /**
     * @brief Whether a limit on an output or a state, or a coupled one, held the last plan off its reference: one of
     *        their rows was active in its QP, with a positive multiplier, at any period of the horizon
     *
     * An active row anywhere shapes the first move, and with fewer moves than periods a plan on a limit may have it active
     * late in the horizon alone: with 4 moves over 20 periods, at the 13th and the 14th, and at none of the first ones. It
     * is read off the active set the solver keeps to start the next solve from, and costs the law nothing. An explicit
     * MPC, a branch and bound (integer inputs), and another solver keep none, and do not say.
     */
    [[nodiscard]] constexpr bool reference_cut() const
        requires(S.nyc + S.nxc + S.ncl > 0 && requires { requires detail::Access::has_active_rows<decltype(qp_.solver)>; })
    {
        return detail::Access::active_row(qp_.solver, MpcRows<S>::y, MpcRows<S>::terminal);
    }

    /** @brief The box on one tick's move, the limits' rate times T_s, formed where they are set (Access). */
    [[nodiscard]] constexpr Bounds<NDU, T> actuator_move() const
        requires(NDU > 0)
    {
        return move_.value();
    }

    /** @brief Puts @p lim in force, or refuses it: false, nothing changed (set_limits). */
    [[nodiscard]] constexpr bool take_limits(const Limits& lim) {
        if (!lim.disturbance.valid() || (ND > 0 && !kDisturbanceLimit && detail::bounds_anything(lim.disturbance)) || !limits_into(art_, lim, point_)) {
            return false;
        }
        if constexpr (!kLimitsFixed) {
            move_ = move_of(art(), art_.limits());
        }
        take_disturbance_limits(lim.disturbance);
        return true;
    }

    /** @brief Whether the list, the softness, and the rows of the limit option @p o are the design's, which the QP's rows were built for (set_limits). */
    template<typename Option>
    [[nodiscard]] constexpr bool same_rows(const Option& o) const {
        using Kind = Option::option_kind;
        if constexpr (damp::is_same_v<Kind, design::kind::OutputLimits>) {
            return detail::same_listed(art().constraints.y_outputs, art().constraints.y_softness, o.outputs, o.softness);
        } else if constexpr (damp::is_same_v<Kind, design::kind::StateLimits>) {
            detail::check_planned_states<Option>();
            return !detail::outer_given(o) && detail::same_listed(art().constraints.x_states, art().constraints.x_softness, o.states, o.softness);
        } else if constexpr (damp::is_same_v<Kind, design::kind::CoupledLimits>) {
            constexpr bool kSized = detail::coupled_limits_sized<NU, NY, Option>;
            static_assert(kSized, "The CoupledLimits given to set_limits has the design's rows: .Eu and .Edu with a column for each input of the plant, and .Ey one for each output.");
            const auto& held = art().coupling;
            const auto  given = detail::coupled_rows<damp::remove_cvref_t<decltype(held)>, NU, NY, T>(o);
            return detail::same_entries(held.Eu, given.Eu) && detail::same_entries(Matrix<NCL, NU, T>(held.Edu * art().Ts), given.Edu) && detail::same_entries(held.Ey, given.Ey)
                && detail::same_entries(held.softness.lower, given.softness.lower) && detail::same_entries(held.softness.upper, given.softness.upper);
        } else {
            static_cast<void>(o);
            return true;
        }
    }

    // ---- state --------------------------------------------------------------------------

    /** @brief Reset the controller memory (the held input returns to zero, to u_op about an operating point), and return a state estimate to its start. */
    constexpr void reset() {
        applied_ = detail::AppliedRecord<NU, T>{};
        if constexpr (NDU > 0) {
            move_cut_ = false;
        }
        if constexpr (kHeldMeasured) {
            measured_ = ColVec<NM, T>{};
        }
        if constexpr (estimated) {
            estimator.reset();
        } else if constexpr (NID > 0) {
            x_ = MeasuredState{}; // no input on its way, as the held input
        }
        reset_to_point();
        last_qp_status_ = QPStatus::Success;
        last_iterations_ = 0;
        last_slack_ = T{0};
        last_cost_ = T{0};
        if constexpr (kFree) {
            qp_.f = ColVec<NMOVES, T>{}; // what last_cost() reads
        }
    }

    /** @brief The last command, or after a back_calculate the input it reported: what the next predict holds as the base of the next Δu; a number on a law with one input. */
    [[nodiscard]] constexpr decltype(auto) last_command() const { return detail::held_command(applied_.applied); }

    /**
     * @brief Whether the last command is at a limit of the law's, on one of its inputs: at an end of its
     *        ActuatorLimits, or its move from the input before it at an end of its ActuatorRateLimits
     *
     * It is about what last_command() reads: after a back_calculate the input reported, and after a track the one
     * tracked. A plan is on an end to its solver's tolerance (end_room).
     */
    [[nodiscard]] constexpr bool saturated() const {
        bool at = false;
        if constexpr (NUC > 0) {
            at = detail::at_an_end(actuator_box(art_.limits()), applied_.applied, end_room(applied_.applied));
        }
        if constexpr (NDU > 0) {
            at = at || move_cut_;
        }
        return at;
    }

    /** @brief The input target of the first move (physical units): the one set_input_target set, else the target's input the last control used (zero before it, u_op about an operating point); a number on a law with one input. */
    [[nodiscard]] constexpr decltype(auto) input_target() const { return detail::held_command(u_target_[0]); }
    /** @brief The input target of every move over the control horizon, as input_target(). */
    [[nodiscard]] constexpr const InputPreview& input_target_preview() const { return u_target_; }
    /** @brief The status of the last QP solve, or Refused for a tick on a law that is not valid(). */
    constexpr QPStatus last_qp_status() const { return last_qp_status_; }

    /**
     * @brief What the filter did with the last reading: ok, refused where it was not finite, or rejected by an InnovationGate. The law
     *        then plans from the filter's prediction
     */
    constexpr UpdateStatus last_status() const
        requires estimated
    {
        return estimator.last_status();
    }

    /** @brief The sample time of the design, 0 on a law with no design. */
    [[nodiscard]] constexpr T sample_time() const { return art().Ts; }

    /** @brief False when default-constructed (no design) and when built from a failed design: control holds the last input, last_qp_status() Refused. */
    [[nodiscard]] constexpr bool valid() const { return art().success; }
    /** @brief The iterations of the last QP solve. */
    [[nodiscard]] constexpr size_t last_iterations() const { return last_iterations_; }
    /** @brief Soft-constraint slack ε from the last solve (0 = no output bound was relaxed) */
    [[nodiscard]] constexpr T last_slack() const { return last_slack_; }
    /** @brief QP objective ½ζᵀHζ + fᵀζ from the last solve (for a Lyapunov / monotonicity check). A law without a limit forms it on this call, O((NC·NU)³), not on the tick. */
    [[nodiscard]] constexpr T last_cost() const {
        if constexpr (kFree) {
            const auto z = mat::cholesky_solve(art().H, qp_.f);
            return z ? static_cast<T>(-0.5) * qp_.f.dot(*z) : T{0};
        } else {
            return last_cost_;
        }
    }

    /** @brief The filter's estimate of the law's model state, absolute (with an InputDelay, its delay states too). */
    constexpr ColVec<NXL, T> state_estimate() const
        requires(estimated)
    {
        return detail::leading<NXL>(estimator.state_estimate());
    }

    /** @brief The estimated disturbance d̂ (what the integrating model has absorbed), a number where there is one. */
    [[nodiscard]] constexpr detail::reported_t<ND, T> disturbance_estimate() const
        requires(ND > 0)
    {
        return estimator.disturbance_estimate();
    }

    /** @brief The solver policy on this law's QP, sized (WarmStartActiveSetSolver::On by default), with its warm start and factor. A law without a limit solves no QP and has none, and one with integer inputs keeps no warm start. */
    [[nodiscard]] constexpr auto& qp_solver()
        requires(!kFree && !kExplicit && !kInteger)
    {
        return qp_.solver;
    }
    /** @brief The same, read only. */
    [[nodiscard]] constexpr const auto& qp_solver() const
        requires(!kFree && !kExplicit && !kInteger)
    {
        return qp_.solver;
    }
    /** @brief An explicit MPC's piecewise-affine law, read only: its regions, their maps, and its range, a constant of the type on a `constexpr` design's Law. */
    [[nodiscard]] constexpr const auto& qp_solver() const
        requires(kExplicit)
    {
        return qp_.table.value();
    }

    // ---- operating point ----------------------------------------------------------------

    /**
     * @brief The operating point the law runs about, the plant's: x_op on its states, u_op and y_op
     *        (a design that took one)
     */
    [[nodiscard]] constexpr design::OperatingPoint<NX, NU, NY, T> operating_point() const
        requires kPoint
    {
        return {detail::leading<NX>(point_.value().x), point_.value().u, point_.value().y};
    }

    /**
     * @brief Move the operating point to @p op (any scalar), the plant's, keeping the QP, the
     *        filter's gain and the target's maps: the law then runs about @p op as design::mpc would
     *        have posed it there on the same deviation model
     *
     * The QP's rows become the limits in force less the new point, so the limits stay absolute; a
     * target moves with it (its steady state is its move from the point, SteadyStateTarget::shift,
     * with y_ref less its value at the new point), and a filter's point too, its estimate kept where it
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
        requires(kPoint && (!estimated || requires(Estimator& e, const design::OperatingPoint<NX, NU, NY, T>& p) { e.set_operating_point(p); }))
    [[nodiscard]] constexpr bool set_operating_point(const design::OperatingPoint<GX, GU, GY, U>& op) {
        static_assert(
            (GX == 0 || GX == NX) && (GU == 0 || GU == NU) && (GY == 0 || GY == NY),
            "The point is the plant's: .x one entry per state, .u one per input, .y one per output."
        );
        static_assert(
            GY == NY || !kPointOutput,
            "This law reads the point's y (its filter's readings, y_ref in y's units, or its output limits): give .y, as linearize's point holds it."
        );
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
        if (!detail::point_finite(p) || kLimitsFixed) {
            return false;
        }
        if constexpr (!kLimitsFixed) {
            if constexpr (estimated) {
                if (!estimator.set_operating_point(p)) { // the plant's point: the filter places it on its own model
                    return false;
                }
            }
            HeldPoint moved = point_.value();
            place_point(moved, p);
            point_.set(moved);
            detail::mpc_box_bounds(art_.bounds(), art(), about_point(limits(), art(), point_));
        }
        return true;
    }

    // ---- a table's designs --------------------------------------------------------------

    /**
     * @brief What the law takes of its design, for a table that switches designs (design::schedule): the
     *        QP with its solver prepared, the target's maps, the scales, and the point. The limits in
     *        force, the memory, and the filter's model and gain are not in it.
     */
    struct Regime {
        [[no_unique_address]] Point     point{};       ///< The operating point
        Artifacts                       art{};         ///< The QP, its bounds the design's limits about the point
        QP                              qp{};          ///< The solver with H factored and the rows read
        [[no_unique_address]] Target    target{};      ///< The target's maps
        [[no_unique_address]] HeldMap   y_r{};         ///< The target's outputs per unit reference
        [[no_unique_address]] InvScaleU inv_scale_u{}; ///< 1/s_u
        [[no_unique_address]] InvScaleY inv_scale_y{}; ///< 1/s_y
    };

    /** @brief The regime of the design the law was built from. */
    [[nodiscard]] constexpr Regime regime() const { return {point_, art(), qp_, target_, y_r_, inv_scale_u_, inv_scale_y_}; }

    /**
     * @brief Put the regime @p next in force, the design of a law of this type with this one's limits,
     *        period, and lists of outputs, states, and integer inputs (schedule_family::same_rest)
     *
     * It is a copy: nothing is condensed or factored. The memory is absolute and stays: the input
     * applied, from which the next move starts, the measured state with its delay states, the filter's
     * estimate (which refit_filter has moved onto the next model where it holds a d̂), an input target
     * set, and the solver's last active set, a hint for the next solve. So do the limits in force: where
     * a set_limits moved them, the new QP's rows are written from them.
     */
    constexpr void take_regime(const Regime& next) {
        const Limits lim = limits();
        point_ = next.point;
        art_ = QpData{next.art};
        static_cast<void>(limits_into(art_, lim, point_)); // never refused: boxes this law already held, and with an invariant set the design's own
        if constexpr (requires { qp_.take(next.qp); }) {
            qp_.take(next.qp);
        } else {
            qp_ = next.qp; // no warm start to keep
        }
        target_ = next.target;
        y_r_ = next.y_r;
        inv_scale_u_ = next.inv_scale_u;
        inv_scale_y_ = next.inv_scale_y;
        if constexpr (estimated && kPoint) {
            static_cast<void>(estimator.set_operating_point(operating_point())); // finite: a design's
        }
    }

    /**
     * @brief Ahead of take_regime(@p next) and of the filter's next model @p model: the filter's estimate
     *        moved so that the next model predicts the same motion under the input applied, as the loop's
     *        plant did not change with the design (FixedGainObserver::refit, whose @p inverse is the
     *        next model's)
     */
    template<typename Model, typename Inverse>
    constexpr void refit_filter(const Regime& next, const Model& model, const Inverse& inverse)
        requires(ND > 0)
    {
        if constexpr (kPoint) {
            const design::OperatingPoint<NX, NU, NY, T> at{detail::leading<NX>(next.point.value().x), next.point.value().u, next.point.value().y};
            detail::Access::refit(estimator, model, filter_input(), inverse, at);
        } else {
            detail::Access::refit(estimator, model, filter_input(), inverse);
        }
    }

    // ---- a redesign ---------------------------------------------------------------------

    /** @brief The law takes a redesign whose QP is a @p QP (set_gains): its data are members, and the QP is of its shape, with u rows or without them where it holds none. */
    template<typename QP>
    static constexpr bool takes_redesign = !Slots::constant && !kExplicit && detail::with_bounded_inputs(QP::shape, NUC) == S;

    /**
     * @brief Put the design @p result in force on a law that runs, its memory and its limits kept
     *        (MPC::set_gains): false, nothing changed, for one it does not take
     *
     * The filter takes its design as its own set_gains(res) does, its estimate kept: a table's switch moves it
     * (refit_filter), as there the model jumps and the plant does not. The solver keeps its last active set.
     */
    template<typename Observer>
        requires(!Slots::constant && !kExplicit)
    [[nodiscard]] constexpr bool take_redesign(const ResultWith<Observer>& result) {
        const auto& next = result.mpc;
        const auto& held = art();
        if (next.Ts != held.Ts || !same_list(next.constraints.y_outputs, held.constraints.y_outputs) || !same_list(next.constraints.x_states, held.constraints.x_states)) {
            return false;
        }
        if constexpr (kInteger) {
            if (!same_list(next.integer_inputs, held.integer_inputs)) {
                return false;
            }
        }
        if constexpr (NCL > 0) { // what the ends in force are on
            if (!(next.coupling.Eu == held.coupling.Eu && next.coupling.Edu == held.coupling.Edu && next.coupling.Ey == held.coupling.Ey)) {
                return false;
            }
        }
        const Point at = point_of(result);
        QpData      qp{next};
        if (!limits_into(qp, limits(), at)) {
            return false;
        }
        if constexpr (estimated) {
            if (!estimator.set_gains(result.estimator)) { // all or none, and nothing of the law's is in force yet
                return false;
            }
        }
        point_ = at;
        art_ = qp;
        move_ = move_of(art(), art_.limits());
        y_r_ = held_map(art(), take_target(result.target));
        inv_scale_u_ = InvScaleU{reciprocals(art().scale_u)};
        inv_scale_y_ = output_reciprocals(art());
        if constexpr (kFree || kInteger) {
            prepare_solver();
        } else {
            qp_.renew(art().H, art().A_con);
        }
        return true;
    }

private:
    /** @brief The design's QP as designed: its bounds and limits in force are art_.bounds() and art_.limits(). */
    [[nodiscard]] constexpr const Artifacts& art() const { return art_.value(); }

    // ---- construction -------------------------------------------------------------------

    /** @brief A design's point as the law holds it (nothing without one). */
    template<typename Observer>
    [[nodiscard]] static constexpr Point point_of(const ResultWith<Observer>& result) {
        if constexpr (kPoint) {
            HeldPoint p{};
            if constexpr (NREF > 0) {
                p.ref.map = result.reference_map;
            }
            place_point(p, result.operating_point);
            return Point{p};
        } else {
            static_cast<void>(result);
            return Point{};
        }
    }

    /** @brief The plant's point @p op into @p p: on the law's model (filter_point), and y_ref's value there through the map @p p holds (point_reference). */
    static constexpr void place_point(HeldPoint& p, const design::OperatingPoint<NX, NU, NY, T>& op) {
        p.x = detail::filter_point<NXL, NU, NID>(op).x;
        p.u = op.u;
        p.y = op.y;
        if constexpr (NREF > 0) {
            p.ref.y_ref = detail::point_reference<NID>(p.ref.map, op, Matrix<0, NXL, T>{}, Matrix<0, NU, T>{});
        }
    }

    /** @brief The absolute limits @p lim as the QP @p a's rows read them about the point @p p: less the point (mpc_limits_about), themselves without one. */
    [[nodiscard]] static constexpr Limits about_point(const Limits& lim, const Artifacts& a, const Point& p) {
        if constexpr (kPoint) {
            ColVec<NCL, T> coupled_op{};
            if constexpr (NCL > 0) {
                coupled_op = a.coupling.at(p.value().u, p.value().y);
            }
            return detail::mpc_limits_about(lim, a.constraints.y_outputs, a.constraints.x_states, p.value().x, p.value().u, p.value().y, coupled_op);
        } else {
            static_cast<void>(a);
            static_cast<void>(p);
            return lim;
        }
    }

    /** @brief 1/@p s entry by entry, 0 where a scale is not finite and positive (a failed design's). */
    template<size_t N>
    static constexpr ColVec<N, T> reciprocals(const ColVec<N, T>& s) {
        ColVec<N, T> out{};
        for (size_t i = 0; i < N; ++i) {
            out(i) = damp::finite_positive(s(i)) ? (T{1} / s(i)) : T{0};
        }
        return out;
    }

    /** @brief The reciprocals of the output scales of the QP @p a, where a reference is scaled (NZ > 0). */
    [[nodiscard]] static constexpr InvScaleY output_reciprocals(const Artifacts& a) {
        if constexpr (NZ > 0) {
            return InvScaleY{reciprocals(a.scale_y)};
        } else {
            static_cast<void>(a);
            return InvScaleY{};
        }
    }

    /** @brief The fallback clamp's box on Δu for the QP `a` (mpc_move_box): the rate per second of the limits @p lim in force times its T_s, formed with the limits (none without an ActuatorRateLimits). */
    template<typename Held>
    [[nodiscard]] static constexpr ActuatorMove move_of(const Artifacts& a, const Held& lim) {
        if constexpr (NDU > 0) {
            return ActuatorMove{detail::mpc_move_box(a, lim.actuator_rate)};
        } else {
            static_cast<void>(a);
            static_cast<void>(lim);
            return ActuatorMove{};
        }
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

    /** @brief The tick's QP on the solver @p policy; a QP without rows takes none. */
    [[nodiscard]] static constexpr QP make_qp(const Solver& policy) {
        if constexpr (kFree || kInteger) {
            static_cast<void>(policy);
            return QP{};
        } else {
            return QP(policy);
        }
    }

    /** @brief The QP of a design, refused with the design when its filter or target was: valid() is false and control holds its input. */
    template<typename Observer>
    [[nodiscard]] static constexpr QpData artifacts_of(const ResultWith<Observer>& result, const Point& p) {
        QpData     held{result.mpc};
        Artifacts& a = held.art;
        if (!result.success && a.success) {
            a.success = false;
            a.status = result.status;
        }
        if (a.success && !limits_into(held, result.limits, p)) {
            a.success = false; // limits edited on the result into ones the law cannot take
            a.status = design::DesignStatus::invalid_parameter;
        }
        return held;
    }

    /**
     * @brief The target's outputs per unit reference, C·Nₓ (0 < NZ < NY): a step of the preview
     *        moves the QP's reference on every output by it, the held outputs by the step of y_ref.
     */
    [[nodiscard]] static constexpr HeldMap held_map(const Artifacts& a, const Target& t) {
        if constexpr (kSomeHeld) {
            HeldMap m{};
            for (size_t i = 0; i < NY; ++i) {
                for (size_t j = 0; j < NREF; ++j) {
                    T sum{0};
                    for (size_t k = 0; k < NXL; ++k) {
                        sum += a.C(i, k) * t.target_y_ref(k, j);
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

    /** @brief Takes the runtime target from its design, refused only by the constructor; nothing for a regulator without a disturbance. @return The target */
    constexpr const Target& take_target(const TargetResult& design) {
        target_ = Target{};
        if constexpr (kTarget) {
            target_.target_d = design.target_d;
            if constexpr (NREF > 0) {
                target_.target_y_ref = design.target_y_ref;
            }
        } else {
            static_cast<void>(design);
        }
        return target_;
    }

    /** @brief A design the law does not run (failed, or its limits refused) does not compile when constant-evaluated. */
    template<typename Observer>
    constexpr void refuse_unusable(const ResultWith<Observer>& result) const {
        if (!valid() && damp::is_constant_evaluated()) {
            refuse_failed_design(result.success ? art().status : result.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
    }

    /** @brief d̂'s box @p lim, where held (built, then moved in: see StateFeedbackCore::set_limits). */
    constexpr void take_disturbance_limits(const Bounds<ND, T>& lim) {
        if constexpr (kDisturbanceLimit) {
            disturbance_lim_ = Bounds<ND, T>(lim);
        } else {
            static_cast<void>(lim);
        }
    }

    /** @brief About an operating point, the law's memory as it starts: the held input, the input target and on a measured state each input delay state at u_op (the deviation law's 0). */
    constexpr void start_memory() {
        if constexpr (kPoint) {
            applied_.emit(point_.value().u);
            u_target_ = held_target(point_.value().u);
            if constexpr (!estimated) {
                x_ = point_.value().x; // the plant at the point until the first update, the inputs on their way at u_op
            }
        }
    }

    /** @brief About an operating point, the memory reset() returns to: the held input at u_op, and on a measured state with input delays the plant at the point and each delay state at u_op (the deviation law's 0); nothing without a point. */
    constexpr void reset_to_point() {
        if constexpr (kPoint) {
            applied_.emit(point_.value().u); // the held input at u_op: the deviation law's 0
            if constexpr (!estimated && NID > 0) {
                x_ = point_.value().x; // the delay states at u_op, the plant at the point with them, as without a point they are 0
            }
        }
    }

    /**
     * @brief What the solver reads of the QP that no tick changes, formed where the law is built
     *        (TickSolver::prepare): a law built at compile time does not factor H or read A on its first tick.
     */
    constexpr void prepare_solver() {
        if constexpr (kFree) {
            take_free_gain();
        } else if constexpr (kInteger) {
            if (valid()) {
                detail::integer_solver_t<S, T> solver{};
                if constexpr (kAllInteger) {
                    solver.prepare(art().H, art().A_con);
                } else {
                    damp::array<bool, NZ1> whole{};
                    for (size_t m = 0; m < NC; ++m) {
                        for (const size_t j : art().integer_inputs) {
                            if (j < NU) {
                                whole[(m * NU) + j] = true;
                            }
                        }
                    }
                    solver.prepare(art().H, whole);
                }
                qp_ = QP{solver};
            }
        } else if constexpr (!kExplicit) {
            if (valid()) {
                qp_.prepare(art().H, art().A_con);
            }
        }
    }

    /** @brief The first move of a QP without rows per unit gradient, −S_u·[I 0]·H⁻¹, formed where the law is built. */
    constexpr void take_free_gain()
        requires(kFree)
    {
        Matrix<NMOVES, NU, T> first{};
        for (size_t j = 0; j < NU; ++j) {
            first(j, j) = T{1};
        }
        const auto rows = mat::cholesky_solve(art().H, first); // H⁻¹ is symmetric: its first columns
        if (!rows) {
            art_.art.success = false; // not a design's H, which factored
            return;
        }
        for (size_t j = 0; j < NU; ++j) {
            for (size_t c = 0; c < NMOVES; ++c) {
                qp_.gain(j, c) = -(*rows)(c, j) * art().scale_u(j);
            }
        }
    }

    // ---- the tick helpers ---------------------------------------------------------------

    /** @brief Keep the measured disturbance @p d for the filter's next predict (nothing on the measured state, which has no filter to move). */
    constexpr void hold_measured(const ColVec<NM, T>& d) {
        if constexpr (kHeldMeasured) {
            measured_ = d;
        } else {
            static_cast<void>(d);
        }
    }

    /** @brief The filter's d̂ in the law's limits, where it has them. */
    constexpr void limit_estimate()
        requires estimated
    {
        if constexpr (kDisturbanceLimit) {
            detail::Access::limit_disturbance(estimator, disturbance_lim_);
        }
    }

    /** @brief What the filter's next predict holds: the input applied, with the measured disturbance the last control took after it. */
    [[nodiscard]] constexpr decltype(auto) filter_input() const {
        if constexpr (kHeldMeasured) {
            return detail::stacked(applied_.applied, measured_);
        } else {
            return (applied_.applied);
        }
    }

    /** @brief The input the next move is from: the input applied itself (no copy), or with integer inputs the integer nearest it on those. */
    [[nodiscard]] constexpr decltype(auto) held_input() const {
        if constexpr (kInteger) {
            return rounded(applied_.applied);
        } else {
            return (applied_.applied);
        }
    }

    /** @brief @p u, an input or a move, with the nearest integers on the integer inputs. */
    constexpr ColVec<NU, T> rounded(ColVec<NU, T> u) const
        requires(kInteger)
    {
        for (const size_t j : art().integer_inputs) {
            if (j < NU) {
                u(j) = detail::round_scalar(u(j));
            }
        }
        return u;
    }

    /** @brief The command @p u, the input applied until a back_calculate says otherwise. */
    constexpr ColVec<NU, T> record(const ColVec<NU, T>& u) {
        applied_.emit(u);
        return u;
    }

    /**
     * @brief The QP about the target (x_t, u_t): @p x the state for the bounds,
     *        @p x_dev = x − x_t for the gradient, @p dq the disturbance channels (absolute), the
     *        estimated then the measured, and @p dq_dev their deviation from the target's (zero:
     *        the target holds under both). @p y_ref is held (a ColVec<NREF>) or a Preview, by its type.
     *
     * About an operating point @p x, @p x_t, @p u_t and @p y_ref come as deviations from it, each
     * formed by its caller from what the law took absolute (law_state, steady, reference_at), and
     * the held input comes less u_op here. No absolute state or target is formed on the way.
     *
     * A MeasuredPreview @p d_ahead moves the plan by its moves from the value now, which @p dq holds.
     *
     * A planned move @p du_ref (planned_move; no entries: none) is free: the QP's first move is what u
     * moves beyond it, from the held input with it added, and the limit on Δu₀ comes less it.
     */
    template<typename Ref, typename D, size_t NPM = 0>
    constexpr ColVec<NU, T> control_impl(
        const Ref&            y_ref,
        const ColVec<NXL, T>& x,
        const ColVec<NDM, T>& dq,
        const ColVec<NDM, T>& dq_dev,
        const ColVec<NXL, T>& x_t,
        const ColVec<NU, T>&  u_t,
        const ColVec<NXL, T>& x_dev,
        const D&              d_ahead,
        const ColVec<NPM, T>& du_ref = ColVec<NPM, T>{}
    ) {
        if (!valid()) { // no design: its scale factors are zero, so it holds the last input
            last_qp_status_ = QPStatus::Refused;
            return ColVec<NU, T>(applied_.applied - applied_.feedforward);
        }
        if constexpr (kExplicit && !kFree) {
            return explicit_move(y_ref, x, dq, u_t);
        } else {

            // x̃0 = [x; u'_prev; d] for the bounds, and its deviation from the target for the gradient.
            ColVec<NXA, T> xa{detail::unfilled};
            ColVec<NXA, T> xa_dev{detail::unfilled};
            for (size_t i = 0; i < NXL; ++i) {
                xa(i) = x(i);
                xa_dev(i) = x_dev(i);
            }
            const auto& u_from = held_input();
            const auto& u_held = less_point_u(u_from); // about an operating point the QP's x̃0 is the deviation from it: u'_prev − u'_op
            const auto& u_prev = plus_move(u_held, du_ref);
            for (size_t j = 0; j < NU; ++j) {
                xa(NXL + j) = u_prev(j) * inv_scale_u_.value()(j);
                xa_dev(NXL + j) = (u_prev(j) - u_t(j)) * inv_scale_u_.value()(j);
            }
            for (size_t j = 0; j < NDM; ++j) {
                xa(NXL + NU + j) = dq(j);
                xa_dev(NXL + NU + j) = dq_dev(j);
            }

            const auto              d_moves = disturbance_moves(d_ahead);
            const ColVec<NMOVES, T> f_z = gradient(y_ref, xa_dev, u_t, d_moves);
            if constexpr (kFree) {
                return ColVec<NU, T>((applied_.applied + free_move(f_z, du_ref)) - applied_.feedforward);
            } else {
                // the target's output (its deviation from y_op about a point), with any estimated output bias: the terminal set's rows alone read it
                ColVec<NY, T> y_t{detail::unfilled};
                if constexpr (NT_max > 0) {
                    y_t = art().C * x_t;
                    if constexpr (NDM > 0) {
                        y_t = y_t + (art().Cd * dq);
                    }
                } else {
                    static_cast<void>(x_t);
                }
                ColVec<NZ1, T> f{};
                for (size_t i = 0; i < NMOVES; ++i) {
                    f(i) = f_z(i);
                }
                Bounds<NI1, T> b = bounds(xa, xa_dev, y_t, u_t); // the terminal set's target about the point
                if constexpr (d_moves.rows() > 0 && Artifacts::NIX > 0) {
                    move_bounds(b, d_moves);
                }
                if constexpr (NT_max > 0 && NREF > 0 && damp::is_same_v<Ref, Preview>) {
                    move_terminal_set(b, ColVec<NREF, T>(y_ref[NP - 1] - y_ref[0]));
                }
                if constexpr (NPM > 0 && NDU > 0) {
                    for (size_t j = 0; j < NU; ++j) {
                        shift_bounds(b, j, -du_ref(j) * inv_scale_u_.value()(j)); // Δu₀ within its limit, the planned move in it
                    }
                }
                if constexpr (NPM > 0 && NCL > 0) {
                    const ColVec<NCL, T> planned = art().coupling.Edu * du_ref; // Δu₀'s share of the coupled limits now, the planned move in it
                    for (size_t g = 0; g < NCL; ++g) {
                        b.lower(MpcRows<S>::coupled + g) -= planned(g) / art().coupling.scale(g);
                        b.upper(MpcRows<S>::coupled + g) -= planned(g) / art().coupling.scale(g);
                    }
                }

                // The default WarmStartActiveSetSolver caches chol(H) across ticks and
                // seeds each solve with the previous active set; the artifacts' QP
                // matrices are constant by construction, so its cache contract holds.
                const auto qp = [&] {
                    if constexpr (kAllInteger) {
                        return qp_.value().solve(art().H, f, art().A_con, b, art().max_iterations);
                    } else if constexpr (kInteger) {
                        return qp_.value().solve(search_, art().H, f, art().A_con, b, art().max_iterations);
                    } else {
                        return qp_.solve(art().H, f, art().A_con, b, art().max_iterations);
                    }
                }();
                last_qp_status_ = qp.status;
                last_iterations_ = qp.iterations;
                if constexpr (Artifacts::NS > 0) {
                    last_slack_ = qp.x(NMOVES) * art().scale_slack; // back to the limits' own units
                }
                last_cost_ = qp.objective;

                bool take = qp.status == QPStatus::Success || (kInteger && qp.success); // an integer plan of a search that stopped early meets every row
                if (!take && (qp.status == QPStatus::MaxIterations || qp.status == QPStatus::Degenerate || qp.status == QPStatus::Infeasible)) {
                    take = !hard_row() || qp_primal_feasible(qp.x, b);
                }
                ColVec<NU, T> du{};
                if (take) {
                    for (size_t j = 0; j < NU; ++j) {
                        du(j) = qp.x(j) * art().scale_u(j); // back to physical units
                    }
                    if constexpr (NPM > 0) {
                        du += du_ref;
                    }
                }
                if constexpr (NCL > 0) {
                    if (!take && (qp.status == QPStatus::MaxIterations || qp.status == QPStatus::Degenerate || qp.status == QPStatus::Infeasible)) { // finite data
                        du = onto_coupled_limits(b, du_ref);
                    }
                }
                return clamped(du);
            }
        }
    }

    /**
     * @brief The input held on a tick without a plan, @p du_ref the plan's own move: the QP's rows of the
     *        coupled limits now, on their bounds @p b, say what the next command may be, and the move is
     *        the one from the input held onto the hard ones it is past, in the QP's units
     *
     * An input past a hard limit has to move, or the QP that starts from it stays infeasible: a budget
     * that set_limits lowered by more than an ActuatorRateLimits allows in a tick. Each row past its end
     * takes the shortest move onto it, whole steps on an integer input, in turn, for up to 8 passes over the
     * rows (the method of alternating projections, whose error halves on each pass between two sides of an
     * octagon). The clamp follows: the box on u, and the rate, which spreads a large move over ticks.
     *
     * @see "The method of successive projection for finding a common point of convex sets" (Bregman,
     *      1965), Soviet Mathematics Doklady 6
     */
    template<size_t NPM>
    constexpr ColVec<NU, T> onto_coupled_limits(const Bounds<NI1, T>& b, const ColVec<NPM, T>& du_ref) const
        requires(S.ncl > 0)
    {
        ColVec<NU, T> z{}; // the QP's first move: 0 less the planned one
        if constexpr (NPM > 0) {
            for (size_t j = 0; j < NU; ++j) {
                z(j) = -du_ref(j) * inv_scale_u_.value()(j);
            }
        }
        constexpr T tol = T{32} * eps<T>();
        bool        moved = true;
        for (size_t pass = 0; pass < 8 && moved; ++pass) {
            moved = false;
            for (size_t g = 0; g < S.ncl; ++g) {
                const size_t row = MpcRows<S>::coupled + g;
                T            az{0};
                T            size{0};
                for (size_t j = 0; j < NU; ++j) {
                    az += art().A_con.A(row, j) * z(j);
                    size += art().A_con.A(row, j) * art().A_con.A(row, j);
                }
                const T over = az - b.upper(row);
                const T under = az - b.lower(row);
                T       past{0}; // how far past its end beyond the bound's own rounding, + the upper one
                if (art().coupling.softness.upper(g) == T{0} && over > tol * (damp::abs(art_.bounds().upper(row)) + damp::abs(b.upper(row)))) {
                    past = over;
                } else if (art().coupling.softness.lower(g) == T{0} && under < -tol * (damp::abs(art_.bounds().lower(row)) + damp::abs(b.lower(row)))) {
                    past = under;
                }
                if (past != T{0} && size > T{0}) {
                    const T step = past / size;
                    for (size_t j = 0; j < NU; ++j) {
                        z(j) -= whole_step(art().A_con.A(row, j) * step, j);
                    }
                    moved = true;
                }
            }
        }
        ColVec<NU, T> du{};
        for (size_t j = 0; j < NU; ++j) {
            du(j) = z(j) * art().scale_u(j);
        }
        if constexpr (NPM > 0) {
            du += du_ref;
        }
        return du;
    }

    /** @brief The step @p v on input @p j, away from 0 to a whole one where the input takes integers. */
    [[nodiscard]] constexpr T whole_step(T v, size_t j) const {
        if constexpr (kInteger) {
            for (const size_t i : art().integer_inputs) {
                if (i == j) {
                    return (v > T{0}) ? -detail::integer_below(-v) : detail::integer_below(v);
                }
            }
        }
        static_cast<void>(j);
        return v;
    }

    /** @brief How near an end of a limit the input or the move @p u of a plan is on it: 4·√ε of it and of the input's scale, as an ADMM and an interior-point solver stop about √ε short of a limit, where the active set is on it. */
    constexpr ColVec<NU, T> end_room(const ColVec<NU, T>& u) const {
        constexpr T   kNear = T{4} * damp::sqrt(eps<T>());
        ColVec<NU, T> room{};
        for (size_t j = 0; j < NU; ++j) {
            room(j) = kNear * (damp::abs(u(j)) + damp::abs(art().scale_u(j)));
        }
        return room;
    }

    /**
     * @brief The command of the move @p du, inside the boxes: the safety clamp guarantees box
     *        feasibility of the applied command. The plan is the total input; a feedforward recorded
     *        with it is added outside the law, so the command is the law's share.
     */
    constexpr ColVec<NU, T> clamped(ColVec<NU, T> du) {
        if constexpr (NDU > 0) {
            move_cut_ = detail::at_an_end(move_.value(), du, end_room(du));
            du = move_.value().saturate(du); // the rate over the design's Ts, formed with the limits
        }
        if constexpr (NUC > 0) {
            return ColVec<NU, T>(art_.limits().actuator.saturate(held_input() + du) - applied_.feedforward);
        } else {
            return ColVec<NU, T>((held_input() + du) - applied_.feedforward);
        }
    }

    /**
     * @brief An explicit MPC's move: its piecewise-affine law at θ = [@p x; u_prev; @p dq; y_ref]
     *        (each about the operating point, as the QP's), then the clamp, as control_impl's QP and
     *        clamp. The regions are solved for a held reference and Ru toward the target's input
     *        @p u_t, which input_target() then reports.
     *
     * The command is the region's map wherever θ lies: inside a region (Success), past the range
     * (OutsideRange) or in a gap between regions (BetweenRegions), the nearest region's.
     */
    template<typename Ref>
    constexpr ColVec<NU, T> explicit_move(const Ref& y_ref, const ColVec<NXL, T>& x, const ColVec<NDM, T>& dq, const ColVec<NU, T>& u_t)
        requires(kExplicit)
    {
        static_assert(
            !damp::is_same_v<Ref, Preview>, "An explicit MPC's regions are solved for a reference held over the horizon: its law takes no Preview. Run the online MPC for one."
        );
        for (size_t jm = 0; jm < NC; ++jm) {
            u_target_[jm] = input_target_of(u_t);
        }
        ColVec<NXL + NU + NDM + NREF, T> theta{detail::unfilled};
        const auto&                      u_prev = less_point_u(applied_.applied);
        for (size_t i = 0; i < NXL; ++i) {
            theta(i) = x(i);
        }
        for (size_t j = 0; j < NU; ++j) {
            theta(NXL + j) = u_prev(j);
        }
        for (size_t k = 0; k < NDM; ++k) {
            theta(NXL + NU + k) = dq(k);
        }
        const ColVec<NREF, T>& r = first_of(y_ref);
        for (size_t k = 0; k < NREF; ++k) {
            theta(NXL + NU + NDM + k) = r(k);
        }
        const auto lookup = qp_.table.value().evaluate(theta);
        last_qp_status_ = lookup.status;
        last_iterations_ = 0;
        last_cost_ = T{0};
        if constexpr (Artifacts::NS > 0) {
            last_slack_ = lookup.value(NU) * art().scale_slack;
        }
        const bool    take = lookup.status == QPStatus::Success || lookup.status == QPStatus::OutsideRange || lookup.status == QPStatus::BetweenRegions;
        ColVec<NU, T> du{};
        for (size_t j = 0; j < NU; ++j) {
            du(j) = take ? lookup.value(j) * art().scale_u(j) : T{0};
        }
        return clamped(du);
    }

    /** @brief The QP about the anchor the target just set under [d̂; d], d the one of @p d_ahead now, the plan's own move @p du_ref: the estimated channels at d̂'s anchor, the measured at d (ND > 0, NM > 0). */
    template<typename Ref, typename D, size_t NPM = 0>
    constexpr ColVec<NU, T> anchored_impl(const Ref& ahead, const D& d_ahead, const ColVec<NPM, T>& du_ref = ColVec<NPM, T>{})
        requires(ND > 0 && NM > 0)
    {
        const auto x_dev = detail::leading<NXL>(detail::Access::at_command(estimator));
        const auto x_a = detail::leading<NXL>(estimator.anchor_state());
        const auto dq = detail::stacked(estimator.anchor_disturbance(), disturbance_now(d_ahead));
        return control_impl(ahead, ColVec<NXL, T>(x_dev + x_a), dq, ColVec<NDM, T>{}, x_a, detail::leading<NU>(estimator.anchor_input()), x_dev, d_ahead, du_ref);
    }

    /**
     * @brief About an operating point, the filter anchored on the target for @p r0 (y_ref less its
     *        value at the point) about the planned (@p x_ref, @p u_ref) under [d̂; d], d the one of
     *        @p d_ahead now, then the QP about it: the estimated channels at d̂'s anchor, the measured at d (ND > 0).
     *        @p ahead is the reference the QP reads.
     *
     * The QP is posed about the target's move from the point (anchor_about_point), in deviations
     * from the point: the filter's deviation from its anchor is the deviation from the target, and
     * the anchor added to it the state. The filter holds that move as it is, so neither is rounded
     * at x_op's resolution.
     */
    template<typename Ref, typename D, size_t NPM = 0>
    constexpr ColVec<NU, T> point_anchored_impl(
        const Ref&             ahead,
        const ColVec<NREF, T>& r0,
        const ColVec<NXE, T>&  x_ref,
        const ColVec<NU, T>&   u_ref,
        const D&               d_ahead,
        const ColVec<NPM, T>&  du_ref = ColVec<NPM, T>{}
    )
        requires(ND > 0 && kPoint)
    {
        const ColVec<NM, T>& d = disturbance_now(d_ahead);
        const auto           t = anchor_about_point(r0, x_ref, u_ref, d);
        const auto           x_dev = detail::leading<NXL>(detail::Access::at_command(estimator));
        const auto           x_t = detail::leading<NXL>(t.x);
        ColVec<NDM, T>       dq{};
        const ColVec<ND, T>& d_a = estimator.anchor_disturbance();
        for (size_t j = 0; j < ND; ++j) {
            dq(j) = d_a(j);
        }
        for (size_t j = 0; j < NM; ++j) {
            dq(ND + j) = d(j);
        }
        return control_impl(ahead, ColVec<NXL, T>(x_dev + x_t), dq, ColVec<NDM, T>{}, x_t, t.u, x_dev, d_ahead, du_ref);
    }

    /**
     * @brief About an operating point, the filter's anchor moved to the target for @p r0 (y_ref less
     *        its value at the point) about (@p x_ref, @p u_ref) under [d̂; @p d]
     *        (SteadyStateTarget::anchor_shift): the target's move from the point,
     *        target_d·[d̂; d] + target_y_ref·(y_ref − y_op), with no x_op in the sum, which the filter holds
     *        as it is.
     *
     * @return The target about the point, x_ref and u_ref added: what the QP is posed about
     */
    [[nodiscard]] constexpr detail::SteadyTargetPoint<NXE, NU, T> anchor_about_point(
        const ColVec<NREF, T>& r0, const ColVec<NXE, T>& x_ref, const ColVec<NU, T>& u_ref, const ColVec<NM, T>& d
    )
        requires(ND > 0 && kPoint)
    {
        if constexpr (NM > 0) {
            return target_.anchor_shift(estimator, r0, x_ref, u_ref, d);
        } else {
            static_cast<void>(d);
            return target_.anchor_shift(estimator, r0, x_ref, u_ref);
        }
    }

    /**
     * @brief The filter anchored on the target for @p r0, the reference now, about the planned
     *        (@p x_ref, @p u_ref) under [d̂; @p d], as track() holds it: about an operating point the
     *        target's move from the point, with r0 less its value there (anchor_about_point); the
     *        target itself without one
     */
    constexpr void anchor_filter(const ColVec<NREF, T>& r0, const ColVec<NXE, T>& x_ref, const ColVec<NU, T>& u_ref, const ColVec<NM, T>& d)
        requires(ND > 0)
    {
        if constexpr (kPoint) {
            static_cast<void>(anchor_about_point(reference_at(r0), x_ref, u_ref, d)); // under [d̂; d], y_ref less its value at the point
        } else if constexpr (NM > 0) {
            target_.anchor(estimator, r0, x_ref, u_ref, d); // under [d̂; d]
        } else {
            static_cast<void>(d);
            target_.anchor(estimator, r0, x_ref, u_ref);
        }
    }

    /**
     * @brief The steady state for @p r0 under the measured `d`, about the operating point: the
     *        target's move from the point with y_ref less its value there (reference_at) and d
     *        (SteadyStateTarget::shift), or for a regulator without a disturbance x = 0, u = 0, the
     *        point itself. Without a point, the target's steady state.
     *
     * The absolute target, target_y_ref·y_ref + offset, is never formed: it would round the move at x_op's
     * resolution before the law's state is taken off it.
     */
    [[nodiscard]] constexpr detail::SteadyTargetPoint<NXE, NU, T> steady(const ColVec<NREF, T>& r0, const ColVec<NM, T>& d) const {
        if constexpr (kTarget && kPoint) {
            return target_.shift(r0, d);
        } else if constexpr (kTarget) {
            return target_.equilibrium(r0, d);
        } else {
            static_cast<void>(r0);
            static_cast<void>(d);
            return detail::SteadyTargetPoint<NXE, NU, T>{};
        }
    }

    /**
     * @brief The reference @p y_ref about the operating point, held or a Preview: less its value at the
     *        point (point_reference), each difference formed before the QP's small terms meet it
     *        (detail::formed); @p y_ref itself, no copy, without a point.
     *
     * `(y_ref − y_op) − y_t` is free to become `y_ref − (y_op + y_t)` under -fassociative-math, which rounds
     * the target's output y_t at y_op's resolution.
     */
    template<typename Ref>
    [[nodiscard]] constexpr decltype(auto) reference_at(const Ref& y_ref) const {
        if constexpr (kPoint && NREF > 0 && damp::is_same_v<Ref, Preview>) {
            Preview out{};
            for (size_t kb = 0; kb < NP; ++kb) {
                out[kb] = detail::formed(detail::minus_column(y_ref[kb], point_.value().ref.y_ref));
            }
            return out;
        } else if constexpr (kPoint && NREF > 0) {
            return detail::formed(detail::minus_column(y_ref, point_.value().ref.y_ref));
        } else {
            return (y_ref);
        }
    }

    /** @brief The reference now, y_ref[0]: a held reference's value, or a preview's first step. */
    template<typename Ref>
    [[nodiscard]] static constexpr const ColVec<NREF, T>& first_of(const Ref& y_ref) {
        if constexpr (damp::is_same_v<Ref, Preview>) {
            return y_ref[0];
        } else {
            return y_ref;
        }
    }

    /** @brief The measured disturbance acting now: @p d held over the horizon itself, or a MeasuredPreview's first value. */
    template<typename D>
    [[nodiscard]] static constexpr const ColVec<NM, T>& disturbance_now(const D& d) {
        if constexpr (kDisturbanceAhead<D>) {
            static_assert(
                !(kExplicit && sizeof(D) > 0), "An explicit MPC's regions are solved for a d held over the horizon: its law takes no MeasuredPreview. Run the online MPC for one."
            );
            static_assert(
                kExplicit || detail::takes_disturbance_preview<S>,
                "This law holds the measured disturbance d over the horizon: to give it a value for each period, add design::DisturbancePreview{} to the design's options."
            );
            return d[0];
        } else {
            return d;
        }
    }

    /** @brief The moves of the measured disturbance from its value now, at periods 1 … NP − 1 of a MeasuredPreview @p d; no entries for a d held over the horizon. */
    template<typename D>
    [[nodiscard]] static constexpr auto disturbance_moves(const D& d) {
        if constexpr (kDisturbanceAhead<D> && detail::takes_disturbance_preview<S>) {
            ColVec<(NP - 1) * NM, T> moves{detail::unfilled};
            for (size_t k = 1; k < NP; ++k) {
                for (size_t c = 0; c < NM; ++c) {
                    moves(((k - 1) * NM) + c) = d[k](c) - d[0](c);
                }
            }
            return moves;
        } else {
            static_cast<void>(d);
            return ColVec<0, T>{};
        }
    }

    /**
     * @brief A planned trajectory's state @p x_ref on the law's model, as the QP reads it: each delay
     *        state's own reference where @p x_ref has them (NXR = NXL), else @p u_ref. Beside y_ref it is
     *        a difference from the target, as given; a regulator's (NZ = 0) is absolute, and about an
     *        operating point comes less x_op, formed first.
     */
    template<size_t NXR>
    constexpr ColVec<NXL, T> planned_state(const ColVec<NXR, T>& x_ref, const ColVec<NU, T>& u_ref) const {
        if constexpr (NXR < NXL) {
            return planned_state(detail::on_law_model<NID>(x_ref, u_ref), u_ref);
        } else if constexpr (kPoint && NZ == 0) {
            return detail::formed(detail::minus_column(x_ref, point_.value().x));
        } else {
            return x_ref;
        }
    }

    /**
     * @brief The move the plan itself makes this tick, u_ref less the input the plan sent last, which
     *        a reference @p x_ref with delay states holds first: Rdu weighs the command's move beyond
     *        it. No entries for one on the plant's states, whose plan holds u_ref. The nearest whole
     *        steps on an integer input, whose QP starts from the integer the plan is at.
     */
    template<size_t NXR>
    constexpr auto planned_move(const ColVec<NXR, T>& x_ref, const ColVec<NU, T>& u_ref) const {
        if constexpr (NXR > NX && kInteger) {
            return rounded(detail::formed(ColVec<NU, T>(u_ref - mat::segment<NU>(x_ref, NX))));
        } else if constexpr (NXR > NX) {
            return detail::formed(ColVec<NU, T>(u_ref - mat::segment<NU>(x_ref, NX)));
        } else {
            static_cast<void>(x_ref);
            static_cast<void>(u_ref);
            return ColVec<0, T>{};
        }
    }

    /** @brief @p u with the planned move @p du_ref added; @p u itself (no copy) where the plan makes none. */
    template<size_t NPM>
    [[nodiscard]] static constexpr decltype(auto) plus_move(const ColVec<NU, T>& u, const ColVec<NPM, T>& du_ref) {
        if constexpr (NPM > 0) {
            return ColVec<NU, T>(u + du_ref);
        } else {
            static_cast<void>(du_ref);
            return (u);
        }
    }

    /** @brief A planned trajectory's input beside planned_state(): a regulator's about an operating point less u_op, @p u_ref itself (no copy) otherwise. */
    [[nodiscard]] constexpr decltype(auto) planned_input(const ColVec<NU, T>& u_ref) const {
        if constexpr (kPoint && NZ == 0) {
            return less_point_u(u_ref);
        } else {
            return (u_ref);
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
    constexpr ColVec<NXL, T> law_state() const {
        if constexpr (estimated && kPoint) {
            return detail::leading<NXL>(detail::Access::at_command(estimator)); // no disturbance model on this path: no anchor, the stored deviation from the point
        } else if constexpr (estimated) {
            return detail::leading<NXL>(estimator.state_estimate()); // no disturbance model on this path: no anchor, the stored state
        } else if constexpr (kPoint) {
            return detail::formed(detail::minus_column(x_, point_.value().x));
        } else {
            return x_;
        }
    }

    /**
     * @brief An absolute input @p u (the held input, an input target, a regulator's u_ref) less the
     *        operating point's u_op, formed before the target's input meets it (detail::formed):
     *        the QP's input about one, @p u itself (no copy) without.
     */
    [[nodiscard]] constexpr decltype(auto) less_point_u(const ColVec<NU, T>& u) const {
        if constexpr (kPoint) {
            return detail::formed(detail::minus_column(u, point_.value().u));
        } else {
            return (u);
        }
    }

    /** @brief less_point_u() on one entry: an absolute input @p v on input @p j less u_op there, formed first; @p v itself without a point. */
    [[nodiscard]] constexpr T less_point_u(T v, size_t j) const {
        if constexpr (kPoint) {
            return detail::formed(v - point_.value().u(j));
        } else {
            static_cast<void>(j);
            return v;
        }
    }

    /** @brief The target's input @p u_t as input_target() reports it: u_op added about an operating point, @p u_t itself (no copy) without. */
    [[nodiscard]] constexpr decltype(auto) input_target_of(const ColVec<NU, T>& u_t) const {
        if constexpr (kPoint) {
            return detail::plus_column(u_t, point_.value().u);
        } else {
            return (u_t);
        }
    }

    /** @brief The QP's input @p v on input @p j as input_target() reports it: u_op added about an operating point, @p v itself without. */
    [[nodiscard]] constexpr T point_plus_u(T v, size_t j) const {
        if constexpr (kPoint) {
            return v + point_.value().u(j);
        } else {
            static_cast<void>(j);
            return v;
        }
    }

    /**
     * @brief The QP's gradient on the moves, f = F_x·x̃0_dev − F_r·y_ref'_dev − F_ut·u'_t,dev, from the
     *        target's input @p u_t
     *
     * Scaled deviations: the reference at every prediction step from the target's output, the
     * input target at every move from u_t. The target is an equilibrium of the prediction model,
     * so its own free response contributes nothing and this f is the absolute form's in exact
     * arithmetic, without its difference of two large terms in float.
     *
     * Each step's reference is the output of the target for y_ref there. A held reference (@p y_ref a
     * ColVec<NREF>) then asks for the target's output y_t itself at every step: y_ref'_dev is 0, and so is the input target's
     * deviation while Ru follows the target, so neither product is formed. A Preview forms both, from
     * its moves y_ref[k] − y_ref[0]. An output the target holds off y_ref (one a TrackedOutputs lists and
     * the disturbance model does not, under d̂) is thus asked for where the target puts it, never at
     * y_ref, which would pull against the target's input.
     *
     * The moves @p d_moves of a MeasuredPreview (disturbance_moves; none for a d held) add their own
     * share, and move each move's input target to the target's input under the d there.
     */
    template<typename Ref, size_t NDA>
    constexpr ColVec<NMOVES, T> gradient(const Ref& y_ref, const ColVec<NXA, T>& xa_dev, const ColVec<NU, T>& u_t, const ColVec<NDA, T>& d_moves) {
        constexpr bool    kHeld = !damp::is_same_v<Ref, Preview>;
        ColVec<NMOVES, T> f_z = art().F_x * xa_dev;
        if constexpr (NDA > 0) {
            f_z = f_z + (art().preview.gradient * d_moves);
        }
        if constexpr (!kHeld && NZ > 0) {
            ColVec<NYS, T> r_dev{detail::unfilled};
            for (size_t kb = 0; kb < NP; ++kb) {
                //! The target's output for y_ref[kb]: y_t moved by C·Nₓ·(y_ref[kb] − y_ref[0]), the held outputs at y_ref[kb]'s move (every one: that move itself), the others where it puts them
                const auto dy = [&] {
                    const ColVec<NREF, T> move = y_ref[kb] - y_ref[0];
                    if constexpr (NZ == NY) {
                        return move;
                    } else {
                        return ColVec<NY, T>(y_r_ * move);
                    }
                }();
                for (size_t i = 0; i < NY; ++i) {
                    r_dev((kb * NY) + i) = dy(i) * inv_scale_y_.value()(i);
                }
            }
            f_z = f_z - (art().F_r * r_dev);
        } else {
            static_cast<void>(y_ref); // a regulator, or y_ref held: each step's reference is the target's output
        }
        //! Ru's anchor at each move: the target's input for y_ref there (u_t moved by Nᵤ·(y_ref − y_ref[0]), value_at_move), or the input target set
        if (follow_target_ && (kHeld || NREF == 0) && NDA == 0) {
            for (size_t jm = 0; jm < NC; ++jm) {
                u_target_[jm] = input_target_of(u_t); // the target's input at every move: no deviation to weigh
            }
            return f_z;
        }
        ColVec<NMOVES, T> ut_dev{detail::unfilled};
        for (size_t jm = 0; jm < NC; ++jm) {
            for (size_t j = 0; j < NU; ++j) {
                if (follow_target_) {
                    T du{0};
                    if constexpr (!kHeld && NREF > 0) {
                        for (size_t c = 0; c < NREF; ++c) {
                            du += target_.target_y_ref(NXE + j, c) * (value_at_move([&](size_t k) { return y_ref[k](c); }, jm) - y_ref[0](c));
                        }
                    }
                    if constexpr (NDA > 0) {
                        for (size_t c = 0; c < NM; ++c) {
                            du += target_.target_d(NXE + j, ND + c) * value_at_move([&](size_t k) { return (k > 0) ? d_moves(((k - 1) * NM) + c) : T{0}; }, jm);
                        }
                    }
                    u_target_[jm](j) = point_plus_u(u_t(j) + du, j);
                    ut_dev((jm * NU) + j) = du * inv_scale_u_.value()(j);
                } else {
                    // the input target set, absolute: about the point, formed before u_t meets it
                    ut_dev((jm * NU) + j) = (less_point_u(u_target_[jm](j), j) - u_t(j)) * inv_scale_u_.value()(j);
                }
            }
        }
        return ColVec<NMOVES, T>(f_z - (art().F_ut * ut_dev));
    }

    /**
     * @brief The previewed signal @p value, a function of the period, at the planned move @p move, for
     *        Ru's anchor there: its mean over the periods Ru weighs that move's input (mpc_weighed_periods),
     *        which gives the gradient of the sum over them, and so its value there for a hold of one period
     */
    template<typename Signal>
    [[nodiscard]] constexpr T value_at_move(const Signal& value, size_t move) const {
        if constexpr (S.nh > 0) {
            const size_t from = detail::mpc_move_start(art(), move);
            const size_t count = detail::mpc_weighed_periods(art(), move);
            T            sum{0};
            for (size_t k = from; k < from + count && k < NP; ++k) {
                sum += value(k);
            }
            return sum / static_cast<T>(count);
        } else if constexpr (NC < NP) {
            if (move + 1 < NC) {
                return value(move); // held one period
            }
            constexpr T per_period = T{1} / static_cast<T>(NP - NC + 1); // the last move, to the horizon's end
            T           sum{0};
            for (size_t k = NC - 1; k < NP; ++k) {
                sum += value(k);
            }
            return sum * per_period;
        } else {
            return value(move);
        }
    }

    /**
     * @brief The QP's bounds, both ends b_bound + B_map·x̃0
     *
     * design::mpc writes every limit as one two-sided row, whose state term moves both ends: the
     * output, state, and coupled rows' is B_map's, and the input rows' −u'_prev, read directly. The
     * move rows and the slack's row have none. The terminal set's rows read @p xa_dev
     * and the target's output @p y_t and input @p u_t; the others read @p xa. About an operating
     * point every one is the deviation from it: the QP's rows are the limits less the point.
     * An integer input's u rows are the whole moves from the input held to its limits, rounded to
     * them: about a point, the limits less u_op and the held input less u_op each round.
     */
    [[nodiscard]] constexpr Bounds<NI1, T> bounds(const ColVec<NXA, T>& xa, const ColVec<NXA, T>& xa_dev, const ColVec<NY, T>& y_t, const ColVec<NU, T>& u_t) const {
        using R = MpcRows<S>;
        Bounds<NI1, T> b{.lower = ColVec<NI1, T>{detail::unfilled}, .upper = ColVec<NI1, T>{detail::unfilled}};
        for (size_t i = 0; i < R::u; ++i) {
            b.lower(i) = art_.bounds().lower(i); // Δu: no state term
            b.upper(i) = art_.bounds().upper(i);
        }
        for (size_t m = 0; m < NC; ++m) {
            for (size_t j = 0; j < NUC; ++j) {
                shift_bounds(b, R::u + (m * NU) + j, -xa(NXL + j)); // Σ Δu within the limits less u'_prev
            }
            if constexpr (kInteger && NUC > 0) {
                for (const size_t j : art().integer_inputs) {
                    const size_t row = R::u + (m * NU) + j;
                    b.lower(row) = detail::round_scalar(b.lower(row));
                    b.upper(row) = detail::round_scalar(b.upper(row));
                }
            }
        }
        for (size_t row = R::y; row < Artifacts::NI; ++row) {
            const ColVec<NXA, T>& about = (row < R::terminal) ? xa : xa_dev;
            T                     sh{0};
            for (size_t c = 0; c < NXA; ++c) {
                sh += art().B_map(row - R::y, c) * about(c);
            }
            shift_bounds(b, row, sh);
        }
        if constexpr (Artifacts::NS > 0) {
            b.lower(Artifacts::NI) = art_.bounds().lower(Artifacts::NI); // ε ≥ 0
            b.upper(Artifacts::NI) = art_.bounds().upper(Artifacts::NI);
        }
        if constexpr (NT_max > 0) {
            //! Terminal rows are G·z_N + G_target·q ≤ h: the target q = [y_t; u_t] moves each offset.
            ColVec<NY + NU, T> q{};
            for (size_t i = 0; i < NY; ++i) {
                q(i) = y_t(i);
            }
            for (size_t j = 0; j < NU; ++j) {
                q(NY + j) = u_t(j);
            }
            const ColVec<NT_max, T> tq = art().G_terminal_target * q;
            for (size_t row = 0; row < art().n_terminal; ++row) {
                b.upper(R::terminal + row) -= tq(row);
            }
        } else {
            static_cast<void>(y_t);
            static_cast<void>(u_t);
        }
        return b;
    }

    /**
     * @brief The bounds @p b of the rows that read the state moved by its free response to @p d_moves, the
     *        moves of a MeasuredPreview: e_{k+1} = A·e_k + B_d·δd_k from e_1 = 0, δd the move of d from
     *        its value now, simulated on the law's model
     *
     * The rows at sample k + 1 are those of the limited outputs and states there, and of the coupled limits
     * with an output. The terminal set's read the state at NP, and the target under the last d. An end left
     * out stays past the unbounded sentinel's test.
     */
    template<size_t NDA>
    constexpr void move_bounds(Bounds<NI1, T>& b, const ColVec<NDA, T>& d_moves) const {
        using R = MpcRows<S>;
        const auto&      ahead = art().preview;
        constexpr size_t NR = damp::remove_cvref_t<decltype(ahead)>::NR;
        const auto       move_row = [&b](size_t row, T sh) {
            b.lower(row) += sh;
            b.upper(row) += sh;
        };
        ColVec<NXL, T> e{};
        for (size_t k = 1; k < NP; ++k) {
            const ColVec<NM, T> dd = mat::segment<NM>(d_moves, (k - 1) * NM);
            e = ColVec<NXL, T>((ahead.A * e) + (ahead.Bd * dd));
            if constexpr (NR > 0) {
                const ColVec<NR, T> sh = ahead.rows * e;
                for (size_t j = 0; j < NYC; ++j) {
                    move_row(R::y + (k * NYC) + j, sh(j));
                }
                for (size_t j = 0; j < NXC; ++j) {
                    move_row(R::x + (k * NXC) + j, sh(NYC + j));
                }
                for (size_t g = 0; NR > NYC + NXC && g < NCL; ++g) {
                    move_row(R::coupled + ((k + 1) * NCL) + g, sh(NYC + NXC + g));
                }
            }
        }
        if constexpr (NT_max > 0) {
            const ColVec<NM, T> last = mat::segment<NM>(d_moves, NDA - NM);
            for (size_t row = 0; row < art().n_terminal; ++row) {
                T sh{0};
                for (size_t i = 0; i < NXL; ++i) {
                    sh -= art().G_terminal(row, i) * e(i);
                }
                for (size_t c = 0; c < NM; ++c) {
                    sh += ahead.terminal(row, c) * last(c);
                }
                b.upper(R::terminal + row) += sh;
            }
        }
    }

    /**
     * @brief The terminal set's rows moved to the steady state of the last reference of a Preview, @p move from
     *        the first, about which the QP is posed: z_N and q = [y_t; u_t] both by the target's move
     */
    constexpr void move_terminal_set(Bounds<NI1, T>& b, const ColVec<NREF, T>& move) const
        requires(NT_max > 0 && NREF > 0)
    {
        const ColVec<NXE + NU, T> target = target_.target_y_ref * move;
        const ColVec<NXL, T>      dx = detail::leading<NXL>(target);
        const ColVec<NY, T>       dy = art().C * dx;
        for (size_t row = 0; row < art().n_terminal; ++row) {
            T sh{0};
            for (size_t i = 0; i < NXL; ++i) {
                sh += art().G_terminal(row, i) * dx(i);
            }
            for (size_t j = 0; j < NU; ++j) {
                const T du = target(NXE + j);
                sh += ((art().G_terminal(row, NXL + j) * inv_scale_u_.value()(j)) - art().G_terminal_target(row, NY + j)) * du;
            }
            for (size_t i = 0; i < NY; ++i) {
                sh -= art().G_terminal_target(row, i) * dy(i);
            }
            b.upper(MpcRows<S>::terminal + row) += sh;
        }
    }

    /** @brief Row @p row's bounds moved by its state term @p sh, an end its limit leaves out kept the unbounded sentinel. */
    constexpr void shift_bounds(Bounds<NI1, T>& b, size_t row, T sh) const {
        constexpr T sentinel = unbounded_bound<T>();
        const T     lo = art_.bounds().lower(row);
        const T     hi = art_.bounds().upper(row);
        b.lower(row) = (lo <= -sentinel / T{4}) ? -sentinel : lo + sh;
        b.upper(row) = (hi >= sentinel / T{4}) ? sentinel : hi + sh;
    }

    /** @brief Whether the QP has a hard row beyond the boxes on u and Δu, which clamped() holds: a terminal set's, or a hard end of an output, state, or coupled limit. */
    [[nodiscard]] constexpr bool hard_row() const {
        if (art().n_terminal > 0) {
            return true;
        }
        for (size_t i = 0; i < NYC; ++i) {
            if (art().constraints.y_softness.hard(i)) {
                return true;
            }
        }
        for (size_t i = 0; i < NXC; ++i) {
            if (art().constraints.x_softness.hard(i)) {
                return true;
            }
        }
        if constexpr (NCL > 0) {
            for (size_t g = 0; g < NCL; ++g) {
                if (art().coupling.softness.hard(g)) {
                    return true;
                }
            }
        }
        return false;
    }

    /** @brief True when @p z is inside both bounds of every row, an unbounded end (a sentinel) left out. */
    [[nodiscard]] constexpr bool qp_primal_feasible(const ColVec<Artifacts::NZ1, T>& z, const Bounds<Artifacts::NI1, T>& b) const {
        constexpr T      skip = unbounded_bound<T>() / T{4};
        constexpr T      tol = T{32} * eps<T>();
        constexpr size_t last = NZ1 - 1;
        const auto       met = [](T az, T size, T beta) { return !(beta < skip) || az <= beta + (tol * (damp::abs(beta) + size)); };
        for (size_t i = 0; i < Artifacts::NI1; ++i) {
            T az{0}; // the row's terms but the last variable's, which each side has its own coefficient on
            T size{0};
            for (size_t j = 0; j < last; ++j) {
                const T term = art().A_con.A(i, j) * z(j);
                az += term;
                size += damp::abs(term);
            }
            const T hi = art().A_con.A(i, last) * z(last);
            const T lo = art().A_con.lower_last(i) * z(last);
            if (!met(az + hi, size + damp::abs(hi), b.upper(i)) || !met(lo - az, size + damp::abs(lo), -b.lower(i))) {
                return false;
            }
        }
        return true;
    }

    /**
     * @brief The first move Δu of a QP without rows, from its gradient @p f: the gain on f, NU·NMOVES
     *        products in place of the two triangular solves the whole plan takes, beyond the planned
     *        move @p du_ref. f that is not finite is NonFinite, and no move.
     */
    template<size_t NPM>
    constexpr ColVec<NU, T> free_move(const ColVec<NMOVES, T>& f, const ColVec<NPM, T>& du_ref)
        requires(kFree)
    {
        ColVec<NU, T> du{plus_move(ColVec<NU, T>(qp_.gain * f), du_ref)};
        qp_.f = f;
        last_qp_status_ = QPStatus::Success;
        if (!mat::all_of(du, [](T v) { return damp::isfinite(v); })) {
            du = ColVec<NU, T>{};
            qp_.f = ColVec<NMOVES, T>{};
            last_qp_status_ = QPStatus::NonFinite;
        }
        return du;
    }

    // ---- limit helpers ------------------------------------------------------------------

    /**
     * @brief @p lim's u, Δu, output, state, and coupled limits into the QP of @p a (its bound rows, less the
     *        point @p p about one, and its clamp), as set_limits takes them: false, nothing changed,
     *        for one that is not a box, that leaves an integer input no integer or no step, that leaves a
     *        hard coupled limit on the inputs no input to meet it (coupled_rows_meetable), or that is
     *        not the design's on a design with an invariant set, which was built for them.
     */
    [[nodiscard]] static constexpr bool limits_into(QpData& held, const Limits& given, const Point& p) {
        const Artifacts& a = held.value();
        const auto&      lim = whole_limits(a, given);
        if constexpr (kInteger) {
            if (!detail::integer_steps_fit(lim.actuator_rate, a.Ts, a.integer_inputs)) {
                return false;
            }
        }
        if (!lim.actuator.valid() || !lim.actuator_rate.valid() || !lim.output.valid() || !lim.state.valid()) {
            return false;
        }
        const auto& c = held.limits();
        const auto  same = [](const auto& x, const auto& y) { return x.lower == y.lower && x.upper == y.upper; }; // both boxes: their ends are numbers
        if (NUC == 0 && bounds_anything(lim.actuator)) {
            return false; // no row and no clamp to hold it
        }
        bool unchanged = same(lim.actuator, actuator_box(c)) && same(lim.actuator_rate, c.actuator_rate) && same(lim.output, c.output) && same(lim.state, c.state);
        if constexpr (NCL > 0) {
            if (!lim.coupled.valid() || !detail::coupled_rows_meetable(a.coupling, about_point(lim, a, p))) {
                return false;
            }
            unchanged = unchanged && same(lim.coupled, c.coupled);
        }
        if (unchanged) {
            return true;
        }
        if constexpr (kLimitsFixed) {
            return false; // the set's, or the explicit law's regions
        } else {
            detail::mpc_box_bounds(held.bounds(), a, about_point(lim, a, p));
            auto& in_force = held.limits();
            if constexpr (NUC > 0) {
                in_force.actuator = lim.actuator;
            }
            in_force.actuator_rate = lim.actuator_rate;
            in_force.output = lim.output;
            in_force.state = lim.state;
            in_force.coupled = lim.coupled;
            return true;
        }
    }

    /** @brief @p lim with an integer input's limits on u moved in to the integers inside them (integers_inside); @p lim itself (no copy) without one. */
    [[nodiscard]] static constexpr decltype(auto) whole_limits(const Artifacts& a, const Limits& lim) {
        if constexpr (kInteger) {
            Limits out = lim;
            out.actuator = detail::integers_inside(lim.actuator, a.integer_inputs);
            return out;
        } else {
            static_cast<void>(a);
            return (lim);
        }
    }

    /** @brief The limits on u of the QP's limits @p held, unbounded where it holds none. */
    template<typename Held>
    [[nodiscard]] static constexpr Bounds<NU, T> actuator_box(const Held& held) {
        if constexpr (NUC > 0) {
            return held.actuator;
        } else {
            static_cast<void>(held);
            return {};
        }
    }
};

} // namespace detail

} // namespace damp
