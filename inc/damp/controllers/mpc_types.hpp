// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file mpc_types.hpp
 * @brief The types of an MPC design: what it is given (MPCCost, MPCBrysonWeights, OutputLimits,
 *        CoupledLimits, IntegerInputs, HoldSteps, and the terminal options DareCost, TerminalCost, and InvariantSet), the limits its law holds
 *        (detail::MPCLimits), and what it hands its runtime (MPCArtifacts, MPCResult).
 *
 * The design is design::mpc and the runtime MPC (mpc.hpp), over detail/mpc_design.hpp and
 * detail/mpc_core.hpp. The QP's box rows, which the design writes and the runtime's set_limits
 * rewrites, follow MPCArtifacts here.
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/integer_values.hpp"
#include "damp/controllers/detail/lq_parts.hpp"
#include "damp/controllers/mpc_shape.hpp" // IWYU pragma: export
#include "damp/controllers/state_feedback_types.hpp"
#include "damp/design/detail/config.hpp"
#include "damp/design/detail/field.hpp"
#include "damp/design/options.hpp"
#include "damp/design/qp_types.hpp"
#include "damp/design/state_limits.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/law.hpp"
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

/** @brief The terminal ingredient a design::mpc call was given, as its result records it (internal: the options are DareCost, InvariantSet, and TerminalCost). */
enum class MPCTerminal : uint8_t {
    dare_cost = 0, ///< No terminal option, or DareCost: V_f, the Δu stage cost's cost-to-go on z, no extra set
    invariant_set, ///< InvariantSet: that cost and the target-augmented invariant set
    weight,        ///< TerminalCost: the plain cost, the last step's output weighted, nothing past it
};

/**
 * @brief The sizes of the limits of an MPC of the shape @p S: its inputs, disturbance states, moves,
 *        bounded outputs, bounded states, and coupled limits, the rest left out, so that the laws whose
 *        limits have the same sizes (the Law and the ::Dense of one design) take the same MPCLimits.
 */
template<MpcShape S>
inline constexpr MpcShape mpc_limits_shape = MpcShape{.nu = S.nu, .nd = S.nd, .ndu = S.ndu, .nyc = S.nyc, .nxc = S.nxc, .ncl = S.ncl};

/**
 * @brief The limits of an MPC as it holds them, in physical units: on u, on Δu as a rate, on the outputs
 *        its OutputLimits lists, on the states its StateLimits lists, on the rows of its CoupledLimits,
 *        and on the disturbance estimate d̂. Unbounded by default, and empty where the law has none.
 *
 * Its shape names the sizes of the limits alone (mpc_limits_shape), so the Law and the ::Dense of one
 * design hold the same type.
 *
 * @tparam L The limits' sizes, an MpcShape of which it reads `nu`, `ndu`, `nyc`, `nxc`, `ncl`, and `nd`
 * @tparam T Scalar type
 */
template<MpcShape L, typename T = double>
struct MPCLimits {
    Bounds<L.nu, T>  actuator{};      ///< On the command (ActuatorLimits)
    Bounds<L.ndu, T> actuator_rate{}; ///< On u's rate, per second: Δu within them times Ts (ActuatorRateLimits)
    Bounds<L.nyc, T> output{};        ///< On the outputs the OutputLimits lists, in its order
    Bounds<L.nxc, T> state{};         ///< On the states the StateLimits lists, in its order

    /** @brief On the rows of the CoupledLimits (no member to use, and no room, without one). */
    [[no_unique_address]] detail::maybe<(L.ncl > 0), Bounds<L.ncl, T>, detail::LqSlot::mpc_coupled_limits> coupled{};

    Bounds<L.nd, T> disturbance{}; ///< On the disturbance estimate d̂, in d's units (DisturbanceLimits)

    /** @brief The limits in another scalar (an unbounded end stays one). */
    template<typename U>
    [[nodiscard]] constexpr MPCLimits<L, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/** @brief The kinds of limits an MPC takes at run time, its design's. */
using mpc_limit_kinds = option_set<
    design::kind::ActuatorLimits, design::kind::ActuatorRateLimits, design::kind::OutputLimits, design::kind::StateLimits, design::kind::CoupledLimits, design::kind::DisturbanceLimits>;

/** @brief The shape @p s with @p nuc inputs bounded: an MPC's u rows on every input, or on none. */
[[nodiscard]] constexpr MpcShape with_bounded_inputs(MpcShape s, size_t nuc) {
    s.nuc = nuc;
    return s;
}

/** @brief The shape @p S with @p NUC inputs bounded: 0 for the Law of a `constexpr` design without an ActuatorLimits, which holds no u rows. */
template<MpcShape S, size_t NUC>
inline constexpr MpcShape mpc_bounded_shape = with_bounded_inputs(S, NUC);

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

using ::damp::detail::mpc_bounded_shape;
using ::damp::detail::MPCLimits;
using ::damp::detail::MPCTerminal;

} // namespace detail

/**
 * @struct MPCCost
 * @brief Weights an MPC's output error, its moves, and each input's distance from its target.
 *
 * `MPCCost{}` is the default cost on any plant: the identity for `Qy` and `Rdu`, and zero for `Ru`.
 * `MPCCost{.Qy = diag(20.0, 1.0), .Rdu = 1.6}` weights two outputs and one input. A weight is a
 * `Matrix`, or a floating-point scalar for one output or input. The cost names no size:
 * `design::mpc` checks each weight against the plant (`Qy` is `NY × NY`, `Rdu` and `Ru` are
 * `NU × NU`, and another size does not compile) and converts it to the plant's scalar. Write a
 * scalar without braces: `.Rdu = {1.6}` carries no type and does not compile.
 *
 * Give the weights in the order `Qy`, `Rdu`, `Ru`, and stop where the rest keep their defaults. Write `{}` for one left
 * out ahead of another, `MPCCost{.Qy = {}, .Rdu = 0.1}`: it is that weight's default, not 0. The call does not compile
 * without it. The price of a soft limit is an option, `SlackWeight`.
 *
 * The weights are on the signals in their own units: `Qy` per unit of `y` squared, `Rdu` and `Ru`
 * per unit of `u` squared. The limits do not scale them, so while no limit is active the law is the
 * same with the limits and without. To weight a signal as a fraction of its range `s`, divide the
 * weight by `s²`. `MPCBrysonWeights` does that from a tolerance on each signal.
 *
 * Their time base is the plant's. On a discrete plant they are per prediction step: `Qy` on each
 * sampled output, `Rdu` on each move `Δu`, `Ru` on the input at every step of the horizon, the ones over
 * which the plan holds it included. On a continuous plant,
 * `design::mpc(plant, kTs, …)`, they are per second: `Qy` and `Ru` weight the output error and the
 * input deviation integrated over time, and `Rdu` weights the input rate `Δu / Ts`. A change of
 * `Ts` then keeps their meaning.
 *
 * Every weight is symmetric and positive semidefinite (`DesignStatus::bad_weights` otherwise). The
 * QP's Hessian has to be positive definite (`DesignStatus::singular` otherwise), and is whenever
 * `Rdu ≻ 0` or `Ru ≻ 0`. The DARE terminal cost, which is the default, needs `Rdu + Ru ≻ 0`
 * (`bad_weights` otherwise). With a `TerminalCost`, both can be zero if the output weights alone
 * make the Hessian positive definite.
 *
 * `Qy` covers every output of the plant, the rows of `C`. A zero row and column leave an output out
 * of the cost. The last step is weighted by the terminal option: the cost-to-go of this stage cost
 * by default, or a weight of its own (`TerminalCost`).
 *
 * `Ru` pulls each input toward `u_t`, the target's input, the steady input that holds the reference under the estimated
 * or measured disturbance. It damps the input and leaves no offset. At run time,
 * `set_input_target()` replaces `u_t` with an input target of your own, and `clear_input_target()`
 * returns to `u_t`.
 *
 * @tparam TQy  Type of Qy: Matrix or scalar (Unset = identity)
 * @tparam TRdu Type of Rdu: Matrix or scalar (Unset = identity)
 * @tparam TRu  Type of Ru: Matrix or scalar (Unset = zero)
 * @note Compare with MATLAB®'s `mpc` `Weights.OV`, `Weights.MVRate`, and `Weights.MV`.
 */
template<typename TQy = Unset, typename TRdu = Unset, typename TRu = Unset>
struct MPCCost {
    using option_kind = kind::MPCCost; ///< Design spec kind for design::mpc

    TQy  Qy{};  ///< Output-error weight, NY × NY or a scalar for one output: per step, per second on a continuous plant (default: identity)
    TRdu Rdu{}; ///< Move weight on Δu, NU × NU or a scalar for one input: per step, on the rate Δu/Ts per second on a continuous plant (default: identity)
    TRu  Ru{};  ///< Weight on u − u_t, the input's deviation from its target, NU × NU or a scalar: per step, per second on a continuous plant (default: 0)
};

// The fields' types, in order. The compiler's own deduction reads them by name, but clang's drops a weight set to a literal
// inside a template (llvm/llvm-project#114870), and the design then ran on its default (#751). With these a weight given
// after a gap reaches Unset's constructor, which does not compile and says what to write.
MPCCost() -> MPCCost<>;
template<typename TQy = Unset>
MPCCost(TQy) -> MPCCost<TQy>;
template<typename TQy = Unset, typename TRdu = Unset>
MPCCost(TQy, TRdu) -> MPCCost<TQy, TRdu>;
template<typename TQy = Unset, typename TRdu = Unset, typename TRu = Unset>
MPCCost(TQy, TRdu, TRu) -> MPCCost<TQy, TRdu, TRu>;

/**
 * @struct SlackWeight
 * @brief Prices the violation of an MPC's soft limits against the rest of its cost.
 *
 * Every soft limit of the design shares one slack ε, whose square costs this weight: a limit of softness V that is passed
 * by v costs weight·(v/V)². A larger one lets the limits give less. The default, 10⁵, suits weights near 1 on signals of
 * ordinary size. It is not scaled by `Ts`, and a design whose limits are all hard does not read it. One that is not
 * finite and positive is refused with `DesignStatus::bad_weights`.
 *
 * @code
 * constexpr auto kSoft = design::mpc<20, 5>(plant, kTs, design::MPCCost{.Qy = 50.0, .Rdu = 0.1},
 *                                           design::OutputLimits{.outputs = {0}, .upper = 1.0}, design::SlackWeight{1e6});
 * @endcode
 *
 * @note Compare with MATLAB®'s `mpc` `Weights.ECR`.
 * @tparam T Scalar type (converted to the plant's)
 */
template<typename T = double>
struct SlackWeight {
    using option_kind = kind::SlackWeight; ///< Design option kind

    T weight{static_cast<T>(1.0e5)}; ///< Weight on the squared slack, finite and > 0 (default 10⁵)
};

namespace detail {

/** @brief The first entry of a tolerance list the braces leave out, −max(), which no tolerance takes: mpc_tolerance_cost reads it as no tolerance. */
template<typename T>
inline constexpr T kNoTolerance = -damp::numeric_limits<T>::max();

/** @brief The initializer of an MPCBrysonWeights' .y_max that the braces leave out: refused at compile time where it is used, as required_noise() refuses a KalmanNoise's Q or R. */
template<typename T>
[[nodiscard]] constexpr T required_output_tolerance() {
    static_assert(
        sizeof(T) == 0,
        "MPCBrysonWeights' .y_max is required: the largest acceptable error of each output, +Inf for one left unweighted. "
        "Give it, MPCBrysonWeights{.y_max = {...}, .du_max = {...}}."
    );
    return T{};
}

} // namespace detail

/**
 * @struct MPCBrysonWeights
 * @brief Weights an MPC's cost by the largest acceptable value of each output's error and of each
 *        input's distance from its target and move, by Bryson's rule.
 *
 * Each weight is one over its tolerance squared: `.y_max` gives
 * @f$ Q_y = \mathrm{diag}(1/y_{max}^2) @f$, `.u_max` gives @f$ R_u = \mathrm{diag}(1/u_{max}^2) @f$,
 * and `.du_max` gives @f$ R_{\Delta u} = \mathrm{diag}(1/\Delta u_{max}^2) @f$. It takes the place of
 * an `MPCCost` in `design::mpc`:
 * `mpc<30, 6>(plant, kTs, MPCBrysonWeights{.y_max = {0.02}, .u_max = {6.0}, .du_max = {50.0}}, opts...)`.
 * The design is the one of the `MPCCost` with those weights, bit for bit. These are weights, not limits: `ActuatorLimits` and `OutputLimits` bound the signals.
 *
 * `.y_max` is on each output's error, from `y_ref` or, on an output that holds none, from its value
 * at the steady state. `.u_max` is on `u − u_t`, the input's distance from the steady input there.
 * The time base of `.du_max` is that of `MPCCost::Rdu`: on a discrete plant it is the largest
 * acceptable move per step, in `u`'s units, and on a continuous plant, `design::mpc(plant, kTs, …)`,
 * the largest acceptable rate `Δu / Ts`, in `u`'s units per second.
 *
 * A tolerance of +∞ (`damp::numeric_limits<double>::infinity()`) means "don't care": its weight is
 * 0. Every other one must be finite and positive, else the design returns
 * `DesignStatus::bad_weights`. A `.u_max` or a `.du_max` left out is +∞ on every input. So `Rdu` is then 0,
 * not the identity that `MPCCost` defaults to, which would be a tolerance of 1 in whatever units `u`
 * has. The DARE terminal cost, the default, needs a finite `.u_max` or `.du_max` on every input, and
 * without a `.u_max` the outputs with a finite `.y_max` must see every input at steady state
 * (`bad_weights` otherwise). `.y_max` left out does not compile.
 *
 * The counts and the scalar come from the braces, as an `ActuatorLimits`' do: one entry per output
 * and one per input. A count other than the plant's does not compile. A `TerminalCost` takes its own
 * weight on the last step, or these outputs' weights when its `Qy` is left out.
 *
 * @see "Applied Optimal Control" (Bryson & Ho, 1975): the weights from the largest acceptable
 *      values
 * @see design::BrysonWeights, the same rule for `design::state_feedback`
 * @note Compare with MATLAB®'s `mpc` `ScaleFactor`, which divides each signal by its span before the
 *       weights apply.
 * @tparam NY Number of outputs
 * @tparam NU Number of inputs
 * @tparam T  Scalar type (converted to the plant's scalar)
 */
template<size_t NY = 1, size_t NU = 1, typename T = double>
struct MPCBrysonWeights {
    using option_kind = kind::MPCCost;    ///< Design spec kind for design::mpc
    static constexpr size_t outputs = NY; ///< Number of weighted outputs
    static constexpr size_t inputs = NU;  ///< Number of weighted inputs
    static_assert(damp::is_floating_point_v<T>, "A tolerance is a floating-point number: MPCBrysonWeights{.y_max = {0.02}, .u_max = {6.0}, .du_max = {50.0}}.");

    // C arrays, so that braces give their counts. A list left out keeps its default first entry.
    T y_max[NY] = {detail::required_output_tolerance<T>()}; ///< Largest acceptable error of each output [units of y]; +∞ for none; required
    T u_max[NU] = {detail::kNoTolerance<T>};                ///< Largest acceptable distance of each input from its target [units of u]; +∞ for none (default: none)
    T du_max[NU] = {detail::kNoTolerance<T>};               ///< Largest acceptable move of each input: per step [units of u], a rate on a continuous plant [units of u/s]; +∞ for none (default: none)
};

/**
 * @struct OutputLimits
 * @brief Constrains the listed plant outputs over an MPC's whole horizon, as soft constraints by
 *        default.
 *
 * `OutputLimits{.outputs = {1, 2}, .lower = {-0.4, -0.26}, .upper = {0.4, 0.26}}` bounds outputs 1
 * and 2 and leaves the others free. The indices are zero-based rows of `C`, as in a
 * `TrackedOutputs` and a disturbance model. `NYC` is deduced from `.outputs`, which lists at least
 * one output (`OutputLimits<0>` does not compile): leave the option out when no output is bounded.
 * An end on one output may be a bare number, `OutputLimits{.outputs = {0}, .upper = 1.02}`. An end
 * left out is unbounded, and an output not listed adds no rows to the QP.
 *
 * The limits are soft by default. `softness.lower(i)` and `softness.upper(i)` say how readily each
 * end gives, finite and ≥ 0, and `1` when left out. `0` makes that end hard, and a larger value
 * relaxes it more readily than the others. One slack `ε`, with the penalty `SlackWeight`,
 * relaxes every soft row by its softness times `ε`, in the output's own units. A limit that is too
 * tight then degrades the plan instead of making the QP infeasible. Where outputs of very different
 * sizes share the slack (a speed in rpm and an angle in rad), give each a softness about its range.
 * At the default slack weight, a softness of 0.001 to 10 times the signal's range `upper − lower`
 * works, and the range itself is a good first value: the default `1` suits a range between 0.1 and
 * 1000 (`Softness` gives the reasons).
 *
 * At run time, the law's `set_limits()` takes this option, and `output_limits()` returns it. It moves the ends:
 * `.outputs` and `.softness` are the design's, and an option with others is refused. A listed output with both ends
 * left out still has its rows, so its limits can be given at run time. An index out of range or listed twice is
 * refused with `DesignStatus::bad_index_lists`, and an end that is not finite, or a lower end above
 * its upper one, with `DesignStatus::invalid_parameter`. A negative or non-finite softness is refused with
 * `DesignStatus::bad_weights`.
 *
 * @note Compare with MATLAB®'s `mpc` `OutputVariables` `Min` and `Max`, with `MinECR` and `MaxECR`.
 */
template<size_t NYC, typename T = double>
struct OutputLimits {
    using option_kind = kind::OutputLimits; ///< Design option kind
    static constexpr size_t listed = NYC;   ///< Number of bounded outputs
    static_assert(NYC > 0, "OutputLimits lists the outputs it bounds: .outputs = {i, ...}, at least one; leave it out for none.");

    // An array, so bare braces give NYC.
    size_t outputs[NYC]{}; ///< Zero-based indices of the plant outputs it bounds (rows of C), each once

    /** @brief Lower bound per listed output [units of y], relaxed by softness.lower (default: unbounded). */
    ColVec<NYC, T> lower = Matrix<NYC, 1, T>::constant(-damp::numeric_limits<T>::max());

    /** @brief Upper bound per listed output [units of y], relaxed by softness.upper (default: unbounded). */
    ColVec<NYC, T> upper = Matrix<NYC, 1, T>::constant(damp::numeric_limits<T>::max());

    Softness<NYC, T> softness{}; ///< Softness per end [units of y], finite and ≥ 0, sized near upper − lower (0 = hard; default 1)
};

/** @brief OutputLimits{.outputs = {i, …}, …}: the count from the indices, and the scalar of the first field that is a number, a column, or a Softness (double with none). */
template<size_t N, typename L = detail::FieldBraces<N>, typename U = detail::FieldBraces<N>, typename S = detail::FieldBraces<N>>
OutputLimits(const size_t (&)[N], L = {}, U = {}, S = {}) -> OutputLimits<N, detail::first_scalar_t<detail::field_scalar_t<L>, detail::field_scalar_t<U>, detail::field_scalar_t<S>, double>>;

/**
 * @struct CoupledLimits
 * @brief Constrains combinations of an MPC's inputs, moves, and outputs, such as the total of two
 *        actuators or an octagon inside a current circle.
 *
 * Each row limits one combination of the signals at the same instant,
 * @f[
 *   \text{lower} \le E_u u_k + E_{\Delta u} \Delta u_k + E_y y_k \le \text{upper} .
 * @f]
 * `CoupledLimits{.Eu = Matrix{{1.0, 1.0}}, .upper = {5.0}}` keeps `u₀ + u₁` at or below 5. The limits
 * that an `ActuatorLimits` or an `OutputLimits` cannot give are of this kind: a power or flow budget
 * that several actuators share, two actuators that may differ by only so much, or a voltage limit
 * that depends on the speed.
 *
 * @code
 * // The two current commands of a motor, i_d² + i_q² ≤ i_max², as the octagon inside the circle
 * constexpr double kCos = 0.9238795325112867; // cos(π/8), the distance to a side of an octagon of radius 1
 * constexpr double kHalf = 0.7071067811865476;
 * constexpr double kSide = 10.0 * kCos; // i_max = 10 A
 * constexpr design::CoupledLimits kOctagon{
 *     .Eu = Matrix{{1.0, 0.0}, {0.0, 1.0}, {kHalf, kHalf}, {kHalf, -kHalf}},
 *     .lower = {-kSide, -kSide, -kSide, -kSide},
 *     .upper = {kSide, kSide, kSide, kSide},
 * };
 * @endcode
 *
 * Give the matrices that the limit needs, each with one row per limit. `Eu` and `Edu` have a column for
 * each input, and `Ey` one for each output of the plant. One left out is zero, and a floating-point number
 * is a matrix with one entry. Each end has one entry per row, and an end left out is unbounded. Another
 * size does not compile, and neither does an option with none of the three.
 *
 * What the rows read:
 * - `u` is the command, in the units of an `ActuatorLimits`. With an `InputDelay`, it is the command sent,
 *   not the input that arrives.
 * - `Δu` is the move as its rate `Δu / Ts`, in u's units per second on every plant, as an
 *   `ActuatorRateLimits` bounds it. A discrete plant's `Ts` is its period.
 * - `y` is the plant's output that the QP predicts, with the `d̂` of an output disturbance, as an
 *   `OutputLimits` bounds it. An output that `Ey` reads must have `D = 0`.
 *
 * A row of inputs and moves holds in every period of the plan. A row with an output holds at every sample
 * from the present one, where it limits the next command by the output now, to the end of the horizon. The
 * QP leaves out a sample that repeats the one before it, or that no planned move reaches, so a row of inputs
 * alone costs one row for each of the `NC` moves.
 *
 * A row of inputs and moves alone is hard by default, as an `ActuatorLimits` is, and a row with an output is
 * soft, as an `OutputLimits` is. A disturbance then cannot make the QP infeasible through an output. Give
 * `.softness` to choose for every row: `0` is hard, and a larger value gives more readily, in the row's own
 * units. An end left out of a `.softness` is `1`, as in an `OutputLimits`. The soft rows share the slack of the `OutputLimits` and the `StateLimits`, and its penalty,
 * `SlackWeight`. A softness near the row's range, `upper − lower`, is a good first value (`Softness`
 * gives the reasons).
 *
 * The law clamps its command into an `ActuatorLimits` on every tick, but it holds these limits through its
 * QP. When the QP has no plan (`QPStatus::Infeasible`, for example after `set_limits()` lowers a budget
 * below the input applied), the law moves the input it holds onto the hard rows, as far as the
 * `ActuatorRateLimits` allows in a tick.
 *
 * At run time, the law's `set_limits()` takes this option, and `coupled_limits()` returns it, with all three matrices.
 * It moves the ends, so a limit can start unbounded: the matrices and the softness are the design's, and an option
 * with others is refused. About an operating point the limits are on the absolute signals, except `Δu`, which has
 * no point.
 *
 * An `InvariantSet` beside it does not compile, since the set's rows do not cover these. The design refuses
 * an end that is not finite, a lower end above its upper one, a matrix with an entry that is not finite, a
 * row of zeros, and a hard row of inputs alone that no input inside the `ActuatorLimits` meets, such as
 * `u₀ + u₁ ≥ 5` with each input within ±1, with `DesignStatus::invalid_parameter`, and so does it hard rows of
 * inputs alone that conflict there, such as `u₀ + u₁ ≥ 1.5` beside `u₀ + u₁ ≤ 1`. A negative or
 * non-finite softness is refused with `DesignStatus::bad_weights`. `set_limits()` refuses the same limits, but it
 * tests each row alone: rows that conflict only with one another are in force, and `last_qp_status()` then reads
 * `Infeasible`.
 *
 * @note Compare with MATLAB®'s `setconstraint(mpcobj, E, F, G, V)`, whose rows are soft by default
 *       (`V = 1`). A lower and an upper end are two of its rows.
 *
 * @tparam NCL  Number of combinations limited, from the ends
 * @tparam TEu  Type of Eu: Matrix or number (Unset = zero)
 * @tparam TEdu Type of Edu: Matrix or number (Unset = zero)
 * @tparam TEy  Type of Ey: Matrix or number (Unset = zero)
 * @tparam T    Scalar type of the ends
 */
template<size_t NCL = 1, typename TEu = Unset, typename TEdu = Unset, typename TEy = Unset, typename T = double>
struct CoupledLimits {
    using option_kind = kind::CoupledLimits; ///< Design option kind
    static constexpr size_t listed = NCL;    ///< Number of combinations limited

    TEu  Eu{};  ///< What each limit reads of the inputs, one row per limit and one column per input (default: zero)
    TEdu Edu{}; ///< What it reads of the moves, one column per input: the rate Δu/Ts per second, on every plant (default: zero)
    TEy  Ey{};  ///< What it reads of the outputs, one column per output of the plant (default: zero)

    // An end left out keeps its default first entry, which detail::end_left_out reads as unbounded, and so does the softness.
    T lower[NCL] = {damp::numeric_limits<T>::max()};  ///< Lower bound of each combination [its units]; left out, unbounded
    T upper[NCL] = {-damp::numeric_limits<T>::max()}; ///< Upper bound of each combination [its units]; left out, unbounded

    /** @brief Softness of each row's ends [its units], finite and ≥ 0, sized near upper − lower (0 = hard; default 0 on a row of inputs and moves, 1 on one with an output). */
    Softness<NCL, T> softness{
        .lower = Matrix<NCL, 1, T>::constant(-damp::numeric_limits<T>::max()),
        .upper = Matrix<NCL, 1, T>::constant(-damp::numeric_limits<T>::max()),
    };

    /** @brief Refuses a conversion to a CoupledLimits of other matrix types, which only clang's deduction asks for (MPCCost's says why). */
    template<size_t N, typename OEu, typename OEdu, typename OEy, typename OT>
    constexpr operator CoupledLimits<N, OEu, OEdu, OEy, OT>() const { // NOLINT(google-explicit-constructor): implicit, so clang's conversion reaches the message
        static_assert(
            sizeof(OEu) == 0,
            "Inside a template, clang deduces nothing from a CoupledLimits' matrix set to a number or to a constant declared outside it (llvm/llvm-project#114870): "
            "write the matrix there, .Eu = Matrix{{1.0, 1.0}}, or declare the CoupledLimits outside the template."
        );
        return {};
    }
};

/**
 * @struct IntegerInputs
 * @brief Makes the listed inputs of an MPC take integer values: a relay, a number of stages, or a
 *        gear beside a valve or a torque.
 *
 * `IntegerInputs{1}` makes input 1 an integer and leaves the others continuous. The indices are
 * zero-based columns of `B`, each once. The command on a listed input is an exact integer on every
 * tick. An input whose steps are not 1, such as a heater in steps of 500 W, goes into the plant in its
 * steps: scale its column of `B`, and its weights.
 *
 * @code
 * // A tank heated by a valve in [0, 1] and by up to three stages of a fixed heater
 * constexpr double     kTs = 10.0; // [s]
 * constexpr StateSpace tank{.A = Matrix{{-0.002}}, .B = Matrix{{0.03, 0.05}}, .C = Matrix{{1.0}}};
 * static constexpr auto kRes = design::mpc<12, 4>(
 *     tank, kTs, design::MPCCost{.Qy = 1.0, .Rdu = diag(1.0, 2000.0), .Ru = diag(1.0, 0.0)},
 *     design::ActuatorLimits{.lower = {0.0, 0.0}, .upper = {1.0, 3.0}},
 *     design::IntegerInputs{1},
 *     design::TrackedOutputs{});
 * static constinit Law<kRes, float> law;
 * // each tick: const auto u = law.step(T_ref, T); // u(1) is 0, 1, 2, or 3
 * @endcode
 *
 * Each tick the law searches the integer plans over the `NC` moves by branch and bound, the method of
 * `design::solve_miqp`. Its cost grows quickly with the integer moves, `NC` for each listed input, so
 * keep them few: 8 to 15. One integer input beside a continuous one takes about as many relaxations as
 * it has moves on an average tick, each a QP. Where every input is an integer the search is far longer:
 * two such inputs over 4 moves can take thousands. `QPIterations` caps the relaxations a tick solves,
 * and left out it is 16 for each integer move. A search that runs out of them applies the best integer plan it found, with
 * `QPStatus::MaxIterations`. With none found, it rounds the plan of the QP without the integer
 * condition, or holds the input where a hard output or state limit refuses that plan.
 *
 * The worst case of a tick is the relaxations times the changes of the active set each may take,
 * `10·(3n + 2m)` for a QP with `n` variables (the moves, and the slack of soft limits) and `m` rows. The
 * design above has 8 variables, 8 rows, and 64 relaxations, so its bound is 64·400 = 25,600 changes. The
 * same design without `IntegerInputs` stops at 240. Size the tick on the bound, or lower `QPIterations`.
 *
 * The law holds the room for the search as a member, so `sizeof` counts it: a copy of the QP's rows
 * and up to two waiting subproblems for each integer move.
 *
 * On a listed input:
 * - A limit of an `ActuatorLimits` that is not an integer is the next one inside it, and `actuator_limits()`
 *   reports that one. An interval with no integer in it is refused (`invalid_parameter`).
 * - An `ActuatorRateLimits` allows the whole steps that fit in a period, its rate times `Ts`. An end
 *   that is not 0 but allows less than one step is refused (`invalid_parameter`), since the input
 *   could never move that way. `set_limits()` refuses the same limits.
 * - Where the input applied was not an integer (one that `back_calculate()` or `track()` reported, or
 *   an operating point's), the next moves are from the integer nearest it. With a feedforward added
 *   outside the law, `back_calculate(u_sat, u_ff)`, the input the plant receives is the integer, and
 *   so is the command where `u_ff` is one.
 *
 * With integer inputs alone, a loop settles at an output that an integer holds, or switches between
 * two of them about `y_ref`. A continuous input beside them takes up the rest. The design's checks (its
 * poles, a `Require`, `unconstrained_law()`) are those of the law without the integer condition.
 *
 * An `InvariantSet` beside it does not compile, since its argument needs a terminal move that is not an
 * integer, and neither does a solver other than the law's own, or `design::explicit_mpc` on the design.
 * An index out of range or listed twice is refused with `DesignStatus::bad_index_lists`.
 *
 * @note Compare with MATLAB®'s `mpc` `ManipulatedVariables` `Type`, `'integer'` and `'binary'`.
 * @see "Control of systems integrating logic, dynamics, and constraints" (Bemporad & Morari, 1999),
 *      Automatica 35(3)
 *
 * @tparam NUI Number of inputs that take integer values
 */
template<size_t NUI>
struct IntegerInputs {
    using option_kind = kind::IntegerInputs; ///< Design option kind
    static constexpr size_t listed = NUI;    ///< Number of listed inputs
    static_assert(NUI > 0, "IntegerInputs lists the inputs that take integer values: IntegerInputs{j, ...}, at least one; leave it out for none.");

    size_t inputs[NUI]{}; ///< Zero-based indices of the plant's inputs that take integer values, each once
};

/** @brief IntegerInputs{0, 2}: NUI from the indices, as TrackedOutputs{…} takes its count. */
template<typename I, typename... Rest>
    requires(damp::is_integral_v<I> && (damp::is_integral_v<Rest> && ...))
IntegerInputs(I, Rest...) -> IntegerInputs<1 + sizeof...(Rest)>;
/** @brief IntegerInputs{{0, 2}} and IntegerInputs{.inputs = {0, 2}}: NUI from the braces. */
template<size_t NUI>
IntegerInputs(size_t (&&)[NUI]) -> IntegerInputs<NUI>;

/**
 * @struct HoldSteps
 * @brief Holds each planned move of an MPC for a number of periods, so that a few moves cover a long
 *        horizon.
 *
 * `HoldSteps{1, 1, 2, 6}` on `design::mpc<10, 4>` plans four moves over ten periods. The first two
 * inputs are held for 1 period each, the third for 2, and the last for 6. The model predictive control
 * literature calls this move blocking, or input blocking.
 *
 * There is one entry for each of the `NC` moves, and another count does not compile. Every entry is at
 * least 1, and together they are `NP` (`DesignStatus::invalid_parameter` otherwise). Left out, each move
 * is held for 1 period and the last to the end of the horizon, `HoldSteps{1, …, 1, NP − NC + 1}`.
 *
 * The time of a tick grows with the moves, and the horizon has to cover the loop's settling. Without this
 * option the moves are all at the horizon's start, and the plan holds one input over the rest. Short
 * holds first and longer ones later keep the plan free where the next command is decided, and still let it
 * brake or turn back near the end.
 *
 * @code
 * // A double integrator that has to stop at y_ref: 30 periods planned with 5 moves
 * constexpr double     kTs = 0.1; // [s]
 * constexpr StateSpace cart{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
 * static constexpr auto kRes = design::mpc<30, 5>(
 *     cart, kTs, design::MPCCost{.Qy = 10.0, .Rdu = 0.01},
 *     design::HoldSteps{1, 2, 4, 8, 15},
 *     design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}},
 *     design::TrackedOutputs{});
 * static constinit Law<kRes, float> law;
 * @endcode
 *
 * The law still plans on every tick and applies the first input for one period, whatever its hold. The
 * plan is that of an MPC with a move at every period, with the moves inside each hold left at 0:
 *
 * - `Rdu` weights each planned move once.
 * - `Ru` weights the input at every period of its hold, the last one's to the end of the horizon. An input
 *   target set for each move (`set_input_target()`) covers its hold. With a `Preview`, the target's input at
 *   a move is the mean over its hold.
 * - An `ActuatorRateLimits` is per period, and a planned move is made in one, so a longer hold does
 *   not allow a larger move. The plan cannot ramp inside a hold.
 * - An `OutputLimits` and a `StateLimits` hold at every period of the horizon, also inside a hold.
 * - A `Preview` of `y_ref` has one value for each of the `NP` periods, as without it.
 *
 * An `InvariantSet` needs a free move at every period, `NC = NP`, where the only holds are 1 each.
 * `design::explicit_mpc` takes the design, and gains the most: its regions grow in number with the moves,
 * and the horizon adds rows but no moves.
 *
 * @note Compare with MATLAB®'s `mpc` control horizon given as a vector of block sizes, `m = [1 1 2 6]`.
 * @see "Move blocking strategies in receding horizon control" (Cagienard, Grieder, Kerrigan & Morari,
 *      2007), Journal of Process Control 17(6)
 *
 * @tparam NH Number of moves it gives a hold for: the design's `NC`
 */
template<size_t NH>
struct HoldSteps {
    using option_kind = kind::HoldSteps; ///< Design option kind
    static constexpr size_t listed = NH; ///< Number of moves it gives a hold for
    static_assert(NH > 0, "HoldSteps gives the periods each of the NC moves is held, summing to NP: HoldSteps{1, 1, 2, 6} on mpc<10, 4>; leave it out for 1 each and the last to the horizon's end.");

    size_t steps[NH]{}; ///< Periods each planned move is held, in the plan's order, each at least 1 and `NP` together
};

/** @brief HoldSteps{1, 1, 2, 6}: NH from the entries, as IntegerInputs{…} takes its count. */
template<typename I, typename... Rest>
    requires(damp::is_integral_v<I> && (damp::is_integral_v<Rest> && ...))
HoldSteps(I, Rest...) -> HoldSteps<1 + sizeof...(Rest)>;
/** @brief HoldSteps{{1, 1, 2, 6}} and HoldSteps{.steps = {1, 1, 2, 6}}: NH from the braces. */
template<size_t NH>
HoldSteps(size_t (&&)[NH]) -> HoldSteps<NH>;

/**
 * @struct DisturbancePreview
 * @brief Lets an MPC take its measured disturbance for each period of the horizon, where you know it
 *        ahead, such as a road grade or a planned load.
 *
 * It goes beside a `MeasuredDisturbance`, and does not compile without one. The law then takes its
 * `MeasuredPreview` in place of `d`, on every form of `control`, `step`, and `track`. That is
 * `law.step(y_ref, d_ahead, m)`, where `d_ahead` is an array of `NP` values of `d`. The value `d_ahead[k]`
 * acts over period `k`, from sample `k` to sample `k + 1`, so `d_ahead[0]` is the `d` a tick takes
 * without a preview. A `Preview` of `y_ref` starts a sample later, at sample 1.
 *
 * @code
 * // A car that knows the grade of the road ahead: x = the speed, u = the drive force per mass
 * constexpr double     kTs = 0.1; // [s]
 * constexpr StateSpace car{.A = Matrix{{-0.2}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}};
 * static constexpr auto kRes = design::mpc<12, 12>(
 *     car, kTs, design::MPCCost{.Qy = 10.0, .Rdu = 0.01},
 *     design::MeasuredDisturbance{.Bd = -9.81}, // d = the grade
 *     design::DisturbancePreview{},
 *     design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}},
 *     design::TrackedOutputs{});
 *
 * static constinit Law<kRes, float> law;
 * float tick(float speed_ref, const damp::array<ColVec<1, float>, 12>& grade_ahead, float speed) {
 *     return law.step(speed_ref, grade_ahead, speed);
 * }
 * @endcode
 *
 * The plan sees a change of `d` before it happens and moves ahead of it. At each period the plan's
 * target is the steady state under that period's `d`, and `Ru` pulls toward its input. The last value is
 * held after the horizon: the terminal cost, and the rows of an `InvariantSet`, are about the steady
 * state under it. Repeat the last value you know to fill the array.
 *
 * Give the plan a move wherever it can see a change: `NC = NP`, or a `HoldSteps` that spreads the moves
 * over the horizon. A plan whose moves end before the change holds one input across it. It then moves too
 * early, and can do worse than a law that holds `d`.
 *
 * A filter takes `d_ahead[0]` alone, at its next `predict()`. A tick given one `d` still holds it over the
 * horizon, and is the tick of a constant preview. An entry that is not finite ends the tick
 * `QPStatus::NonFinite`, as such a `d` does.
 *
 * The option costs the law one map of the gradient, `NC·NU` by `(NP − 1)·NM` numbers, and with limits
 * on outputs or states the model `A` and `B_d` and a row for each such limit. A tick with a preview adds
 * that map's products, and with those limits simulates the model over the horizon, about `NP·NX²`
 * products. A tick with one `d` costs what it does without the option, and a design without the option
 * holds none of it.
 *
 * @note Compare with MATLAB®'s `mpcmove(mpcobj, xc, ym, r, v)` with a row of `v` for each step.
 */
struct DisturbancePreview {
    using option_kind = kind::DisturbancePreview; ///< Design option kind
};

/**
 * @struct DareCost
 * @brief Ends an MPC's horizon with the cost-to-go of its own Δu stage cost, from a DARE (the
 *        default).
 *
 * A design without a terminal option uses this one, and `DareCost{}` names it. A design takes at
 * most one of `DareCost`, `InvariantSet`, and `TerminalCost`.
 *
 * It replaces the last step's output weight with @f$ V_f = z_N^\top P z_N @f$ on
 * @f$ z = [x - x_t;\, u'_{prev} - u'_t] @f$, the infinite-horizon cost-to-go of the MPC's own stage
 * cost. `P` solves a DARE on `z` with the move as input, so @f$ V_f @f$ is a control Lyapunov
 * function of the Δu form. It needs `Rdu + Ru ≻ 0` (`DesignStatus::bad_weights` otherwise).
 *
 * The stability argument shifts the last plan by one step and appends the terminal move, so it
 * needs a free move at every step, `NC = NP`. There the law with no limit active is the LQR of that
 * stage cost. With `NC < NP` the argument does not hold, and the design's own check of the loop's
 * poles with no limit active takes its place.
 *
 * On a discrete plant @f$ V_f @f$ replaces the last sampled output's weight. On a continuous plant
 * every period keeps its output integral on `Qy`, the last included, and @f$ V_f @f$ is the
 * cost-to-go from @f$ z_{NP} @f$. It is solved once at design time, adds nothing to the tick, and
 * is cheap enough for a `constinit` design.
 */
struct DareCost {
    using option_kind = kind::Terminal; ///< Design option kind
    static constexpr size_t rows = 0;   ///< Terminal inequality rows added to the QP (none)
};

/**
 * @struct TerminalCost
 * @brief Ends an MPC's horizon with a plain output weight on the last step, and no cost past it.
 *
 * It opts out of the DARE terminal cost. `Qy` weights the last predicted output on a discrete
 * plant, or the last period's output integral on a continuous one. It is a scalar on a plant with
 * one output, or an `NY × NY` `Matrix` (another size does not compile), symmetric and positive
 * semidefinite (`DesignStatus::bad_weights` otherwise). Left out, it is `MPCCost::Qy`, as on every
 * other step, which is MATLAB®'s default until `setterminal`. Examples are `TerminalCost{}`,
 * `TerminalCost{.Qy = 10.0}`, and `TerminalCost{.Qy = lqr.S}`, an LQR's cost-to-go set by hand on a
 * plant with `C = I`.
 *
 * Nothing weights the state left at step `NP`, so the loop is stable only if `NP·Ts` covers its
 * settling. The design checks the loop it closes with no limit active. It refuses one that is not
 * Schur stable (`not_stabilizable`), and weights that do not see a mode on the unit circle
 * (`bad_weights`), as the DARE cost does. An input with no `Ru` whose first move reaches no output
 * within `NP` steps is refused (`invalid_parameter`). So is a Hessian that is not positive definite
 * (`singular`): `Rdu` and `Ru` can both be zero if the output weights alone make it positive
 * definite.
 *
 * @tparam TQ Type of Qy: scalar or Matrix (Unset = reuse MPCCost::Qy)
 */
template<typename TQ = Unset>
struct TerminalCost {
    using option_kind = kind::Terminal; ///< Design option kind
    static constexpr size_t rows = 0;   ///< Terminal inequality rows added to the QP (none)

    TQ Qy{}; ///< Output-error weight on final step NP (or final period for continuous plants), NY × NY or scalar (default: MPCCost::Qy)
};

// Its one field's type, by a guide, so clang deduces it inside a template too (llvm/llvm-project#114870);
// a weight in braces deduces nothing, Unset, whose constructor says to write the value.

/** @brief TerminalCost{.Qy = q}: deduces the weight type from its value. */
template<typename TQ = Unset>
TerminalCost(TQ) -> TerminalCost<TQ>;

/**
 * @struct InvariantSet
 * @brief Ends an MPC's horizon with the DARE terminal cost, and keeps the last state in that cost's
 *        maximal invariant set with up to `NT_max` hard rows.
 *
 * It adds to `DareCost` the maximal positively invariant set of the terminal law `Δu′ = −K·z`, as
 * hard rows on the last state's `z`: `InvariantSet<64>{.target_margin = 0.05}`. The set is
 * augmented with the constant target (MPC for tracking), so one set is valid for every target that
 * keeps `target_margin` of each half-range clear of the bounds in `ActuatorLimits` and
 * `OutputLimits`. The target moves each row's offset at run time. A design takes at most one
 * terminal option.
 *
 * `NT_max` is the room the QP keeps for the set's rows. You name it because the number of rows is
 * known only once the set is computed. A target-augmented set has more of them than one for a zero
 * target: about 48 on a 2-state double integrator. A set that does not fit, that the Gilbert–Tan
 * iteration has not closed within 32 steps, or that is empty is refused with
 * `DesignStatus::not_converged`. Make this design at initialization: constant-evaluated, it exceeds
 * GCC's default `-fconstexpr-ops-limit`.
 *
 * The rows are hard, and the target is the steady state of `y_ref`, of its last value with a `Preview`,
 * and under the last value of a `MeasuredPreview`. The QP is then feasible only
 * from states that can reach the set within `NP` steps for that target. A reference step outside
 * that region makes every tick `Infeasible`, and the runtime holds its input. Size `NP` for the
 * range of your references.
 *
 * `InvariantSet<0>` and `InvariantSet{}` without its `NT_max` do not compile. Neither does a design
 * with `NC < NP`, since the stability argument needs a free move at every step, or one with a
 * `StateLimits` or a `CoupledLimits`, whose rows the set does not cover. A `target_margin` outside `(0, 1)` is refused
 * with `DesignStatus::invalid_parameter`. At run time, `set_limits()` refuses a change of the
 * limits the set was built for: `ActuatorLimits`, `ActuatorRateLimits`, and `OutputLimits`. The `DisturbanceLimits`
 * of an MPC with a disturbance model still move.
 *
 * @see "Linear Systems with State and Control Constraints: The Theory and Application of Maximal
 *      Output Admissible Sets" (Gilbert & Tan, 1991)
 * @see "MPC for Tracking Piecewise Constant References for Constrained Linear Systems" (Limón,
 *      Alvarado, Alamo & Camacho, 2008), Automatica 44(9): the target-augmented set
 */
template<size_t NT_max = 0, typename T = double>
struct InvariantSet {
    using option_kind = kind::Terminal;    ///< Design option kind
    static constexpr size_t rows = NT_max; ///< Capacity for terminal-set inequality rows in the QP
    static_assert(
        NT_max > 0,
        "InvariantSet<N>{.target_margin = ...} names the room N the QP keeps for the terminal set's rows, at least its facet count "
        "(~48 on a 2-state double integrator): the count is known only once the set is computed."
    );

    T target_margin{static_cast<T>(0.05)}; ///< Fraction of each input/output limit half-range kept clear by tracked targets, in (0, 1) (default 0.05)
};

namespace detail {

/**
 * @brief The constraints design::mpc's QP holds: its limits (MPCLimits on its rows' sizes, the
 *        disturbance's left to the runtime), the bounded outputs and states by index (NYC and NXC;
 *        0: none) and the softness of their rows. The terminal ingredient and the QP budget are the
 *        design's arguments (MPCTerminalChoice, QPIterations), not limits.
 *
 * Its sizes stay its own: the design forms it from the options before the law's shape is known, on
 * the plant's NU inputs, and the QP holds it on the inputs with u rows (MpcShape::nuc).
 */
template<size_t NU, size_t NXC = 0, size_t NYC = 0, typename T = double, size_t NDU = 0, size_t NCL = 0>
struct MPCConstraintSet {
    /** @brief The boxes on u, Δu, the bounded outputs, the bounded states, and the coupled limits (what those read: MPCCoupling). */
    MPCLimits<MpcShape{.nu = NU, .ndu = NDU, .nyc = NYC, .nxc = NXC, .ncl = NCL}, T> limits{};

    damp::array<size_t, NYC> y_outputs{};  ///< The bounded outputs (OutputLimits::outputs)
    Softness<NYC, T>         y_softness{}; ///< Of the limits.output rows
    damp::array<size_t, NXC> x_states{};   ///< The bounded states (StateLimits::states)
    Softness<NXC, T>         x_softness{}; ///< Of the limits.state rows

    /** @brief The constraints in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr MPCConstraintSet<NU, NXC, NYC, U, NDU, NCL> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief What an MPC's CoupledLimits reads, as the QP holds it: its matrices sized to the plant in its
 *        scalar, the softness of each row, and each row's scale. The bounds are the law's limits
 *        (MPCLimits::coupled).
 *
 * @tparam NCL  Rows (MpcShape::ncl; 0: no CoupledLimits)
 * @tparam NCLP The points of the horizon each holds at (MpcShape::nclp, coupled_points)
 */
template<size_t NCL, size_t NCLP, size_t NU, size_t NY, typename T>
struct MPCCoupling {
    Matrix<NCL, NU, T> Eu{};       ///< On the inputs
    Matrix<NCL, NU, T> Edu{};      ///< On the moves per step in the QP: the option's, on the rate Δu/Ts, divided by Ts
    Matrix<NCL, NY, T> Ey{};       ///< On the outputs
    Softness<NCL, T>   softness{}; ///< Of each row's ends
    ColVec<NCL, T>     scale{};    ///< Each row's scale factor in the QP

    /** @brief The rows at the input @p u and the output @p y, at rest: what a limit about an operating point is less. */
    [[nodiscard]] constexpr ColVec<NCL, T> at(const ColVec<NU, T>& u, const ColVec<NY, T>& y) const { return ColVec<NCL, T>((Eu * u) + (Ey * y)); }

    /** @brief The rows in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr MPCCoupling<NCL, NCLP, NU, NY, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief What the plan of an MPC with a DisturbancePreview reads of the measured disturbance ahead, per
 *        unit of δd_k = d_k − d_0, its move from the value now at each period k = 1 … NP − 1.
 *
 * The QP is posed about the steady state under d_0, held over the horizon, and what the moves δd add to
 * it is linear: `gradient` to the gradient on the moves, and to the bounds of the rows that read the
 * state its free response e_{k+1} = A·e_k + B_d·δd_k, which the tick simulates, NP·NXL² products
 * where a map per row and period would hold NP²·NM numbers for each limit.
 *
 * @tparam S The law's shape, its u rows left out of account (mpc_bounded_shape on every input), so that
 *           the Law and the ::Dense of one design hold the same
 */
template<MpcShape S, typename T>
struct MPCDisturbancePreview {
    static constexpr size_t NR = S.nyc + S.nxc + ((S.nclp > S.np) ? S.ncl : 0); ///< Limits that read the state at every sample: on outputs, on states, and coupled with an output
    static constexpr size_t NXR = (NR + S.nt_max > 0) ? S.nxl() : 0;            ///< States simulated: the law's model, or none where no row reads them

    Matrix<S.nc * S.nu, (S.np - 1) * S.nm, T> gradient{}; ///< Into the gradient on the moves, a block of NM columns per period 1 … NP − 1
    Matrix<NXR, NXR, T>                       A{};        ///< The law's model
    Matrix<NXR, S.nm, T>                      Bd{};       ///< d into its states
    Matrix<NR, NXR, T>                        rows{};     ///< Into both bounds of each limit's row at a sample, per unit e there: the outputs', the states', the coupled ones'
    Matrix<S.nt_max, S.nm, T>                 terminal{}; ///< Into the terminal rows' bounds, per unit of the last δd: the target's move under it

    /** @brief The maps in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr MPCDisturbancePreview<S, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

} // namespace detail

/**
 * @struct MPCArtifacts
 * @brief Condensed-QP data produced by mpc() (MPCResult::mpc), consumed by damp::MPC
 *
 * Holds the dense QP in [Z; ε] (move increments, then the soft rows' slack, ε there only with an
 * OutputLimits, a StateLimits, or a CoupledLimits):
 * Hessian H, gradient maps (f = F_x·x̃0 − F_r·y'_r − F_ut·u'_t with
 * x̃0 = [x; u'_prev; d], y'_r the reference on the outputs at each step and u'_t the input
 * target at each move), the stacked two-sided constraint rows A_con with their
 * state-dependent bounds (both ends b_bound + B_map·x̃0, one row per limit), the per-channel scale
 * factors, and the physical clamping limits. Primes denote internally scaled
 * quantities. Use .as<float>() for embedded deployment (bound sentinels
 * convert safely).
 *
 * @tparam S The law's sizes and parts (MpcShape): the QP is on the law's model, `S.nxl()` states,
 *           with `S.ndm()` disturbance channels (the estimated disturbances, then the measured ones),
 *           u rows on `S.nuc` inputs (`S.nu`: a design's; 0: none, what a `constexpr` design without
 *           an ActuatorLimits deploys as Law<kRes, T> on), and Δu rows on `S.ndu`
 * @tparam T Scalar type
 */
template<MpcShape S, typename T = double>
struct [[nodiscard]] MPCArtifacts {
    /** @brief The artifacts in another scalar: as<U>()'s type. */
    template<typename U>
    using as_t = MPCArtifacts<S, U>;

    static_assert(S.nuc == 0 || S.nuc == S.nu, "An ActuatorLimits bounds every input, an end left out unbounded: the plant's NU, or none.");
    static_assert(S.nmp == 0 || S.nmp == S.nm, "A DisturbancePreview covers every measured disturbance: the shape's nm, or none.");
    static_assert(S.nh == 0 || S.nh == S.nc, "A HoldSteps holds every planned move: the shape's nc, or none.");
    static_assert(
        S.ncl == 0 ? S.nclp == 0 : (S.nclp == S.nc || S.nclp == S.np || S.nclp == S.np + 1),
        "A CoupledLimits holds at each planned move, each period, or each sample: the shape's nc, np, or np + 1."
    );
    static_assert(S.ndu == 0 || S.ndu == S.nu, "A move limit bounds every input: an ActuatorRateLimits on the plant's NU.");

    // the design's sizes, which its law_family reads
    using scalar = T;                    ///< The scalar of its matrices
    static constexpr MpcShape shape = S; ///< The law's sizes and parts

    // the QP's sizes
    static constexpr size_t NXL = S.nxl();                            ///< States of the prediction model: the plant's, then the input delay states
    static constexpr size_t NDM = S.ndm();                            ///< Disturbance channels [d̂; d]: the estimated ones, then the measured ones
    static constexpr size_t NXA = NXL + S.nu + NDM;                   ///< Augmented state size [x; u'_prev; d]
    static constexpr size_t NYS = S.np * S.ny;                        ///< Stacked outputs over the prediction horizon (the reference)
    static constexpr size_t NYCS = S.np * S.nyc;                      ///< Stacked bounded outputs over the prediction horizon
    static constexpr size_t NXS = S.np * S.nxc;                       ///< Stacked bounded states over the prediction horizon
    static constexpr size_t NCLS = S.nclp * S.ncl;                    ///< Stacked coupled limits over the horizon (0 without a CoupledLimits)
    static constexpr size_t NMOVES = S.nc * S.nu;                     ///< Move-increment decision variables
    static constexpr size_t NZR = S.nc * S.ndu;                       ///< Bounded moves over the control horizon (0 without an ActuatorRateLimits)
    static constexpr size_t NZU = S.nc * S.nuc;                       ///< Bounded inputs over the control horizon
    static constexpr size_t NS = (S.nyc + S.nxc + S.ncl > 0) ? 1 : 0; ///< Slack ε of the soft rows: one with an OutputLimits, a StateLimits, or a CoupledLimits, none without
    static constexpr size_t NZ1 = NMOVES + NS;                        ///< QP decision size (moves, then the slack ε)
    static constexpr size_t NI_box = NZR + NZU + NYCS + NXS + NCLS;   ///< Two-sided rows before the terminal block: Δu (with an ActuatorRateLimits), u, y, x, the coupled limits
    static constexpr size_t NI = NI_box + S.nt_max;                   ///< The limits' rows (+ terminal capacity)
    static constexpr size_t NI1 = NI + NS;                            ///< QP constraint rows, each two-sided (+ ε ≥ 0 with the slack)
    static constexpr size_t NIX = NYCS + NXS + NCLS + S.nt_max;       ///< Rows whose bounds read the state through B_map: the bounded y and x, the coupled limits, the terminal block

    Matrix<NZ1, NZ1, T>       H{};       ///< QP Hessian (positive definite)
    Matrix<NMOVES, NXA, T>    F_x{};     ///< Gradient state map
    Matrix<NMOVES, NYS, T>    F_r{};     ///< Gradient reference map, one scaled reference per prediction step (preview)
    Matrix<NMOVES, NMOVES, T> F_ut{};    ///< Gradient input-target map, one scaled target per move
    TwoSidedRows<NZ1, NI1, T> A_con{};   ///< Constraint rows on [Z;ε], each limit one two-sided row with a softness per side
    Bounds<NI1, T>            b_bound{}; ///< Constant term of the rows' bounds (an unbounded end a sentinel)
    Matrix<NIX, NXA, T>       B_map{};   ///< State term of both bounds, B_map·x̃0, on the last NIX limit rows; the u rows' is −u'_prev and the Δu rows have none

    Matrix<S.ny, NXL, T> C{};  ///< Output map of the prediction model (the target's output)
    Matrix<S.ny, NDM, T> Cd{}; ///< Disturbance channels into the outputs (C_d,z; zero for measured disturbances)

    ColVec<S.nu, T>  scale_u{};      ///< Input scale factors
    ColVec<S.ny, T>  scale_y{};      ///< Output scale factors (1 on an output the OutputLimits does not list)
    ColVec<S.nxc, T> scale_x{};      ///< Scale factors of the bounded states
    T                scale_slack{1}; ///< The slack's scale factor: ε is this times the QP's

    /** @brief The limits in force: the design's, or the last set_limits (the runtime's clamp). */
    detail::MPCConstraintSet<S.nuc, S.nxc, S.nyc, T, S.ndu, S.ncl> constraints{};

    /** @brief What the coupled limits read, where a CoupledLimits gave some. */
    [[no_unique_address]] detail::maybe<(S.ncl > 0), detail::MPCCoupling<S.ncl, S.nclp, S.nu, S.ny, T>, detail::LqSlot::mpc_coupling> coupling{};

    /** @brief The inputs that take integer values (IntegerInputs::inputs), where the design has any: at unit scale in the QP. */
    [[no_unique_address]] detail::maybe<(S.nui > 0), damp::array<size_t, S.nui>, detail::LqSlot::mpc_integers> integer_inputs{};

    /** @brief The period of the horizon each planned move is made at, where a HoldSteps spaces them (detail::mpc_move_start). */
    [[no_unique_address]] detail::maybe<(S.nh > 0), damp::array<size_t, S.nh>, detail::LqSlot::mpc_move_starts> move_starts{};

    /** @brief What the plan reads of a measured disturbance over the horizon, where a DisturbancePreview lets a tick give it. */
    [[no_unique_address]] detail::maybe<(S.nmp > 0), detail::MPCDisturbancePreview<detail::mpc_bounded_shape<S, S.nu>, T>, detail::LqSlot::mpc_preview> preview{};

    size_t max_qp_iterations{}; ///< Per-tick QP iteration budget: active-set changes, or with integer inputs the relaxations of the branch and bound

    Matrix<NXL + S.nu, NXL + S.nu, T> P{};                                      ///< Terminal cost on z = [x − x_t; u′_prev − u′_t] (zero with a TerminalCost)
    Matrix<S.nu, NXL + S.nu, T>       K_terminal{};                             ///< Terminal move law Δu′ = −K·z (zero with a TerminalCost)
    Matrix<S.nt_max, NXL + S.nu, T>   G_terminal{};                             ///< Terminal-set rows on z; first n_terminal used
    Matrix<S.nt_max, S.ny + S.nu, T>  G_terminal_target{};                      ///< Their target terms: G·z + G_target·[y_t; u_t] ≤ h
    ColVec<S.nt_max, T>               h_terminal{};                             ///< Terminal-set offsets
    size_t                            n_terminal{0};                            ///< Live terminal-set rows
    detail::MPCTerminal               terminal{detail::MPCTerminal::dare_cost}; ///< The terminal option it was given (internal: the DARE cost, InvariantSet, or TerminalCost)

    DesignStatus status{DesignStatus::not_converged}; ///< ok, or why the design failed
    bool         success{false};                      ///< status == DesignStatus::ok
    T            Ts{0};                               ///< Sample time of the law [s]

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The artifacts in another scalar; refused (singular) when H does not factor in it. */
    template<typename U>
    [[nodiscard]] constexpr as_t<U> as() const {
        static_assert(detail::member_count<MPCArtifacts> == 29, "MPCArtifacts: a member added here needs a line in as<U>()");
        as_t<U> out{
            .H = damp::as<U>(H),
            .F_x = damp::as<U>(F_x),
            .F_r = damp::as<U>(F_r),
            .F_ut = damp::as<U>(F_ut),
            .A_con = damp::as<U>(A_con),
            .b_bound = damp::as<U>(b_bound),
            .B_map = damp::as<U>(B_map),
            .C = damp::as<U>(C),
            .Cd = damp::as<U>(Cd),
            .scale_u = ColVec<S.nu, U>{damp::as<U>(scale_u)},
            .scale_y = ColVec<S.ny, U>{damp::as<U>(scale_y)},
            .scale_x = ColVec<S.nxc, U>{damp::as<U>(scale_x)},
            .scale_slack = static_cast<U>(scale_slack),
            .constraints = damp::as<U>(constraints),
            .coupling = detail::member_as<T, U>(coupling),
            .integer_inputs = integer_inputs,
            .move_starts = move_starts,
            .preview = detail::member_as<T, U>(preview),
            .max_qp_iterations = max_qp_iterations,
            .P = damp::as<U>(P),
            .K_terminal = damp::as<U>(K_terminal),
            .G_terminal = damp::as<U>(G_terminal),
            .G_terminal_target = damp::as<U>(G_terminal_target),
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

/** @brief A matrix a CoupledLimits gives as a value of type @p V fits NCL rows of NS signals: left out, a Matrix of that size, or a floating-point number for one of each. */
template<typename V, size_t NCL, size_t NS>
inline constexpr bool coupled_matrix_fits = damp::is_same_v<V, design::Unset> || MatrixLikeOf<V, NCL, NS> || (NCL == 1 && NS == 1 && damp::is_floating_point_v<V>);

/**
 * @brief A CoupledLimits among @p Opts has a row in each matrix it gives for each entry of its ends, and a
 *        column for each of the plant's NU inputs or NY outputs: true without one
 */
template<size_t NU, size_t NY, typename... Opts>
inline constexpr bool coupled_limits_sized = [] {
    if constexpr (option_count<design::kind::CoupledLimits, Opts...> == 0) {
        return true;
    } else {
        using Given = option_t<design::kind::CoupledLimits, void, Opts...>;
        return coupled_matrix_fits<decltype(Given::Eu), Given::listed, NU> && coupled_matrix_fits<decltype(Given::Edu), Given::listed, NU>
            && coupled_matrix_fits<decltype(Given::Ey), Given::listed, NY>;
    }
}();

/** @brief A CoupledLimits' matrix @p value as NCL × NS in T: zero where left out, or of another size (which check_mpc_options refuses). */
template<size_t NCL, size_t NS, typename T, typename V>
[[nodiscard]] constexpr Matrix<NCL, NS, T> coupled_matrix(const V& value) {
    if constexpr (MatrixLikeOf<V, NCL, NS>) {
        return damp::as<T>(value);
    } else if constexpr (NCL == 1 && NS == 1 && damp::is_floating_point_v<V>) {
        return Matrix<NCL, NS, T>{static_cast<T>(value)};
    } else {
        static_cast<void>(value);
        return Matrix<NCL, NS, T>{};
    }
}

/** @brief Whether row @p g of @p E reads any signal, an entry that is not 0. */
template<size_t NCL, size_t NS, typename T>
[[nodiscard]] constexpr bool row_reads(const Matrix<NCL, NS, T>& E, size_t g) {
    bool any = false;
    for (size_t c = 0; c < NS; ++c) {
        any = any || E(g, c) != T{0};
    }
    return any;
}

/**
 * @brief What the CoupledLimits @p given reads as an MPCCoupling, @p Coupling, on the plant's inputs and outputs in its scalar T, the moves
 *        per second as the option has them. A softness left out is 1 on a row that reads an output and
 *        0, hard, on one of inputs and moves alone.
 */
template<typename Coupling, size_t NU, size_t NY, typename T, typename Given>
[[nodiscard]] constexpr Coupling coupled_rows(const Given& given) {
    constexpr size_t NCL = Given::listed;
    Coupling         out{};
    out.Eu = coupled_matrix<NCL, NU, T>(given.Eu);
    out.Edu = coupled_matrix<NCL, NU, T>(given.Edu);
    out.Ey = coupled_matrix<NCL, NY, T>(given.Ey);
    using U = damp::remove_cvref_t<decltype(given.softness.lower(0))>;
    constexpr U left_out = -damp::numeric_limits<U>::max();
    if (end_left_out(given.softness.lower(0), left_out) && end_left_out(given.softness.upper(0), left_out)) {
        for (size_t g = 0; g < NCL; ++g) {
            out.softness.lower(g) = row_reads(out.Ey, g) ? T{1} : T{0};
            out.softness.upper(g) = out.softness.lower(g);
        }
    } else {
        out.softness = damp::as<T>(given.softness);
    }
    return out;
}

/**
 * @brief The first row of each block of the QP's box rows of an MPC of the shape @p S, two-sided:
 *        Δu (with an ActuatorRateLimits, S.ndu > 0; none without), then u over the control horizon
 *        on the S.nuc inputs with u rows, the bounded outputs and states over the prediction horizon,
 *        and the coupled limits at each of their points (MPCArtifacts).
 */
template<MpcShape S>
struct MpcRows {
    static constexpr size_t du = 0;                                ///< Δu
    static constexpr size_t u = S.nc * S.ndu;                      ///< u
    static constexpr size_t y = u + (S.nc * S.nuc);                ///< The bounded outputs: B_map's first row
    static constexpr size_t x = y + (S.np * S.nyc);                ///< The bounded states
    static constexpr size_t coupled = x + (S.np * S.nxc);          ///< The coupled limits
    static constexpr size_t terminal = coupled + (S.nclp * S.ncl); ///< The terminal set's rows (NI_box)
};

/** @brief The period of the horizon the QP @p art makes its planned move @p move at: that move's own number without a HoldSteps. */
template<MpcShape S, typename T>
[[nodiscard]] constexpr size_t mpc_move_start(const design::MPCArtifacts<S, T>& art, size_t move) {
    if constexpr (S.nh > 0) {
        return art.move_starts[move];
    } else {
        static_cast<void>(art);
        return move;
    }
}

/**
 * @brief The periods over which Ru weighs the input the planned move @p move of the QP @p art leaves: every
 *        one it is held, the last move's to the end of the horizon
 */
template<MpcShape S, typename T>
[[nodiscard]] constexpr size_t mpc_weighed_periods(const design::MPCArtifacts<S, T>& art, size_t move) {
    return ((move + 1 < S.nc) ? mpc_move_start(art, move + 1) : S.np) - mpc_move_start(art, move);
}

/** @brief The box on one tick's move of the QP @p art from its limits' rate @p rate: times the design's Ts, and on an integer input the whole steps inside it. */
template<MpcShape S, typename T>
[[nodiscard]] constexpr Bounds<S.ndu, T> mpc_move_box(const design::MPCArtifacts<S, T>& art, const Bounds<S.ndu, T>& rate) {
    if constexpr (S.nui > 0) {
        return integers_inside(move_box(rate, art.Ts), art.integer_inputs);
    } else {
        return move_box(rate, art.Ts);
    }
}

/**
 * @brief Write the box rows of the QP's bounds from @p lim with the design's scales: Δu (with
 *        an ActuatorRateLimits, its rate per second times the design's Ts, mpc_move_box)
 *        and u over the control horizon, the bounded outputs and states over the prediction horizon,
 *        and the coupled limits at each of their points.
 *
 * Each distinct bound is scaled once, one division, and written to every row it bounds: a limit
 * on an input holds at each of the NC moves, one on an output or a state at each of the NP steps.
 * A coupled limit's row that reads no move (mpc_coupled_rows) stays unbounded: no plan can meet or
 * break it.
 */
template<MpcShape S, typename T, MpcShape L>
constexpr void mpc_box_bounds(design::MPCArtifacts<S, T>& art, const MPCLimits<L, T>& lim) {
    static_assert(
        L.nu == S.nu && L.ndu == S.ndu && L.nyc == S.nyc && L.nxc == S.nxc && L.ncl == S.ncl,
        "The limits are the law's: a box on each input, move, bounded output, bounded state, and coupled limit."
    );
    constexpr size_t NU = S.nu;
    constexpr size_t NP = S.np;
    constexpr size_t NC = S.nc;
    constexpr size_t NUC = S.nuc;
    constexpr size_t NDU = S.ndu;
    constexpr size_t NYC = S.nyc;
    constexpr size_t NXC = S.nxc;
    using R = MpcRows<S>;
    const auto move = mpc_move_box(art, lim.actuator_rate);
    for (size_t j = 0; j < NU; ++j) {
        const T su = art.scale_u(j);
        if constexpr (NDU > 0) {
            const T hi = scaled_bound(move.upper(j), su);
            const T lo = scaled_bound(move.lower(j), su);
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
    if constexpr (S.ncl > 0) {
        for (size_t g = 0; g < S.ncl; ++g) {
            const T hi = scaled_bound(lim.coupled.upper(g), art.coupling.scale(g));
            const T lo = scaled_bound(lim.coupled.lower(g), art.coupling.scale(g));
            for (size_t p = 0; p < S.nclp; ++p) {
                const size_t row = R::coupled + (p * S.ncl) + g;
                bool         reads = false;
                for (size_t c = 0; c < NC * NU; ++c) {
                    reads = reads || art.A_con.A(row, c) != T{0};
                }
                art.b_bound.upper(row) = reads ? hi : unbounded_bound<T>();
                art.b_bound.lower(row) = reads ? lo : -unbounded_bound<T>();
            }
        }
    }
}

/**
 * @brief MPC limits @p lim about an operating point, in the QP's deviations from it: u less @p u_op,
 *        the outputs @p outputs lists less @p y_op there, the states @p states lists less @p x_op
 *        there (the law's model, u_op in each input delay state), the coupled limits less @p coupled_op, their
 *        value there (MPCCoupling::at), each by bounds_less; Δu and d̂
 *        as they are (a move and d have no point). An index past the model, which the design
 *        refuses, reads no point. design::mpc's QP bounds and the runtime's set_limits.
 */
template<MpcShape L, typename T, size_t NXL, size_t NY>
[[nodiscard]] constexpr MPCLimits<L, T> mpc_limits_about(
    const MPCLimits<L, T>&            lim,
    const damp::array<size_t, L.nyc>& outputs,
    const damp::array<size_t, L.nxc>& states,
    const ColVec<NXL, T>&             x_op,
    const ColVec<L.nu, T>&            u_op,
    const ColVec<NY, T>&              y_op,
    const ColVec<L.ncl, T>&           coupled_op
) {
    constexpr size_t NYC = L.nyc;
    constexpr size_t NXC = L.nxc;
    ColVec<NYC, T>   y_listed{};
    for (size_t k = 0; k < NYC; ++k) {
        y_listed(k) = (outputs[k] < NY) ? y_op(outputs[k]) : T{0};
    }
    ColVec<NXC, T> x_listed{};
    for (size_t k = 0; k < NXC; ++k) {
        x_listed(k) = (states[k] < NXL) ? x_op(states[k]) : T{0};
    }
    MPCLimits<L, T> out{
        bounds_less(lim.actuator, u_op), lim.actuator_rate, bounds_less(lim.output, y_listed), bounds_less(lim.state, x_listed), lim.coupled, lim.disturbance
    };
    if constexpr (L.ncl > 0) {
        out.coupled = bounds_less(lim.coupled, coupled_op);
    } else {
        static_cast<void>(coupled_op);
    }
    return out;
}

/** @brief Whether row @p g of the coupled limits @p c (an MPCCoupling) reads the inputs alone: no move and no output. */
template<typename Coupling>
[[nodiscard]] constexpr bool reads_inputs_alone(const Coupling& c, size_t g) {
    using T = damp::remove_cvref_t<decltype(c.scale(0))>;
    bool alone = true;
    for (size_t j = 0; j < c.Edu.cols(); ++j) {
        alone = alone && c.Edu(g, j) == T{0};
    }
    for (size_t k = 0; k < c.Ey.cols(); ++k) {
        alone = alone && c.Ey(g, k) == T{0};
    }
    return alone;
}

/** @brief How high a row of a coupled limit on the inputs reaches inside their box (coupled_reach). */
template<typename T>
struct CoupledReach {
    T    value{0};    ///< The highest Σ eⱼ·uⱼ inside the box
    T    terms{0};    ///< Σ |eⱼ·uⱼ| there, what the rounding of the sum is relative to
    bool open{false}; ///< No bound: an input the row reads is unbounded on the side that raises it, or a term reaches max()/4
};

/** @brief How high row @p g of @p E, times @p sign (1, or −1 for how low), reaches inside the box @p u: each input at the end its entry's sign picks. */
template<size_t NCL, size_t NU, typename T>
[[nodiscard]] constexpr CoupledReach<T> coupled_reach(const Matrix<NCL, NU, T>& E, size_t g, T sign, const Bounds<NU, T>& u) {
    constexpr T     unbounded = damp::numeric_limits<T>::max() / T{4};
    CoupledReach<T> out{};
    for (size_t j = 0; j < NU; ++j) {
        const T e = sign * E(g, j);
        if (e == T{0}) {
            continue;
        }
        const T end = (e > T{0}) ? u.upper(j) : u.lower(j);
        const T size = damp::abs(e);
        out.open = out.open || damp::abs(end) >= unbounded || (size > T{1} && damp::abs(end) >= unbounded / size) || out.terms >= unbounded; // as move_bound's
        if (!out.open) {
            out.value += e * end;
            out.terms += damp::abs(e * end);
        }
    }
    return out;
}

/**
 * @brief Whether some input inside the box on u of @p lim meets each hard end of each row of @p c (an
 *        MPCCoupling) that reads the inputs alone, @p lim as the QP reads it (less the point about one:
 *        mpc_limits_about)
 *
 * Over the box lo ≤ u ≤ hi a row e·u reaches up to Σ eⱼ·(hiⱼ where eⱼ > 0, else loⱼ), and down to the
 * same sum with the ends swapped: the test is exact, and costs NU products an end. An end is met to
 * (NU + 1)·ε of the terms, the rounding of the sum. A row that reads a move or an output can be met
 * through what the box does not bound, and a soft end gives, so neither is tested. design::mpc refuses
 * a row that fails with invalid_parameter, and set_limits with false: no command could meet it, so every
 * tick's QP would be infeasible. Rows that each meet the box and that no input meets together pass here:
 * the design tests them together too (coupled_rows_compatible), with a QP that no tick's set_limits solves.
 */
template<MpcShape L, typename Coupling, typename T>
    requires(L.ncl > 0)
[[nodiscard]] constexpr bool coupled_rows_meetable(const Coupling& c, const MPCLimits<L, T>& lim) {
    constexpr T unbounded = damp::numeric_limits<T>::max() / T{4};
    constexpr T rounding = static_cast<T>(L.nu + 1) * eps<T>();
    for (size_t g = 0; g < L.ncl; ++g) {
        const T    lower = lim.coupled.lower(g);
        const T    upper = lim.coupled.upper(g);
        const auto high = coupled_reach(c.Eu, g, T{1}, lim.actuator);
        const auto low = coupled_reach(c.Eu, g, T{-1}, lim.actuator); // less how low it reaches
        const bool lower_met = c.softness.lower(g) != T{0} || lower <= -unbounded || high.open || high.value >= lower - (rounding * (high.terms + damp::abs(lower)));
        const bool upper_met = c.softness.upper(g) != T{0} || upper >= unbounded || low.open || -low.value <= upper + (rounding * (low.terms + damp::abs(upper)));
        if (reads_inputs_alone(c, g) && !(lower_met && upper_met)) {
            return false;
        }
    }
    return true;
}

} // namespace detail

namespace design {

/** @brief The QP's box rows and the limits' sizes under the designs' own detail: design::mpc writes the rows as the runtime's set_limits does. */
namespace detail {

using ::damp::detail::coupled_limits_sized;
using ::damp::detail::coupled_rows;
using ::damp::detail::coupled_rows_meetable;
using ::damp::detail::mpc_box_bounds;
using ::damp::detail::mpc_limits_about;
using ::damp::detail::mpc_limits_shape;
using ::damp::detail::mpc_move_start;
using ::damp::detail::mpc_weighed_periods;
using ::damp::detail::MpcRows;
using ::damp::detail::reads_inputs_alone;
using ::damp::detail::row_reads;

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
template<MpcShape S, typename T>
[[nodiscard]] constexpr auto mpc_first_move_gain(const MPCArtifacts<S, T>& art) -> damp::optional<Matrix<S.nu, MPCArtifacts<S, T>::NXL + S.nu, T>> {
    constexpr size_t      NXL = MPCArtifacts<S, T>::NXL;
    constexpr size_t      NU = S.nu;
    constexpr size_t      NMOVES = MPCArtifacts<S, T>::NMOVES;
    Matrix<NMOVES, NU, T> E{};
    for (size_t j = 0; j < NU; ++j) {
        E(j, j) = T{1};
    }
    const auto first = mat::cholesky_solve(Matrix<NMOVES, NMOVES, T>(mat::block<NMOVES, NMOVES>(art.H, 0, 0)), E);
    if (!first) {
        return damp::nullopt;
    }
    return Matrix<NU, NXL + NU, T>(first->transpose() * Matrix<NMOVES, NXL + NU, T>(mat::block<NMOVES, NXL + NU>(art.F_x, 0, 0)));
}

} // namespace detail

/**
 * @struct MPCResult
 * @brief An MPC design: the condensed QP, the estimator when there is one, the steady-state
 *        target the runtime poses the QP about, and the limits the law starts with; consumed by
 *        damp::MPC
 *
 * The runtime starts from `limits`, as an LQ law starts from `StateFeedbackResult::limits`. Limits
 * edited on the result before it is deployed rewrite the QP's bounds as `set_limits()` does. Limits
 * that are not boxes, or on a design with an `InvariantSet` any other than the design's, leave the
 * law invalid (and do not compile when constant-evaluated). `mpc.constraints.limits` is the QP's
 * own copy.
 *
 * About an operating point (a linearization as the plant, or an `OperatingPoint` option), the QP,
 * the filter, and the target are the deviation model's, and the law works in absolute units. The
 * QP's rows are the limits less the point. `limits`, the target (through its offset), and the
 * filter's readings and estimate are absolute; the runtime reads the target's maps alone and takes
 * the target's move from the point. `operating_point` holds the point, and `reference_map` the map
 * to the outputs `y_ref` covers, which the runtime's `set_operating_point()` reads.
 *
 * The law's sizes and parts are its QP's shape (`MPCArtifacts::shape`): the input delay states per
 * input (`nid`, which the runtime holds on the measured state and a filter carries), the outputs held
 * at y_ref (`nz`: those a TrackedOutputs or the disturbance model lists, every output when it lists
 * none; 0: a regulator, which takes no y_ref), and whether it runs about an operating point.
 *
 * @tparam Law       The QP on the law's model (MPCArtifacts), with the law's shape
 * @tparam Estimator The filter's design (ObserverResult, of the filter option's kind), or NoEstimator on the measured state
 * @tparam Target    Steady-state target maps for the outputs held (SteadyStateTargetResult, on the filter's model, or the law's without one)
 */
template<typename Law, typename Estimator, typename Target>
struct [[nodiscard]] MPCResult {
    using T = Law::scalar;                        ///< Scalar type
    static constexpr MpcShape shape = Law::shape; ///< The law's sizes and parts

    /** @brief Number of estimated disturbance states (0 if none). */
    static constexpr size_t ND = detail::estimator_traits<detail::runtime_estimator_t<Estimator, T>>::ND;

    /** @brief True when an observer estimates the state. */
    static constexpr bool kEstimated = detail::estimator_traits<detail::runtime_estimator_t<Estimator, T>>::present;

    static_assert(ND == shape.nd, "The shape's nd is the filter's disturbance states.");

    static constexpr bool   kPoint = shape.about_point(); ///< True when designed around an operating point
    static constexpr size_t NZ = shape.nz;                ///< Outputs held at y_ref (0: a regulator)
    static constexpr size_t kReferences = NZ;             ///< Number of y_ref reference channels (0 for a regulator)

    using Limits = detail::MPCLimits<detail::mpc_limits_shape<shape>, T>; ///< The limits as the law holds them
    using Point = detail::maybe<kPoint, OperatingPoint<shape.nx, shape.nu, shape.ny, T>, detail::LqSlot::mpc_point>;
    using PointMap = detail::maybe<kPoint && (NZ > 0), Matrix<NZ, shape.ny, T>, detail::LqSlot::mpc_point_map>;

    Law                             mpc{};                               ///< The condensed Δu QP on the law's model (MPCArtifacts), its rows built for the limits (less the operating point about one)
    [[no_unique_address]] Estimator observer{};                          ///< Observer design result (ObserverResult) matching the selected filter option, or empty NoEstimator for measured states
    Target                          target{};                            ///< Steady-state target maps from y_ref and d to (x_t, u_t), absolute about an operating point through its offset
    Limits                          limits{};                            ///< The limits the law starts with, in physical units: actuator, actuator_rate, output, state, coupled, and disturbance (unbounded on a failed design)
    bool                            success{false};                      ///< True when status == DesignStatus::ok
    DesignStatus                    status{DesignStatus::not_converged}; ///< DesignStatus::ok, or the reason the design failed
    [[no_unique_address]] Point     operating_point{};                   ///< The plant's operating point, about which the runtime works in absolute units (on a design about an operating point)
    [[no_unique_address]] PointMap  reference_map{};                     ///< Map from y to the outputs y_ref covers, which moves the target's offset with the point (about a point, with y_ref)

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The design in another scalar; refused when the QP's Hessian does not factor in it. */
    template<typename U>
    [[nodiscard]] constexpr auto as() const {
        static_assert(detail::member_count<MPCResult> == 8, "MPCResult: a member added here needs a line in as<U>()");
        const auto         law = damp::as<U>(mpc);
        const DesignStatus st = (status == DesignStatus::ok) ? law.status : status;

        MPCResult<typename Law::template as_t<U>, typename Estimator::template as_t<U>, typename Target::template as_t<U>> out{
            law, damp::as<U>(observer), damp::as<U>(target), damp::as<U>(limits), st == DesignStatus::ok, st
        };
        if constexpr (kPoint) {
            out.operating_point = damp::as<U>(operating_point);
        }
        if constexpr (kPoint && NZ > 0) {
            out.reference_map = damp::as<U>(reference_map);
        }
        return out;
    }

    /**
     * @brief The unconstrained receding-horizon law as a discrete controller block: state u_prev,
     *        inputs [y_ref; d; x], output u
     *
     * While no row of the QP is active its minimizer is linear in its data, and the runtime poses
     * it about the steady-state target (x_t, u_t) of y_ref and d: with y_ref held over the horizon the
     * reference, the input target Ru pulls toward, and the disturbance sit at the target's, so the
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
     * The inputs are the tick's, in its order: y_ref on the NZ outputs the target holds (none for a
     * regulator), d the disturbance channels [d̂; d], the estimate of a disturbance model's states
     * (the disturbance_estimate() of an MPC with a disturbance model) then a MeasuredDisturbance's
     * inputs (none without either), and x the state of the law's model the QP is solved from: the
     * plant's state with an InputDelay's delay states after it (on the measured state, the delayed
     * model's state), or the filter's estimate of it (state_estimate()). Close it around a plant
     * that reports [0; d; x] (y_ref and a measured d entering through the first rows) for the loop's
     * poles, margins, and DC gain; through a filter, x and d̂ are the filter's (the observer's model
     * and gain, outside this block). The block is the law with no limit active, y_ref held (no
     * Preview), Ru toward the target's input (no set_input_target), and no planned trajectory
     * (x_ref, u_ref): its poles are those design::mpc certified. A failed design gives the zero
     * block. About an operating point it is the law in deviations from it: u − u_op from
     * [y_ref − y_op; d; x − x_op].
     *
     * @note Compare with MATLAB®'s ss(mpcobj): the controller while no constraint is active, here
     *       without its estimator.
     *
     * @return StateSpace with NU states (u_prev), NZ + NDM + NX inputs ([y_ref; d̂; d; x]: the held outputs'
     *         references, the NDM disturbance channels, the law's model), NU outputs (u)
     */
    [[nodiscard]] constexpr StateSpace<shape.nu, NZ + Law::NDM + Law::NXL, shape.nu, T> unconstrained_law() const {
        constexpr size_t           NXL = Law::NXL;
        constexpr size_t           NU = shape.nu;
        constexpr size_t           NDM = Law::NDM;
        constexpr size_t           NIN = NZ + NDM + NXL;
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
            return Matrix<NU, NM, T>((Kx * mat::block<NXL, NM>(map, 0, 0)) + (Ku * mat::block<NU, NM>(map, NXT, 0)));
        };
        out.A = Matrix<NU, NU, T>::identity() - Ku;
        if constexpr (NZ > 0) {
            mat::block<NU, NZ>(out.B, 0, 0) = pulled(target.target_y_ref);
        }
        if constexpr (NDM > 0) {
            mat::block<NU, NDM>(out.B, 0, NZ) = pulled(target.target_d);
        }
        mat::block<NU, NXL>(out.B, 0, NZ + NDM) = -Kx;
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
     * @return StateSpace with NZ references then what the law reads as inputs, and NU outputs (u)
     */
    [[nodiscard]] constexpr auto to_state_space() const {
        constexpr size_t  NXL = Law::NXL;
        constexpr size_t  NU = shape.nu;
        const auto        law = unconstrained_law();
        Matrix<NU, NZ, T> F{};
        if constexpr (NZ > 0) {
            F = mat::block<NU, NZ>(law.B, 0, 0);
        }
        const Matrix<NU, NXL, T> Gx = mat::block<NU, NXL>(law.B, 0, NZ + Law::NDM);
        if constexpr (!kEstimated) {
            StateSpace<NU, NZ + NXL, NU, T> out{.A = law.A, .C = law.C, .Ts = law.Ts};
            if constexpr (NZ > 0) {
                mat::block<NU, NZ>(out.B, 0, 0) = F;
            }
            mat::block<NU, NXL>(out.B, 0, NZ) = Gx;
            out.D = out.B;
            return out;
        } else {
            const auto        sys = detail::commanded_model<NU>(observer.sys);
            constexpr size_t  NF = damp::remove_cvref_t<decltype(sys.A)>::rows();
            constexpr size_t  NY = damp::remove_cvref_t<decltype(sys.C)>::rows();
            Matrix<NU, NF, T> G{}; // on [x; late readings; d̂]
            mat::block<NU, NXL>(G, 0, 0) = Gx;
            if constexpr (ND > 0) {
                mat::block<NU, ND>(G, 0, NF - ND) = mat::block<NU, ND>(law.B, 0, NZ);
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
template<MpcShape S, typename T, typename Estimator, typename Target>
    requires(S.nuc == S.nu)
struct WithoutUnboundedRows<design::MPCResult<design::MPCArtifacts<S, T>, Estimator, Target>> {
    using Full = design::MPCArtifacts<S, T>;                          ///< The design's QP
    using Rowless = design::MPCArtifacts<mpc_bounded_shape<S, 0>, T>; ///< The same without its u rows
    using Design = design::MPCResult<Full, Estimator, Target>;        ///< The design
    using Result = design::MPCResult<Rowless, Estimator, Target>;     ///< The design without the u rows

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
        static_assert(member_count<Full> == 29, "MPCArtifacts: a member added here needs a line in WithoutUnboundedRows");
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
                .limits = {
                    .actuator_rate = art.constraints.limits.actuator_rate,
                    .output = art.constraints.limits.output,
                    .state = art.constraints.limits.state,
                    .coupled = art.constraints.limits.coupled,
                },
                .y_outputs = art.constraints.y_outputs,
                .y_softness = art.constraints.y_softness,
                .x_states = art.constraints.x_states,
                .x_softness = art.constraints.x_softness,
            },
            .coupling = art.coupling,
            .integer_inputs = art.integer_inputs,
            .move_starts = art.move_starts,
            .preview = art.preview,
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
