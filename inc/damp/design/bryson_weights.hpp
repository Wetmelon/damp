// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file bryson_weights.hpp
 * @brief BrysonWeights, the cost of design::state_feedback and design::mpc written as tolerances (Bryson's
 *        rule)
 */

#include "damp/backend.hpp"
#include "damp/design/detail/config.hpp"
#include "damp/design/lqr_cost.hpp"
#include "damp/design/options.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"

namespace damp::design {

namespace detail {

/** @brief The member of a BrysonWeights' tolerance list that the braces leave out. */
struct NoTolerances {};

/** @brief A tolerance list of a BrysonWeights as a member: the N entries of its braces, or NoTolerances for a list left out. */
template<size_t N, typename T>
using Tolerances = damp::conditional_t<(N > 0), T[(N > 0) ? N : 1], NoTolerances>;

} // namespace detail

/**
 * @struct BrysonWeights
 * @brief Weights the cost of an LQ gain or an MPC by the largest acceptable value of each signal, by
 *        Bryson's rule.
 *
 * Each weight is one over its tolerance squared. The code then reads "2 cm, 5°, 1.5 N·m" where a cost
 * would read `diag(2500, 4, 123.5)`, and a reviewer can check the tolerances against the requirements. It
 * takes the place of the cost in the design call, and the design is the one of that cost with these
 * weights, bit for bit:
 *
 * @code
 * // An LQ gain: x = [position, angle, speed], u = torque
 * constexpr auto kGain = design::state_feedback(plant, kTs, design::BrysonWeights{.x_max = {0.02, 0.087, 0.5}, .u_max = {1.5}});
 *
 * // An MPC: y = position, u = voltage, its moves at most 50 V/s
 * constexpr auto kPlan = design::mpc<30, 6>(plant, kTs, design::BrysonWeights{.y_max = {0.02}, .u_max = {6.0}, .du_max = {50.0}});
 * @endcode
 *
 * | Field | `design::state_feedback`, an `LQRCost` | `design::mpc`, an `MPCCost` |
 * | --- | --- | --- |
 * | `.x_max` | @f$ Q = \mathrm{diag}(1/x_{max}^2) @f$ | does not compile: weigh an output that reads the state |
 * | `.y_max` | in place of `.x_max`: @f$ Q = C^\top Q_y C @f$, @f$ N = C^\top Q_y D @f$, and @f$ R = R_u + D^\top Q_y D @f$, as MATLAB®'s `lqry` | @f$ Q_y = \mathrm{diag}(1/y_{max}^2) @f$ |
 * | `.u_max` | @f$ R = \mathrm{diag}(1/u_{max}^2) @f$ | @f$ R_u = \mathrm{diag}(1/u_{max}^2) @f$ |
 * | `.du_max` | does not compile: an LQ gain's cost has no moves | @f$ R_{\Delta u} = \mathrm{diag}(1/\Delta u_{max}^2) @f$ |
 *
 * Give `.x_max` or `.y_max`: both, or neither, does not compile. Every signal is weighed by its distance from its
 * target, on both designs. The target of an input is the steady input that holds the reference, or on a regulator 0, or
 * the operating point's u. These are weights, not limits: an `ActuatorLimits` bounds the command.
 *
 * A field left out weighs nothing, and so does a tolerance of +∞ (`damp::numeric_limits<double>::infinity()`):
 * "don't care". Every other tolerance is finite and positive, else the design returns
 * `DesignStatus::bad_weights`. What a design needs of its cost, it needs of these weights:
 *
 * - An input without a weight leaves `R` singular, which a discrete or sampled plant takes (cheap control on that
 *   input) and the gain alone of a continuous plant refuses with `bad_weights`.
 * - A `.y_max` with an `InputDelay` on a plant whose D is not 0 is refused by `design::state_feedback`
 *   (`bad_weights`): y then depends on the delayed input, which its cost on the state and the command cannot weigh.
 * - An MPC's DARE terminal cost, the default, needs a finite `.u_max` or `.du_max` on every input, and without a
 *   `.u_max` the outputs with a finite `.y_max` must see every input at steady state (`bad_weights` otherwise). Its
 *   `Rdu` is 0 without a `.du_max`, not the identity that `MPCCost` defaults to. A `TerminalCost` takes its own
 *   weight on the last step, or these outputs' weights when its `Qy` is left out.
 *
 * The time base is the cost's. On a discrete plant the weights are per step, and `.du_max` is the largest
 * acceptable move per step. On a continuous plant they are the weights of the integral, and `.du_max` is the largest
 * acceptable rate, per second.
 *
 * The counts and the scalar come from the braces, as an `ActuatorLimits`' do: one entry per state or output, and one
 * per input. A count other than the plant's does not compile. The integrators of an `IntegralAction` take their own
 * tolerance, `IntegralAction::integral_max`, and an MPC's soft limits their price in a `SlackWeight`.
 *
 * @see "Applied Optimal Control" (Bryson & Ho, 1975): the weights from the largest acceptable
 *      values
 * @note Compare with MATLAB®'s lqr and lqry, whose documentation gives Bryson's rule for a first Q
 *       and R, and with its `mpc` `ScaleFactor`, which divides each signal by its span before the weights apply.
 * @tparam NX  Number of states weighted by .x_max (0 with .y_max)
 * @tparam NU  Number of inputs weighted by .u_max (0: left out)
 * @tparam T   Scalar type (converted to the plant's scalar)
 * @tparam NY  Number of outputs weighted by .y_max (0 with .x_max)
 * @tparam NDU Number of inputs weighted by .du_max (0: left out)
 */
template<size_t NX = 0, size_t NU = 0, typename T = double, size_t NY = 0, size_t NDU = 0>
struct BrysonWeights {
    // The members the braces deduce the counts from, by name. With a list left out its count is 0, and the
    // specialization below, which has the same members, is the type.
    using option_kind = kind::BrysonWeights; ///< Design spec kind for design::state_feedback and design::mpc
    static constexpr size_t states = NX;     ///< Number of weighted states
    static constexpr size_t inputs = NU;     ///< Number of weighted inputs
    static constexpr size_t outputs = NY;    ///< Number of weighted outputs
    static constexpr size_t moves = NDU;     ///< Number of inputs whose moves are weighted
    using scalar = T;                        ///< Scalar of the tolerances
    static_assert(NX == 0 || NY == 0, "BrysonWeights weighs the states or the outputs: give .x_max or .y_max, not both.");

    T x_max[NX]{};   ///< Largest acceptable distance of each state from its target [units of x]; +∞ for none
    T y_max[NY]{};   ///< Largest acceptable error of each output [units of y]; +∞ for none
    T u_max[NU]{};   ///< Largest acceptable distance of each input from its target, the steady input that holds the reference [units of u]; +∞ for none
    T du_max[NDU]{}; ///< Largest acceptable move of each input: per step [units of u], a rate on a continuous plant [units of u/s]; +∞ for none
};

// One with neither .x_max nor .y_max is refused where a design reads it (bryson_spelled), not here: the
// compiler forms BrysonWeights<> while it deduces the counts of a single list.
/** @brief Weights a cost with one of the lists left out, whose member is empty: every BrysonWeights a design takes. */
template<size_t NX, size_t NU, typename T, size_t NY, size_t NDU>
    requires(NX == 0 || NU == 0 || NY == 0 || NDU == 0)
struct BrysonWeights<NX, NU, T, NY, NDU> {
    using option_kind = kind::BrysonWeights; ///< Design spec kind for design::state_feedback and design::mpc
    static constexpr size_t states = NX;     ///< Number of weighted states
    static constexpr size_t inputs = NU;     ///< Number of weighted inputs
    static constexpr size_t outputs = NY;    ///< Number of weighted outputs
    static constexpr size_t moves = NDU;     ///< Number of inputs whose moves are weighted
    using scalar = T;                        ///< Scalar of the tolerances
    static_assert(NX == 0 || NY == 0, "BrysonWeights weighs the states or the outputs: give .x_max or .y_max, not both.");
    static_assert(damp::is_floating_point_v<T>, "A tolerance is a floating-point number: BrysonWeights{.x_max = {0.02, 0.5}, .u_max = {1.5}}.");

    detail::Tolerances<NX, T>  x_max{};  ///< Largest acceptable distance of each state from its target [units of x]; +∞ for none
    detail::Tolerances<NY, T>  y_max{};  ///< Largest acceptable error of each output [units of y]; +∞ for none
    detail::Tolerances<NU, T>  u_max{};  ///< Largest acceptable distance of each input from its target, the steady input that holds the reference [units of u]; +∞ for none
    detail::Tolerances<NDU, T> du_max{}; ///< Largest acceptable move of each input: per step [units of u], a rate on a continuous plant [units of u/s]; +∞ for none
};

namespace detail {

/** @brief Whether @p S is a BrysonWeights. */
template<typename S>
inline constexpr bool is_bryson = false;

/** @brief A BrysonWeights is. */
template<size_t NX, size_t NU, typename T, size_t NY, size_t NDU>
inline constexpr bool is_bryson<BrysonWeights<NX, NU, T, NY, NDU>> = true;

/** @brief Whether the BrysonWeights @p S weighs the states or the outputs, one of the two. */
template<typename S>
inline constexpr bool bryson_weighs_one = (S::states > 0) != (S::outputs > 0);

/** @brief Whether the BrysonWeights @p S weighs states, which design::mpc's cost does not. */
template<typename S>
inline constexpr bool bryson_weighs_states = S::states > 0;

/** @brief Whether the BrysonWeights @p S weighs moves, which design::state_feedback's cost does not. */
template<typename S>
inline constexpr bool bryson_weighs_moves = S::moves > 0;

/** @brief Whether the BrysonWeights @p S lists a tolerance for each of a plant's @p NU inputs, in each of .u_max and .du_max that it gives. */
template<typename S, size_t NU>
inline constexpr bool bryson_fits_inputs = (S::inputs == 0 || S::inputs == NU) && (S::moves == 0 || S::moves == NU);

/** @brief Whether a design can read the BrysonWeights @p S: on the states or on the outputs, and in a floating-point scalar. A compile error otherwise, here or in its type. */
template<typename S>
consteval bool bryson_spelled() {
    constexpr bool kNone = S::states == 0 && S::outputs == 0;
    static_assert(
        !kNone,
        "BrysonWeights weighs the states or the outputs: give .x_max or .y_max, BrysonWeights{.x_max = {...}, .u_max = {...}}. "
        "design::mpc takes .y_max, +Inf for an output left unweighted."
    );
    return bryson_weighs_one<S> && damp::is_floating_point_v<typename S::scalar>;
}

/** @brief The weight of a tolerance, and whether the tolerance is one a design takes. */
template<typename T>
struct ToleranceWeight {
    T    weight{};     ///< 1/x², 0 for +∞, and 0 for a tolerance refused
    bool valid{false}; ///< The tolerance is finite and positive, or +∞
};

/**
 * @brief The weight of the tolerance @p x by Bryson's rule, 1/x²: 0 for +∞ (don't care), and
 *        refused (0, not valid) for NaN, −∞, a value ≤ 0, or one whose 1/x² is not finite.
 */
template<typename T>
[[nodiscard]] constexpr ToleranceWeight<T> tolerance_weight(T x) {
    if (is_plus_infinity(x)) {
        return {T{0}, true};
    }
    if (!damp::finite_positive(x)) {
        return {};
    }
    const T square = x * x;
    // 1/x² finite: x² not 0 nor below 1/max (no division by 0, no overflow, at compile time either)
    if (!damp::finite_positive(square) || square < (T{1} / damp::numeric_limits<T>::max())) {
        return {};
    }
    return {T{1} / square, true};
}

/** @brief The weights of the tolerances @p tol as a diagonal Matrix, and whether every tolerance is valid. */
template<size_t N, typename T>
[[nodiscard]] constexpr bool tolerance_weights(const T (&tol)[N], Matrix<N, N, T>& out) {
    bool valid = true;
    for (size_t i = 0; i < N; ++i) {
        const auto w = tolerance_weight(tol[i]);
        out(i, i) = w.weight;
        valid = valid && w.valid;
    }
    return valid;
}

/** @brief The weights of a list left out: none, @p out as it is, zero. */
template<size_t N, typename T>
[[nodiscard]] constexpr bool tolerance_weights(NoTolerances /*left out*/, Matrix<N, N, T>& /*out*/) {
    return true;
}

/** @brief An IntegralAction's tolerance on N integrators: a ColVec of N floating-point entries, or a floating-point scalar for N = 1. */
template<typename V, size_t N>
concept IntegralTolerance = (MatrixLikeOf<V, N, 1> && damp::is_floating_point_v<typename V::value_type>) || (N == 1 && damp::is_floating_point_v<V>);

/**
 * @brief An IntegralAction's cost on its N integrators in `T`: its .Q (@p weight), or the weights of
 *        its .integral_max (@p tolerance) where .Q is left out, formed in the tolerance's scalar and
 *        converted as a .Q is. A tolerance refused weighs 0, which the design refuses as an
 *        unweighted integrator (DesignStatus::bad_weights).
 */
template<size_t N, typename T, typename TQ, typename TE>
constexpr Matrix<N, N, T> integral_weight(const TQ& weight, const TE& tolerance) {
    if constexpr (is_unset<TQ> && !is_unset<TE>) {
        Matrix<N, N, T> out{};
        for (size_t i = 0; i < N; ++i) {
            if constexpr (MatrixLike<TE>) {
                out(i, i) = static_cast<T>(tolerance_weight(tolerance(i, 0)).weight);
            } else {
                out(i, i) = static_cast<T>(tolerance_weight(tolerance).weight);
            }
        }
        return out;
    } else {
        static_cast<void>(tolerance);
        return square_matrix<N, T>(weight, Matrix<N, N, T>{});
    }
}

/** @brief The cost BrysonWeights stands for, in the plant's scalar `T`, and whether every tolerance is valid. */
template<size_t NX, size_t NU, typename T>
struct BrysonCost {
    LQRCost<NX, NU, T> cost{};       ///< The LQ cost: an invalid tolerance's weight is 0
    bool               valid{false}; ///< Every tolerance is finite and positive, or +∞
};

/**
 * @brief The LQRCost of @p spec on a plant with output map @p C and feedthrough @p D, in its scalar
 *        `T`: on the states, the LQRCost{.Q, .R} of the weights in the spec's scalar, converted as
 *        an LQRCost is; on the outputs, output_weighted_cost, matlab::lqry's map.
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t SX, size_t SU, typename U, size_t SY>
[[nodiscard]] constexpr BrysonCost<NX, NU, T> bryson_cost(const BrysonWeights<SX, SU, U, SY>& spec, const Matrix<NY, NX, T>& C, const Matrix<NY, NU, T>& D) {
    Matrix<NU, NU, U> R{};
    bool              valid = tolerance_weights(spec.u_max, R);
    if constexpr (SY == 0) {
        static_cast<void>(C);
        static_cast<void>(D);
        Matrix<NX, NX, U> Q{};
        valid = tolerance_weights(spec.x_max, Q) && valid;
        return {damp::as<T>(LQRCost<NX, NU, U>{.Q = Q, .R = R}), valid};
    } else {
        Matrix<NY, NY, U> Qy{};
        valid = tolerance_weights(spec.y_max, Qy) && valid;
        return {output_weighted_cost(C, D, damp::as<T>(Qy), damp::as<T>(R)), valid};
    }
}

} // namespace detail

} // namespace damp::design
