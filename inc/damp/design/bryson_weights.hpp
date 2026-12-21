// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file bryson_weights.hpp
 * @brief BrysonWeights, design::state_feedback's LQ cost written as tolerances (Bryson's rule)
 */

#include "damp/backend.hpp"
#include "damp/design/detail/config.hpp"
#include "damp/design/lqr_cost.hpp"
#include "damp/design/options.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"

namespace damp::design {

/**
 * @struct BrysonWeights
 * @brief Weights an LQ cost by the largest acceptable value of each state or output and of each
 *        input, by Bryson's rule.
 *
 * Each weight is one over its tolerance squared: `.x_max` gives @f$ Q = \mathrm{diag}(1/x_{max}^2) @f$
 * and `.u_max` gives @f$ R = \mathrm{diag}(1/u_{max}^2) @f$. The code then reads "2 cm, 5°, 1.5 N·m"
 * where an `LQRCost` would read `Q = diag(2500, 4, 123.5)`, and a reviewer can check the tolerances
 * against the requirements:
 * `state_feedback(plant, kTs, BrysonWeights{.x_max = {0.02, 0.087, 0.5}, .u_max = {1.5}})`.
 *
 * `.y_max` weighs the outputs `y = C·x + D·u` in place of the states, as MATLAB®'s `lqry` does:
 * @f$ Q = C^\top Q_y C @f$, @f$ N = C^\top Q_y D @f$, and @f$ R = R_u + D^\top Q_y D @f$ with
 * @f$ Q_y = \mathrm{diag}(1/y_{max}^2) @f$. Give `.x_max` or `.y_max`: both, or neither, does not
 * compile.
 *
 * A tolerance of +∞ (`damp::numeric_limits<double>::infinity()`) means "don't care": its weight is
 * 0. Every other one must be finite and positive, else the design returns
 * `DesignStatus::bad_weights`. So does a `.y_max` with an `InputDelay` on a plant whose D is not 0: y then
 * depends on the delayed input, which this cost on the state and the command cannot weigh. An input at +∞ leaves `R` singular, which a discrete or sampled
 * plant takes (cheap control on that input) and the gain alone of a continuous plant refuses with
 * `DesignStatus::bad_weights`. The design is the one of the `LQRCost` with those weights, bit for bit: the same
 * gain, the same poles, and the same runtime. It means the same on a continuous plant, its weights
 * those of the integral, as on a discrete one, per step.
 *
 * The counts and the scalar come from the braces, as an `ActuatorLimits`' do: one entry per state
 * (or output) and one per input. A count other than the plant's does not compile. The integrators
 * of an `IntegralAction` take their own tolerance, `IntegralAction::integral_max`.
 *
 * @see "Applied Optimal Control" (Bryson & Ho, 1975): the weights from the largest acceptable
 *      values
 * @note Compare with MATLAB®'s lqr and lqry, whose documentation gives Bryson's rule for a first Q
 *       and R.
 * @tparam NX Number of states weighted by .x_max (0 with .y_max)
 * @tparam NU Number of inputs
 * @tparam T  Scalar type (converted to the plant's scalar)
 * @tparam NY Number of outputs weighted by .y_max (0 with .x_max)
 */
template<size_t NX = 0, size_t NU = 1, typename T = double, size_t NY = 0>
struct BrysonWeights {
    using option_kind = kind::GainSpec;   ///< Design spec kind for design::state_feedback
    static constexpr size_t states = NX;  ///< Number of weighted states
    static constexpr size_t inputs = NU;  ///< Number of weighted inputs
    static constexpr size_t outputs = NY; ///< Number of weighted outputs
    static_assert(NX == 0 || NY == 0, "BrysonWeights weighs the states or the outputs: give .x_max or .y_max, not both.");

    T x_max[NX]{}; ///< Largest acceptable value of each state [units of x]; +∞ for none
    T y_max[NY]{}; ///< Largest acceptable value of each output [units of y]; +∞ for none
    T u_max[NU]{}; ///< Largest acceptable value of each input [units of u]; +∞ for none
};

/** @brief BrysonWeights on the states: .x_max and .u_max. */
template<size_t NX, size_t NU, typename T>
struct BrysonWeights<NX, NU, T, 0> {
    using option_kind = kind::GainSpec;  ///< Design spec kind for design::state_feedback
    static constexpr size_t states = NX; ///< Number of weighted states
    static constexpr size_t inputs = NU; ///< Number of weighted inputs
    static constexpr size_t outputs = 0; ///< Number of weighted outputs: none, the states are
    static_assert(damp::is_floating_point_v<T>, "A tolerance is a floating-point number: BrysonWeights{.x_max = {0.02, 0.5}, .u_max = {1.5}}.");

    T x_max[NX]{}; ///< Largest acceptable value of each state [units of x]; +∞ (damp::numeric_limits<T>::infinity()) for none
    T u_max[NU]{}; ///< Largest acceptable value of each input [units of u]; +∞ for none
};

/** @brief BrysonWeights on the outputs: .y_max and .u_max. */
template<size_t NU, typename T, size_t NY>
struct BrysonWeights<0, NU, T, NY> {
    using option_kind = kind::GainSpec;   ///< Design spec kind for design::state_feedback
    static constexpr size_t states = 0;   ///< Number of weighted states: none, the outputs are
    static constexpr size_t inputs = NU;  ///< Number of weighted inputs
    static constexpr size_t outputs = NY; ///< Number of weighted outputs
    static_assert(damp::is_floating_point_v<T>, "A tolerance is a floating-point number: BrysonWeights{.y_max = {0.02}, .u_max = {1.5}}.");

    T y_max[NY]{}; ///< Largest acceptable value of each output [units of y]; +∞ for none
    T u_max[NU]{}; ///< Largest acceptable value of each input [units of u]; +∞ for none
};

/** @brief BrysonWeights with neither .x_max nor .y_max: does not compile. */
template<size_t NU, typename T>
struct BrysonWeights<0, NU, T, 0> {
    using option_kind = kind::GainSpec;  ///< Design spec kind for design::state_feedback
    static constexpr size_t states = 0;  ///< Number of weighted states
    static constexpr size_t inputs = NU; ///< Number of weighted inputs
    static constexpr size_t outputs = 0; ///< Number of weighted outputs
    static_assert(NU == 0, "BrysonWeights weighs the states or the outputs: give .x_max or .y_max, BrysonWeights{.x_max = {...}, .u_max = {...}}.");

    T u_max[NU]{}; ///< Largest acceptable value of each input [units of u]
};

namespace detail {

/** @brief Whether @p S is a BrysonWeights. */
template<typename S>
inline constexpr bool is_bryson = false;

/** @brief A BrysonWeights is. */
template<size_t NX, size_t NU, typename T, size_t NY>
inline constexpr bool is_bryson<BrysonWeights<NX, NU, T, NY>> = true;

/** @brief Whether a BrysonWeights' tolerances are floating-point: its own message refuses others. */
template<typename S>
inline constexpr bool bryson_floating = false;

/** @brief A BrysonWeights' scalar. */
template<size_t NX, size_t NU, typename T, size_t NY>
inline constexpr bool bryson_floating<BrysonWeights<NX, NU, T, NY>> = damp::is_floating_point_v<T>;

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
template<size_t NX, size_t NU, size_t NY, typename T, size_t SX, typename U, size_t SY>
[[nodiscard]] constexpr BrysonCost<NX, NU, T> bryson_cost(const BrysonWeights<SX, NU, U, SY>& spec, const Matrix<NY, NX, T>& C, const Matrix<NY, NU, T>& D) {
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
