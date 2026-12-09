// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file lqr_cost.hpp
 * @brief LQRCost, the quadratic cost of an LQ design: design::state_feedback's spec, and what
 *        design::discretize_lqr_cost returns
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/matrix/matrix.hpp"

namespace damp::design {

/**
 * @struct LQRCost
 * @brief The quadratic cost of an LQ design (design::state_feedback's spec): what to penalize and
 *        how much, ∫ xᵀQx + uᵀRu + 2xᵀNu
 *
 * Q, R and N weigh the states, the inputs and their cross term in the plant's own time domain: a
 * cost integral on a continuous plant (with a Ts argument it is discretized exactly), per step on
 * a discrete one. The cost takes its sizes from its fields: `LQRCost{.Q = diag(1.0, 0.1), .R = 0.5}`
 * is LQRCost<2, 1>, a scalar one input's weight (or one state's, `.Q = 1.0`; braced, `.R = {0.5}`,
 * the same). Q gives the scalar, double for an integer; the design converts it to the plant's. A
 * cost of another size than the plant's does not compile.
 *
 * Its deduction guides read the fields in order, not by name, and tell them apart by their shapes.
 * A lone weight, Q or R, is square either way, so it sizes both: `LQRCost{.R = diag(1.0, 2.0)}` is
 * LQRCost<2, 2>, Q zero, a cost for a plant with as many states as inputs. On any other plant give
 * both, or name the type, `LQRCost<3, 2>{.R = diag(1.0, 2.0)}`. Q alone leaves R zero, which no
 * design takes.
 *
 * Integral action brings its own cost: IntegralAction{.Q, …} among the options. The limits the law
 * runs within are not the cost's: InputLimits among the options.
 *
 * | Field | Penalizes | Size |
 * | --- | --- | --- |
 * | Q | the plant states x | NX × NX, positive semidefinite |
 * | R | the inputs u | NU × NU, positive definite |
 * | N | the cross term 2xᵀNu (default zero) | NX × NU |
 *
 * An R that is not positive definite is refused with DesignStatus::bad_weights.
 * design::discretize_lqr_cost returns the discrete cost of a continuous one as an LQRCost.
 */
template<size_t NX, size_t NU = 1, typename T = double>
struct LQRCost {
    using option_kind = kind::GainSpec;  ///< Its kind: design::state_feedback's spec
    static constexpr size_t states = NX; ///< The states it weighs: the rows of Q
    static constexpr size_t inputs = NU; ///< The inputs it weighs: the rows of R
    Matrix<NX, NX, T>       Q{};         ///< On the plant states x (positive semidefinite)
    Matrix<NU, NU, T>       R{};         ///< On the inputs u (positive definite)
    Matrix<NX, NU, T>       N{};         ///< Cross term between x and u (default zero)

    /** @brief The cost in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr LQRCost<NX, NU, U> as() const {
        return LQRCost<NX, NU, U>{.Q = Q.template as<U>(), .R = R.template as<U>(), .N = N.template as<U>()};
    }
};

// Sizes from the fields, as KalmanNoise's: a Matrix gives its size, a scalar is 1 × 1, and a field
// in braces gives none (`.R = {0.5}` and `.R = {{0.5}}` are one input, the struct's NU = 1). Q gives
// the scalar, double for an integer, and R and N take it (type_identity_t). A guide reads the
// fields in order, not by name, so the guides on two matrices tell R from N by their shapes: a
// square one is R, one with Q's rows N (R left out), one with R's columns N (Q left out). A lone
// square weight could be Q or R, so it sizes both: NX = NU, and the field named takes it.

/** @brief LQRCost{.Q = Q} or LQRCost{.R = R} alone: the guide cannot tell which, so N × N sizes both, NX = NU = N. */
template<size_t N, typename T>
LQRCost(Matrix<N, N, T>) -> LQRCost<N, N, T>;
/** @brief LQRCost{.Q = q} or LQRCost{.R = r} alone, a scalar: one state and one input. */
template<typename Q>
    requires damp::is_arithmetic_v<Q>
LQRCost(Q) -> LQRCost<1, 1, detail::literal_scalar_t<Q>>;
/** @brief LQRCost{.N = N} alone, N not square: NX and NU from N. */
template<size_t NX, size_t NU, typename T>
    requires(NX != NU)
LQRCost(Matrix<NX, NU, T>) -> LQRCost<NX, NU, T>;
/** @brief LQRCost{.Q = Q, .R = R}: NX from Q, NU from R. */
template<size_t NX, typename T, size_t NU = 1>
LQRCost(Matrix<NX, NX, T>, Matrix<NU, NU, damp::type_identity_t<T>>) -> LQRCost<NX, NU, T>;
/** @brief LQRCost{.Q = Q, .R = r}: one input's weight, a scalar. */
template<size_t NX, typename T>
LQRCost(Matrix<NX, NX, T>, damp::type_identity_t<T>) -> LQRCost<NX, 1, T>;
/** @brief LQRCost{.Q = q, .R = R}: one state's weight, a scalar. */
template<typename Q, size_t NU = 1>
    requires damp::is_arithmetic_v<Q>
LQRCost(Q, Matrix<NU, NU, detail::literal_scalar_t<Q>>) -> LQRCost<1, NU, detail::literal_scalar_t<Q>>;
/** @brief LQRCost{.Q = q, .R = r}: one state, one input. */
template<typename Q>
    requires damp::is_arithmetic_v<Q>
LQRCost(Q, detail::literal_scalar_t<Q>) -> LQRCost<1, 1, detail::literal_scalar_t<Q>>;
/** @brief LQRCost{.Q = Q, .N = N}, R left out: N has Q's rows and is not square. */
template<size_t NX, typename T, size_t NU>
    requires(NX != NU)
LQRCost(Matrix<NX, NX, T>, Matrix<NX, NU, damp::type_identity_t<T>>) -> LQRCost<NX, NU, T>;
/** @brief LQRCost{.Q = Q, .N = {{…}}}, R left out: N's rows are Q's, its columns NU. */
template<size_t NX, typename T, size_t NU>
    requires(NX != NU)
LQRCost(Matrix<NX, NX, T>, const damp::type_identity_t<T> (&)[NX][NU]) -> LQRCost<NX, NU, T>;
/** @brief LQRCost{.R = R, .N = N}, Q left out: N has R's columns and is not square. */
template<size_t NX, size_t NU, typename T>
    requires(NX != NU)
LQRCost(Matrix<NU, NU, T>, Matrix<NX, NU, damp::type_identity_t<T>>) -> LQRCost<NX, NU, T>;
/** @brief LQRCost{.Q = Q, .R = R, .N = N}. */
template<size_t NX, typename T, size_t NU = 1>
LQRCost(Matrix<NX, NX, T>, Matrix<NU, NU, damp::type_identity_t<T>>, Matrix<NX, NU, damp::type_identity_t<T>>) -> LQRCost<NX, NU, T>;
/** @brief LQRCost{.Q = Q, .R = r, .N = N}: one input's weight, a scalar. */
template<size_t NX, typename T>
LQRCost(Matrix<NX, NX, T>, damp::type_identity_t<T>, damp::type_identity_t<Matrix<NX, 1, T>>) -> LQRCost<NX, 1, T>;
/** @brief LQRCost{.Q = q, .R = R, .N = N}: one state's weight, a scalar. */
template<typename Q, size_t NU = 1>
    requires damp::is_arithmetic_v<Q>
LQRCost(Q, Matrix<NU, NU, detail::literal_scalar_t<Q>>, Matrix<1, NU, detail::literal_scalar_t<Q>>) -> LQRCost<1, NU, detail::literal_scalar_t<Q>>;
/** @brief LQRCost{.Q = q, .R = r, .N = n}: one state, one input, scalars. */
template<typename Q>
    requires damp::is_arithmetic_v<Q>
LQRCost(Q, detail::literal_scalar_t<Q>, damp::type_identity_t<Matrix<1, 1, detail::literal_scalar_t<Q>>>) -> LQRCost<1, 1, detail::literal_scalar_t<Q>>;

} // namespace damp::design
