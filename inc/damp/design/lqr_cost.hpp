// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file lqr_cost.hpp
 * @brief LQRCost, the quadratic cost of an LQ design: design::state_feedback's spec, and the cost
 *        design::discretize_lqr_cost takes and returns
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/detail/convert.hpp"
#include "damp/matrix/matrix.hpp"

namespace damp::design {

/**
 * @struct LQRCost
 * @brief Weights the states, the inputs, and their cross term in an LQ cost: ∫ (xᵀQx + uᵀRu + 2xᵀNu)
 *        dt, or its sum per step on a discrete plant.
 *
 * `Q` weights the plant states `x`, `R` the inputs `u`, and `N` the cross term `2xᵀNu`, in the
 * plant's own time domain. On a continuous plant they are the weights of the integral, which a
 * design at `Ts` discretizes exactly. On a discrete plant they are weights per step.
 *
 * @code
 * // A mass on a spring: x = [position, speed], u = force [N]
 * constexpr double kTs = 0.01; // [s]
 * constexpr StateSpace plant{
 *     .A = Matrix{{0.0, 1.0}, {-1.0, -0.5}},
 *     .B = Matrix{{0.0}, {1.0}},
 *     .C = Matrix{{1.0, 0.0}},
 * };
 * // 10 on the position, 1 on the speed, 0.1 on the force: the weights of the integral of the cost
 * constexpr auto cost = design::LQRCost{.Q = diag(10.0, 1.0), .R = 0.1};
 * static constexpr auto kRes = design::state_feedback(plant, kTs, cost); // the sampled-data LQR at kTs
 * static constinit Law<kRes, float> law;                                  // each tick: u = law.step(x);
 * @endcode
 *
 * The sizes are deduced from the fields: `LQRCost{.Q = diag(1.0, 0.1), .R = 0.5}` is an
 * `LQRCost<2, 1>`. A scalar weights one input (`.R = 0.5`, or `.R = {0.5}`) or one state
 * (`.Q = 1.0`). `Q` gives the scalar type, `double` for an integer, and the design converts it to
 * the plant's. A cost of another size than the plant's does not compile.
 *
 * The deduction guides read the fields in order, not by name, and tell them apart by their shapes.
 * A lone weight, `Q` or `R`, is square either way, so it sizes both: `LQRCost{.R = diag(1.0, 2.0)}`
 * is an `LQRCost<2, 2>` with `Q` zero, a cost for a plant with as many states as inputs. On any
 * other plant give both weights, or name the type: `LQRCost<3, 2>{.R = diag(1.0, 2.0)}`. `Q` alone
 * leaves `R` zero: cheap control on a discrete or sampled plant, and refused on a continuous one's
 * gain.
 *
 * `R` is positive semidefinite. A singular one is the gain's only on a discrete or sampled plant,
 * where `R + BᵀSB` is what the gain divides by; the gain alone of a continuous plant divides by `R`
 * and needs it positive definite. An `R` that is indefinite, or not finite, is refused with
 * `DesignStatus::bad_weights`. The
 * integrators' cost is not here but in `IntegralAction{.Q, …}`, and the command's limits are in
 * `ActuatorLimits`, both among the design's options. `design::discretize_lqr_cost(plant, kTs, cost)`
 * returns the discrete cost of a continuous one, an `LQRCost` in its result's `cost`.
 */
template<size_t NX, size_t NU = 1, typename T = double>
struct LQRCost {
    using option_kind = kind::GainSpec;  ///< Design spec kind for design::state_feedback
    static constexpr size_t states = NX; ///< Number of weighted states (rows of Q)
    static constexpr size_t inputs = NU; ///< Number of weighted inputs (rows of R)
    Matrix<NX, NX, T>       Q{};         ///< State cost weight on x (NX × NX, positive semidefinite; default 0)
    Matrix<NU, NU, T>       R{};         ///< Input cost weight on u (NU × NU, positive semidefinite; positive definite for a continuous plant's gain; default 0)
    Matrix<NX, NU, T>       N{};         ///< Weight on the cross term 2xᵀNu (NX × NU; default 0)

    /** @brief The cost in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr LQRCost<NX, NU, U> as() const {
        return detail::convert<T, U>(*this);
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

namespace detail {

/** @brief Whether @p S is an LQRCost. */
template<typename S>
inline constexpr bool is_lq_cost = false;

/** @brief An LQRCost is. */
template<size_t NX, size_t NU, typename T>
inline constexpr bool is_lq_cost<LQRCost<NX, NU, T>> = true;

/**
 * @brief An LQRCost sized to the plant: NX states and NU inputs. A compile error otherwise, the
 *        sizes its template arguments.
 */
template<size_t kStatesExpected, size_t kInputsExpected, size_t kStatesGiven, size_t kInputsGiven>
consteval bool lq_cost_size() {
    static_assert(
        kStatesExpected == kStatesGiven && kInputsExpected == kInputsGiven,
        "LQRCost is sized to the plant (the comparison: its states and inputs == the cost's): .Q NX x NX, .R NU x NU, .N NX x NU. "
        "A field left out takes its size from the others; a lone .Q or .R, which the deduction guides cannot tell apart, sizes both (NX = NU): "
        "give both, or name the type, LQRCost<NX, NU>{...}."
    );
    return kStatesExpected == kStatesGiven && kInputsExpected == kInputsGiven;
}

/**
 * @brief The LQRCost of the output weight @p Qy and the input weight @p R on y = C·x + D·u, as
 *        MATLAB®'s lqry forms it: Q = Cᵀ·Qy·C, N = Cᵀ·Qy·D, and R + Dᵀ·Qy·D (matlab::lqry,
 *        BrysonWeights::y_max).
 */
template<size_t NX, size_t NU, size_t NY, typename T>
[[nodiscard]] constexpr LQRCost<NX, NU, T> output_weighted_cost(const Matrix<NY, NX, T>& C, const Matrix<NY, NU, T>& D, const Matrix<NY, NY, T>& Qy, const Matrix<NU, NU, T>& R) {
    return {C.transpose() * Qy * C, R + (D.transpose() * Qy * D), C.transpose() * Qy * D};
}

} // namespace detail

} // namespace damp::design
