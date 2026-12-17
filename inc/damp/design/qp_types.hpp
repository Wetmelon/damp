// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/design/qp.hpp"

/**
 * @file qp_types.hpp
 * @brief What a QP is given in and answered with: its two-sided rows, its unbounded sentinel, its
 *        status and its results, shared by the one-shot solves (design/qp.hpp), the solvers a tick
 *        runs on (controllers/qp_solvers.hpp) and the designs that write a QP (design::mpc,
 *        design::mhe)
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/design/state_limits.hpp"
#include "damp/detail/convert.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {

namespace detail {

/**
 * @brief The bounds of a QP's rows in scalar U, entry by entry as Bounds::as converts an end
 *        (bound_as): an unbounded sentinel, or a finite entry past a narrower U's range, becomes
 *        U's sentinel instead of a cast that overflows, and a NaN or ±Inf entry stays one, for the
 *        solve to refuse (QPStatus::NonFinite).
 */
template<typename U, size_t N, typename T>
[[nodiscard]] constexpr ColVec<N, U> convert_bounds(const ColVec<N, T>& v) {
    ColVec<N, U> out{};
    for (size_t i = 0; i < N; ++i) {
        out(i) = bound_as<U>(v(i));
    }
    return out;
}

/** @brief Divide a bound by a scale factor, leaving unbounded sentinels untouched. */
template<typename T>
[[nodiscard]] constexpr T scaled_bound(T bound, T scale) {
    constexpr T thresh = damp::numeric_limits<T>::max() / T{4};
    if (bound >= thresh || bound <= -thresh) {
        return bound;
    }
    return bound / scale;
}

} // namespace detail

namespace design {

/**
 * @brief Termination status of a QP solve, or Refused for a tick a runtime could not solve on
 */
enum class QPStatus : uint8_t {
    Success,             ///< KKT point found: primal feasible, dual feasible, complementary
    MaxIterations,       ///< Iteration budget exhausted — x is NOT guaranteed primal feasible (dual method)
    Infeasible,          ///< Constraints admit no solution
    Degenerate,          ///< Active-set normals became numerically dependent
    NotPositiveDefinite, ///< H failed its Cholesky factorization
    Unbounded,           ///< (ADMM) The objective decreases without bound on the feasible set: H d = 0, A d ≤ 0, fᵀd < 0
    NonFinite,           ///< The data or an iterate holds a NaN or an infinity: no solution is reported (x, λ and the objective zero)
    Refused,             ///< No solve: a tick handed to an MHE or MPC that is not valid() (no solver returns it)
};

/**
 * @brief Sentinel bound treated as "no constraint" on that row
 *
 * Any row with @f$ b_i \ge @f$ unbounded_bound()/4 is skipped entirely, so
 * the arithmetic @f$ n_i^\top x - b_i @f$ is never evaluated on sentinel rows
 * (finite-math safe). +Inf is not one: a solver refuses a NaN or ±Inf bound (NonFinite).
 */
template<typename T>
[[nodiscard]] constexpr T unbounded_bound() {
    return damp::numeric_limits<T>::max();
}

/**
 * @struct QPResult
 * @brief Result of a dense QP solve
 *
 * Contains the minimizer x, the Lagrange multipliers of the inequality
 * constraints, the objective value, and the iteration count actually used.
 * Use .as<float>() to convert for embedded deployment.
 *
 * @note Compare with MATLAB®'s [x, fval, exitflag, ~, lambda] = quadprog(...) outputs.
 */
template<size_t NV, size_t NI, typename T = double>
struct [[nodiscard]] QPResult {
    ColVec<NV, T> x{};                             ///< Minimizer
    ColVec<NI, T> lambda{};                        ///< Multipliers: λᵢ ≥ 0, λᵢ·(Ax − b)ᵢ = 0
    T             objective{};                     ///< ½xᵀHx + fᵀx at x
    size_t        iterations{0};                   ///< Active-set changes performed
    QPStatus      status{QPStatus::MaxIterations}; ///< Termination status
    bool          success{false};                  ///< true iff status == Success

    template<typename U>
    [[nodiscard]] constexpr QPResult<NV, NI, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @struct ActiveSetResult
 * @brief Result of an active-set QP solve that hands back its active set, not a multiplier per row
 *
 * The minimizer, the objective, the iterations and the status, as QPResult has them, and the
 * active sides with their multipliers: at most KMAX of them, no more than NV, where QPResult holds NI
 * multipliers, zero but for these. A runtime that reads x and the status pays for neither the
 * zero-fill nor the scan of the NI multipliers (WarmStartActiveSetSolver::solve_active_set); dense()
 * forms the QPResult. A NonFinite result holds no solution: x, the objective and the active set
 * empty. On two-sided rows (TwoSidedRows) side i is the upper side of row i and NI + i its lower one.
 *
 * @tparam KMAX The active set's room: at most NV
 */
template<size_t NV, size_t KMAX, typename T = double>
struct [[nodiscard]] ActiveSetResult {
    ColVec<NV, T>             x{};                             ///< Minimizer
    T                         objective{};                     ///< ½xᵀHx + fᵀx at x
    size_t                    iterations{0};                   ///< Active-set changes performed
    QPStatus                  status{QPStatus::MaxIterations}; ///< Termination status
    bool                      success{false};                  ///< true iff status == Success
    size_t                    active{0};                       ///< Rows in the active set, ≤ KMAX
    damp::array<size_t, KMAX> rows{};                          ///< Their indices, the first `active` entries
    damp::array<T, KMAX>      lambda{};                        ///< Their multipliers, λ ≥ 0

    /** @brief The same solve with a multiplier per row, zero off the active set: QPResult<NV, NI, T>; on two-sided rows, dense<2 * NI>() has one per side. */
    template<size_t NI>
    [[nodiscard]] constexpr QPResult<NV, NI, T> dense() const {
        QPResult<NV, NI, T> out{};
        out.x = x;
        out.objective = objective;
        out.iterations = iterations;
        out.status = status;
        out.success = success;
        for (size_t a = 0; a < active && a < KMAX; ++a) {
            if (rows[a] < NI) {
                out.lambda(rows[a]) = lambda[a];
            }
        }
        return out;
    }
};

/**
 * @struct TwoSidedRows
 * @brief The constraint rows of a QP with two-sided limits, l ≤ A·z ≤ u, each side with its own
 *        softness on the last variable
 *
 * Row i stands for its two sides,
 * @f[
 *   a_i^\top z \le u_i, \qquad -\sum_{c < N_V - 1} a_{ic} z_c + v_i\, z_{N_V-1} \le -l_i ,
 * @f]
 * the lower side the upper's negation, its coefficient on the last variable moved by lower_offset,
 * vᵢ = lower_offset(i) − A(i, last). Left out, lower_offset is 0, the plain row l ≤ aᵢᵀz ≤ u. With the
 * last variable a slack ε, A(i, last) = −V⁺ and lower_offset(i) = −(V⁺ + V⁻) give
 * lᵢ − V⁻ε ≤ aᵢᵀz ≤ uᵢ + V⁺ε. The bounds come apart from it, a Bounds whose ends at ∓max() leave a
 * side out.
 * design::mpc and design::mhe write their limits so, one row per limit, and
 * WarmStartActiveSetSolver solves on it as it is.
 *
 * one_sided() and one_sided_bounds() write the same constraints as rows aᵀz ≤ b, the upper sides
 * then the lower ones: the call shape of the other solver policies.
 */
template<size_t NV, size_t NI, typename T = double>
struct TwoSidedRows {
    Matrix<NI, NV, T> A{};            ///< The rows, as the upper sides read them
    ColVec<NI, T>     lower_offset{}; ///< What the lower sides' coefficients on the last variable have over −A(i, last): 0 for a plain row

    /** @brief The lower side of row @p i on the last variable: lower_offset(i) − A(i, last). */
    [[nodiscard]] constexpr T lower_last(size_t i) const { return lower_offset(i) - A(i, NV - 1); }

    /** @brief The rows in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr TwoSidedRows<NV, NI, U> as() const {
        return detail::convert<T, U>(*this);
    }

    /** @brief Both sides as rows aᵀz ≤ b: row i the upper side of row i, row NI + i its lower side. */
    [[nodiscard]] constexpr Matrix<2 * NI, NV, T> one_sided() const {
        Matrix<2 * NI, NV, T> out{};
        for (size_t i = 0; i < NI; ++i) {
            for (size_t c = 0; c < NV; ++c) {
                out(i, c) = A(i, c);
                out(NI + i, c) = (c + 1 < NV) ? -A(i, c) : lower_last(i);
            }
        }
        return out;
    }

    /** @brief @p b as the bounds of one_sided()'s rows, [u; −l], an unbounded end unbounded. */
    [[nodiscard]] static constexpr ColVec<2 * NI, T> one_sided_bounds(const Bounds<NI, T>& b) {
        ColVec<2 * NI, T> out{};
        for (size_t i = 0; i < NI; ++i) {
            out(i) = b.upper(i);
            out(NI + i) = -b.lower(i);
        }
        return out;
    }
};

/**
 * @struct QPIterations
 * @brief Caps the number of QP solver iterations per tick.
 *
 * `QPIterations{40}` limits each tick's QP solve to 40 iterations (changes of the active set, with
 * the default solver), which bounds the tick's worst-case time. Left out, the budget is the
 * design's own default.
 *
 * A solve that runs out of iterations reports `QPStatus::MaxIterations` through `last_qp_status()`.
 * An MPC then applies that solve's first move, clamped into the input limits, when its output and
 * state limits are all soft. With a hard one, or an `InvariantSet`, it applies the move only when
 * the plan is feasible, and otherwise holds its input. An MHE takes the estimate the solve reached,
 * clamped into its hard limits.
 *
 * A budget of 0 is refused with `DesignStatus::invalid_parameter`.
 */
struct QPIterations {
    using option_kind = kind::QPIterations; ///< Design option kind
    size_t budget{0};                       ///< Maximum QP solver iterations per tick (≥ 1; default 0 is refused)
};

/**
 * @brief The QP's bound rows under the designs' own detail: design::mpc and design::mhe write
 *        them as their runtimes' set_limits do, and convert them as ActionGovernor::as does.
 */
namespace detail {

using ::damp::detail::convert_bounds;
using ::damp::detail::scaled_bound;
using ::damp::detail::unfilled;

/** @brief A ColVec with every entry set to value (bound-vector construction helper) */
template<size_t N, typename T>
[[nodiscard]] constexpr ColVec<N, T> filled_vector(T value) {
    ColVec<N, T> out{};
    for (size_t i = 0; i < N; ++i) {
        out(i) = value;
    }
    return out;
}

/** @brief Scale factor from a constraint range: (max − min) when both finite, else 1 (design::mpc's and design::mhe's QP scaling). */
template<typename T>
[[nodiscard]] constexpr T scale_from_range(T lo, T hi) {
    constexpr T thresh = damp::numeric_limits<T>::max() / T{4};
    if (lo <= -thresh || lo >= thresh || hi >= thresh || hi <= -thresh) {
        return T{1};
    }
    const T span = hi - lo;
    return (span > T{0}) ? span : T{1};
}

/** @brief The largest softness of some soft rows as the QP scales them, V/s: 0 when they are all hard, or there is none. */
template<size_t N, typename T>
[[nodiscard]] constexpr T softest_row(const Softness<N, T>& softness, const ColVec<N, T>& scale) {
    T softest{0};
    for (size_t j = 0; j < N; ++j) {
        softest = damp::max(softest, damp::max(softness.lower(j), softness.upper(j)) / scale(j));
    }
    return softest;
}

/**
 * @brief The unit s_ε design::mpc's and design::mhe's QPs hold the slack in, ε = s_ε·ε′: the
 *        reciprocal of the largest softness of a scaled soft row, V/s (@p softest, softest_row()),
 *        so the largest coefficient on ε′ is 1 whatever the signals' units; 1 without a soft row
 *
 * A row whose V/s is far below the largest reaches the slack through a small coefficient, which the
 * active set resolves down to about 10⁻⁴ in single precision (gi_active_set's row test).
 */
template<typename T>
[[nodiscard]] constexpr T slack_scale(T softest) {
    return (softest > T{0}) ? (T{1} / softest) : T{1};
}

} // namespace detail

} // namespace design

} // namespace damp
