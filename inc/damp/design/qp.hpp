// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file qp.hpp
 * @brief Dense convex quadratic programming: Goldfarb–Idnani dual active-set
 *        solver over the library's fixed-size matrices.
 *
 * Solves the strictly convex QP
 * @f[
 *   \min_x \tfrac{1}{2} x^\top H x + f^\top x
 *   \quad \text{s.t.} \quad A x \le b
 * @f]
 * with @f$ H \succ 0 @f$, allocation-free and `constexpr`-capable. This is the
 * shared small dense QP used by constrained MPC and the constraint-enforcement
 * safety filters.
 *
 * Rows of @f$ A x \le b @f$ whose bound is the unbounded sentinel
 * (@f$ b_i \ge \texttt{max}/4 @f$, see unbounded_bound) are ignored, so a
 * fixed constraint block can carry optional limits without rebuilding the
 * matrices (the library builds with -ffinite-math-only; sentinels are
 * `numeric_limits` extremes, never infinity).
 *
 * design::mpc and design::mhe write each of their limits as one two-sided row, l ≤ aᵀz ≤ u
 * (TwoSidedRows), and their default solver, WarmStartActiveSetSolver, solves on it as it is.
 *
 * Every solver here refuses a NaN or ±Inf in its data with QPStatus::NonFinite and reports no
 * solution (x, λ, and the objective zero). A bound @f$ b_i @f$ is tested by its bits before
 * anything compares it with the sentinel: under -ffinite-math-only that comparison may read a
 * NaN as unbounded and drop its row.
 *
 * @note Compare with MATLAB®'s `quadprog(H, f, A, b)`.
 * @see Goldfarb & Idnani, "A numerically stable dual method for solving
 *      strictly convex quadratic programs," Mathematical Programming 27, 1983,
 *      https://doi.org/10.1007/BF02591962
 * @see Nocedal & Wright, "Numerical Optimization," 2nd ed., 2006, §16.5
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/active_set.hpp"
#include "damp/controllers/detail/interior_point.hpp"
#include "damp/controllers/qp_solvers.hpp" // IWYU pragma: export
#include "damp/design/qp_types.hpp"        // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"

namespace damp::design {

/** @brief Branch and bound's rounding, beside the solves it calls. */
namespace detail {

/**
 * @brief constexpr floor for branch-and-bound bounds. A value at or past 1/ε in magnitude is
 *        already an integer and is returned as is, as is a NaN: the long long cast never sees them.
 */
template<typename T>
[[nodiscard]] constexpr T floor_scalar(T v) {
    if (!damp::isfinite(v) || !(damp::abs(v) < T{1} / eps<T>())) {
        return v;
    }
    T fl = static_cast<T>(static_cast<long long>(v));
    if (fl > v) {
        fl -= T{1};
    }
    return fl;
}

/** @brief constexpr round-to-nearest for integrality checks */
template<typename T>
[[nodiscard]] constexpr T round_scalar(T v) {
    return floor_scalar(v + static_cast<T>(0.5));
}

} // namespace detail

/**
 * @brief Solves a quadratic program under inequality constraints.
 *
 * Solves a small, dense quadratic program exactly, to the rounding of its scalar type, by the dual
 * active-set method of Goldfarb and Idnani. The Hessian must be positive definite. It returns a
 * `QPResult`: the minimizer, a multiplier per row, and a `QPStatus` that says how the solve ended.
 *
 * The problem is
 * @f[
 *   \min_x\; \tfrac{1}{2} x^\top H x + f^\top x \quad \text{s.t.} \quad A x \le b,
 * @f]
 * with H symmetric positive definite, so the minimizer is unique. A row whose bound is at or above
 * `design::unbounded_bound()`/4 is skipped, so a fixed set of rows can hold optional limits.
 *
 * It runs in constant expressions and on target, without allocating. Four functions solve this problem:
 *
 * | Solver | Pick it when |
 * | --- | --- |
 * | `design::solve_qp` | by default: it is exact, and an infeasible problem is proved infeasible |
 * | `design::solve_qp_interior_point` | many constraints bind at once, or a solve that runs out of iterations must still come close to feasible |
 * | `design::solve_qp_admm` | H is only positive semidefinite (an LP has H = 0), or a set tolerance is accurate enough |
 * | `design::solve_miqp` | some variables must be integers |
 *
 * Each call starts from the beginning. On a tick, hold a solver object instead, which keeps its factor
 * of H and its last active set: `WarmStartActiveSetSolver::On<NV, NI, T>`. `MPC` and `MHE` hold their
 * own.
 *
 * @code
 * // The example of MATLAB®'s quadprog documentation: the minimum is at x = [2/3, 4/3]
 * constexpr Matrix H{{1.0, -1.0}, {-1.0, 2.0}};
 * constexpr ColVec f{-2.0, -6.0};
 * constexpr Matrix A{{1.0, 1.0}, {-1.0, 2.0}, {2.0, 1.0}};
 * constexpr ColVec b{2.0, 2.0, 3.0};
 * constexpr auto kAnswer = design::solve_qp(H, f, A, b);
 * static_assert(kAnswer.success);
 * @endcode
 *
 * Use `x` only when `success` is true. The method reaches feasibility at the last step, so the `x` of a
 * solve that stopped early may violate the constraints: clamp it or reject it.
 *
 * @note Compare with MATLAB®'s `quadprog(H, f, A, b)` with the `'active-set'` algorithm, and
 *       `mpcActiveSetSolver`.
 *
 * @param H               Hessian (NV × NV, symmetric positive definite).
 * @param f               Linear cost (NV).
 * @param A               Constraint matrix (NI × NV), one constraint aᵢᵀx ≤ bᵢ per row.
 * @param b               Bounds of the rows (NI), finite, or `unbounded_bound()` for a row without one.
 * @param max_iterations  Largest number of changes to the active set (default 10·(NV + NI)).
 * @return Solution (@ref QPResult) holding the minimizer, the multiplier of each row, the cost, the
 *         iterations used, and the `QPStatus`.
 *
 * @par Errors
 * - `QPStatus::MaxIterations`: the budget ran out. `x` is the last point, and may violate the
 *   constraints.
 * - `QPStatus::Infeasible`: no `x` meets every constraint, with a certificate (Farkas).
 * - `QPStatus::Degenerate`: the active constraints are too close to dependent for the scalar type, and
 *   there is no certificate that the problem is infeasible.
 * - `QPStatus::NotPositiveDefinite`: H did not factor.
 * - `QPStatus::NonFinite`: an entry of the data is NaN or ±Inf, or the solve overflowed. `x`, `lambda`
 *,   and `objective` are zero.
 *
 * @par Algorithm
 * The dual active-set method of Goldfarb and Idnani. It starts at the unconstrained minimum
 * @f$ x = -H^{-1} f @f$ and adds violated constraints one at a time, dropping an active one where its
 * multiplier reaches zero. The multipliers stay nonnegative throughout, and `x` is feasible only at
 * the end.
 *
 * A change of the active set costs @f$ O(N_V^2) @f$: triangular solves with the Cholesky factor of H,
 * and an update of the orthogonal factors of the active normals. Those factors resolve a nearly
 * dependent constraint in single precision, where a Cholesky factor of their Gram matrix does not.
 *
 * @see design::unbounded_bound(), WarmStartActiveSetSolver
 * @see "A numerically stable dual method for solving strictly convex quadratic programs"
 *      (Goldfarb & Idnani, 1983), Mathematical Programming 27, https://doi.org/10.1007/BF02591962
 * @see "Numerical Optimization" (Nocedal & Wright, 2006), §16.5
 */
template<size_t NV, size_t NI, typename T = double>
    requires damp::is_floating_point_v<T>
constexpr QPResult<NV, NI, T> solve_qp(
    const Matrix<NV, NV, T>& H,
    const ColVec<NV, T>&     f,
    const Matrix<NI, NV, T>& A,
    const ColVec<NI, T>&     b,
    size_t                   max_iterations = 10 * (NV + NI)
) {
    return detail::cold_active_set(H, f, A, b, max_iterations);
}

/**
 * @brief Solves a quadratic program under inequality and equality constraints.
 *
 * The problem is
 * @f[
 *   \min_x\; \tfrac{1}{2} x^\top H x + f^\top x \quad \text{s.t.} \quad
 *   A x \le b,\quad A_{eq}\, x = b_{eq}.
 * @f]
 * The result has `NI + 2·NE` rows: each equality is written as two inequalities, after the `NI` of
 * `A`. The multiplier of equality `e` is `lambda(NI + e) − lambda(NI + NE + e)`, and may have either
 * sign.
 *
 * @note Compare with MATLAB®'s `quadprog(H, f, A, b, Aeq, beq)`.
 *
 * @param H               Hessian (NV × NV, symmetric positive definite).
 * @param f               Linear cost (NV).
 * @param A               Constraint matrix (NI × NV), one constraint aᵢᵀx ≤ bᵢ per row.
 * @param b               Bounds of the rows (NI), finite, or `unbounded_bound()` for a row without one.
 * @param Aeq             Equality constraint matrix (NE × NV).
 * @param beq             Values of the equalities (NE), finite.
 * @param max_iterations  Largest number of changes to the active set (default 10·(NV + NI + 2·NE)).
 * @return Solution (@ref QPResult) with a multiplier for each of the NI + 2·NE rows.
 *
 * @par Errors
 * - `QPStatus::Infeasible`: also when the equalities contradict one another.
 *
 * @par Algorithm
 * With equalities, each one becomes the pair @f$ a^\top x \le b @f$ and @f$ -a^\top x \le -b @f$, and
 * the same method solves the larger problem. The two cannot both be violated, so at most one of a pair
 * is active, and the multiplier changes sign when the other becomes the active one.
 */
template<size_t NV, size_t NI, size_t NE, typename T = double>
    requires damp::is_floating_point_v<T>
constexpr QPResult<NV, NI + (2 * NE), T> solve_qp(
    const Matrix<NV, NV, T>& H,
    const ColVec<NV, T>&     f,
    const Matrix<NI, NV, T>& A,
    const ColVec<NI, T>&     b,
    const Matrix<NE, NV, T>& Aeq,
    const ColVec<NE, T>&     beq,
    size_t                   max_iterations = 10 * (NV + NI + (2 * NE))
) {
    // ponytail: paired-row encoding, no native equality phase; a dedicated never-drop equality pass would
    // save a few iterations if it ever matters.
    Matrix<NI + (2 * NE), NV, T> A_ext{};
    ColVec<NI + (2 * NE), T>     b_ext{};
    for (size_t i = 0; i < NI; ++i) {
        for (size_t v = 0; v < NV; ++v) {
            A_ext(i, v) = A(i, v);
        }
        b_ext(i) = b(i);
    }
    for (size_t e = 0; e < NE; ++e) {
        for (size_t v = 0; v < NV; ++v) {
            A_ext(NI + e, v) = Aeq(e, v);
            A_ext(NI + NE + e, v) = -Aeq(e, v);
        }
        b_ext(NI + e) = beq(e);
        b_ext(NI + NE + e) = -beq(e);
    }
    return solve_qp(H, f, A_ext, b_ext, max_iterations);
}

/**
 * @brief Solves a convex quadratic program to a set tolerance by ADMM.
 *
 * Solves a convex quadratic program to a set tolerance by ADMM, the operator splitting of OSQP, also
 * where its Hessian is only positive semidefinite. With a zero Hessian it solves a linear program
 * (LP).
 *
 * The problem is
 * @f[
 *   \min_x\; \tfrac{1}{2} x^\top H x + f^\top x \quad \text{s.t.} \quad A x \le b,
 * @f]
 * with H symmetric positive semidefinite. A row whose bound is at or above
 * `design::unbounded_bound()`/4 is skipped.
 *
 * Pick it when H is singular, or when an answer to the tolerance of `settings` is accurate enough.
 * `design::solve_qp` is exact, and is the one to start with: its page compares the four QP solvers. A
 * converged `x` may violate a constraint by up to the tolerance.
 *
 * Each call starts from zero. To solve on a tick, hold an `AdmmSolver<>::On<NV, NI, T>`, which starts
 * from its last solution and keeps its factor, or name the solver to a law:
 * `MPC law{res, AdmmSolver{}}`.
 *
 * @code
 * // An LP: the largest x₀ + x₁ with x₀ + 2·x₁ ≤ 4, x₀ ≤ 3, x₀ ≥ 0 and x₁ ≥ 0, at x = [3, 0.5]
 * constexpr Matrix H{{0.0, 0.0}, {0.0, 0.0}};
 * constexpr ColVec f{-1.0, -1.0};
 * constexpr Matrix A{{1.0, 2.0}, {1.0, 0.0}, {-1.0, 0.0}, {0.0, -1.0}};
 * constexpr ColVec b{4.0, 3.0, 0.0, 0.0};
 * const auto answer = design::solve_qp_admm(H, f, A, b);
 * @endcode
 *
 * @param H               Hessian (NV × NV, symmetric positive semidefinite).
 * @param f               Linear cost (NV).
 * @param A               Constraint matrix (NI × NV), one constraint aᵢᵀx ≤ bᵢ per row.
 * @param b               Bounds of the rows (NI), finite, or `unbounded_bound()` for a row without one.
 * @param max_iterations  Largest number of ADMM iterations (default 4000).
 * @param settings        Penalty, tolerances, and relaxation (default `AdmmSettings{}`, tolerances of √ε).
 * @return Solution (@ref QPResult) holding the minimizer, the multiplier of each row, the cost, the
 *         iterations used, and the `QPStatus`.
 *
 * @par Errors
 * - `QPStatus::MaxIterations`: the budget ran out before the residuals met the tolerance. `x` is the
 *   last iterate, and may violate the constraints.
 * - `QPStatus::Infeasible`: no `x` meets every constraint, with a certificate.
 * - `QPStatus::Unbounded`: the cost decreases without bound on the feasible set, along a direction
 *   where H is singular. `design::solve_qp` and `design::solve_qp_interior_point` report
 *   `NotPositiveDefinite` there.
 * - `QPStatus::NotPositiveDefinite`: @f$ H + \sigma I + \rho A^\top A @f$ did not factor, so H is not
 *   positive semidefinite. Not every indefinite H is caught.
 * - `QPStatus::Refused`: a setting is out of its range (`AdmmSettings`). `x`, `lambda`, and `objective` are
 *   zero.
 * - `QPStatus::NonFinite`: an entry of the data or a setting is NaN or ±Inf, or the iterates
 *   overflowed. `x`, `lambda`, and `objective` are zero.
 *
 * @par Algorithm
 * The operator splitting of OSQP: one factorization of @f$ H + \sigma I + \rho A^\top A @f$, then
 * iterations of a pair of triangular solves and a projection onto the bounds. `AdmmSolver` gives the
 * update of the penalty ρ, the infeasibility certificates, and the cost per iteration.
 *
 * @see AdmmSolver, AdmmSettings, design::solve_qp()
 * @see "OSQP: an operator splitting solver for quadratic programs" (Stellato et al., 2020),
 *      Mathematical Programming Computation 12, https://doi.org/10.1007/s12532-020-00179-2
 */
template<size_t NV, size_t NI, typename T = double>
constexpr QPResult<NV, NI, T> solve_qp_admm(
    const Matrix<NV, NV, T>& H,
    const ColVec<NV, T>&     f,
    const Matrix<NI, NV, T>& A,
    const ColVec<NI, T>&     b,
    size_t                   max_iterations = 4000,
    const AdmmSettings<T>&   settings = {}
) {
    typename AdmmSolver<T>::template On<NV, NI, T> solver{AdmmSolver<T>{settings}};
    return solver(H, f, A, b, max_iterations);
}

/**
 * @brief Solves a quadratic program by an interior-point method.
 *
 * Solves a quadratic program by a primal-dual interior-point method, in about the same number of steps
 * however many constraints bind, typically 10 to 30. The Hessian must be positive definite.
 *
 * The problem is the one `design::solve_qp` solves,
 * @f[
 *   \min_x\; \tfrac{1}{2} x^\top H x + f^\top x \quad \text{s.t.} \quad A x \le b.
 * @f]
 * A row whose bound is at or above `design::unbounded_bound()`/4 is skipped.
 *
 * Pick it when many constraints bind at once, where an active-set method takes a step for each, or
 * when a solve that runs out of iterations must still come close to feasible. `design::solve_qp` is
 * otherwise the one to start with: it is exact, and its page compares the four QP solvers. To run this
 * one on a tick, name it to a law: `MPC law{res, InteriorPointSolver{}}`.
 *
 * @code
 * constexpr Matrix H{{1.0, -1.0}, {-1.0, 2.0}};
 * constexpr ColVec f{-2.0, -6.0};
 * constexpr Matrix A{{1.0, 1.0}, {-1.0, 2.0}, {2.0, 1.0}};
 * constexpr ColVec b{2.0, 2.0, 3.0};
 * constexpr auto kAnswer = design::solve_qp_interior_point(H, f, A, b); // x = [2/3, 4/3]
 * static_assert(kAnswer.success);
 * @endcode
 *
 * @note Compare with MATLAB®'s `mpcInteriorPointSolver`, and `quadprog` with the
 *       `'interior-point-convex'` algorithm.
 *
 * @param H               Hessian (NV × NV, symmetric positive definite).
 * @param f               Linear cost (NV).
 * @param A               Constraint matrix (NI × NV), one constraint aᵢᵀx ≤ bᵢ per row.
 * @param b               Bounds of the rows (NI), finite, or `unbounded_bound()` for a row without one.
 * @param max_iterations  Largest number of Newton steps (default 50).
 * @return Solution (@ref QPResult) holding the minimizer, the multiplier of each row, the cost, the
 *         iterations used, and the `QPStatus`. A solution meets the optimality conditions to √ε of
 *         their terms.
 *
 * @par Errors
 * - `QPStatus::MaxIterations`: the budget ran out. After the first few steps `x` is close to feasible.
 * - `QPStatus::Infeasible`: the step length collapsed, below 1e-10 three times in a row. It is a
 *   heuristic, not a certificate, so an infeasible problem may end another way.
 * - `QPStatus::Degenerate`: the matrix of a Newton step did not factor.
 * - `QPStatus::NotPositiveDefinite`: H did not factor.
 * - `QPStatus::NonFinite`: an entry of the data is NaN or ±Inf, or an iterate overflowed. `x`,
 *   `lambda`, and `objective` are zero.
 *
 * @par Algorithm
 * Primal-dual path following: damped Newton steps on the perturbed optimality conditions, with slacks
 * @f$ s > 0 @f$ and multipliers @f$ \lambda > 0 @f$,
 * @f[
 *   Hx + f + A^\top\lambda = 0,\quad Ax + s = b,\quad s_i\lambda_i = \sigma\mu,
 * @f]
 * with the centering fixed at @f$ \sigma = 0.1 @f$ and a step of at most @f$ \tau = 0.995 @f$ of the
 * way to the boundary. Each step solves one positive definite system of NV unknowns,
 * @f$ H + A^\top \mathrm{diag}(\lambda/s) A @f$.
 *
 * @see design::solve_qp(), InteriorPointSolver
 * @see "Numerical Optimization" (Nocedal & Wright, 2006), §16.6
 *      (predictor-corrector variants) and ch. 19 (interior methods)
 */
template<size_t NV, size_t NI, typename T = double>
    requires damp::is_floating_point_v<T>
constexpr QPResult<NV, NI, T> solve_qp_interior_point(
    const Matrix<NV, NV, T>& H,
    const ColVec<NV, T>&     f,
    const Matrix<NI, NV, T>& A,
    const ColVec<NI, T>&     b,
    size_t                   max_iterations = 50
) {
    return detail::interior_point(H, f, A, b, max_iterations);
}

/**
 * @brief Solves a quadratic program whose marked variables must be integers.
 *
 * Solves a mixed-integer quadratic program (MIQP), in which the variables you mark must be integers,
 * by branch and bound. The Hessian must be positive definite.
 *
 * The problem is
 * @f[
 *   \min_x\; \tfrac{1}{2} x^\top H x + f^\top x \quad \text{s.t.} \quad A x \le b,\quad
 *   x_i \in \mathbb{Z} \;\text{ for each marked } i.
 * @f]
 * Each step of the search solves the problem without the integer condition (a relaxation) with
 * `design::solve_qp`, so it costs many times a plain QP. `iterations` is the number of relaxations
 * solved.
 *
 * The search may stop early, at `max_nodes` relaxations or when its stack of `MaxNodes` is full. It
 * then returns the best integer point found so far, with the status `QPStatus::MaxIterations` and
 * `success` true. Test `status` when you need the proven optimum, and `success` when any integer point
 * will do.
 *
 * @code
 * // The integer point nearest (2.4, 1.6) with x₀ + x₁ ≤ 3: x = [2, 1]
 * const auto H = Matrix<2, 2>::identity();
 * const ColVec f{-2.4, -1.6};
 * const Matrix A{{1.0, 1.0}};
 * const ColVec b{3.0};
 * const auto answer = design::solve_miqp(H, f, A, b, damp::array<bool, 2>{true, true});
 * @endcode
 *
 * For integer moves in an `MPC`, wrap this function in a solver of your own that marks the moves Δu:
 * the Solver section of `MPC` gives the call the law makes. The design scales each input by the range
 * of its limits (the Algorithm of `design::mpc`), and a scaled move is no longer an integer: keep that
 * scale at 1, with unbounded limits on `u` or a range of exactly 1.
 *
 * @note Compare with MATLAB®'s `mpc` with integer manipulated variables, and its `BranchBound`
 *       options.
 *
 * @tparam MaxNodes   Room for the subproblems that wait their turn
 * @param H           Hessian (NV × NV, symmetric positive definite).
 * @param f           Linear cost (NV).
 * @param A           Constraint matrix (NI × NV), one constraint aᵢᵀx ≤ bᵢ per row.
 * @param b           Bounds of the rows (NI), finite, or `unbounded_bound()` for a row without one.
 * @param is_integer  Which variables must be integers, one flag per variable.
 * @param max_nodes   Largest number of relaxations solved (default 16·NV).
 * @param integer_tol Distance from an integer that counts as one (default 1e-6). The relaxation's roundoff,
 *                    8·(NV + 1)·ε of the value and at most 0.25, is added to it.
 * @return Solution (@ref QPResult) over the NV variables, with the multipliers of the relaxation that
 *         gave it for the NI rows of A.
 *
 * @par Errors
 * - `QPStatus::MaxIterations`: the search stopped before it was complete. `success` is true when `x`
 *   holds an integer point. It is false when none was found.
 * - `QPStatus::Infeasible`: no integer point meets every constraint.
 * - `QPStatus::NotPositiveDefinite`: H did not factor.
 * - `QPStatus::NonFinite`: an entry of the data or `integer_tol` is NaN or ±Inf. `x`, `lambda`, and
 *   `objective` are zero.
 *
 * @par Algorithm
 * Depth-first branch and bound. The relaxation at each node bounds the cost of every integer point
 * below it, so a node whose relaxation does not beat the best point so far is dropped. Otherwise the
 * most fractional marked variable is split into two nodes, one at or below the integer under it and
 * one at or above the integer over it, the nearer explored first.
 *
 * @see design::solve_qp()
 * @see "Nonlinear and Mixed-Integer Optimization" (Floudas, 1995), ch. 5: branch and bound
 * @see "Control of systems integrating logic, dynamics, and constraints" (Bemporad & Morari, 1999),
 *      Automatica 35(3): hybrid MPC
 */
template<size_t MaxNodes = 64, size_t NV, size_t NI, typename T>
    requires damp::is_floating_point_v<T>
constexpr QPResult<NV, NI, T> solve_miqp(
    const Matrix<NV, NV, T>&     H,
    const ColVec<NV, T>&         f,
    const Matrix<NI, NV, T>&     A,
    const ColVec<NI, T>&         b,
    const damp::array<bool, NV>& is_integer,
    size_t                       max_nodes = 16 * NV,
    T                            integer_tol = static_cast<T>(1.0e-6)
) {
    constexpr T      big = unbounded_bound<T>();
    constexpr size_t NIE = NI + (2 * NV); // relaxation rows: original + integer box bounds
    // Integral within integer_tol plus the roundoff of the value (a float relaxation on a bound
    // is off by its ulp). The cap keeps a half-integer fractional at any magnitude.
    constexpr T roundoff = static_cast<T>(8 * (NV + 1)) * eps<T>();
    const auto  fraction = [&](T value) {
        const T frac = damp::abs(value - detail::round_scalar(value));
        return (frac > integer_tol + damp::min(roundoff * damp::abs(value), T{0.25})) ? frac : T{0};
    };

    QPResult<NV, NI, T> result{};
    if (!damp::isfinite(integer_tol)) {
        result.status = QPStatus::NonFinite; // a NaN tolerance could read every relaxation as integral
        return result;
    }

    //! The search runs about x₀, the root relaxation rounded on the integer variables: each
    //! relaxation then sees an integer bound at the scale of its offset from x₀ rather than of x.
    //! In float a bound at 1e4 lies inside the active-set solver's slack tolerance ((NV+1)·64·ε of
    //! the row's magnitude) and would never bind.
    const auto root = solve_qp(H, f, A, b);
    if (root.status == QPStatus::NonFinite || root.status == QPStatus::Infeasible || root.status == QPStatus::NotPositiveDefinite) {
        result.status = root.status;
        result.iterations = 1;
        return result;
    }
    ColVec<NV, T> x0{};
    bool          integral = root.success;
    for (size_t v = 0; v < NV; ++v) {
        if (is_integer[v] && root.success) {
            x0(v) = detail::round_scalar(root.x(v));
            integral = integral && !(fraction(root.x(v)) > T{0});
        }
    }
    if (integral) {
        QPResult<NV, NI, T> out = root;
        out.iterations = 1; // the root relaxation is integral
        return out;
    }
    const ColVec<NV, T> fs{f + (H * x0)};
    ColVec<NI, T>       bs{};
    for (size_t i = 0; i < NI; ++i) {
        T ax = T{0};
        for (size_t v = 0; v < NV; ++v) {
            ax += A(i, v) * x0(v);
        }
        bs(i) = (b(i) >= big / T{4}) ? b(i) : (b(i) - ax);
    }
    result.iterations = 1;

    // Extended constraint matrix: [A; I; −I]. Bound rows are sentinel-disabled
    // until branching tightens them.
    Matrix<NIE, NV, T> A_ext{};
    for (size_t i = 0; i < NI; ++i) {
        for (size_t v = 0; v < NV; ++v) {
            A_ext(i, v) = A(i, v);
        }
    }
    for (size_t v = 0; v < NV; ++v) {
        A_ext(NI + v, v) = T{1};
        A_ext(NI + NV + v, v) = T{-1};
    }

    struct Node {
        ColVec<NV, T> lb{};
        ColVec<NV, T> ub{};
    };
    damp::array<Node, MaxNodes> stack{};
    for (size_t v = 0; v < NV; ++v) {
        stack[0].lb(v) = -big;
        stack[0].ub(v) = big;
    }
    size_t depth = 1;

    T    best_obj = big;
    bool truncated = false;

    while (depth > 0 && result.iterations < max_nodes) {
        const Node node = stack[--depth];

        ColVec<NIE, T> b_ext{};
        for (size_t i = 0; i < NI; ++i) {
            b_ext(i) = bs(i);
        }
        for (size_t v = 0; v < NV; ++v) {
            b_ext(NI + v) = node.ub(v);
            b_ext(NI + NV + v) = (node.lb(v) <= -big / T{4}) ? big : -node.lb(v);
        }

        const auto relaxed = solve_qp(H, fs, A_ext, b_ext);
        ++result.iterations;
        if (relaxed.status == QPStatus::NonFinite) {
            const size_t solved = result.iterations;
            result = QPResult<NV, NI, T>{};
            result.iterations = solved;
            result.status = QPStatus::NonFinite;
            return result;
        }
        if (!relaxed.success) {
            // Only a proven-infeasible relaxation prunes soundly; a budget or
            // degeneracy stop leaves the subtree unexplored, so the result can no
            // longer claim optimality (or infeasibility).
            truncated = truncated || (relaxed.status != QPStatus::Infeasible);
            continue;
        }
        if (relaxed.objective >= best_obj) {
            continue; // bound — cannot beat the incumbent
        }

        // Most fractional integer variable (offsets from the integral x₀ keep integrality).
        size_t branch_var = NV;
        T      worst_frac = T{0};
        for (size_t v = 0; v < NV; ++v) {
            if (!is_integer[v]) {
                continue;
            }
            const T frac = fraction(relaxed.x(v));
            if (frac > worst_frac) {
                worst_frac = frac;
                branch_var = v;
            }
        }

        if (branch_var == NV) {
            // Integer feasible: new incumbent.
            best_obj = relaxed.objective;
            result.x = relaxed.x;
            for (size_t i = 0; i < NI; ++i) {
                result.lambda(i) = relaxed.lambda(i);
            }
            result.objective = relaxed.objective;
            result.success = true;
            continue;
        }

        if (depth + 2 > MaxNodes) {
            truncated = true;
            continue;
        }
        const T value = relaxed.x(branch_var);
        const T fl = detail::floor_scalar(value);
        // Down child (x ≤ floor) and up child (x ≥ ceil); explore the nearer first.
        Node down = node;
        down.ub(branch_var) = fl;
        Node up = node;
        up.lb(branch_var) = fl + T{1};
        if (value - fl < static_cast<T>(0.5)) {
            stack[depth++] = up;
            stack[depth++] = down; // popped first
        } else {
            stack[depth++] = down;
            stack[depth++] = up;
        }
    }

    truncated = truncated || (depth > 0);
    if (result.success) {
        // Anytime: the incumbent is a valid integer-feasible point even when
        // the search was truncated (it just may not be proven optimal).
        result.status = truncated ? QPStatus::MaxIterations : QPStatus::Success;
        result.x = result.x + x0; // back from the offsets
        T obj = T{0};
        for (size_t r = 0; r < NV; ++r) {
            T hx = T{0};
            for (size_t c = 0; c < NV; ++c) {
                hx += H(r, c) * result.x(c);
            }
            obj += result.x(r) * ((static_cast<T>(0.5) * hx) + f(r));
        }
        result.objective = obj;
    } else if (truncated) {
        result.status = QPStatus::MaxIterations; // budget ran out before any integer point was found
    } else {
        result.status = QPStatus::Infeasible;
    }
    return result;
}

} // namespace damp::design
