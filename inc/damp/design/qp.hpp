// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file qp.hpp
 * @brief Solves dense convex quadratic programs: the Goldfarb–Idnani dual active-set solver over
 *        the library's fixed-size matrices.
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
 * @see "A numerically stable dual method for solving strictly convex quadratic programs" (Goldfarb & Idnani, 1983),
 *      Mathematical Programming 27, https://doi.org/10.1007/BF02591962
 * @see "Numerical Optimization" (Nocedal & Wright, 2006), 2nd ed., §16.5
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/active_set.hpp"
#include "damp/controllers/detail/branch_and_bound.hpp"
#include "damp/controllers/detail/interior_point.hpp"
#include "damp/controllers/qp_solvers.hpp" // IWYU pragma: export
#include "damp/design/qp_types.hpp"        // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp::design {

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
 * `unbounded_bound()`/4 is skipped, so a fixed set of rows can hold optional limits.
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
 * - `QPStatus::NonFinite`: an entry of the data is NaN or ±Inf, or the solve overflowed. `x`, `lambda`,
 *   and `objective` are zero.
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
 * @see unbounded_bound(), WarmStartActiveSetSolver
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
 * The result has `NI + 2·NE` multipliers: after the `NI` of `A`, one for each side of each equality. The
 * multiplier of equality `e` is `lambda(NI + e) − lambda(NI + NE + e)`, and may have either sign.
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
 * @return Solution (@ref QPResult) with a multiplier for each of the NI rows and the 2·NE sides of the equalities.
 *
 * @par Errors
 * - `QPStatus::Infeasible`: also when the equalities contradict one another.
 *
 * @par Algorithm
 * With equalities, each one is a row with two equal limits, @f$ b \le a^\top x \le b @f$, and the same
 * method solves the larger problem. The two sides cannot both be violated, so at most one is active, and
 * the multiplier changes sign when the other becomes the active one. An equality that the others imply
 * stays out of the active set.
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
    constexpr size_t        NR = NI + NE;
    TwoSidedRows<NV, NR, T> rows{};
    Bounds<NR, T>           bounds{};
    for (size_t i = 0; i < NR; ++i) {
        for (size_t v = 0; v < NV; ++v) {
            rows.A(i, v) = (i < NI) ? A(i, v) : Aeq(i - NI, v);
        }
        bounds.upper(i) = (i < NI) ? b(i) : beq(i - NI);
        if (i >= NI) {
            bounds.lower(i) = beq(i - NI);
        }
    }
    auto result = detail::cold_active_set(H, f, detail::two_sided(rows, bounds), max_iterations);
    for (size_t a = 0; a < result.active; ++a) {
        if (result.rows[a] >= NR) {
            result.rows[a] -= NI; // the lower side of an equality, NR + NI + e: only equalities have one
        }
    }
    return result.template dense<NI + (2 * NE)>();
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
 * `unbounded_bound()`/4 is skipped.
 *
 * Pick it when H is singular, or when an answer to the tolerance of `settings` is accurate enough.
 * `design::solve_qp` is exact, and is the one to start with: its page compares the four QP solvers. A
 * converged `x` may violate a constraint by up to the tolerance.
 *
 * Each call starts from zero. To solve on a tick, hold an `ADMMSolver<>::On<NV, NI, T>`, which starts
 * from its last solution and keeps its factor, or name the solver to a law:
 * `MPC law{res, ADMMSolver{}}`.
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
 * @param settings        Penalty, tolerances, and relaxation (default `ADMMSpec{}`, tolerances of √ε).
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
 * - `QPStatus::NotPositiveDefinite`: @f$ H + \sigma I + A^\top \mathrm{diag}(\rho_i) A @f$ did not factor, so H is not
 *   positive semidefinite. Not every indefinite H is caught.
 * - `QPStatus::Refused`: a setting is out of its range (`ADMMSpec`). `x`, `lambda`, and `objective` are
 *   zero.
 * - `QPStatus::NonFinite`: an entry of the data or a setting is NaN or ±Inf, or the iterates
 *   overflowed. `x`, `lambda`, and `objective` are zero.
 *
 * @par Algorithm
 * The operator splitting of OSQP: one factorization of
 * @f$ H + \sigma I + A^\top \mathrm{diag}(\rho_i) A @f$, then iterations of a pair of triangular solves
 * and a projection onto the bounds. `ADMMSolver` gives the penalties @f$ \rho_i @f$ and their update,
 * the infeasibility certificates, and the cost per iteration.
 *
 * @see ADMMSolver, ADMMSpec, design::solve_qp()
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
    const ADMMSpec<T>&       settings = {}
) {
    typename ADMMSolver<T>::template On<NV, NI, T> solver{ADMMSolver<T>{settings}};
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
 * A row whose bound is at or above `unbounded_bound()`/4 is skipped.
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
 * Each step of the search solves the problem without the integer condition (a relaxation) by the
 * method of `design::solve_qp`, so it costs many times a plain QP. `iterations` is the number of relaxations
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
 * For the inputs of an `MPC` that take integer values, give the design an `IntegerInputs`: the law then
 * searches its integer plans each tick, by this method, or faster where every input is an integer.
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
 *   holds an integer point. It is false when none was found, and `x` is then the first relaxation's
 *   solution, whose marked variables are not integers.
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
 * H is factored once. A relaxation starts from the active set of the one it was split from, whose
 * solution is still optimal but for the new limit, so it takes a few changes of the active set, not one
 * for each constraint that binds.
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
    const auto factor = detail::factor_hessian(H);
    if (!factor) {
        QPResult<NV, NI, T> result{};
        result.status = detail::factor_failure(H);
        return result;
    }
    const Bounds<NI, T>                          bounds{.upper = b};
    detail::BranchWorkspace<MaxNodes, NV, NI, T> work{};
    return detail::branch_and_bound(work, *factor, H, f, TwoSidedRows<NV, NI, T>{.A = A}, bounds, is_integer, max_nodes, integer_tol).template dense<NI>();
}

} // namespace damp::design
