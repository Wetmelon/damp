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
 * shared small dense QP used by constrained MPC (roadmap #14) and the
 * constraint-enforcement safety filters (roadmap #34).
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
 * solution (x, λ and the objective zero). A bound @f$ b_i @f$ is tested by its bits before
 * anything compares it with the sentinel: under -ffinite-math-only that comparison may read a
 * NaN as unbounded and drop its row.
 *
 * @note Compare with MATLAB®'s quadprog(H, f, A, b).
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
 * @brief Solve a strictly convex inequality-constrained QP (dual active-set)
 *
 * Minimizes
 * @f[
 *   \tfrac{1}{2} x^\top H x + f^\top x \quad \text{s.t.} \quad A x \le b
 * @f]
 * by the Goldfarb–Idnani dual active-set method: start at the unconstrained
 * minimum @f$ x = -H^{-1} f @f$ and add violated constraints one at a time,
 * taking dual steps (dropping blocking constraints) as needed. Iterates are
 * dual feasible throughout; primal feasibility holds only at Success — a
 * MaxIterations result may violate constraints and callers must clamp or
 * reject it.
 *
 * Each active-set change costs @f$ O(N_V^2) @f$: triangular solves against the
 * Cholesky factor of H, and the update of the orthogonal factors of the active
 * normals, which resolve a nearly dependent constraint in single precision
 * (detail::gi_active_set has the method, what it guards against and its limits).
 *
 * @note Compare with MATLAB®'s quadprog(H, f, A, b) ('active-set' algorithm).
 * @see QPResult, unbounded_bound()
 * @see Goldfarb & Idnani, Mathematical Programming 27, 1983,
 *      https://doi.org/10.1007/BF02591962
 *
 * @code
 * // MATLAB® quadprog documentation example: minimum at x = [2/3, 4/3]
 * constexpr Matrix H{{1.0, -1.0}, {-1.0, 2.0}};
 * constexpr ColVec f{-2.0, -6.0};
 * constexpr Matrix A{{1.0, 1.0}, {-1.0, 2.0}, {2.0, 1.0}};
 * constexpr ColVec b{2.0, 2.0, 3.0};
 * constexpr auto res = design::solve_qp(H, f, A, b);
 * static_assert(res.success);
 * @endcode
 *
 * @param H               Hessian (NV × NV, symmetric positive definite)
 * @param f               Linear cost term (NV)
 * @param A               Inequality constraint matrix (NI × NV), rows aᵢᵀx ≤ bᵢ
 * @param b               Inequality bounds (NI); entries ≥ unbounded_bound()/4 disable the row; a NaN or ±Inf one refuses the solve (NonFinite)
 * @param max_iterations  Active-set change budget (default 10·(NV + NI))
 * @return QPResult with minimizer, multipliers, objective, and status
 */
template<size_t NV, size_t NI, typename T = double>
    requires damp::is_floating_point_v<T>
[[nodiscard]] constexpr QPResult<NV, NI, T> solve_qp(
    const Matrix<NV, NV, T>& H,
    const ColVec<NV, T>&     f,
    const Matrix<NI, NV, T>& A,
    const ColVec<NI, T>&     b,
    size_t                   max_iterations = 10 * (NV + NI)
) {
    return detail::cold_active_set(H, f, A, b, max_iterations);
}

/**
 * @brief Solve a strictly convex QP with equality and inequality constraints
 *
 * Minimizes
 * @f[
 *   \tfrac{1}{2} x^\top H x + f^\top x \quad \text{s.t.} \quad
 *   A x \le b,\;\; A_{eq} x = b_{eq}
 * @f]
 * by encoding each equality as the paired inequalities
 * @f$ a^\top x \le b @f$ and @f$ -a^\top x \le -b @f$ and running the same
 * Goldfarb–Idnani solver. The twins are mutually exclusive in the active set
 * (violating one means satisfying the other), so the pairing is safe; it costs
 * two constraint rows per equality and lets the equality's multiplier change
 * sign by swapping which twin is active.
 * // ponytail: paired-row encoding, no native equality phase; a dedicated
 * // never-drop equality pass would save a few iterations if it ever matters.
 *
 * The multiplier of equality e is lambda(NI+e) − lambda(NI+NE+e) in the
 * returned result (upper twin minus lower twin). Inconsistent equalities are
 * reported as Infeasible.
 *
 * @note Compare with MATLAB®'s quadprog(H, f, A, b, Aeq, beq).
 * @see solve_qp
 *
 * @param H               Hessian (NV × NV, symmetric positive definite)
 * @param f               Linear cost term (NV)
 * @param A               Inequality constraint matrix (NI × NV), rows aᵢᵀx ≤ bᵢ
 * @param b               Inequality bounds; sentinel rows (≥ max/4) are skipped; a NaN or ±Inf one refuses the solve (NonFinite)
 * @param Aeq             Equality constraint matrix (NE × NV)
 * @param beq             Equality values (NE)
 * @param max_iterations  Active-set change budget
 * @return QPResult over NI + 2·NE rows (equalities appended as twin pairs)
 */
template<size_t NV, size_t NI, size_t NE, typename T = double>
    requires damp::is_floating_point_v<T>
[[nodiscard]] constexpr QPResult<NV, NI + (2 * NE), T> solve_qp(
    const Matrix<NV, NV, T>& H,
    const ColVec<NV, T>&     f,
    const Matrix<NI, NV, T>& A,
    const ColVec<NI, T>&     b,
    const Matrix<NE, NV, T>& Aeq,
    const ColVec<NE, T>&     beq,
    size_t                   max_iterations = 10 * (NV + NI + (2 * NE))
) {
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
 * @brief One-shot ADMM QP solve (cold start)
 *
 * A local AdmmSolver::On, dropped after the solve. For receding-horizon use, hold one instead and
 * keep its warm start.
 *
 * @see AdmmSolver, solve_qp
 */
template<size_t NV, size_t NI, typename T = double>
[[nodiscard]] constexpr QPResult<NV, NI, T> solve_qp_admm(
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
 * @brief Interior-point QP solver (primal-dual path following)
 *
 * Solves the same problem as solve_qp() by damped Newton steps on the
 * perturbed KKT system with slacks s > 0 and multipliers λ > 0:
 * @f[
 *   Hx + f + A^\top\lambda = 0,\quad Ax + s = b,\quad s_i\lambda_i = \sigma\mu,
 * @f]
 * with fixed centering σ = 0.1 and fraction-to-boundary step τ = 0.995. Each
 * iteration solves one NV×NV SPD system @f$ (H + A^\top \mathrm{diag}(\lambda/s) A)\,\Delta x @f$;
 * convergence is superlinear near the solution and typically takes 10–30
 * iterations regardless of how many constraints are active — the preferred
 * profile when many constraints bind at once. Iterates approach feasibility
 * from the first few steps, so a budget-exhausted stop is near-feasible
 * (unlike the dual active-set method). Infeasible problems are detected by
 * step-length collapse (heuristic, not a certificate).
 *
 * @note Compare with MATLAB®'s mpcInteriorPointSolver / quadprog
 *       'interior-point-convex'.
 * @see solve_qp, InteriorPointSolver
 * @see Nocedal & Wright, "Numerical Optimization," 2nd ed., 2006, ch. 16.6
 *      (predictor-corrector variants) and ch. 19 (interior methods)
 *
 * @param H               Hessian (NV × NV, symmetric positive definite)
 * @param f               Linear cost term (NV)
 * @param A               Inequality constraint matrix (NI × NV), rows aᵢᵀx ≤ bᵢ
 * @param b               Inequality bounds; sentinel rows (≥ max/4) are skipped; a NaN or ±Inf one refuses the solve (NonFinite)
 * @param max_iterations  Newton-step budget (default 50)
 * @return QPResult with minimizer, multipliers, objective, and status
 */
template<size_t NV, size_t NI, typename T = double>
    requires damp::is_floating_point_v<T>
[[nodiscard]] constexpr QPResult<NV, NI, T> solve_qp_interior_point(
    const Matrix<NV, NV, T>& H,
    const ColVec<NV, T>&     f,
    const Matrix<NI, NV, T>& A,
    const ColVec<NI, T>&     b,
    size_t                   max_iterations = 50
) {
    return detail::interior_point(H, f, A, b, max_iterations);
}

/**
 * @brief Mixed-integer QP by branch and bound over the active-set relaxation
 *
 * Solves @f$ \min \tfrac{1}{2}x^\top H x + f^\top x @f$ s.t. @f$ Ax \le b @f$
 * with selected variables restricted to integers. Depth-first branch and
 * bound: each node's continuous relaxation (solve_qp with the node's integer
 * bounds appended as box rows) provides the lower bound; branching splits the
 * most fractional integer variable into floor/ceil children; nodes whose
 * relaxation cannot beat the incumbent are pruned.
 *
 * The node stack is fixed-size (MaxNodes); if it overflows or the node budget
 * is exhausted, the best integer-feasible solution found so far is returned
 * with status MaxIterations (anytime behaviour). `iterations` reports the
 * number of relaxations solved.
 *
 * For integer manipulated variables in damp::MPC, restrict the Δu decision
 * variables through a custom solver policy wrapping this function, and keep
 * the input scale factors at 1 (integrality is not preserved by rescaling) —
 * i.e. unbounded u limits or a constraint span of exactly 1.
 *
 * @note Compare with MATLAB®'s mpc integer MV support (BranchBound options).
 * @see solve_qp
 * @see Floudas, "Nonlinear and Mixed-Integer Optimization," Oxford, 1995, ch. 5
 *      (branch and bound); Bemporad & Morari, "Control of systems integrating
 *      logic, dynamics, and constraints," Automatica 35(3), 1999 (hybrid MPC)
 *
 * @tparam MaxNodes   Node-stack capacity (compile-time; default 64)
 * @param H           Hessian (NV × NV, symmetric positive definite)
 * @param f           Linear cost term (NV)
 * @param A           Inequality constraint matrix (NI × NV)
 * @param b           Inequality bounds; sentinel rows are skipped
 * @param is_integer  Per-variable integrality mask
 * @param max_nodes   Relaxation budget (default: explore up to 16·NV nodes)
 * @param integer_tol Distance from an integer treated as integral, plus 8·(NV+1)·ε of the
 *                    value (the relaxation's roundoff at that magnitude), capped at 0.25
 * @return QPResult over the original variables (lambda reports the incumbent's
 *         relaxation multipliers for the original NI rows); NonFinite for non-finite data or integer_tol
 */
template<size_t MaxNodes = 64, size_t NV, size_t NI, typename T>
    requires damp::is_floating_point_v<T>
[[nodiscard]] constexpr QPResult<NV, NI, T> solve_miqp(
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
    if (root.status == QPStatus::NonFinite || root.status == QPStatus::Infeasible) {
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
