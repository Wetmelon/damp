// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/design/qp.hpp"

/**
 * @file qp_solvers.hpp
 * @brief The QP solvers an MPC's or an MHE's tick runs on: the warm-started active set, their
 *        default, and the stateless active set, ADMM, and interior-point ones that take its place.
 *
 * Each solves the strictly convex QP of design/qp.hpp, min ½xᵀHx + fᵀx on A x ≤ b, as an object: one
 * that keeps a factor or a warm start keeps it from one tick to the next. design::solve_qp and the
 * other one-shot solves are in design/qp.hpp, which runs these, and nothing here reaches a design.
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/active_set.hpp"
#include "damp/controllers/detail/interior_point.hpp"
#include "damp/design/qp_types.hpp" // IWYU pragma: export
#include "damp/detail/access.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/decomposition.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {

/**
 * @brief Solves a tick's QP by the active set from the beginning, and keeps nothing between ticks.
 *
 * A solver policy of `MPC` and `MHE`, named without a size:
 *
 * @code
 * MPC law{res, ActiveSetSolver{}};
 * @endcode
 *
 * Each call runs `design::solve_qp`,
 * @f[
 *   \min_x\; \tfrac{1}{2} x^\top H x + f^\top x \quad \text{s.t.} \quad A x \le b.
 * @f]
 * It factors H and starts from the unconstrained minimum. The default, `WarmStartActiveSetSolver`,
 * gives the same answer with less work per tick. Pick this one when a tick must keep nothing from the
 * one before it, for example to check the default against it. It does not save RAM in a law: the law
 * then holds both sides of every limit as rows of their own, which the default does not need.
 *
 * A solver of your own has the same call, `solver(H, f, A, b, max_iterations)`, and returns a
 * `QPResult`: the Solver section of `MPC` says how the law calls it.
 *
 * @see design::solve_qp(), WarmStartActiveSetSolver, AdmmSolver, InteriorPointSolver
 */
struct ActiveSetSolver {
    /** @brief Solves the QP of H, f, A, and b, and returns its `QPResult`. */
    template<size_t NV, size_t NI, typename T>
    constexpr QPResult<NV, NI, T> operator()(
        const Matrix<NV, NV, T>& H,
        const ColVec<NV, T>&     f,
        const Matrix<NI, NV, T>& A,
        const ColVec<NI, T>&     b,
        size_t                   max_iterations
    ) const {
        return detail::cold_active_set(H, f, A, b, max_iterations);
    }
};

/**
 * @brief Solves a tick's QP by the active set, starting from the last tick's: the default of `MPC` and
 *        `MHE`.
 *
 * `MPC law{res}` and `MHE estimator{res}` run on this solver without naming it, and `Law<kRes, T>`
 * always does. It solves the QP of `design::solve_qp` exactly,
 * @f[
 *   \min_x\; \tfrac{1}{2} x^\top H x + f^\top x \quad \text{s.t.} \quad A x \le b.
 * @f]
 * It keeps between ticks what the next solve can use. Its answer does not depend on the last tick: a
 * poor starting set costs iterations, never correctness.
 *
 * Name another solver when you build the law, as in `MPC law{res, AdmmSolver{}}`:
 *
 * | Solver | Pick it when |
 * | --- | --- |
 * | `WarmStartActiveSetSolver` | by default |
 * | `ActiveSetSolver` | a tick must keep nothing from the one before it, for example to check the default |
 * | `AdmmSolver` | every iteration must cost the same, and an answer to a set tolerance is accurate enough |
 * | `InteriorPointSolver` | many limits bind at once, or a tick that runs out of iterations must still come close to feasible |
 *
 * With any of the others the law also holds both sides of every limit as rows of their own.
 *
 * `WarmStartActiveSetSolver::On<NV, NI, T>` is the solver itself, for a QP of `NV` variables and `NI`
 * rows. Hold one to solve a QP of your own on each tick (its members are under Object functions):
 *
 * @code
 * WarmStartActiveSetSolver::On<2, 3> solver; // 2 variables, 3 rows; keep it between ticks
 *
 * const auto answer = solver(H, f, A, b, 50); // each tick: f and b change, H and A do not
 * @endcode
 *
 * H and A must stay the same from call to call, as they do in an `MPC`. Call `reset()` when they
 * change. One solver takes one form of rows, the one it was first given.
 *
 * | Member | What it is |
 * | --- | --- |
 * | solver(H, f, A, b, max_iterations) | solves on rows `A x ≤ b`, and returns a `QPResult` with a multiplier per row |
 * | solve_active_set(H, f, rows, b, max_iterations) | solves on two-sided rows, `l ≤ aᵀx ≤ u` (`TwoSidedRows` and a `Bounds`), and returns the active sides and their multipliers (`ActiveSetResult`) |
 * | prepare(H, rows) | factors H and reads the rows before the first solve; false when H does not factor |
 * | reset() | forgets the last active set, the factor, and the rows; call it when H or A changes |
 *
 * @par Algorithm
 * The dual method of Goldfarb and Idnani, as `design::solve_qp` runs it, with three savings between
 * calls:
 * - The Cholesky factor of H is computed once and kept, with the reciprocals of its diagonal. A tick
 *   has no @f$ O(N_V^3) @f$ factorization, and its triangular solves have no divisions.
 * - The 1-norm of each row, and whether A is finite, are found once.
 * - The last active set is tried first. While one of its constraints is violated, the next one is
 *   picked among them at a cost of @f$ O(N_V) @f$ each, in place of a scan of all @f$ N_I N_V @f$
 *   entries, and fewer wrong constraints join and leave again.
 *
 * It keeps one NV × NV factor, the reciprocals of its diagonal, a weight per row, and the last active
 * set. On two-sided rows the scan forms each product @f$ a^\top x @f$ once for both sides. An `MHE`
 * runs the same method on the factor of its window's blocks, which it holds in place of a dense one.
 *
 * @see design::solve_qp(), ActiveSetSolver, AdmmSolver, InteriorPointSolver
 * @see "A numerically stable dual method for solving strictly convex quadratic programs"
 *      (Goldfarb & Idnani, 1983), Mathematical Programming 27, https://doi.org/10.1007/BF02591962
 */
struct WarmStartActiveSetSolver {
    template<size_t NV, size_t NI, typename T = double>
        requires damp::is_floating_point_v<T>
    class On;
};

/**
 * @brief The warm-started active set on a QP of NV variables
 *
 * @tparam NV Variables
 * @tparam NI Rows: two-sided ones for solve_active_set(), rows aᵀx ≤ b for operator()
 */
template<size_t NV, size_t NI, typename T>
    requires damp::is_floating_point_v<T>
class WarmStartActiveSetSolver::On {
public:
    static constexpr size_t KMAX = detail::WarmStart<NV, NI, T>::KMAX; ///< The sides active at once, at most

    constexpr On() = default;

    /** @brief Solves on rows aᵀx ≤ b, and returns a multiplier per row (the policies' call shape). */
    constexpr QPResult<NV, NI, T> operator()(
        const Matrix<NV, NV, T>& H,
        const ColVec<NV, T>&     f,
        const Matrix<NI, NV, T>& A,
        const ColVec<NI, T>&     b,
        size_t                   max_iterations
    ) {
        return solve(H, f, detail::QPSides<NV, NI, T, detail::Sided::one>{.A = A, .upper = b}, max_iterations).template dense<NI>();
    }

    /**
     * @brief Solves on the two-sided rows @p rows inside @p b, and returns the active sides and their
     *        multipliers.
     *
     * Side i is the upper one of row i and NI + i its lower one (dense<2 * NI>() gives a multiplier per
     * side). The sides with a positive multiplier start the next call.
     */
    constexpr ActiveSetResult<NV, KMAX, T> solve_active_set(
        const Matrix<NV, NV, T>&       H,
        const ColVec<NV, T>&           f,
        const TwoSidedRows<NV, NI, T>& rows,
        const Bounds<NI, T>&           b,
        size_t                         max_iterations
    ) {
        return solve(H, f, detail::two_sided(rows, b), max_iterations);
    }

    /**
     * @brief Forms what a solve on @p H and @p rows reads and no tick changes, where it is missing: the
     *        factor of H, and the norms of the rows.
     *
     * damp::MPC calls it where it is built, so a law built at compile time (constinit) does this work
     * there, not on its first tick.
     *
     * @return Whether H factored (false: no factor is kept, and a solve reports why)
     */
    [[nodiscard]] constexpr bool prepare(const Matrix<NV, NV, T>& H, const TwoSidedRows<NV, NI, T>& rows) {
        constexpr Bounds<NI, T> free{}; // what is cached reads no bound
        return prepare(H, detail::two_sided(rows, free));
    }

    /** @brief Forgets the last active set, the factor of H, and the rows (call it when H or A changes). */
    constexpr void reset() {
        factored_ = false;
        warm_.reset();
    }

private:
    /** @brief The solve on @p sides from the caches and the last solve's active set, which its own replaces. */
    template<detail::Sided S>
    constexpr ActiveSetResult<NV, KMAX, T> solve(const Matrix<NV, NV, T>& H, const ColVec<NV, T>& f, const detail::QPSides<NV, NI, T, S>& sides, size_t max_iterations) {
        if (!prepare(H, sides)) {
            ActiveSetResult<NV, KMAX, T> failed{};
            failed.status = detail::factor_failure(H);
            return failed;
        }
        return warm_.solve(factor_, f, sides, max_iterations);
    }

    /** @brief prepare(), on the rows of @p sides. */
    template<detail::Sided S>
    [[nodiscard]] constexpr bool prepare(const Matrix<NV, NV, T>& H, const detail::QPSides<NV, NI, T, S>& sides) {
        if (!factored_) {
            auto factor = detail::factor_hessian(H);
            if (factor) {
                factor_ = damp::move(*factor); // moved: a copy's self-assignment test is not constant on a constinit law
                factored_ = true;
            }
        }
        warm_.prepare(sides);
        return factored_;
    }

    /**
     * @brief Takes what @p other has prepared, the factor and the row norms of another H and A of this
     *        size, and keeps this one's last active set, a hint, as the next solve's start: an MPC of a
     *        table (design::schedule) switching its design, with no factorization
     */
    constexpr void take_prepared(const On& other) {
        factor_ = other.factor_;
        factored_ = other.factored_;
        warm_.take_rows(other.warm_);
    }

    friend struct detail::Access; // take_prepared()

private:
    detail::HessianFactor<NV, T> factor_{}; // cached chol(H), with its diagonal's reciprocals
    detail::WarmStart<NV, NI, T> warm_{};   // the last active set, and what the scan reads of A
    bool                         factored_{false};
};

/**
 * @struct AdmmSettings
 * @brief Sets the penalty, the tolerances, and the relaxation of an ADMM solve.
 *
 * `design::solve_qp_admm` and `AdmmSolver` take it. The defaults follow OSQP's, with tighter
 * tolerances: `eps_abs` and `eps_rel` are √ε of the scalar type, 1.5e-8 in `double` and 3.4e-4 in
 * `float`, which iterates in that type can reach. Loosen them, to 1e-4 for example, for a cheaper
 * solve.
 *
 * An `AdmmSolver` needs its settings in the scalar of its law:
 * `AdmmSolver{AdmmSettings<float>{.rho = 0.5F}}` for a `float` one. A setting that is NaN or ±Inf
 * refuses every solve (`QPStatus::NonFinite`), and so does one out of its range below
 * (`QPStatus::Refused`).
 *
 * @tparam T Scalar type of the solve (`float` or `double`)
 */
template<typename T = double>
struct AdmmSettings {
    T      rho{static_cast<T>(0.1)};             ///< Penalty ρ on the constraints, > 0 (default 0.1). The solve adapts it from here, unless adapt_rho is false
    T      sigma{static_cast<T>(1.0e-6)};        ///< Regularization σ added to H, > 0 (default 1e-6)
    T      alpha{static_cast<T>(1.6)};           ///< Over-relaxation α, above 0 and below 2 (default 1.6)
    T      eps_abs{damp::sqrt(eps<T>())};        ///< Absolute tolerance on both residuals, ≥ 0 (default √ε)
    T      eps_rel{damp::sqrt(eps<T>())};        ///< Tolerance on both residuals relative to the size of their terms, ≥ 0 (default √ε)
    T      eps_infeasible{damp::sqrt(eps<T>())}; ///< Tolerance of the certificates that a problem is infeasible or unbounded, relative to the size of their terms, ≥ 0 (default √ε)
    size_t adapt_every{25};                      ///< Iterations between updates of ρ, ≥ 1 (default 25)
    bool   adapt_rho{true};                      ///< Whether the solve adapts ρ every adapt_every iterations; false keeps rho as given (default true)
};

/** @brief No settings given: AdmmSettings' defaults in the scalar of the QP solved (`AdmmSolver{}`). */
template<>
struct AdmmSettings<void> {};

/**
 * @brief Solves a tick's QP by ADMM, the operator splitting of OSQP, to a set tolerance, starting from
 *        the last tick's solution.
 *
 * A solver policy of `MPC` and `MHE`, named without a size. The settings are in the law's scalar, and
 * left out they are the defaults of `AdmmSettings` in it.
 *
 * @code
 * MPC law{res, AdmmSolver{}};
 * MHE estimator{res.as<float>(), AdmmSolver{AdmmSettings<float>{.rho = 0.5F}}};
 * @endcode
 *
 * It solves the QP of `design::solve_qp`,
 * @f[
 *   \min_x\; \tfrac{1}{2} x^\top H x + f^\top x \quad \text{s.t.} \quad A x \le b.
 * @f]
 * Pick it when every iteration must cost the same and an answer to a set tolerance is accurate enough.
 * The default, `WarmStartActiveSetSolver`, is exact, and an iteration of it changes one constraint.
 * ADMM also takes an H that is only positive semidefinite.
 *
 * The design's own iteration budget is sized for the default solver. ADMM may need more: give the
 * design a `QPIterations`, or loosen `eps_abs` and `eps_rel`. It starts each tick from the last
 * solution, so a problem that changes little between ticks takes fewer iterations.
 *
 * `AdmmSolver<>::On<NV, NI, T>` is the solver itself, for a QP of `NV` variables and `NI` rows. Hold
 * one to solve a QP of your own on each tick. H and A must stay the same from call to call, as they do
 * in an `MPC`. Call `reset()` when they change. Its members are under Object functions.
 *
 * | Member | What it is |
 * | --- | --- |
 * | solver(H, f, A, b, max_iterations) | solves on rows `A x ≤ b`, and returns a `QPResult` with a multiplier per row |
 * | reset() | forgets the last solution, the penalty ρ it adapted, and the factor; call it when H or A changes |
 *
 * @tparam S Scalar type of the settings, deduced from them; `void` for the defaults
 *
 * @par Algorithm
 * The operator splitting of OSQP. The factor of @f$ K = H + \sigma I + \rho A^\top A @f$ is kept, and
 * an iteration is a pair of triangular solves and a projection onto the bounds. It stops when the
 * residuals @f$ Ax - z @f$ and @f$ Hx + f + A^\top y @f$ are within `eps_abs` plus `eps_rel` times the
 * size of their terms.
 *
 * The best ρ depends on the sizes of H, A, and b, over six decades between an MPC and an MHE, and a
 * wrong one does not converge. So every `adapt_every` iterations ρ moves to balance the residuals
 * (OSQP, §5.2),
 * @f[
 *   \rho \leftarrow \rho \sqrt{\frac{\|Ax - z\|_\infty / \max(\|Ax\|_\infty, \|z\|_\infty)}
 *                           {\|Hx + f + A^\top y\|_\infty / s_d}},
 * @f]
 * with @f$ s_d @f$ the largest sum of the sizes of the terms of @f$ Hx + f + A^\top y @f$ in one row.
 * It moves only where that changes it fivefold or more, and K is then factored again. ρ persists
 * across calls as the iterates do, so a law settles on its own in its first ticks and seldom factors
 * after.
 *
 * Infeasibility is detected from the differences of successive iterates,
 * @f$ \delta y^k = y^k - y^{k-1} @f$ and @f$ \delta x^k = x^k - x^{k-1} @f$, which converge on every
 * convex QP; a nonzero limit is a certificate. With @f$ \hat y = \Pi(\delta y) @f$, which is
 * @f$ \delta y @f$ with its negative entries and the rows without a bound zeroed, each iteration that
 * fails the convergence test checks
 * @f[
 *   \text{primal: } \|A^\top \hat y\|_\infty \le \epsilon \textstyle\sum_i \|a_i\|_\infty \hat y_i,
 *   \quad b^\top \hat y < -\epsilon \textstyle\sum_i |b_i| \hat y_i ,
 * @f]
 * @f[
 *   \text{dual: } \|H\delta x\|_\infty \le \epsilon \textstyle\sum_j \|h_j\|_\infty |\delta x_j|,
 *   \quad a_i^\top \delta x \le \epsilon \|a_i\|_\infty \|\delta x\|_\infty,
 *   \quad f^\top \delta x < -\epsilon \textstyle\sum_j |f_j \delta x_j| ,
 * @f]
 * the middle dual test on bounded rows only, with @f$ \epsilon @f$ the setting `eps_infeasible`. The
 * primal test runs first. Where it holds, no `x` meets the constraints, and the status is
 * `Infeasible`. Where the dual one holds, the cost decreases without bound along a direction in which
 * H is singular, and the status is `Unbounded`. Scaling a row @f$ (a_i, b_i) @f$ or the whole problem
 * does not change either test for given iterates. The variables are assumed to be of comparable size,
 * as an `MPC` scales its moves. The iteration itself does depend on the rows' scale, since one ρ
 * serves every row: a badly scaled row slows it. A certificate also clears the iterates and puts ρ
 * back where it starts, since both diverge on such a problem, so the next call factors again.
 *
 * Worst-case time: an iteration costs about @f$ 4 N_I N_V + 2 N_V^2 @f$ multiply-adds. The
 * certificates add at most half as much, behind a test that usually skips them. A new ρ costs one more
 * factorization, about @f$ N_I N_V^2 + N_V^3/3 @f$, at most once every `adapt_every` iterations. So
 * budget 1.5 times the cost of an iteration for each of the `max_iterations`, and a factorization for
 * every `adapt_every` of them.
 *
 * @see design::solve_qp_admm(), AdmmSettings, WarmStartActiveSetSolver
 * @see "OSQP: an operator splitting solver for quadratic programs" (Stellato et al., 2020),
 *      Mathematical Programming Computation 12, https://doi.org/10.1007/s12532-020-00179-2
 * @see "Infeasibility detection in the alternating direction method of
 *      multipliers for convex optimization" (Banjac, Goulart, Stellato & Boyd,
 *      2019), §3.2 Prop. 3.1 (certificates), §5.1 Thm. 5.1 (limits of δx, δy),
 *      §5.2 (termination criteria, Remark 5.3 projection), JOTA 183(2),
 *      https://doi.org/10.1007/s10957-019-01575-y
 */
template<typename S = void>
struct AdmmSolver {
    AdmmSettings<S> settings{}; ///< Penalty, tolerances, and relaxation

    constexpr AdmmSolver() = default;
    /** @brief Takes its settings from @p s, in the scalar of the law it runs in. */
    constexpr explicit AdmmSolver(const AdmmSettings<S>& s) : settings(s) {}

    template<size_t NV, size_t NI, typename T = damp::conditional_t<damp::is_same_v<S, void>, double, S>>
    class On;
};

/**
 * @brief ADMM on a QP of NV variables and NI rows aᵀx ≤ b, with its iterates and its factor
 *
 * @tparam NV Variables
 * @tparam NI Rows
 */
template<typename S>
template<size_t NV, size_t NI, typename T>
class AdmmSolver<S>::On {
    // not a requires clause: clang 19 refuses one on a member template defined outside its class template
    static_assert(damp::is_floating_point_v<T>, "AdmmSolver solves in a floating-point scalar.");

    // ---- members ------------------------------------------------------------------------

    Matrix<NV, NV, T> L_{};   // Cholesky factor of H + σI + ρAᵀA
    T                 rho_{}; // The ρ it was formed with
    ColVec<NV, T>     x_{};   // warm-started primal iterate
    ColVec<NI, T>     z_{};   // warm-started auxiliary iterate
    ColVec<NI, T>     y_{};   // warm-started dual iterate
    AdmmSettings<T>   settings_{};
    bool              factored_{false};

public:
    // ---- constructors -------------------------------------------------------------------

    constexpr On() = default;

    /** @brief On the policy's settings, or on the defaults in T where it has none. */
    constexpr explicit On(const AdmmSolver& policy) {
        if constexpr (!damp::is_same_v<S, void>) {
            static_assert(
                damp::is_same_v<S, T>,
                "AdmmSolver{settings}: the settings are in another scalar than the QP. Give them in the law's own, "
                "AdmmSolver{AdmmSettings<float>{...}} for a float law: their tolerances are its √ε."
            );
            settings_ = policy.settings;
        } else {
            static_cast<void>(policy);
        }
    }

    // ---- the solve ----------------------------------------------------------------------

    /** @brief Solves on rows aᵀx ≤ b from the last solution, and returns a multiplier per row (the policies' call shape). */
    constexpr QPResult<NV, NI, T> operator()(
        const Matrix<NV, NV, T>& H,
        const ColVec<NV, T>&     f,
        const Matrix<NI, NV, T>& A,
        const ColVec<NI, T>&     b,
        size_t                   max_iterations
    ) {
        constexpr T big = unbounded_bound<T>();
        constexpr T skip_threshold = big / T{4};

        QPResult<NV, NI, T> result{};
        if (!detail::all_finite(b) || !settings_finite()) {
            // A NaN bound is no sentinel, and -ffast-math would drop its row; a NaN tolerance
            // could pass the convergence test on the first iterate.
            result.status = QPStatus::NonFinite;
            return result;
        }
        if (!settings_in_range()) {
            result.status = QPStatus::Refused; // an α of 2 or more diverges, and a ρ ≤ 0 weights no constraint
            return result;
        }

        if (!factored_) {
            if (const QPStatus why = factor(H, A, settings_.rho); why != QPStatus::Success) {
                result.status = why; // NonFinite for a NaN or ±Inf in H or A
                return result;
            }
            factored_ = true;
        }

        const T alpha = settings_.alpha;
        size_t  until_adapt = settings_.adapt_every;

        size_t   it = 0;
        QPStatus status = QPStatus::MaxIterations;
        for (; it < max_iterations; ++it) {
            const T rho = rho_;
            // x̃ = K⁻¹(σx − f + Aᵀ(ρz − y))
            ColVec<NV, T> rhs{};
            for (size_t v = 0; v < NV; ++v) {
                T acc = settings_.sigma * x_(v) - f(v);
                for (size_t i = 0; i < NI; ++i) {
                    acc += A(i, v) * (rho * z_(i) - y_(i));
                }
                rhs(v) = acc;
            }
            const ColVec<NV, T> x_tilde = mat::backward_substitute_transpose(L_, mat::forward_substitute(L_, rhs));

            // Relaxed updates with projection onto (−∞, b].
            ColVec<NV, T> x_next{};
            for (size_t v = 0; v < NV; ++v) {
                x_next(v) = alpha * x_tilde(v) + (T{1} - alpha) * x_(v);
            }
            ColVec<NI, T> z_next{};
            ColVec<NI, T> dy{}; // δy = y^k − y^{k−1}
            for (size_t i = 0; i < NI; ++i) {
                T ax = T{0};
                for (size_t v = 0; v < NV; ++v) {
                    ax += A(i, v) * x_tilde(v);
                }
                const T v_relaxed = (alpha * ax) + ((T{1} - alpha) * z_(i));
                const T candidate = v_relaxed + (y_(i) / rho);
                if (b(i) >= skip_threshold || candidate < b(i)) {
                    z_next(i) = candidate;
                } else {
                    z_next(i) = b(i);
                }
                dy(i) = rho * (v_relaxed - z_next(i));
                y_(i) += dy(i);
            }
            const ColVec<NV, T> dx = x_next - x_; // δx = x^k − x^{k−1}
            x_ = x_next;
            z_ = z_next;

            // Termination: ‖Ax − z‖∞ and ‖Hx + f + Aᵀy‖∞ under (abs + rel) tolerances.
            // The maxima drop a NaN, so the sum of the residuals carries it.
            T r_sum = T{0};
            T r_prim = T{0};
            T ax_norm = T{0};
            T z_norm = T{0};
            for (size_t i = 0; i < NI; ++i) {
                T ax = T{0};
                for (size_t v = 0; v < NV; ++v) {
                    ax += A(i, v) * x_(v);
                }
                const T rp = damp::abs(ax - z_(i));
                r_sum += rp;
                r_prim = (rp > r_prim) ? rp : r_prim;
                ax_norm = (damp::abs(ax) > ax_norm) ? damp::abs(ax) : ax_norm;
                z_norm = (damp::abs(z_(i)) > z_norm) ? damp::abs(z_(i)) : z_norm;
            }
            T r_dual = T{0};
            T scale_dual = T{0};
            for (size_t v = 0; v < NV; ++v) {
                T hx = f(v);
                for (size_t c = 0; c < NV; ++c) {
                    hx += H(v, c) * x_(c);
                }
                T aty = T{0};
                for (size_t i = 0; i < NI; ++i) {
                    aty += A(i, v) * y_(i);
                }
                const T rd = damp::abs(hx + aty);
                r_sum += rd;
                r_dual = (rd > r_dual) ? rd : r_dual;
                const T sd = damp::abs(hx - f(v)) + damp::abs(aty) + damp::abs(f(v));
                scale_dual = (sd > scale_dual) ? sd : scale_dual;
            }
            const T scale_prim = (ax_norm > z_norm) ? ax_norm : z_norm;
            const T eps_prim = settings_.eps_abs + settings_.eps_rel * scale_prim;
            const T eps_dual = settings_.eps_abs + settings_.eps_rel * scale_dual;
            if (!damp::isfinite(r_sum)) {
                status = QPStatus::NonFinite; // a non-finite H, f, A, or b
            } else if (r_prim <= eps_prim && r_dual <= eps_dual) {
                status = QPStatus::Success;
            } else if (primal_infeasible(A, b, dy)) {
                status = QPStatus::Infeasible;
            } else if (dual_infeasible(H, f, A, b, dx)) {
                status = QPStatus::Unbounded;
            }
            if (status != QPStatus::MaxIterations) {
                ++it;
                break;
            }
            if (settings_.adapt_rho && --until_adapt == 0) {
                until_adapt = settings_.adapt_every;
                balance_penalty(H, A, r_prim * scale_dual, r_dual * scale_prim);
            }
        }

        result.iterations = it;
        result.status = status;
        result.success = (status == QPStatus::Success);
        if (status == QPStatus::NonFinite) {
            reset(); // non-finite iterates are no warm start, and no solution: x, λ, and the objective zero
            return result;
        }
        result.x = x_;
        for (size_t i = 0; i < NI; ++i) {
            result.lambda(i) = (y_(i) > T{0}) ? y_(i) : T{0};
        }
        T obj = T{0};
        for (size_t r = 0; r < NV; ++r) {
            T hx = T{0};
            for (size_t c = 0; c < NV; ++c) {
                hx += H(r, c) * x_(c);
            }
            obj += x_(r) * (static_cast<T>(0.5) * hx + f(r));
        }
        result.objective = obj;
        if (status == QPStatus::Infeasible || status == QPStatus::Unbounded) {
            reset(); // diverging iterates, and the ρ they led to, are no start for the next call
        }
        return result;
    }

    /** @brief Forgets the last solution, the ρ it adapted, and the factor (call it when H or A changes). */
    constexpr void reset() {
        x_ = ColVec<NV, T>{};
        z_ = ColVec<NI, T>{};
        y_ = ColVec<NI, T>{};
        factored_ = false;
    }

private:
    // ---- the factor and ρ ---------------------------------------------------------------

    /** @brief The factor of K = H + σI + ρAᵀA at @p rho, which it then runs on; not Success, and nothing changed, where K has none. */
    constexpr QPStatus factor(const Matrix<NV, NV, T>& H, const Matrix<NI, NV, T>& A, T rho) {
        // Sentinel rows included: harmless regularization, and it keeps the factorization
        // independent of which bounds are active.
        Matrix<NV, NV, T> K = H;
        for (size_t r = 0; r < NV; ++r) {
            K(r, r) += settings_.sigma;
            for (size_t c = 0; c < NV; ++c) {
                T acc = T{0};
                for (size_t i = 0; i < NI; ++i) {
                    acc += A(i, r) * A(i, c);
                }
                K(r, c) += rho * acc;
            }
        }
        const auto L_opt = mat::cholesky(K);
        if (!L_opt) {
            return detail::factor_failure(K);
        }
        L_ = L_opt.value();
        rho_ = rho;
        return QPStatus::Success;
    }

    /** @brief ρ·√(@p primal / @p dual), the relative residuals' ratio cross-multiplied, inside OSQP's [10⁻⁶, 10⁶], where that moves ρ fivefold or more. */
    constexpr void balance_penalty(const Matrix<NV, NV, T>& H, const Matrix<NI, NV, T>& A, T primal, T dual) {
        if (!damp::finite_positive(primal) || !damp::finite_positive(dual)) {
            return; // one residual is already 0: nothing to balance
        }
        const T rho = damp::clamp(rho_ * damp::sqrt(primal / dual), static_cast<T>(1e-6), static_cast<T>(1e6));
        if (rho > T{5} * rho_ || T{5} * rho < rho_) {
            static_cast<void>(factor(H, A, rho)); // a K with no factor leaves the last one in force
        }
    }

    // ---- the settings -------------------------------------------------------------------

    /** @brief Every setting finite, read from its bits: ρ, σ, and α reach K, the tolerances every test. */
    [[nodiscard]] constexpr bool settings_finite() const {
        return damp::isfinite(settings_.rho) && damp::isfinite(settings_.sigma) && damp::isfinite(settings_.alpha)
            && damp::isfinite(settings_.eps_abs) && damp::isfinite(settings_.eps_rel) && damp::isfinite(settings_.eps_infeasible);
    }

    /** @brief Every setting, finite, in the range AdmmSettings gives it: ρ, σ > 0 and 0 < α < 2, where the splitting converges, no negative tolerance, and ρ adapted every 1 or more iterations. */
    [[nodiscard]] constexpr bool settings_in_range() const {
        return settings_.rho > T{0} && settings_.sigma > T{0} && settings_.alpha > T{0} && settings_.alpha < T{2}
            && settings_.eps_abs >= T{0} && settings_.eps_rel >= T{0} && settings_.eps_infeasible >= T{0} && settings_.adapt_every >= 1;
    }

    // ---- the certificates of infeasibility ----------------------------------------------

    /**
     * @brief Primal infeasibility certificate from δy (Banjac et al. 2019, (30) with Remark 5.3)
     *
     * ŷ is δy projected onto the polar of the recession cone of {z : z ≤ b}: negative
     * entries and sentinel rows zeroed. True when Aᵀŷ cancels and the support bᵀŷ is
     * negative, each relative to the terms that form it. The O(NI) support test runs first.
     */
    [[nodiscard]] constexpr bool primal_infeasible(const Matrix<NI, NV, T>& A, const ColVec<NI, T>& b, const ColVec<NI, T>& dy) const {
        constexpr T   skip_threshold = unbounded_bound<T>() / T{4};
        const T       tol = settings_.eps_infeasible;
        ColVec<NI, T> y_hat{};
        T             support = T{0};
        T             support_scale = T{0};
        for (size_t i = 0; i < NI; ++i) {
            if (b(i) < skip_threshold && dy(i) > T{0}) {
                y_hat(i) = dy(i);
                support += b(i) * dy(i);
                support_scale += damp::abs(b(i)) * dy(i);
            }
        }
        if (!(support < -(tol * support_scale))) {
            return false;
        }
        ColVec<NV, T> aty{};
        T             aty_scale = T{0}; // Σᵢ ‖aᵢ‖∞ ŷᵢ
        for (size_t i = 0; i < NI; ++i) {
            T row_norm = T{0};
            for (size_t v = 0; v < NV; ++v) {
                aty(v) += A(i, v) * y_hat(i);
                row_norm = damp::max(row_norm, damp::abs(A(i, v)));
            }
            aty_scale += row_norm * y_hat(i);
        }
        for (size_t v = 0; v < NV; ++v) {
            if (damp::abs(aty(v)) > tol * aty_scale) {
                return false;
            }
        }
        return true;
    }

    /**
     * @brief Dual infeasibility certificate from δx (Banjac et al. 2019, (31))
     *
     * True when δx is a descent direction (fᵀδx < 0) in the null space of H that stays in
     * the recession cone of the constraints (aᵢᵀδx ≤ 0 on bounded rows), each relative to
     * the terms that form it. The O(NV) descent test runs first. H is taken symmetric, so
     * its row norms are its column norms.
     */
    [[nodiscard]] constexpr bool dual_infeasible(
        const Matrix<NV, NV, T>& H, const ColVec<NV, T>& f, const Matrix<NI, NV, T>& A, const ColVec<NI, T>& b, const ColVec<NV, T>& dx
    ) const {
        constexpr T skip_threshold = unbounded_bound<T>() / T{4};
        const T     tol = settings_.eps_infeasible;
        T           descent = T{0};
        T           descent_scale = T{0};
        T           dx_norm = T{0};
        for (size_t v = 0; v < NV; ++v) {
            descent += f(v) * dx(v);
            descent_scale += damp::abs(f(v) * dx(v));
            dx_norm = damp::max(dx_norm, damp::abs(dx(v)));
        }
        if (!(descent < -(tol * descent_scale))) {
            return false;
        }
        T hdx_norm = T{0};
        T hdx_scale = T{0}; // Σⱼ ‖hⱼ‖∞ |δxⱼ|
        for (size_t r = 0; r < NV; ++r) {
            T hdx = T{0};
            T row_norm = T{0};
            for (size_t c = 0; c < NV; ++c) {
                hdx += H(r, c) * dx(c);
                row_norm = damp::max(row_norm, damp::abs(H(r, c)));
            }
            hdx_norm = damp::max(hdx_norm, damp::abs(hdx));
            hdx_scale += row_norm * damp::abs(dx(r));
        }
        if (hdx_norm > tol * hdx_scale) {
            return false;
        }
        for (size_t i = 0; i < NI; ++i) {
            if (b(i) >= skip_threshold) {
                continue; // a free row bounds no direction
            }
            T adx = T{0};
            T row_norm = T{0};
            for (size_t v = 0; v < NV; ++v) {
                adx += A(i, v) * dx(v);
                row_norm = damp::max(row_norm, damp::abs(A(i, v)));
            }
            if (adx > tol * row_norm * dx_norm) {
                return false;
            }
        }
        return true;
    }
};

/**
 * @brief Solves a tick's QP by an interior-point method, in about as many steps however many limits
 *        bind.
 *
 * A solver policy of `MPC` and `MHE`, named without a size:
 *
 * @code
 * MPC law{res, InteriorPointSolver{}};
 * @endcode
 *
 * Each call runs `design::solve_qp_interior_point`,
 * @f[
 *   \min_x\; \tfrac{1}{2} x^\top H x + f^\top x \quad \text{s.t.} \quad A x \le b.
 * @f]
 * Pick it in place of the default, `WarmStartActiveSetSolver`, when many limits bind at once, or when
 * a tick that runs out of iterations must still come close to feasible. It keeps nothing between
 * ticks, because an interior-point method gains little from the last solution.
 *
 * A tick takes at most 50 Newton steps, or the design's iteration budget (`QPIterations`) where that
 * is less. Each step factors a matrix of the size of H. The answer is to √ε of the scalar type, not
 * exact.
 *
 * @see design::solve_qp_interior_point(), WarmStartActiveSetSolver, AdmmSolver
 */
struct InteriorPointSolver {
    /** @brief Solves the QP of H, f, A, and b in at most 50 Newton steps, and returns its `QPResult`. */
    template<size_t NV, size_t NI, typename T>
    constexpr QPResult<NV, NI, T> operator()(
        const Matrix<NV, NV, T>& H,
        const ColVec<NV, T>&     f,
        const Matrix<NI, NV, T>& A,
        const ColVec<NI, T>&     b,
        size_t                   max_iterations
    ) const {
        return detail::interior_point(H, f, A, b, (max_iterations < 50) ? max_iterations : size_t{50});
    }
};

namespace detail {

/**
 * @brief Whether the policy @p Policy factors H alone, so that every solve fails where H does not factor in
 *        its scalar: the active set and the interior point do, ADMM factors H + σI + ρAᵀA, and a policy of
 *        the user's is not assumed to
 */
template<typename Policy>
inline constexpr bool factors_hessian_alone = damp::is_same_v<Policy, ActiveSetSolver> || damp::is_same_v<Policy, InteriorPointSolver>;

/** @brief The solver of @p Policy on @p NV variables and @p N rows: its On, or itself where it has none. */
template<typename Policy, size_t NV, size_t N, typename T>
struct sized_solver {
    using type = Policy; ///< The solver
};

template<typename Policy, size_t NV, size_t N, typename T>
    requires requires { typename Policy::template On<NV, N, T>; }
struct sized_solver<Policy, NV, N, T> {
    using type = Policy::template On<NV, N, T>; ///< The solver
};

/**
 * @brief The QP of a runtime's tick on the policy @p Policy: the solver sized on NV variables and the
 *        runtime's NI two-sided rows, and the rows in the form it takes
 *
 * A policy with a member template On is sized here, any other is the solver itself. One that takes
 * two-sided rows (WarmStartActiveSetSolver::On::solve_active_set) reads the design's. Any other takes
 * rows aᵀz ≤ b, twice as many: both sides written out (TwoSidedRows::one_sided), once, where the
 * runtime is built, and held here. damp::MPC holds one, and damp::MHE on a policy that is not the
 * default (WarmStart), and they read x, the status, the iterations, and the objective, which both kinds
 * of result have.
 */
template<typename Policy, size_t NV, size_t NI, typename T>
class TickSolver {
    using Rows = TwoSidedRows<NV, NI, T>;

    template<typename S>
    static constexpr bool takes_two_sided = requires(S& s, const Matrix<NV, NV, T>& H, const ColVec<NV, T>& f, const Rows& rows, const Bounds<NI, T>& b) {
        s.solve_active_set(H, f, rows, b, size_t{});
    };

    using OnTwoSided = sized_solver<Policy, NV, NI, T>::type;
    static constexpr bool kTwoSided = takes_two_sided<OnTwoSided>;

    /** @brief No rows held: the solver reads the design's. */
    struct NoRows {};

public:
    using Solver = damp::conditional_t<kTwoSided, OnTwoSided, typename sized_solver<Policy, NV, 2 * NI, T>::type>; ///< The solver on this QP

    constexpr TickSolver() = default;

    /** @brief The solver of @p policy, with its settings where it has any. */
    constexpr explicit TickSolver(const Policy& policy) : solver(of(policy)) {}

    /** @brief Form what a solve on @p H and @p rows reads that no tick changes: the solver's caches where it keeps them, or the one-sided rows. */
    constexpr void prepare(const Matrix<NV, NV, T>& H, const Rows& rows) {
        if constexpr (!kTwoSided) {
            static_cast<void>(H);
            rows_ = rows.one_sided();
        } else if constexpr (requires { solver.prepare(H, rows); }) {
            static_cast<void>(solver.prepare(H, rows));
        } else {
            static_cast<void>(H);
            static_cast<void>(rows);
        }
    }

    /** @brief Take what @p other has prepared on another H and rows of this size, the last solve's active set kept (the warm-started active set, the solver of a table's Law). */
    constexpr void take(const TickSolver& other)
        requires(damp::is_same_v<Policy, WarmStartActiveSetSolver>)
    {
        Access::take_prepared(solver, other.solver);
    }

    /** @brief The tick's solve, inside @p b: on @p H and @p rows as prepare() took them. */
    [[nodiscard]] constexpr auto solve(const Matrix<NV, NV, T>& H, const ColVec<NV, T>& f, const Rows& rows, const Bounds<NI, T>& b, size_t max_iterations) {
        if constexpr (kTwoSided) {
            return solver.solve_active_set(H, f, rows, b, max_iterations);
        } else {
            static_cast<void>(rows);
            return solver(H, f, rows_, Rows::one_sided_bounds(b), max_iterations);
        }
    }

    Solver solver{}; ///< The solver, sized

private:
    /** @brief The solver @p policy names. */
    [[nodiscard]] static constexpr Solver of(const Policy& policy) {
        if constexpr (damp::is_constructible_v<Solver, const Policy&>) {
            return Solver(policy);
        } else {
            static_cast<void>(policy); // it has no settings
            return Solver{};
        }
    }

    [[no_unique_address]] damp::conditional_t<kTwoSided, NoRows, Matrix<2 * NI, NV, T>> rows_{}; ///< Both sides of every row, aᵀz ≤ b
};

} // namespace detail

} // namespace damp
