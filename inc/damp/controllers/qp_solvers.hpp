// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/design/qp.hpp"

/**
 * @file qp_solvers.hpp
 * @brief The QP solvers an MPC's or an MHE's tick runs on: the warm-started active set, their
 *        default, and the stateless active set, ADMM and interior-point ones that take its place
 *
 * Each solves the strictly convex QP of design/qp.hpp, min ½xᵀHx + fᵀx on A x ≤ b, as an object: one
 * that keeps a factor or a warm start keeps it from one tick to the next. design::solve_qp and the
 * other one-shot solves are in design/qp.hpp, which runs these, and nothing here reaches a design.
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/active_set.hpp"
#include "damp/controllers/detail/interior_point.hpp"
#include "damp/design/qp_types.hpp" // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/decomposition.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {

/**
 * @brief Solves a tick's QP by the Goldfarb–Idnani active set, as solve_qp() does: H factored on each
 *        call, nothing kept between calls
 *
 * A solver policy of damp::MPC and damp::MHE, named without a size: `MPC law{res, ActiveSetSolver{}}`.
 * A policy of your own has this call shape, `solver(H, f, A, b, max_iterations)` to a
 * design::QPResult, the rows aᵀx ≤ b both sides of each of the runtime's two-sided rows (the upper
 * ones, then the lower ones), formed once where the runtime is built. One that keeps state sized on
 * the QP puts the class that holds it in a member template `On<NV, NI, T>`, as AdmmSolver does, and
 * the runtime names its sizes; qp_solver() reads it.
 *
 * @see design::solve_qp, damp::MPC, damp::MHE
 */
struct ActiveSetSolver {
    template<size_t NV, size_t NI, typename T>
    [[nodiscard]] constexpr design::QPResult<NV, NI, T> operator()(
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
 * @brief Solves a tick's QP by the Goldfarb–Idnani active set from the last tick's: the default of
 *        damp::MPC and damp::MHE
 *
 * `On<NV, NI, T>` is the solver on a QP of NV variables and NI rows, which the runtimes size
 * themselves. Same Goldfarb–Idnani algorithm as solve_qp(), with the cross-call savings that matter on a
 * small microcontroller:
 *
 * - the Cholesky factor of H is computed once and cached with the reciprocals of its diagonal,
 *   removing the O(NV³) factorization and every division of the substitutions from each tick;
 * - what the scan reads of A is formed once with it (detail::QPRows): each row's 1-norm and
 *   whether A is finite;
 * - the active set of the previous solve seeds the next one, so each
 *   constraint pick costs O(NV) against the hint instead of an O(NI·NV)
 *   most-violated scan, and add/drop churn from picking the wrong
 *   constraints first is avoided.
 *
 * A hint is only ever a hint — a stale or wrong one costs iterations, never
 * correctness. The cache assumes H and A are constant across calls (true for
 * damp::MPC, whose QP matrices are fixed at synthesis); call reset() if they
 * change. RAM cost over the stateless policy: one NV×NV factor and its diagonal's reciprocals,
 * NI row weights and the hint's sides.
 *
 * solve_active_set() takes two-sided rows (TwoSidedRows), each limit l ≤ aᵀz ≤ u one row whose
 * product aᵀz the scan forms once for both sides, and hands back the active set
 * (ActiveSetResult): the solve damp::MPC runs. damp::MHE runs the same active set on the factor of its
 * window's blocks, which it holds in place of a dense one. operator() takes rows aᵀx ≤ b and
 * forms the multiplier of every row, the call shape the other policies have. An instance solves one
 * problem or the other: the caches are of the rows it was first given.
 *
 * @see design::solve_qp, ActiveSetSolver, damp::MPC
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

    /** @brief The solve on rows aᵀx ≤ b, a multiplier per row (the policies' call shape). */
    [[nodiscard]] constexpr design::QPResult<NV, NI, T> operator()(
        const Matrix<NV, NV, T>& H,
        const ColVec<NV, T>&     f,
        const Matrix<NI, NV, T>& A,
        const ColVec<NI, T>&     b,
        size_t                   max_iterations
    ) {
        return solve(H, f, detail::QPSides<NV, NI, T, false>{.A = A, .upper = b}, max_iterations).template dense<NI>();
    }

    /**
     * @brief The solve on the two-sided rows @p rows inside @p b, its active set handed back: the
     *        sides and their multipliers, side i the upper one of row i and NI + i its lower one
     *        (dense<2 * NI>() gives a multiplier per side). The sides with a positive multiplier seed
     *        the next call.
     */
    [[nodiscard]] constexpr design::ActiveSetResult<NV, KMAX, T> solve_active_set(
        const Matrix<NV, NV, T>&               H,
        const ColVec<NV, T>&                   f,
        const design::TwoSidedRows<NV, NI, T>& rows,
        const Bounds<NI, T>&                   b,
        size_t                                 max_iterations
    ) {
        return solve(H, f, detail::two_sided(rows, b), max_iterations);
    }

    /**
     * @brief Form the caches a solve on @p H and @p rows reads, where they are missing: the factor of H
     *        and what the scan reads of A. damp::MPC calls it where it is built, so
     *        a law built at compile time (constinit) does this work there, not on its first tick.
     *
     * @return Whether H factored (false: no factor cached, and a solve reports why)
     */
    [[nodiscard]] constexpr bool prepare(const Matrix<NV, NV, T>& H, const design::TwoSidedRows<NV, NI, T>& rows) {
        constexpr Bounds<NI, T> free{}; // what is cached reads no bound
        return prepare(H, detail::two_sided(rows, free));
    }

private:
    /** @brief The solve on @p sides from the caches and the last solve's active set, which its own replaces. */
    template<bool Two>
    [[nodiscard]] constexpr design::ActiveSetResult<NV, KMAX, T> solve(const Matrix<NV, NV, T>& H, const ColVec<NV, T>& f, const detail::QPSides<NV, NI, T, Two>& sides, size_t max_iterations) {
        if (!prepare(H, sides)) {
            design::ActiveSetResult<NV, KMAX, T> failed{};
            failed.status = detail::factor_failure(H);
            return failed;
        }
        return warm_.solve(factor_, f, sides, max_iterations);
    }

    /** @brief prepare(), on the rows of @p sides. */
    template<bool Two>
    [[nodiscard]] constexpr bool prepare(const Matrix<NV, NV, T>& H, const detail::QPSides<NV, NI, T, Two>& sides) {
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

public:
    /** @brief Drop the warm start and the cached factorization (call when H or A change) */
    constexpr void reset() {
        factored_ = false;
        warm_.reset();
    }

private:
    detail::HessianFactor<NV, T> factor_{}; // cached chol(H), with its diagonal's reciprocals
    detail::WarmStart<NV, NI, T> warm_{};   // the last active set, and what the scan reads of A
    bool                         factored_{false};
};

/**
 * @struct AdmmSettings
 * @brief Tuning parameters for the ADMM QP solver
 *
 * The defaults follow OSQP's, with tighter tolerances so results agree with
 * the exact active-set solver at test precision: eps_abs and eps_rel default to
 * √ε (ε the machine epsilon of T), 1.5e-8 in double and 3.4e-4 in float, which
 * float iterates can reach. Loosen them (e.g. to 1e-4) when a cheaper
 * moderate-accuracy solve is acceptable.
 *
 * eps_infeasible is relative: each infeasibility certificate test compares a
 * residual with the magnitude of the terms that form it (see AdmmSolver). Its
 * default √ε keeps half the digits of T. A setting that is not finite refuses every solve
 * (NonFinite).
 */
template<typename T = double>
struct AdmmSettings {
    T      rho{static_cast<T>(0.1)};             ///< Constraint penalty ρ, where it starts unless adapt_every is 0
    T      sigma{static_cast<T>(1.0e-6)};        ///< Primal regularization σ
    T      alpha{static_cast<T>(1.6)};           ///< Over-relaxation α ∈ (0, 2)
    T      eps_abs{damp::sqrt(eps<T>())};        ///< Absolute residual tolerance
    T      eps_rel{damp::sqrt(eps<T>())};        ///< Relative residual tolerance
    T      eps_infeasible{damp::sqrt(eps<T>())}; ///< Relative tolerance of the primal and dual infeasibility certificates
    size_t adapt_every{25};                      ///< Iterations between updates of ρ from the residuals; 0 keeps rho as given
};

/** @brief No settings given: AdmmSettings' defaults in the scalar of the QP solved (`AdmmSolver{}`). */
template<>
struct AdmmSettings<void> {};

/**
 * @brief Solves a tick's QP by ADMM (OSQP-style): warm-started, with iterations of a fixed cost
 *
 * Operator-splitting solver for the same problem as solve_qp():
 * @f$ \min \tfrac{1}{2}x^\top H x + f^\top x @f$ s.t. @f$ Ax \le b @f$. One
 * Cholesky factorization of @f$ K = H + \sigma I + \rho A^\top A @f$ is cached
 * on the first call; each iteration then costs a fixed pair of triangular
 * solves plus a projection — the deterministic-per-tick embedded workhorse.
 * The primal/dual iterates persist across calls (warm start), so a receding-
 * horizon problem that changes little between ticks converges in fewer
 * iterations.
 *
 * The best ρ depends on the sizes of H, A and b, over six decades between an MPC and an MHE, and a
 * wrong one does not converge. So every adapt_every iterations ρ moves to balance the residuals
 * (OSQP, §5.2),
 * @f[
 *   \rho \leftarrow \rho \sqrt{\frac{\|Ax - z\|_\infty / \max(\|Ax\|_\infty, \|z\|_\infty)}
 *                           {\|Hx + f + A^\top y\|_\infty / s_d}},
 * @f]
 * with @f$ s_d @f$ the largest sum of the sizes of the terms of @f$ Hx + f + A^\top y @f$ in one row,
 * where that changes it fivefold or more, and K is factored again. ρ persists across calls as the
 * iterates do, so a law settles on its own in its first ticks and seldom factors after.
 *
 * The cached factorization assumes H and A are constant across calls (true for
 * damp::MPC, whose QP matrices are fixed at synthesis); call reset() if they
 * change. Compared with the active-set solver: solutions are accurate to the
 * configured tolerance rather than exact. Because σ > 0 keeps K positive
 * definite, H may be positive semidefinite (H = 0 is an LP).
 *
 * Infeasibility is detected from the successive iterate differences
 * @f$ \delta y^k = y^k - y^{k-1} @f$ and @f$ \delta x^k = x^k - x^{k-1} @f$,
 * which converge on every convex QP; a nonzero limit is a certificate. With
 * @f$ \hat y = \Pi(\delta y) @f$, δy with negative entries and sentinel rows
 * zeroed (the projection onto the polar of the constraint set's recession
 * cone), each iteration that fails the convergence test checks
 * @f[
 *   \text{primal: } \|A^\top \hat y\|_\infty \le \epsilon \textstyle\sum_i \|a_i\|_\infty \hat y_i,
 *   \quad b^\top \hat y < -\epsilon \textstyle\sum_i |b_i| \hat y_i ,
 * @f]
 * @f[
 *   \text{dual: } \|H\delta x\|_\infty \le \epsilon \textstyle\sum_j \|h_j\|_\infty |\delta x_j|,
 *   \quad a_i^\top \delta x \le \epsilon \|a_i\|_\infty \|\delta x\|_\infty,
 *   \quad f^\top \delta x < -\epsilon \textstyle\sum_j |f_j \delta x_j| ,
 * @f]
 * the middle dual test on bounded rows only, with ε = eps_infeasible. The
 * primal test runs first. A primal certificate (no x satisfies Ax ≤ b) is
 * reported as Infeasible. A dual certificate (a direction along which H is
 * singular and the objective decreases without bound on the feasible set) is
 * reported as Unbounded; solve_qp() and solve_qp_interior_point() report
 * NotPositiveDefinite for the same problem, because they cannot factor H. Each
 * test is relative to the constraint rows and the cost, so scaling a row
 * (aᵢ, bᵢ) or the whole problem does not change its outcome for given
 * iterates; the variables are assumed comparably scaled (damp::MPC scales its
 * moves). The iteration itself is not row-scale invariant (one ρ for every
 * row): a badly scaled row slows detection as it slows convergence. A
 * certificate also clears the warm start and puts ρ back where it starts (both
 * diverge on an infeasible problem), so the next call factors again.
 *
 * Worst-case time: an iteration costs four passes over A, one over H and the
 * two triangular solves, about 4·NI·NV + 2·NV² multiply-adds. In an iteration
 * that fails the convergence test, the certificates add at most two passes
 * over A and one over H (2·NI·NV + NV²), each behind an O(NI) or O(NV) sign
 * test that usually skips it. A new ρ costs one more factorization, about NI·NV² + NV³/3
 * multiply-adds, at most once every adapt_every iterations. Budget the worst case at 1.5× the
 * iteration cost times max_iterations, and a factorization per adapt_every of them.
 *
 * Named without a size, as every policy: the runtime sizes the iterates. Settings are in the law's
 * scalar, and left out they are AdmmSettings' defaults in it.
 * @code
 * MPC law{res, AdmmSolver{}};
 * MHE estimator{res.as<float>(), AdmmSolver{AdmmSettings<float>{.rho = 0.5F}}};
 * @endcode
 * `On<NV, NI, T>` is the solver on a QP of NV variables and NI rows, to hold on its own.
 *
 * @tparam S The settings' scalar; void for the defaults
 *
 * @see solve_qp_admm() for one-shot use, ActiveSetSolver for the exact default
 * @see Stellato et al., "OSQP: an operator splitting solver for quadratic
 *      programs," Mathematical Programming Computation 12, 2020,
 *      https://doi.org/10.1007/s12532-020-00179-2
 * @see "Infeasibility detection in the alternating direction method of
 *      multipliers for convex optimization" (Banjac, Goulart, Stellato & Boyd,
 *      2019), §3.2 Prop. 3.1 (certificates), §5.1 Thm. 5.1 (limits of δx, δy),
 *      §5.2 (termination criteria, Remark 5.3 projection), JOTA 183(2),
 *      https://doi.org/10.1007/s10957-019-01575-y
 */
template<typename S = void>
struct AdmmSolver {
    AdmmSettings<S> settings{}; ///< Its tuning

    constexpr AdmmSolver() = default;
    /** @brief With the settings @p s, in the scalar of the QPs it solves. */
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
    static_assert(damp::is_floating_point_v<T>, "AdmmSolver solves in a floating-point scalar."); // not a requires clause: clang 19 refuses one on a member template defined outside its class template

public:
    constexpr On() = default;

    /** @brief On the policy's settings, or on the defaults in T where it has none. */
    constexpr explicit On(const AdmmSolver& policy) {
        if constexpr (!damp::is_same_v<S, void>) {
            static_assert(damp::is_same_v<S, T>, "AdmmSolver{settings}: the settings are in another scalar than the QP. Give them in the law's own, AdmmSolver{AdmmSettings<float>{...}} for a float law: their tolerances are its √ε.");
            settings_ = policy.settings;
        } else {
            static_cast<void>(policy);
        }
    }

    [[nodiscard]] constexpr design::QPResult<NV, NI, T> operator()(
        const Matrix<NV, NV, T>& H,
        const ColVec<NV, T>&     f,
        const Matrix<NI, NV, T>& A,
        const ColVec<NI, T>&     b,
        size_t                   max_iterations
    ) {
        constexpr T big = design::unbounded_bound<T>();
        constexpr T skip_threshold = big / T{4};

        design::QPResult<NV, NI, T> result{};
        if (!detail::all_finite(b) || !settings_finite()) {
            // A NaN bound is no sentinel, and -ffast-math would drop its row; a NaN tolerance
            // could pass the convergence test on the first iterate.
            result.status = design::QPStatus::NonFinite;
            return result;
        }

        if (!factored_) {
            if (const design::QPStatus why = factor(H, A, settings_.rho); why != design::QPStatus::Success) {
                result.status = why; // NonFinite for a NaN or ±Inf in H or A
                return result;
            }
            factored_ = true;
        }

        const T alpha = settings_.alpha;
        size_t  until_adapt = settings_.adapt_every;

        size_t           it = 0;
        design::QPStatus status = design::QPStatus::MaxIterations;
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
                status = design::QPStatus::NonFinite; // a non-finite H, f, A or b
            } else if (r_prim <= eps_prim && r_dual <= eps_dual) {
                status = design::QPStatus::Success;
            } else if (primal_infeasible(A, b, dy)) {
                status = design::QPStatus::Infeasible;
            } else if (dual_infeasible(H, f, A, b, dx)) {
                status = design::QPStatus::Unbounded;
            }
            if (status != design::QPStatus::MaxIterations) {
                ++it;
                break;
            }
            if (until_adapt > 0 && --until_adapt == 0) {
                until_adapt = settings_.adapt_every;
                balance_penalty(H, A, r_prim * scale_dual, r_dual * scale_prim);
            }
        }

        result.iterations = it;
        result.status = status;
        result.success = (status == design::QPStatus::Success);
        if (status == design::QPStatus::NonFinite) {
            reset(); // non-finite iterates are no warm start, and no solution: x, λ and the objective zero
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
        if (status == design::QPStatus::Infeasible || status == design::QPStatus::Unbounded) {
            reset(); // diverging iterates, and the ρ they led to, are no start for the next call
        }
        return result;
    }

    /** @brief Drop the warm start, ρ's adaptation and the cached factorization (call when H or A change) */
    constexpr void reset() {
        x_ = ColVec<NV, T>{};
        z_ = ColVec<NI, T>{};
        y_ = ColVec<NI, T>{};
        factored_ = false;
    }

private:
    /** @brief The factor of K = H + σI + ρAᵀA at @p rho, which it then runs on; not Success, and nothing changed, where K has none. */
    [[nodiscard]] constexpr design::QPStatus factor(const Matrix<NV, NV, T>& H, const Matrix<NI, NV, T>& A, T rho) {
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
        return design::QPStatus::Success;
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

    /** @brief Every setting finite, read from its bits: ρ, σ and α reach K, the tolerances every test. */
    [[nodiscard]] constexpr bool settings_finite() const {
        return damp::isfinite(settings_.rho) && damp::isfinite(settings_.sigma) && damp::isfinite(settings_.alpha)
            && damp::isfinite(settings_.eps_abs) && damp::isfinite(settings_.eps_rel) && damp::isfinite(settings_.eps_infeasible);
    }

    /**
     * @brief Primal infeasibility certificate from δy (Banjac et al. 2019, (30) with Remark 5.3)
     *
     * ŷ is δy projected onto the polar of the recession cone of {z : z ≤ b}: negative
     * entries and sentinel rows zeroed. True when Aᵀŷ cancels and the support bᵀŷ is
     * negative, each relative to the terms that form it. The O(NI) support test runs first.
     */
    [[nodiscard]] constexpr bool primal_infeasible(const Matrix<NI, NV, T>& A, const ColVec<NI, T>& b, const ColVec<NI, T>& dy) const {
        constexpr T   skip_threshold = design::unbounded_bound<T>() / T{4};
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
        constexpr T skip_threshold = design::unbounded_bound<T>() / T{4};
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

    Matrix<NV, NV, T> L_{};   // Cholesky factor of H + σI + ρAᵀA
    T                 rho_{}; // The ρ it was formed with
    ColVec<NV, T>     x_{};   // warm-started primal iterate
    ColVec<NI, T>     z_{};   // warm-started auxiliary iterate
    ColVec<NI, T>     y_{};   // warm-started dual iterate
    AdmmSettings<T>   settings_{};
    bool              factored_{false};
};

/**
 * @brief Solves a tick's QP by the interior-point method
 *
 * Stateless (interior-point methods do not warm start well); each call runs
 * solve_qp_interior_point(). Prefer this over the active-set default when many
 * constraints bind at once, or when a budget-exhausted stop must still be
 * near-feasible.
 *
 * @see solve_qp_interior_point, ActiveSetSolver, AdmmSolver
 */
struct InteriorPointSolver {
    template<size_t NV, size_t NI, typename T>
    [[nodiscard]] constexpr design::QPResult<NV, NI, T> operator()(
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
 * default (WarmStart), and they read x, the status, the iterations and the objective, which both kinds
 * of result have.
 */
template<typename Policy, size_t NV, size_t NI, typename T>
class TickSolver {
    using Rows = design::TwoSidedRows<NV, NI, T>;

    template<typename S>
    static constexpr bool takes_two_sided = requires(S& s, const Matrix<NV, NV, T>& H, const ColVec<NV, T>& f, const Rows& rows, const Bounds<NI, T>& b) { s.solve_active_set(H, f, rows, b, size_t{}); };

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
