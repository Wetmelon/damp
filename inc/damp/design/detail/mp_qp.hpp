// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

// IWYU pragma: private

/**
 * @file mp_qp.hpp
 * @brief A multiparametric QP solved over a box of its parameter: the polyhedral regions on which
 *        its optimal active set is fixed, and the affine optimizer on each, by region exploration
 *        (design::explicit_mpc). The small LPs it needs (a region's largest ball, a facet's) run on a
 *        dense simplex here.
 */

#include "damp/backend.hpp"
#include "damp/design/qp.hpp"
#include "damp/design/qp_types.hpp"
#include "damp/design/status.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/decomposition.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"

namespace damp::design::detail {

// ---- a small dense LP ---------------------------------------------------------------------------

/** @brief How lp_maximize ended. */
enum class LpStatus : uint8_t {
    optimal,    ///< x is optimal
    infeasible, ///< No x ≥ 0 meets A x ≤ b
    unbounded,  ///< The objective grows without bound
    capped,     ///< The pivot cap ran out
    unproven,   ///< It ended, and its answer does not hold on the data (rounding in the tableau)
};

/** @brief An LP's answer: its point, its objective there, and how it ended. */
template<size_t N, typename T>
struct LpAnswer {
    ColVec<N, T> x{};                      ///< The point
    T            value{0};                 ///< cᵀx
    LpStatus     status{LpStatus::capped}; ///< How the solve ended
};

/**
 * @brief The largest cᵀx with A x ≤ b and x ≥ 0, by the two-phase simplex on a condensed tableau.
 *
 * The tableau holds a row per basic variable and a column per nonbasic one, the slacks never stored
 * as columns of their own: each basic variable is its row's right side less its row times the
 * nonbasic ones, and a pivot swaps one of each, (M + 1) × (N + 2) updates where the full tableau
 * takes (M + 1) × (N + M + 2). Phase one adds one artificial variable x₀ to every row and pivots it
 * into the row whose bound is the most negative, which makes the tableau feasible; it then minimizes
 * x₀, and the LP is infeasible when x₀ stays positive. Phase two maximizes cᵀx from the basis phase
 * one left. Each phase enters the variable of the least index whose reduced cost is positive. The
 * data are assumed of order one (rows normalized), and the tolerances are multiples of ε.
 *
 * The leaving row is Harris' two-pass choice: the longest step that leaves every row met to `slack`,
 * √ε/64, then the largest pivot among the rows that step reaches. Two rows of a region that nearly
 * coincide differ by the rounding of its solve, some 1e-12, and a pivot on such an entry multiplies
 * the tableau's rounding by its inverse: the least ratio alone takes it, and the answer is then wrong
 * from its fourth digit, or a feasible LP reads as infeasible. Past half the pivot cap the least index
 * among those rows leaves, Bland's rule but for `slack`, which stops a cycle on a degenerate vertex.
 *
 * The answer is then checked on the data, not on the tableau: an optimal x meets A x ≤ b, and the
 * multipliers bound cᵀx by its value (duality), to the rounding or to 1/64 of the value, whichever is
 * larger. The value is a ball's radius, read only as 0 or not, and a feasible x proves that a radius
 * well above 0 is not 0. An infeasible LP has its Farkas certificate. One infeasible by less than
 * `slack`, whose certificate is lost in rounding, goes on to phase two, and its answer is checked as
 * any other. One that fails is `unproven`, which the exploration takes as no answer.
 *
 * @see "Introduction to Algorithms" (Cormen, Leiserson, Rivest & Stein, 2009), §29.3–29.5: the
 *      simplex algorithm and its initial basic feasible solution
 * @see "Linear Programming" (Chvátal, 1983), ch. 2: the dictionary, a row per basic variable
 * @see "Pivot selection methods of the Devex LP code" (Harris, 1973), Mathematical Programming 5
 * @see "New finite pivoting rules for the simplex method" (Bland, 1977), Mathematics of Operations
 *      Research 2(2)
 */
template<size_t M, size_t N, typename T>
constexpr LpAnswer<N, T> lp_maximize(const Matrix<M, N, T>& A, const ColVec<M, T>& b, const ColVec<N, T>& c) {
    constexpr size_t kAux = N + M;  // x₀'s index; the slacks are N … N + M − 1
    constexpr size_t kAuxCol = N;   // x₀'s column while it is nonbasic
    constexpr size_t kRhs = N + 1;  // the right side
    constexpr size_t kCols = N + 2; // N nonbasic columns, x₀'s, the right side
    constexpr size_t kNone = N + M + 1;
    const T          tol = T{64} * static_cast<T>(M + N) * eps<T>();
    const T          slack = damp::max(tol, damp::sqrt(eps<T>()) / T{64}); // how far a pivot may leave a row violated
    const size_t     cap = 8 * (M + N + 2);

    // row i: basic[i] = t(i, kRhs) − Σⱼ t(i, j)·nonbasic[j]; the objective row M: z = t(M, kRhs) − Σⱼ t(M, j)·nonbasic[j]
    Matrix<M + 1, kCols, T>    t{};
    damp::array<size_t, M>     basic{};
    damp::array<size_t, N + 1> nonbasic{};
    for (size_t i = 0; i < M; ++i) {
        for (size_t j = 0; j < N; ++j) {
            t(i, j) = A(i, j);
        }
        t(i, kAuxCol) = T{-1};
        t(i, kRhs) = b(i);
        basic[i] = N + i;
    }
    for (size_t j = 0; j < N; ++j) {
        nonbasic[j] = j;
    }
    nonbasic[kAuxCol] = kAux;

    // a pivot on (r, e): nonbasic[e] enters, basic[r] leaves, and takes column e
    const auto pivot = [&](size_t r, size_t e) {
        const T inv = T{1} / t(r, e);
        for (size_t j = 0; j < kCols; ++j) {
            t(r, j) = (j == e) ? inv : t(r, j) * inv;
        }
        for (size_t i = 0; i <= M; ++i) {
            const T k = t(i, e);
            if (i == r || k == T{0}) {
                continue;
            }
            for (size_t j = 0; j < kCols; ++j) {
                t(i, j) = (j == e) ? -k * inv : t(i, j) - (k * t(r, j));
            }
        }
        const size_t left = basic[r];
        basic[r] = nonbasic[e];
        nonbasic[e] = left;
    };

    // the entering variable is the least index whose reduced cost −t(M, j) is positive
    const auto run = [&]() -> LpStatus {
        for (size_t it = 0; it < cap; ++it) {
            size_t e = kCols;
            for (size_t j = 0; j <= N; ++j) {
                if (nonbasic[j] != kNone && t(M, j) < -tol && (e == kCols || nonbasic[j] < nonbasic[e])) {
                    e = j;
                }
            }
            if (e == kCols) {
                return LpStatus::optimal;
            }
            // the longest step that leaves every row met to `slack`, then the largest pivot among the rows it reaches
            T step = damp::numeric_limits<T>::max();
            for (size_t i = 0; i < M; ++i) {
                if (t(i, e) > tol) {
                    step = damp::min(step, (t(i, kRhs) + slack) / t(i, e));
                }
            }
            size_t r = M;
            for (size_t i = 0; i < M; ++i) {
                if (t(i, e) > tol && t(i, kRhs) <= step * t(i, e) && (r == M || (it < cap / 2 ? t(i, e) > t(r, e) : basic[i] < basic[r]))) {
                    r = i;
                }
            }
            if (r == M) {
                return LpStatus::unbounded;
            }
            t(r, kRhs) = damp::max(t(r, kRhs), T{0});
            pivot(r, e);
        }
        return LpStatus::capped;
    };

    // The multipliers y ≥ 0 the objective row holds, checked on the data: where Aᵀy ≥ target, targetᵀx ≤ bᵀy on
    // every feasible x, whatever rounding did to the tableau
    struct Dual {
        T bound{0};   // bᵀy
        T sum{0};     // Σ y
        T deficit{0}; // how far Aᵀy falls short of the target, at worst
    };
    const auto dual = [&](const ColVec<N, T>& target) -> Dual {
        Dual         d{};
        ColVec<N, T> Aty{};
        for (size_t j = 0; j <= N; ++j) {
            const bool is_slack = nonbasic[j] >= N && nonbasic[j] < kAux;
            if (is_slack && t(M, j) > T{0}) {
                const size_t i = nonbasic[j] - N;
                for (size_t k = 0; k < N; ++k) {
                    Aty(k) += t(M, j) * A(i, k);
                }
                d.bound += t(M, j) * b(i);
                d.sum += t(M, j);
            }
        }
        for (size_t k = 0; k < N; ++k) {
            d.deficit = damp::max(d.deficit, target(k) - Aty(k));
        }
        return d;
    };

    LpAnswer<N, T> out{};
    size_t         lowest = 0;
    for (size_t i = 1; i < M; ++i) {
        if (b(i) < b(lowest)) {
            lowest = i;
        }
    }
    if (M > 0 && b(lowest) < T{0}) {
        t(M, kAuxCol) = T{1}; // phase one: maximize −x₀
        pivot(lowest, kAuxCol);
        const LpStatus s = run();
        if (s == LpStatus::capped) {
            return out;
        }
        if (t(M, kRhs) < -tol * (T{1} + damp::abs(b(lowest)))) { // −x₀ < 0 at the optimum: x₀ stays positive
            // Farkas: with Aᵀy ≥ 0 and bᵀy < 0 no x ≥ 0 has A x ≤ b. Aᵀy short of 0 by its deficit adds at most
            // deficit·‖x‖₁, and x is of order one, as the data
            const Dual farkas = dual(ColVec<N, T>{});
            const bool proven = farkas.bound + (static_cast<T>(2 * N) * farkas.deficit) < -tol / T{2};
            if (proven || t(M, kRhs) < -slack) {
                out.status = proven ? LpStatus::infeasible : LpStatus::unproven;
                return out;
            }
        } // what is left is feasible to `slack`, as a pivot leaves the rows: phase two's answer is checked on the data
        for (size_t i = 0; i < M; ++i) {
            if (basic[i] == kAux) { // x₀ basic at 0: pivot it out on the largest entry of its row
                size_t e = 0;
                for (size_t j = 1; j <= N; ++j) {
                    e = (damp::abs(t(i, j)) > damp::abs(t(i, e))) ? j : e;
                }
                if (damp::abs(t(i, e)) > tol) {
                    pivot(i, e);
                }
                break;
            }
        }
    }
    for (size_t j = 0; j <= N; ++j) {
        if (nonbasic[j] == kAux) { // x₀ leaves the problem: its column never enters
            nonbasic[j] = kNone;
            for (size_t i = 0; i <= M; ++i) {
                t(i, j) = T{0};
            }
        }
    }
    // phase two's objective in the nonbasic variables: z = Σ c_B·(rhs − row) + Σ c_N·x_N
    for (size_t j = 0; j < kCols; ++j) {
        t(M, j) = (j < kRhs && nonbasic[j] < N) ? -c(nonbasic[j]) : T{0};
    }
    for (size_t i = 0; i < M; ++i) {
        if (basic[i] < N) {
            const T cb = c(basic[i]);
            for (size_t j = 0; j < kCols; ++j) {
                t(M, j) += cb * t(i, j);
            }
        }
    }
    out.status = run();
    if (out.status != LpStatus::optimal) {
        return out;
    }
    for (size_t i = 0; i < M; ++i) {
        if (basic[i] < N) {
            out.x(basic[i]) = t(i, kRhs);
        }
    }
    out.value = c.dot(out.x);

    // the answer on the data: no feasible point above its value, to the rounding or 1/64 of the value, and x feasible
    const Dual best = dual(c);
    const T    room = T{16} * slack;
    bool       holds = damp::max(best.deficit, damp::abs(best.bound - out.value)) <= damp::max(room * (T{1} + best.sum), out.value / T{64});
    for (size_t j = 0; j < N; ++j) {
        holds = holds && out.x(j) >= -room;
    }
    for (size_t i = 0; i < M && holds; ++i) {
        T v = -b(i);
        for (size_t j = 0; j < N; ++j) {
            v += A(i, j) * out.x(j);
        }
        holds = v <= room;
    }
    out.status = holds ? LpStatus::optimal : LpStatus::unproven;
    return out;
}

// ---- the parametric QP --------------------------------------------------------------------------

/**
 * @brief A QP whose gradient and bounds are affine in a parameter s in the box [−1, 1]^NTH:
 *        min ½zᵀHz + (F·s + c)ᵀz subject to G z ≤ w + S·s, on the rows marked live (a row with an
 *        unbounded end is never active, and is not live).
 */
template<size_t NZ, size_t NG, size_t NTH, typename T>
struct ParametricQP {
    Matrix<NZ, NZ, T>     H{};    ///< Hessian, positive definite
    Matrix<NZ, NTH, T>    Fs{};   ///< Gradient per unit parameter (not F, which Arduino.h defines as a macro)
    ColVec<NZ, T>         c{};    ///< Gradient at s = 0
    Matrix<NG, NZ, T>     G{};    ///< One-sided rows
    ColVec<NG, T>         w{};    ///< Their bounds at s = 0 (an unbounded end the sentinel)
    Matrix<NG, NTH, T>    S{};    ///< Their bounds per unit parameter
    damp::array<bool, NG> live{}; ///< Rows that can bind
};

/** @brief One region of the partition in s: its facets P·s ≤ q (unit rows), and the affine optimizer's NL rows kept, z = F·s + g. */
template<size_t NTH, size_t NL, size_t NF_max, typename T>
struct SRegion {
    Matrix<NF_max, NTH, T> P{};       ///< Facets, one unit row each, the first `facets` used
    ColVec<NF_max, T>      q{};       ///< Their offsets
    size_t                 facets{0}; ///< Facets used
    Matrix<NL, NTH, T>     Fs{};      ///< The kept rows of the optimizer per unit s
    ColVec<NL, T>          g{};       ///< Their value at s = 0
};

/** @brief What explore_regions found: the regions, how many, and whether the exploration completed (status ok). */
template<size_t NTH, size_t NL, size_t NR_max, size_t NF_max, typename T>
struct SPartition {
    damp::array<SRegion<NTH, NL, NF_max, T>, NR_max> regions{};                           ///< The regions, the first `count` used
    size_t                                           count{0};                            ///< Regions found
    DesignStatus                                     status{DesignStatus::not_converged}; ///< ok, or why it stopped
};

/** @brief The largest violation of a region's facets at @p s: ≤ 0 inside it. */
template<size_t NTH, size_t NL, size_t NF_max, typename T>
[[nodiscard]] constexpr T region_violation(const SRegion<NTH, NL, NF_max, T>& r, const ColVec<NTH, T>& s) {
    T worst = -numeric_limits<T>::max();
    for (size_t f = 0; f < r.facets; ++f) {
        T v = -r.q(f);
        for (size_t i = 0; i < NTH; ++i) {
            v += r.P(f, i) * s(i);
        }
        worst = damp::max(worst, v);
    }
    return worst;
}

/**
 * @brief The partition of the box [−1, 1]^NTH into the critical regions of the QP @p qp, by region
 *        exploration; NL rows of the optimizer kept per region, the rows @p kept.
 *
 * The exploration starts at s = 0: it solves the QP there (design::solve_qp, whose dual active-set
 * method keeps its active rows linearly independent), takes the rows whose multiplier is positive,
 * and builds their critical region: the multipliers λ(s) ≥ 0 and the inactive rows met by the
 * optimizer z(s), both affine in s from the KKT system, inside the box. The system is solved through
 * the active rows' Gram matrix and refined once, so z(s) meets them to rounding. An inactive row that
 * depends on the active ones is then tight all over the region, 0 ≤ 0 to rounding, and no facet: with
 * two moves, all of a horizon's soft output rows are tight where three are. The region's facets are the
 * rows whose facet holds a ball of positive radius, one unit row each; a region whose largest ball
 * (an LP) is thinner than √ε is lower-dimensional and not kept. Each candidate row is settled as
 * cheaply as it can be: one past the box (‖p‖₁ below its offset) is redundant; one on which the
 * projection of the region's largest ball's centre is clear of every other row bounds the region
 * there, and its crossing starts there; any other takes an LP, the largest ball within its facet, and
 * a row found redundant leaves the LPs after it. Each facet that is not on the
 * box is then crossed: a point a step past the centre of its ball lies either in a region already
 * found, outside the QP's feasible set, or in a region not found yet, whose active set the QP at that
 * point gives. A point whose QP's active set gives no full-dimensional region that holds it, one
 * found already included (degeneracy: an active row with a zero multiplier, or a region too thin), is
 * tried again at ten and a hundred times the step.
 *
 * Every facet inside the box is crossed this way, so the regions found meet along each one: that is
 * the certificate of coverage (status ok). It rests on one region lying past each facet, which holds
 * where the active rows on the facet are independent. Where they are dependent two may share a facet,
 * and it is crossed at one point: a region found by no other facet would then be missed, and the
 * lookup says BetweenRegions there. It fails (not_converged) when the regions or a region's
 * facets overflow their capacity, when the QP at s = 0 or at a crossing is not solved, when a crossing
 * finds no region, or when an LP does not end or its answer is not proven on its data: a facet dropped
 * on a wrong answer would give the region its neighbour's ground.
 *
 * @see "An algorithm for multi-parametric quadratic programming and explicit MPC solutions"
 *      (Tøndel, Johansen & Bemporad, 2003), Automatica 39(3): the exploration across facets, and the
 *      steps past degenerate facets
 * @see "On the facet-to-facet property of solutions to convex parametric quadratic programs"
 *      (Spjøtvold, Kerrigan, Jones, Tøndel & Johansen, 2006), Automatica 42(12): when one region lies past
 *      each facet, and when it does not
 * @see "The explicit linear quadratic regulator for constrained systems" (Bemporad, Morari, Dua &
 *      Pistikopoulos, 2002), Automatica 38(1): the critical region of an active set
 */
template<size_t NR_max, size_t NF_max, size_t NL, size_t NZ, size_t NG, size_t NTH, typename T>
constexpr SPartition<NTH, NL, NR_max, NF_max, T> explore_regions(const ParametricQP<NZ, NG, NTH, T>& qp, const damp::array<size_t, NL>& kept) {
    using Region = SRegion<NTH, NL, NF_max, T>;
    constexpr size_t NCAND = NG + (2 * NTH); // every row, then the box
    constexpr size_t NLP = NCAND + 1;        // and the facet's second side
    const T          tiny = T{256} * eps<T>();
    const T          thin = damp::sqrt(eps<T>());
    const T          step = T{16} * thin;
    const T          clear = T{1024} * step; // ten times the longest crossing step, past which a facet's point is clear of the others

    SPartition<NTH, NL, NR_max, NF_max, T> out{};
    const auto                             Hc = mat::cholesky(qp.H);
    if (!Hc) {
        out.status = DesignStatus::singular;
        return out;
    }
    const auto Hinv_opt = mat::cholesky_solve(qp.H, Matrix<NZ, NZ, T>::identity());
    if (!Hinv_opt) {
        out.status = DesignStatus::singular;
        return out;
    }
    const Matrix<NZ, NZ, T>  Hinv = *Hinv_opt;
    const Matrix<NZ, NTH, T> HiF = Hinv * qp.Fs;
    const ColVec<NZ, T>      Hic = Hinv * qp.c;

    // what each region keeps beside its table while the exploration runs
    damp::array<damp::array<bool, NG>, NR_max>     actives{};
    damp::array<Matrix<NF_max, NTH, T>, NR_max>    centres{};
    damp::array<damp::array<bool, NF_max>, NR_max> on_box{};

    bool overflow = false; // the regions or a region's facets overflowed their capacity

    // the QP at s, and its strongly active rows
    const auto active_at = [&](const ColVec<NTH, T>& s, damp::array<bool, NG>& act) -> QPStatus {
        const ColVec<NZ, T> f = (qp.Fs * s) + qp.c;
        ColVec<NG, T>       b{};
        for (size_t j = 0; j < NG; ++j) {
            b(j) = qp.live[j] ? (qp.w(j) + (qp.S * s)(j)) : unbounded_bound<T>();
        }
        const auto sol = solve_qp(qp.H, f, qp.G, b, 20 * (NZ + NG));
        if (sol.status != QPStatus::Success) {
            return sol.status;
        }
        // A multiplier is positive past the rounding of the solve, relative to the gradient and the largest one. A row's
        // units set its multiplier's size, and one a step past the facet where it becomes active can be 1e-10 of another's
        T largest{0};
        for (size_t i = 0; i < NZ; ++i) {
            largest = damp::max(largest, damp::abs(f(i)));
        }
        for (size_t j = 0; j < NG; ++j) {
            largest = damp::max(largest, sol.lambda(j));
        }
        for (size_t j = 0; j < NG; ++j) {
            act[j] = qp.live[j] && sol.lambda(j) > tiny * largest;
        }
        return QPStatus::Success;
    };

    // the critical region of the active rows `act`: false where the rows are dependent, the region empty or thin, or its facets overflow
    const auto build = [&](const damp::array<bool, NG>& act, Region& reg, Matrix<NF_max, NTH, T>& centre, damp::array<bool, NF_max>& boxed) -> bool {
        damp::array<size_t, NZ> rows{};
        size_t                  k = 0;
        for (size_t j = 0; j < NG; ++j) {
            if (act[j]) {
                if (k == NZ) {
                    return false; // more active rows than variables: dependent
                }
                rows[k++] = j;
            }
        }
        Matrix<NZ, NZ, T> GA{};
        for (size_t a = 0; a < k; ++a) {
            for (size_t i = 0; i < NZ; ++i) {
                GA(a, i) = qp.G(rows[a], i);
            }
        }
        const Matrix<NZ, NZ, T> Y = Hinv * GA.transpose();
        Matrix<NZ, NZ, T>       Mm = GA * Y;
        for (size_t a = k; a < NZ; ++a) {
            Mm(a, a) = T{1};
        }
        Matrix<NZ, NTH, T> rhs_s = GA * HiF;
        ColVec<NZ, T>      rhs_c = GA * Hic;
        for (size_t a = 0; a < k; ++a) {
            for (size_t i = 0; i < NTH; ++i) {
                rhs_s(a, i) += qp.S(rows[a], i);
            }
            rhs_c(a) += qp.w(rows[a]);
        }
        const auto Ls_opt = mat::cholesky_solve(Mm, rhs_s);
        const auto lc_opt = mat::cholesky_solve(Mm, rhs_c);
        if (!Ls_opt || !lc_opt) {
            return false; // the active rows are dependent (LICQ fails)
        }
        const Matrix<NZ, NTH, T> Ls = -(*Ls_opt); // λ = Ls·s + lc
        const ColVec<NZ, T>      lc = -(*lc_opt);
        Matrix<NZ, NTH, T>       Zs = -(HiF + (Y * Ls)); // z = Zs·s + zc
        ColVec<NZ, T>            zc = -(Hic + (Y * lc));

        // One step of refinement on the active rows, G_A·z = S_A·s + w_A. Their Gram matrix has the square of their
        // condition, and an inactive row that depends on them is tight here only as well as they are met: left at
        // 1e-10, its rounding would read as a facet in any direction, and the region as empty
        Matrix<NZ, NTH, T> miss_s = -(GA * Zs);
        ColVec<NZ, T>      miss_c = -(GA * zc);
        for (size_t a = 0; a < k; ++a) {
            for (size_t i = 0; i < NTH; ++i) {
                miss_s(a, i) += qp.S(rows[a], i);
            }
            miss_c(a) += qp.w(rows[a]);
        }
        Zs += Y * *mat::cholesky_solve(Mm, miss_s);
        zc += Y * *mat::cholesky_solve(Mm, miss_c);

        // the candidate facets: λ ≥ 0, the inactive live rows, the box; each one unit row
        Matrix<NCAND, NTH, T>    P{};
        ColVec<NCAND, T>         q{};
        damp::array<bool, NCAND> is_box{};
        size_t                   n = 0;
        const auto               add = [&](const ColVec<NTH, T>& p, T off, bool box) -> bool {
            const T len = p.norm();
            if (!(len > tiny)) {
                return off >= -tiny; // 0 ≤ off: no facet; else the region is empty
            }
            if (!box) {
                T reach{0}; // the most p·s reaches on the box, ‖p‖₁
                for (size_t i = 0; i < NTH; ++i) {
                    reach += damp::abs(p(i));
                }
                if (reach < off - (tiny * len)) {
                    return true; // past the box, which bounds the region: redundant, no LP
                }
            }
            for (size_t i = 0; i < NTH; ++i) {
                P(n, i) = p(i) / len;
            }
            q(n) = off / len;
            for (size_t m = 0; m < n; ++m) { // the same facet twice: keep the first
                T apart = damp::abs(q(m) - q(n));
                for (size_t i = 0; i < NTH; ++i) {
                    apart = damp::max(apart, damp::abs(P(m, i) - P(n, i)));
                }
                if (apart <= tiny) {
                    is_box[m] = is_box[m] || box;
                    return true;
                }
            }
            is_box[n] = box;
            ++n;
            return true;
        };
        for (size_t a = 0; a < k; ++a) {
            ColVec<NTH, T> p{};
            for (size_t i = 0; i < NTH; ++i) {
                p(i) = -Ls(a, i);
            }
            if (!add(p, lc(a), false)) {
                return false;
            }
        }
        for (size_t j = 0; j < NG; ++j) {
            if (!qp.live[j] || act[j]) {
                continue;
            }
            ColVec<NTH, T> p{};
            T              gz{0};
            for (size_t i = 0; i < NZ; ++i) {
                gz += qp.G(j, i) * zc(i);
            }
            for (size_t m = 0; m < NTH; ++m) {
                T s{0};
                for (size_t i = 0; i < NZ; ++i) {
                    s += qp.G(j, i) * Zs(i, m);
                }
                p(m) = s - qp.S(j, m);
            }
            if (!add(p, qp.w(j) - gz, false)) {
                return false;
            }
        }
        for (size_t i = 0; i < NTH; ++i) {
            ColVec<NTH, T> p{};
            p(i) = T{1};
            static_cast<void>(add(p, T{1}, true));
            p(i) = T{-1};
            static_cast<void>(add(p, T{1}, true));
        }

        // the LPs run on y = s + 1 ≥ 0 and the radius t ≥ 0: rows P·y + t ≤ q + P·1, an unused row 0 ≤ 1
        Matrix<NLP, NTH + 1, T> A{};
        ColVec<NLP, T>          bb{};
        ColVec<NTH + 1, T>      cost{};
        cost(NTH) = T{1};
        for (size_t m = 0; m < NLP; ++m) {
            bb(m) = T{1};
        }
        for (size_t m = 0; m < n; ++m) {
            T shift{0};
            for (size_t i = 0; i < NTH; ++i) {
                A(m, i) = P(m, i);
                shift += P(m, i);
            }
            A(m, NTH) = T{1};
            bb(m) = q(m) + shift;
        }
        const auto ball = lp_maximize(A, bb, cost);
        if (ball.status != LpStatus::optimal || !(ball.value > thin)) {
            return false; // empty, or lower-dimensional
        }
        reg = Region{};
        ColVec<NTH, T> middle{}; // the centre of the region's largest ball
        for (size_t i = 0; i < NTH; ++i) {
            middle(i) = ball.x(i) - T{1};
        }
        const auto keep = [&](size_t m, const ColVec<NTH, T>& at) -> bool {
            if (reg.facets == NF_max) {
                overflow = true;
                return false;
            }
            for (size_t i = 0; i < NTH; ++i) {
                reg.P(reg.facets, i) = P(m, i);
                centre(reg.facets, i) = at(i);
            }
            reg.q(reg.facets) = q(m);
            boxed[reg.facets] = is_box[m];
            ++reg.facets;
            return true;
        };
        for (size_t m = 0; m < n; ++m) {
            // the ball's centre projected on facet m: where every other facet holds it clear by `clear`,
            // the facet bounds the region there, and the crossing starts there, with no LP
            T reach = q(m);
            for (size_t i = 0; i < NTH; ++i) {
                reach -= P(m, i) * middle(i);
            }
            ColVec<NTH, T> foot{};
            for (size_t i = 0; i < NTH; ++i) {
                foot(i) = middle(i) + (reach * P(m, i));
            }
            bool apart = true;
            for (size_t o = 0; o < n && apart; ++o) {
                T v = -q(o);
                for (size_t i = 0; i < NTH; ++i) {
                    v += P(o, i) * foot(i);
                }
                apart = (o == m) || v < -clear;
            }
            if (apart) {
                if (!keep(m, foot)) {
                    return false;
                }
                continue;
            }
            // the ball on facet m: its row an equality, both sides, and no room for the radius past it
            A(m, NTH) = T{0};
            for (size_t i = 0; i < NTH; ++i) {
                A(NCAND, i) = -P(m, i);
            }
            bb(NCAND) = -bb(m);
            const auto face = lp_maximize(A, bb, cost);
            A(m, NTH) = T{1};
            if (face.status != LpStatus::optimal && face.status != LpStatus::infeasible) {
                return false; // unknown whether the facet bounds the region: dropping it could give the region its neighbour's ground
            }
            if (face.status == LpStatus::infeasible || !(face.value > tiny)) {
                for (size_t i = 0; i <= NTH; ++i) {
                    A(m, i) = T{0}; // redundant: the facet holds no ball, and the LPs after it drop its row
                }
                bb(m) = T{1};
                continue;
            }
            ColVec<NTH, T> at{};
            for (size_t i = 0; i < NTH; ++i) {
                at(i) = face.x(i) - T{1};
            }
            if (!keep(m, at)) {
                return false;
            }
        }
        for (size_t l = 0; l < NL; ++l) {
            for (size_t i = 0; i < NTH; ++i) {
                reg.Fs(l, i) = Zs(kept[l], i);
            }
            reg.g(l) = zc(kept[l]);
        }
        return true;
    };

    // a new region at s, from the QP's active set there: taken (or found already), s infeasible, or no region holds s
    enum class Taken : uint8_t { region,
                                 infeasible,
                                 none };
    const auto take = [&](const ColVec<NTH, T>& s) -> Taken {
        damp::array<bool, NG> act{};
        const QPStatus        qs = active_at(s, act);
        if (qs != QPStatus::Success) {
            return (qs == QPStatus::Infeasible) ? Taken::infeasible : Taken::none;
        }
        for (size_t r = 0; r < out.count; ++r) {
            bool same = true;
            for (size_t j = 0; j < NG; ++j) {
                same = same && (actives[r][j] == act[j]);
            }
            if (same) {
                return (region_violation(out.regions[r], s) <= thin) ? Taken::region : Taken::none; // found already, where it holds s
            }
        }
        if (out.count == NR_max) {
            overflow = true;
            return Taken::none;
        }
        Region                    reg{};
        Matrix<NF_max, NTH, T>    centre{};
        damp::array<bool, NF_max> boxed{};
        if (!build(act, reg, centre, boxed) || region_violation(reg, s) > thin) {
            return Taken::none;
        }
        out.regions[out.count] = reg;
        actives[out.count] = act;
        centres[out.count] = centre;
        on_box[out.count] = boxed;
        ++out.count;
        return Taken::region;
    };

    if (take(ColVec<NTH, T>{}) != Taken::region) {
        out.status = DesignStatus::not_converged;
        return out;
    }
    for (size_t r = 0; r < out.count; ++r) { // the regions list is the queue: out.count grows as they are found
        for (size_t f = 0; f < out.regions[r].facets; ++f) {
            if (on_box[r][f]) {
                continue;
            }
            bool done = false;
            T    h = step;
            for (size_t attempt = 0; attempt < 3 && !done; ++attempt, h *= T{10}) {
                ColVec<NTH, T> s{};
                bool           inside = true;
                for (size_t i = 0; i < NTH; ++i) {
                    s(i) = centres[r](f, i) + (h * out.regions[r].P(f, i));
                    inside = inside && damp::abs(s(i)) <= T{1};
                }
                if (!inside) {
                    done = true; // past the box
                    break;
                }
                for (size_t m = 0; m < out.count && !done; ++m) {
                    done = region_violation(out.regions[m], s) <= tiny;
                }
                if (done) {
                    break;
                }
                done = take(s) != Taken::none; // a region, or the edge of the feasible set
                if (overflow) {
                    out.status = DesignStatus::not_converged;
                    return out;
                }
            }
            if (!done) {
                out.status = DesignStatus::not_converged; // a gap: no region holds the point past this facet
                return out;
            }
        }
    }
    out.status = DesignStatus::ok;
    return out;
}

} // namespace damp::design::detail
