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
 *        (design::explicit_mpc). The small LPs it needs (a region's largest ball, and each facet's from
 *        there) run on a dense simplex here.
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

// ---- the largest ball in a polyhedron, and in each of its facets --------------------------------

/** @brief The largest ball LargestBall found: its centre, its radius, and whether that is proven on the data. */
template<size_t N, typename T>
struct BallAnswer {
    ColVec<N, T> centre{};      ///< The centre, for a radius above the least asked about
    T            radius{0};     ///< The radius: one at or below the least asked about is a bound on it
    bool         proven{false}; ///< The answer holds on the data
};

/**
 * @brief The largest ball in the polyhedron P·s ≤ q, whose rows are of unit length and bound it, and
 *        in each of its facets, by the simplex method on one tableau.
 *
 * Both are the LP that maximizes the radius t with P·s + t ≤ q, on facet m with its own row an equality
 * without t. The tableau holds a row per basic variable and a column per nonbasic one: a basic variable
 * is its row's right side less its row times the nonbasic ones, the slacks are the rows' indices, and t
 * is the last row. s and t are free, so they enter once and never leave.
 *
 * No phase one is needed. s is measured from a point the caller gives, and t, which may be negative,
 * takes the slack of the nearest row there: every other slack is then positive. The primal simplex
 * (`grow`) goes on from there to the polyhedron's largest ball.
 *
 * A facet's LP starts from that tableau (`on_facet`). Its row's slack with the ball's radius added is the
 * distance to the facet, which the tableau gives as a sum of two rows. The multipliers stay optimal, and
 * the dual simplex takes the distance to 0, then any slack that went negative. The radius only falls on
 * the way, and each value bounds the answer: a row that bounds nothing shows it in a pivot or two. A row
 * added to a facet's LP (`beyond`) leaves the multipliers optimal too, and the same pivots go on.
 *
 * A pivot is Harris' two-pass choice, in both: the longest step that leaves every row (or multiplier) met
 * to `slack`, √ε/64, then the largest entry among those that step reaches. Two rows of a region that nearly
 * coincide differ by the rounding of its solve, some 1e-12, and a pivot on such an entry multiplies the
 * tableau's rounding by its inverse. Past half the pivot cap `grow` takes the least index, Bland's rule but
 * for `slack`, which stops a cycle on a degenerate vertex.
 *
 * The answer is checked on the data, not on the tableau (`prove`), to 16 times `slack`. A radius above
 * the least asked about has its centre, which meets every row that far, or 7/8 as far: a ball that large,
 * if not the largest. One at or below it has its multipliers y ≥ 0, with Σ y = 1 and Pᵀy = 0, which bound every
 * ball's radius by qᵀy (duality). One that fails is not `proven`, which the exploration takes as no answer.
 *
 * @see "Linear Programming" (Chvátal, 1983), ch. 2, 8 and 10: the dictionary, free variables, and the
 *      dual simplex method after a change of the problem
 * @see "Pivot selection methods of the Devex LP code" (Harris, 1973), Mathematical Programming 5
 * @see "New finite pivoting rules for the simplex method" (Bland, 1977), Mathematics of Operations
 *      Research 2(2)
 */
template<size_t M, size_t N, typename T>
struct LargestBall {
    static constexpr size_t kRhs = N + 1;   // the right side's column, after the N + 1 nonbasic ones
    static constexpr size_t kCols = N + 2;  // the tableau's columns
    static constexpr size_t kFixed = M + N; // the index of a facet's distance, held at 0; the slacks are 0 … M − 1, and s the next N
    static constexpr T      tol = T{64} * static_cast<T>(M + N) * eps<T>();

    T                          t[M + 1][kCols]{}; ///< Rows t[i][kRhs] − Σⱼ t[i][j]·nonbasic[j]: the first `rows`, and the radius in row M
    damp::array<size_t, M>     basic{};           ///< The variable of each row
    damp::array<size_t, N + 1> nonbasic{};        ///< The variable of each column
    size_t                     rows{0};           ///< Rows used
    damp::array<bool, M>       relaxed{};         ///< The rows of P that bound nothing any more
    ColVec<N, T>               from{};            ///< The point s is measured from

    /** @brief The largest ball in the first @p n rows of @p P and @p q, from the point @p at, or a proof that its radius is at most @p least. */
    constexpr BallAnswer<N, T> in_region(const Matrix<M, N, T>& P, const ColVec<M, T>& q, size_t n, const ColVec<N, T>& at, T least) {
        from = at;
        ColVec<M, T> room{};
        size_t       nearest = 0;
        for (size_t i = 0; i < n; ++i) {
            room(i) = clearance(P, q, i, at);
            nearest = (room(i) < room(nearest)) ? i : nearest;
        }
        // the radius takes the nearest row's slack, and every other slack is less the difference of the two rows
        for (size_t i = 0; i < n; ++i) {
            const bool radius = i == nearest;
            T* const   row = t[radius ? M : rows];
            for (size_t j = 0; j < N; ++j) {
                row[j] = radius ? P(i, j) : P(i, j) - P(nearest, j);
            }
            row[N] = radius ? T{1} : T{-1};
            row[kRhs] = radius ? room(i) : room(i) - room(nearest);
            if (!radius) {
                basic[rows++] = i;
            }
        }
        for (size_t j = 0; j < N; ++j) {
            nonbasic[j] = M + j;
        }
        nonbasic[N] = nearest;
        return grow() ? prove(P, q, n, M, least) : BallAnswer<N, T>{};
    }

    /** @brief The largest ball on facet @p m within the others, from the region's tableau, or a proof that its radius is at most @p least. */
    [[nodiscard]] constexpr BallAnswer<N, T> on_facet(const Matrix<M, N, T>& P, const ColVec<M, T>& q, size_t n, size_t m, T least) const {
        LargestBall face = *this;
        return face.to_facet(P, q, n, m, least);
    }

    /** @brief The same, this tableau taken there: `beyond` goes on from it. */
    constexpr BallAnswer<N, T> to_facet(const Matrix<M, N, T>& P, const ColVec<M, T>& q, size_t n, size_t m, T least) {
        return settle(distance_to(m), least) ? prove(P, q, n, m, least) : BallAnswer<N, T>{};
    }

    /** @brief The largest ball on facet @p m with the last of the @p n rows added since, this tableau taken there, or a proof that its radius is at most @p least. */
    constexpr BallAnswer<N, T> beyond(const Matrix<M, N, T>& P, const ColVec<M, T>& q, size_t n, size_t m, T least) {
        // the new row's slack in the nonbasic variables, through the rows of s and the radius: the multipliers stay optimal
        T* const row = t[rows];
        for (size_t j = 0; j < kCols; ++j) {
            row[j] = -t[M][j];
        }
        row[kRhs] += clearance(P, q, n - 1, from);
        for (size_t i = 0; i < rows; ++i) {
            if (basic[i] >= M && basic[i] != kFixed) {
                add_row(row, -P(n - 1, basic[i] - M), t[i]);
            }
        }
        for (size_t j = 0; j <= N; ++j) {
            if (nonbasic[j] >= M && nonbasic[j] != kFixed) {
                row[j] += P(n - 1, nonbasic[j] - M);
            }
        }
        basic[rows++] = n - 1;
        return settle(M, least) ? prove(P, q, n, m, least) : BallAnswer<N, T>{};
    }

    /** @brief Takes row @p m, which bounds nothing, out of the LPs after it: false where the simplex does not end. */
    constexpr bool relax(size_t m) {
        relaxed[m] = true; // its slack is free: it enters, and its row then says nothing
        bool ended = true;
        for (size_t j = 0; j <= N; ++j) {
            if (nonbasic[j] == m) {
                ended = grow();
                break;
            }
        }
        for (size_t i = 0; i < rows; ++i) {
            if (basic[i] == m) {
                --rows;
                basic[i] = basic[rows];
                for (size_t j = 0; j < kCols; ++j) {
                    t[i][j] = t[rows][j];
                }
                break;
            }
        }
        return ended;
    }

private:
    static constexpr T      slack = damp::max(tol, damp::sqrt(eps<T>()) / T{64}); // how far a pivot may leave a row or a multiplier violated
    static constexpr size_t cap = 8 * (M + N + 2);                                // pivots

    /** @brief Whether the variable @p v may take either sign: s, and the slack of a relaxed row. */
    [[nodiscard]] constexpr bool is_free(size_t v) const { return (v >= M) ? v != kFixed : relaxed[v]; }

    /** @brief The distance from @p at to row @p i of P·s ≤ q, positive inside. */
    [[nodiscard]] static constexpr T clearance(const Matrix<M, N, T>& P, const ColVec<M, T>& q, size_t i, const ColVec<N, T>& at) {
        T v = q(i);
        for (size_t j = 0; j < N; ++j) {
            v -= P(i, j) * at(j);
        }
        return v;
    }

    /** @brief row += k·by, on every column. */
    static constexpr void add_row(T* row, T k, const T* by) {
        for (size_t j = 0; j < kCols; ++j) {
            row[j] += k * by[j];
        }
    }

    /** @brief nonbasic[e] enters, basic[r] leaves and takes column e. */
    constexpr void pivot(size_t r, size_t e) {
        T* const pr = t[r];
        const T  inv = T{1} / pr[e];
        pr[e] = T{1};
        for (size_t j = 0; j < kCols; ++j) {
            pr[j] *= inv;
        }
        for (size_t i = 0; i <= rows; ++i) {
            T* const row = t[(i == rows) ? M : i];
            const T  k = row[e];
            if (i != r && k != T{0}) {
                row[e] = T{0};
                add_row(row, -k, pr);
            }
        }
        const size_t left = basic[r];
        basic[r] = nonbasic[e];
        nonbasic[e] = left;
    }

    /** @brief The primal simplex: pivots to the largest radius, from slacks that are all met. */
    constexpr bool grow() {
        const T* const z = t[M];
        for (size_t it = 0; it < cap; ++it) {
            // the entering variable: the one the radius grows fastest in, a free one in either direction
            const bool more = it < cap / 2;
            size_t     e = kCols;
            T          rate = tol;
            for (size_t j = 0; j <= N; ++j) {
                const T gain = is_free(nonbasic[j]) ? damp::abs(z[j]) : -z[j];
                if (more ? gain > rate : (gain > tol && (e == kCols || nonbasic[j] < nonbasic[e]))) {
                    e = j;
                    rate = gain;
                }
            }
            if (e == kCols) {
                return true;
            }
            const T sign = (z[e] < T{0}) ? T{1} : T{-1};
            // the longest step that leaves every row met to `slack`, then the largest pivot among the rows it reaches
            T step = damp::numeric_limits<T>::max();
            for (size_t i = 0; i < rows; ++i) {
                const T a = sign * t[i][e];
                if (a > tol && !is_free(basic[i])) {
                    step = damp::min(step, (t[i][kRhs] + slack) / a);
                }
            }
            size_t r = M;
            T      most{0};
            for (size_t i = 0; i < rows; ++i) {
                const T a = sign * t[i][e];
                if (a > tol && !is_free(basic[i]) && t[i][kRhs] <= step * a && (r == M || (more ? a > most : basic[i] < basic[r]))) {
                    r = i;
                    most = a;
                }
            }
            if (r == M) {
                return false; // the rows do not bound the ball
            }
            t[r][kRhs] = damp::max(t[r][kRhs], T{0});
            pivot(r, e);
        }
        return false;
    }

    /** @brief Puts the distance to facet @p m in place of its slack, and returns its row, or M where the ball touches the facet. */
    constexpr size_t distance_to(size_t m) {
        T* const z = t[M];
        for (size_t i = 0; i < rows; ++i) {
            if (basic[i] == m) { // the distance to the facet is its slack and the radius
                add_row(t[i], T{1}, z);
                basic[i] = kFixed;
                return i;
            }
        }
        for (size_t j = 0; j <= N; ++j) {
            if (nonbasic[j] == m) { // the ball touches the facet: its slack is the distance less the radius
                const T k = T{1} / (T{1} - z[j]);
                for (size_t c = 0; c < kCols; ++c) {
                    z[c] *= k;
                }
                for (size_t i = 0; i < rows; ++i) {
                    add_row(t[i], t[i][j], z);
                }
                nonbasic[j] = kFixed;
                break;
            }
        }
        return M;
    }

    /** @brief The dual simplex: takes the variable of row @p r (M for none) to 0, then each negative slack, until the radius is the largest or at most @p least. */
    constexpr bool settle(size_t r, T least) {
        const T* const z = t[M];
        for (size_t it = 0; it < cap; ++it) {
            if (r == M) { // the slack that is the most negative
                T worst = -tol;
                for (size_t i = 0; i < rows; ++i) {
                    if (t[i][kRhs] < worst && !is_free(basic[i])) {
                        worst = t[i][kRhs];
                        r = i;
                    }
                }
            }
            if (r == M || z[kRhs] <= least) {
                return true;
            }
            // the longest step that leaves every multiplier met to `slack`, then the largest pivot among those it reaches
            const T* const row = t[r];
            const T        sign = (basic[r] == kFixed) ? T{1} : T{-1}; // the distance falls to 0, a slack rises to it
            T              step = damp::numeric_limits<T>::max();
            const auto     entry = [&](size_t j) { return is_free(nonbasic[j]) ? damp::abs(row[j]) : ((nonbasic[j] == kFixed) ? T{0} : sign * row[j]); };
            for (size_t j = 0; j <= N; ++j) {
                const T a = entry(j);
                if (a > tol) {
                    step = damp::min(step, (z[j] + slack) / a);
                }
            }
            size_t e = kCols;
            T      most = tol;
            for (size_t j = 0; j <= N; ++j) {
                const T a = entry(j);
                if (a > most && z[j] <= step * a) {
                    e = j;
                    most = a;
                }
            }
            if (e == kCols) {
                return false; // no multiplier to trade: rounding, since a facet's plane always holds a point
            }
            pivot(r, e);
            r = M;
        }
        return false;
    }

    /** @brief The tableau's answer, on facet @p m or on none (M), checked on the data: a point for a radius above @p least, a bound for one at or below it. */
    [[nodiscard]] constexpr BallAnswer<N, T> prove(const Matrix<M, N, T>& P, const ColVec<M, T>& q, size_t n, size_t m, T least) const {
        const T          room = T{16} * slack;
        BallAnswer<N, T> out{};
        out.radius = t[M][kRhs];
        if (out.radius > least) {
            out.centre = from;
            for (size_t i = 0; i < rows; ++i) {
                if (basic[i] >= M && basic[i] != kFixed) {
                    out.centre(basic[i] - M) += t[i][kRhs];
                }
            }
            out.proven = true;
            for (size_t i = 0; i < n && out.proven; ++i) {
                const T v = clearance(P, q, i, out.centre);
                out.proven = relaxed[i] || ((i == m) ? damp::abs(v) <= room : v >= out.radius - damp::max(room, out.radius / T{8}));
            }
            return out;
        }
        // Σ y·(row) over the rows the ball touches: t·Σ y + (Pᵀy)·s ≤ qᵀy, y of either sign on the facet's own row
        ColVec<N, T> Pty{};
        T            bound{0};
        T            sum{0};
        T            total{0};
        for (size_t j = 0; j <= N; ++j) {
            const bool own = nonbasic[j] == kFixed;
            const T    y = own ? t[M][j] : damp::max(t[M][j], T{0});
            if (y == T{0} || is_free(nonbasic[j])) {
                continue;
            }
            const size_t i = own ? m : nonbasic[j];
            for (size_t c = 0; c < N; ++c) {
                Pty(c) += y * P(i, c);
            }
            bound += y * clearance(P, q, i, from);
            sum += own ? T{0} : y;
            total += damp::abs(y);
        }
        T deficit = damp::abs(T{1} - sum);
        for (size_t c = 0; c < N; ++c) {
            deficit = damp::max(deficit, damp::abs(Pty(c)));
        }
        out.proven = damp::max(deficit, bound - out.radius) <= room * (T{1} + total);
        return out;
    }
};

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

/** @brief Whether the region @p r holds @p s, no facet violated by more than @p tol. */
template<size_t NTH, size_t NL, size_t NF_max, typename T>
[[nodiscard]] constexpr bool region_holds(const SRegion<NTH, NL, NF_max, T>& r, const ColVec<NTH, T>& s, T tol) {
    for (size_t f = 0; f < r.facets; ++f) {
        T v = -r.q(f);
        for (size_t i = 0; i < NTH; ++i) {
            v += r.P(f, i) * s(i);
        }
        if (v > tol) {
            return false;
        }
    }
    return true;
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
 * there, and its crossing starts there; any other takes an LP, the largest ball within its facet, a
 * pivot or two from the region's own (LargestBall), and a row found redundant leaves the LPs after it.
 * Each facet that is not on the box is then crossed: a point a step past the centre of its ball lies
 * either in a region already found, outside the QP's feasible set, or in a region not found yet, whose
 * active set the QP at that point gives. A point whose QP's active set gives no full-dimensional region that holds it, one
 * found already included (degeneracy: an active row with a zero multiplier, or a region too thin), is
 * tried again at ten and a hundred times the step.
 *
 * The certificate of coverage (status ok) is that regions, or the edge of the feasible set, lie past all
 * of every facet inside the box, not at its crossing alone. A region whose active set differs by one row
 * does: that row is tight, or its multiplier 0, all over the facet, where both sets give the optimizer.
 * Otherwise the active rows on the facet may be dependent, and several regions may share it. The part of
 * the facet beyond each side of the region found is then an LP on the facet's tableau, and one that holds a
 * ball is crossed at its centre in turn, until nothing is left. A piece thinner than the crossing's step,
 * 16·√ε, is not looked at. The feasible set is convex, so its edge past one point is its edge past the facet.
 *
 * It fails (not_converged) when the regions or a region's facets overflow their capacity, when the pieces
 * of a shared facet nest more than 8 deep, when the QP at s = 0 or at a crossing is not solved, when a
 * crossing finds no region, or when an LP does not end or its answer is not proven on its data: a facet
 * dropped on a wrong answer would give the region its neighbour's ground.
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
        ColVec<NG, T>       b = qp.w + (qp.S * s);
        for (size_t j = 0; j < NG; ++j) {
            b(j) = qp.live[j] ? b(j) : unbounded_bound<T>();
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
    const auto build = [&](const ColVec<NTH, T>& s, const damp::array<bool, NG>& act, Region& reg, Matrix<NF_max, NTH, T>& centre, damp::array<bool, NF_max>& boxed) -> bool {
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
            const T dist = off / len;
            q(n) = dist;
            for (size_t m = 0; m < n; ++m) { // the same facet twice: keep the first
                bool same = damp::abs(q(m) - dist) <= tiny;
                for (size_t i = 0; i < NTH && same; ++i) {
                    same = damp::abs(P(m, i) - P(n, i)) <= tiny;
                }
                if (same) {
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
                p(m) = -qp.S(j, m);
                for (size_t i = 0; i < NZ; ++i) {
                    p(m) += qp.G(j, i) * Zs(i, m);
                }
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

        LargestBall<NCAND, NTH, T> ball{};
        const auto                 inner = ball.in_region(P, q, n, s, thin);
        if (!inner.proven || !(inner.radius > thin)) {
            return false; // empty, or lower-dimensional
        }
        reg = Region{};
        const ColVec<NTH, T>& middle = inner.centre;
        const auto            keep = [&](size_t m, const ColVec<NTH, T>& at) -> bool {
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
                if (o == m || ball.relaxed[o]) {
                    continue;
                }
                T v = -q(o);
                for (size_t i = 0; i < NTH; ++i) {
                    v += P(o, i) * foot(i);
                }
                apart = v < -clear;
            }
            if (apart) {
                if (!keep(m, foot)) {
                    return false;
                }
                continue;
            }
            const auto face = ball.on_facet(P, q, n, m, tiny);
            if (!face.proven) {
                return false; // unknown whether the facet bounds the region: dropping it could give the region its neighbour's ground
            }
            if (!(face.radius > tiny)) { // redundant: the facet holds no ball, and the LPs after it drop its row
                if (!ball.relax(m)) {
                    return false;
                }
                continue;
            }
            if (!keep(m, face.centre)) {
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

    constexpr size_t kEdge = NR_max;     // no region: the edge of the QP's feasible set
    constexpr size_t kBox = NR_max + 1;  // no region: past the box
    constexpr size_t kNone = NR_max + 2; // no region found where there is one

    // the region that holds s, from the QP's active set there, found already or added: its index, kEdge, or kNone
    const auto take = [&](const ColVec<NTH, T>& s) -> size_t {
        damp::array<bool, NG> act{};
        const QPStatus        qs = active_at(s, act);
        if (qs != QPStatus::Success) {
            return (qs == QPStatus::Infeasible) ? kEdge : kNone;
        }
        for (size_t r = 0; r < out.count; ++r) {
            bool same = true;
            for (size_t j = 0; j < NG && same; ++j) {
                same = actives[r][j] == act[j];
            }
            if (same) {
                return region_holds(out.regions[r], s, thin) ? r : kNone; // found already, where it holds s
            }
        }
        if (out.count == NR_max) {
            overflow = true;
            return kNone;
        }
        Region                    reg{};
        Matrix<NF_max, NTH, T>    centre{};
        damp::array<bool, NF_max> boxed{};
        if (!build(s, act, reg, centre, boxed) || !region_holds(reg, s, thin)) {
            return kNone;
        }
        out.regions[out.count] = reg;
        actives[out.count] = act;
        centres[out.count] = centre;
        on_box[out.count] = boxed;
        return out.count++;
    };

    // the region past the point `at` of a facet with the unit normal `out_of`, a step along it, or ten or a hundred: its
    // index, kEdge, kNone, or kBox, with the strip along the box's side that the step leaves it from as a region of one side
    const auto cross = [&](const ColVec<NTH, T>& at, const ColVec<NTH, T>& out_of, Region& strip) -> size_t {
        T h = step;
        for (size_t attempt = 0; attempt < 3 && !overflow; ++attempt, h *= T{10}) {
            ColVec<NTH, T> s{};
            for (size_t i = 0; i < NTH; ++i) {
                s(i) = at(i) + (h * out_of(i));
                if (damp::abs(s(i)) > T{1}) {
                    strip.facets = 1;
                    strip.P(0, i) = (s(i) > T{0}) ? T{-1} : T{1};
                    strip.q(0) = h - T{1};
                    return kBox;
                }
            }
            for (size_t m = 0; m < out.count; ++m) {
                if (region_holds(out.regions[m], s, tiny)) {
                    return m;
                }
            }
            const size_t found = take(s);
            if (found != kNone) {
                return found;
            }
        }
        return kNone;
    };

    // Whether `past`, what `cross` found past the point `at` of a facet of region r, lies past all of it. A region does where
    // it holds the point and the two active sets differ by one row: that row is tight, or its multiplier 0, all over the
    // facet, and both sets then give the optimizer there. The edge of the feasible set, which is convex, does too
    const auto meets_whole = [&](size_t r, size_t past, const ColVec<NTH, T>& at) -> bool {
        if (past >= NR_max) {
            return past == kEdge;
        }
        size_t differ = 0;
        for (size_t j = 0; j < NG && differ < 2; ++j) {
            differ += (actives[r][j] != actives[past][j]) ? 1U : 0U;
        }
        return differ == 1 && region_holds(out.regions[past], at, thin);
    };

    // Whether regions lie past all of facet f of region r, `first` found past its centre (or the `strip`): what each one
    // leaves of the facet, the part beyond each of its sides, is crossed in turn, depth first
    const auto covered = [&](size_t r, size_t f, const ColVec<NTH, T>& out_of, size_t first, const Region& strip) -> bool {
        constexpr size_t kDeep = 8; // cuts of the facet at most, one inside the other
        constexpr size_t kRows = NF_max + kDeep;
        const Region     own = out.regions[r];

        Matrix<kRows, NTH, T> P{}; // the facets of region r, then the cuts
        ColVec<kRows, T>      q{};
        ColVec<NTH, T>        at{};
        for (size_t i = 0; i < NTH; ++i) {
            for (size_t m = 0; m < own.facets; ++m) {
                P(m, i) = own.P(m, i);
            }
            at(i) = centres[r](f, i);
        }
        for (size_t m = 0; m < own.facets; ++m) {
            q(m) = own.q(m);
        }
        damp::array<LargestBall<kRows, NTH, T>, kDeep + 1> piece{}; // the facet, and what each cut leaves of it
        damp::array<Region, kDeep + 1>                     past{};  // the region found past each
        damp::array<size_t, kDeep + 1>                     next{};  // that region's side to look beyond
        damp::array<T, kDeep + 1>                          gap{};   // how far past the piece that region begins, under a step
        // the region found past the point s of a piece, which goes on the stack
        const auto push = [&](size_t depth, const Region& other, const ColVec<NTH, T>& s) {
            past[depth] = other;
            next[depth] = 0;
            gap[depth] = T{0};
            for (size_t k = 0; k < other.facets; ++k) {
                T v = -other.q(k);
                for (size_t i = 0; i < NTH; ++i) {
                    v += other.P(k, i) * s(i);
                }
                gap[depth] = damp::max(gap[depth], v);
            }
        };
        // a side on one of region r's own bounds the facet too: nothing of it lies beyond
        const auto shared = [&](const Region& other, size_t k) -> bool {
            for (size_t m = 0; m < own.facets; ++m) {
                const T sign = (m == f) ? T{-1} : T{1};
                T       apart = damp::abs(own.q(m) - (sign * other.q(k)));
                for (size_t i = 0; i < NTH && apart <= thin; ++i) {
                    apart += damp::abs(own.P(m, i) - (sign * other.P(k, i)));
                }
                if (apart <= thin) {
                    return true;
                }
            }
            return false;
        };

        if (!piece[0].in_region(P, q, own.facets, at, thin).proven) {
            return false;
        }
        const auto whole = piece[0].to_facet(P, q, own.facets, f, step);
        if (!whole.proven || !(whole.radius > step)) {
            return whole.proven;
        }
        size_t depth = 0;
        push(depth, (first < NR_max) ? out.regions[first] : strip, at);
        while (true) {
            if (next[depth] == past[depth].facets) {
                if (depth == 0) {
                    return true;
                }
                --depth;
                continue;
            }
            const size_t k = next[depth]++;
            if (shared(past[depth], k)) {
                continue;
            }
            const size_t cut = own.facets + depth;
            for (size_t i = 0; i < NTH; ++i) {
                P(cut, i) = -past[depth].P(k, i);
            }
            q(cut) = -(past[depth].q(k) + gap[depth]);
            piece[depth + 1] = piece[depth];
            auto left = piece[depth + 1].beyond(P, q, cut + 1, f, step);
            if (!left.proven) { // the pivots add up on a thin piece: once more, from nothing
                piece[depth + 1] = LargestBall<kRows, NTH, T>{};
                static_cast<void>(piece[depth + 1].in_region(P, q, cut + 1, at, thin));
                left = piece[depth + 1].to_facet(P, q, cut + 1, f, step);
            }
            if (!left.proven) {
                return false;
            }
            if (!(left.radius > step)) {
                continue;
            }
            Region       edge{};
            const size_t found = cross(left.centre, out_of, edge);
            if (meets_whole(r, found, left.centre)) {
                continue;
            }
            if (found == kNone || ++depth == kDeep) {
                return false;
            }
            push(depth, (found < NR_max) ? out.regions[found] : edge, left.centre);
        }
    };

    if (take(ColVec<NTH, T>{}) != 0) {
        out.status = DesignStatus::not_converged;
        return out;
    }
    for (size_t r = 0; r < out.count; ++r) { // the regions list is the queue: out.count grows as they are found
        for (size_t f = 0; f < out.regions[r].facets; ++f) {
            if (on_box[r][f]) {
                continue;
            }
            ColVec<NTH, T> at{};
            ColVec<NTH, T> out_of{};
            for (size_t i = 0; i < NTH; ++i) {
                at(i) = centres[r](f, i);
                out_of(i) = out.regions[r].P(f, i);
            }
            Region       strip{};
            const size_t past = cross(at, out_of, strip);
            if (past == kNone || (!meets_whole(r, past, at) && !covered(r, f, out_of, past, strip))) {
                out.status = DesignStatus::not_converged; // a gap: no region found past a part of this facet, or no room for it
                return out;
            }
        }
    }
    out.status = DesignStatus::ok;
    return out;
}

} // namespace damp::design::detail
