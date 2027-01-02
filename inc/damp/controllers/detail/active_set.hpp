// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

// IWYU pragma: private, include "damp/design/qp.hpp"

/**
 * @file active_set.hpp
 * @brief The Goldfarb–Idnani dual active-set iteration on a factored Hessian (detail::gi_iterate):
 *        what WarmStartActiveSetSolver runs on a tick, and design::solve_qp once
 */

#include "damp/backend.hpp"
#include "damp/design/qp_types.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/law.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/decomposition.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {

namespace detail {

/**
 * @brief The status of a solve whose Hessian did not factor: NonFinite when @p H holds a NaN or
 *        ±Inf (which the factorization refuses by its bits), NotPositiveDefinite otherwise. Read
 *        only on that failure, so a solve that factors pays nothing for it.
 */
template<size_t NV, typename T>
constexpr QPStatus factor_failure(const Matrix<NV, NV, T>& H) {
    return all_finite(H) ? QPStatus::NotPositiveDefinite : QPStatus::NonFinite;
}

/**
 * @brief Floor on the sine of the angle between a constraint normal and the span of the active
 *        ones, in the metric of H⁻¹: at or below it the normal counts as dependent on them.
 *
 * 8·(KMAX+1)·ε. Rotating a normal ñ into the basis of the active set leaves a roundoff of at
 * most about (KMAX+1)·ε·‖ñ‖ in each coordinate of its free part, and far less in practice: the
 * dependent rows of a soft-constrained MPC (11 variables, single precision) read 6ε, a sixteenth
 * of the floor. The floor decides between a primal step and a dual one; the point of a full
 * step is recomputed from the factors and does not use the length it tested (gi_active_set).
 * Relative to ‖ñ‖, so it does not change with the scale of H, f, A or b.
 */
template<size_t KMAX, typename T>
[[nodiscard]] constexpr T dependence_tol() {
    return static_cast<T>(KMAX + 1) * T{8} * eps<T>();
}

/**
 * @brief Orthogonal factorization of the active constraint normals in the metric of H⁻¹
 *
 * With H = LLᵀ and y = Lᵀx, a constraint nᵀx ≥ β reads ñᵀy ≥ β with ñ = L⁻¹n, and
 * nᵢᵀH⁻¹nⱼ = ñᵢᵀñⱼ: in y the QP is a least-distance problem. The k active ñ are the columns of
 * @f[
 *   \tilde N = Q^\top R,
 * @f]
 * the k rows of Q orthonormal and R upper triangular. Only the directions of the active normals are
 * held: the free ones are what a vector leaves once its part along them is taken off. A candidate
 * ñ splits so into its coordinates c = Qñ (its coefficients on the active normals are r = R⁻¹c) and
 * its free part ñ − Qᵀc, whose length is ‖ñ‖ times the sine of the angle to their span (Split). Every
 * operation costs O(k·NV): with few of many variables' limits active, as in an MHE's window, that is
 * far below the O(NV²) of an orthogonal factor of all of ℝ^NV. Q is kept apart from L (the paper
 * holds J = L⁻ᵀQ): a normal costs one triangular solve, and no inverse of L is formed.
 *
 * What it guards against:
 *
 * - One pass of Gram–Schmidt leaves ε·‖ñ‖ of the active directions in the free part, which is not
 *   orthogonal to them where the sine is small. The second pass takes that off, so the rows of Q
 *   stay orthonormal to ε down to dependence_tol().
 * - Nothing is formed from the Gram matrix ÑᵀÑ = NᵀH⁻¹N. Its Cholesky factor sees the square of
 *   that sine, so it tells a dependent normal from an independent one only down to an angle of
 *   √ε, 3·10⁻⁴ in single precision; the orthogonal factors resolve ε.
 *
 * A normal joins with its free part as the next row, and leaves by a sweep of Givens rotations. The
 * reciprocals of R's diagonal are kept as R changes, one division per entry written, so the
 * substitutions against R multiply: a tick's solve divides once per active-set change, not once
 * per entry of every substitution.
 *
 * @see "A numerically stable dual method for solving strictly convex quadratic programs"
 *      (Goldfarb & Idnani, 1983), Mathematical Programming 27: the factors of the active set, and
 *      their updates when a constraint is added or dropped
 * @see "Reorthogonalization and Stable Algorithms for Updating the Gram-Schmidt QR Factorization"
 *      (Daniel, Gragg, Kaufman & Stewart, 1976), Mathematics of Computation 30(136): the thin
 *      factors, a column added to them by a second pass and removed by rotations
 */
template<size_t NV, size_t KMAX, typename T>
struct ActiveNormals {
    Matrix<KMAX, NV, T>   Q{unfilled};        ///< Orthonormal rows, the first k spanning the active normals: all of it that is read
    Matrix<KMAX, KMAX, T> R{unfilled};        ///< Upper triangular on its leading k × k block, all of it that is read
    ColVec<KMAX, T>       inv_diag{unfilled}; ///< 1/R(i, i) on the leading k entries, kept as R changes
    size_t                k{0};               ///< Active normals, ≤ KMAX

    /** @brief A candidate normal split on the active ones, ñ = Qᵀc + free */
    struct Split {
        ColVec<KMAX, T> c{};    ///< Its coordinates on the rows of Q, the first k entries
        ColVec<NV, T>   free{}; ///< Its free part, orthogonal to the active normals: the primal step direction LᵀΔx
    };

    /** @brief The split of @p v: two passes of modified Gram–Schmidt against the active normals */
    constexpr Split split(const ColVec<NV, T>& v) const {
        const size_t n = (k < KMAX) ? k : KMAX; // provable index bound for the optimizer
        Split        out{.free = v};
        for (size_t pass = 0; pass < 2; ++pass) {
            for (size_t j = 0; j < n; ++j) {
                const T along = dot_row(j, out.free);
                out.c(j) += along;
                add_row(out.free, -along, j);
            }
        }
        return out;
    }

    /** @brief r = R⁻¹c: the least-squares coefficients of a split normal on the active ones */
    constexpr ColVec<KMAX, T> coefficients(const Split& s) const {
        const size_t    n = (k < KMAX) ? k : KMAX; // provable index bound for the optimizer
        ColVec<KMAX, T> r{};
        for (size_t ii = n; ii > 0; --ii) {
            const size_t i = ii - 1;
            T            sum = s.c(i);
            for (size_t j = i + 1; j < n; ++j) {
                sum -= R(i, j) * r(j);
            }
            r(i) = sum * inv_diag(i);
        }
        return r;
    }

    /**
     * @brief The split normal @p s joins the active set: its free part, scaled to length 1, is the new
     *        row of Q, and (c, ‖free‖) the new column of R
     *
     * @param s       The normal, split
     * @param free_sq ‖free‖², which the caller has checked is not zero
     */
    constexpr void append(const Split& s, T free_sq) {
        if (k >= KMAX) {
            return; // the column would fall outside the fixed-size factor
        }
        const T len = damp::sqrt(free_sq);
        const T inv = T{1} / len;
        for (size_t i = 0; i < NV; ++i) {
            Q(k, i) = s.free(i) * inv;
        }
        for (size_t i = 0; i < k; ++i) {
            R(i, k) = s.c(i);
        }
        R(k, k) = len;
        inv_diag(k) = inv;
        ++k;
    }

    /**
     * @brief Active normal @p drop leaves: the columns after it shift left, and one Givens rotation
     *        per shifted column restores the triangle. @p s, a split candidate, turns with Q, and takes
     *        the direction that leaves into its free part.
     */
    constexpr void remove(size_t drop, Split& s) {
        if (k == 0 || k > KMAX || drop >= k) {
            return;
        }
        const size_t last = k - 1;
        for (size_t j = drop; j < last; ++j) {
            for (size_t i = 0; i <= j + 1; ++i) {
                R(i, j) = R(i, j + 1);
            }
        }
        for (size_t j = drop; j < last; ++j) {
            const T h = plain_hypot(R(j, j), R(j + 1, j)); // as add() sums the squares of the same columns
            if (!(h > T{0})) {
                inv_diag(j) = T{0}; // a zero column, which a normal that joined never leaves: no reciprocal to keep
                continue;           // nothing below the diagonal to remove
            }
            const T inv_h = T{1} / h;
            const T cs = R(j, j) * inv_h;
            const T sn = R(j + 1, j) * inv_h;
            R(j, j) = h;
            inv_diag(j) = inv_h;
            R(j + 1, j) = T{0};
            for (size_t col = j + 1; col < last; ++col) {
                const T top = R(j, col);
                const T bottom = R(j + 1, col);
                R(j, col) = (cs * top) + (sn * bottom);
                R(j + 1, col) = (cs * bottom) - (sn * top);
            }
            for (size_t i = 0; i < NV; ++i) {
                const T upper = Q(j, i);
                const T lower = Q(j + 1, i);
                Q(j, i) = (cs * upper) + (sn * lower);
                Q(j + 1, i) = (cs * lower) - (sn * upper);
            }
            const T upper = s.c(j);
            const T lower = s.c(j + 1);
            s.c(j) = (cs * upper) + (sn * lower);
            s.c(j + 1) = (cs * lower) - (sn * upper);
        }
        add_row(s.free, s.c(last), last);
        k = last;
    }

    /**
     * @brief The point of the active face nearest y₀: y₀ − Qᵀ(Q·y₀) + QᵀR⁻ᵀβ
     *
     * The minimizer of the QP with the active constraints ñₐᵀy = βₐ held as equalities, from the
     * factors alone: the free part of y₀, and the part along the active normals that meets them.
     *
     * A free part within the roundoff of y₀, (KMAX+1)·ε of its largest entry, is 0 wherever it is within
     * the roundoff of its own terms (drop_roundoff). Where the active normals span ℝ^NV or y₀ lies in
     * their span, nothing else is left of it, and the point would be off by the roundoff of y₀ where it
     * should meet its rows to the roundoff of its own terms: at a point of 0, a vertex of limits at 0, no
     * row would be met. An entry the active normals barely reach keeps its digits, however small beside
     * y₀: it can be a real part of the answer.
     *
     * @see "Numerical Optimization" (Nocedal & Wright, 2006), §16.2: the minimizer on a set of active
     *      constraints
     */
    constexpr ColVec<NV, T> nearest(const ColVec<NV, T>& y0, const ColVec<KMAX, T>& beta) const {
        constexpr T   roundoff = static_cast<T>(KMAX + 1) * eps<T>();
        const size_t  n = (k < KMAX) ? k : KMAX; // provable index bound for the optimizer
        ColVec<NV, T> y = y0;
        for (size_t j = 0; j < n; ++j) {
            add_row(y, -dot_row(j, y), j);
        }
        T largest{0};
        T left{0};
        for (size_t i = 0; i < NV; ++i) {
            largest = damp::max(largest, damp::abs(y0(i)));
            left = damp::max(left, damp::abs(y(i)));
        }
        if (left <= roundoff * largest) {
            drop_roundoff(y, y0, largest);
        }
        add_range(y, beta);
        return y;
    }

    /** @brief QᵀR⁻ᵀ·rhs: the shortest y with ñₐᵀy = rhsₐ on every active normal */
    constexpr ColVec<NV, T> shortest(const ColVec<KMAX, T>& rhs) const {
        ColVec<NV, T> y{};
        add_range(y, rhs);
        return y;
    }

private:
    /**
     * @brief Zeroes each entry of the free part @p y of @p y0 within the roundoff of its own terms
     *
     * Entry i of y₀ − Qᵀ(Q·y₀) is y₀ᵢ less, for each of the k rows, Qⱼᵢ times the row's dot product with
     * y, whose terms sum to at most ‖y₀‖ ≤ √NV·max|y₀| (@p largest): its roundoff is at most
     * @f[
     *   (NV + k + 1)\,\varepsilon \Big(|y_{0,i}| + \sqrt{NV}\,\max|y_0| \sum_j |Q_{ji}|\Big).
     * @f]
     * An entry past it is a real part of the answer, which the active normals barely reach: one they do
     * not reach at all is y₀ᵢ itself, exact.
     */
    constexpr void drop_roundoff(ColVec<NV, T>& y, const ColVec<NV, T>& y0, T largest) const {
        constexpr T  root_nv = damp::sqrt(static_cast<T>(NV));
        const size_t n = (k < KMAX) ? k : KMAX; // provable index bound for the optimizer
        const T      tol = static_cast<T>(NV + n + 1) * eps<T>();
        const T      dot_terms = root_nv * largest;
        for (size_t i = 0; i < NV; ++i) {
            T reach{0};
            for (size_t j = 0; j < n; ++j) {
                reach += damp::abs(Q(j, i));
            }
            const bool unresolved = damp::abs(y(i)) <= tol * (damp::abs(y0(i)) + (dot_terms * reach));
            y(i) = unresolved ? T{0} : y(i);
        }
    }

    /**
     * @brief @p y plus QᵀR⁻ᵀ·@p rhs
     *
     * The forward substitution is backward stable: the active constraints are met to the
     * roundoff of the terms of Rᵀ(R⁻ᵀ·rhs), however close to dependent the normals are.
     */
    constexpr void add_range(ColVec<NV, T>& y, const ColVec<KMAX, T>& rhs) const {
        const size_t    n = (k < KMAX) ? k : KMAX; // provable index bound for the optimizer
        ColVec<KMAX, T> w{};
        for (size_t i = 0; i < n; ++i) {
            T sum = rhs(i);
            for (size_t j = 0; j < i; ++j) {
                sum -= R(j, i) * w(j);
            }
            w(i) = sum * inv_diag(i);
            add_row(y, w(i), i);
        }
    }

    /** @brief Row @p j of Q times @p v */
    [[nodiscard]] constexpr T dot_row(size_t j, const ColVec<NV, T>& v) const {
        T dot{0};
        for (size_t i = 0; i < NV; ++i) {
            dot += Q(j, i) * v(i);
        }
        return dot;
    }

    /** @brief @p v plus @p weight times row @p j of Q */
    constexpr void add_row(ColVec<NV, T>& v, T weight, size_t j) const {
        for (size_t i = 0; i < NV; ++i) {
            v(i) += weight * Q(j, i);
        }
    }
};

/**
 * @brief Sine above which a normal is independent of the active ones in any metric: √(64·(KMAX+1)·ε)
 *
 * The square of a sine at this level is what a Gram factor resolves. Between dependence_tol()
 * and this, the metric of H⁻¹ alone does not tell a row that a heavy weight hides from the
 * roundoff of a dependent row, which grows with the conditioning of L; the row itself does
 * (row_stands_clear).
 *
 * Its limit: row_stands_clear takes this as its tolerance too, so a row that reaches a heavily
 * weighted variable only through a coefficient below it, against the row's largest, reads as
 * dependent. In float that is about 5·10⁻³ (more with more active rows), and a feasible problem
 * that can only meet such a row through that variable can end Infeasible. In double the level
 * is about 10⁻⁷.
 */
template<size_t KMAX, typename T>
[[nodiscard]] constexpr T clear_tol() {
    return damp::sqrt(static_cast<T>(KMAX + 1) * T{64} * eps<T>());
}

/** @brief The smallest unsigned type that holds the row indices of a QP with @p NI rows and NI itself, which names no row. */
template<size_t NI>
using qp_row_t = damp::conditional_t<(NI < 256), uint8_t, damp::conditional_t<(NI < 65536), uint16_t, size_t>>;

/** @brief Whether a QP's rows bound aᵀx on one side, aᵀx ≤ b, or on two, l ≤ aᵀx ≤ u (QPSides). */
enum class Sided : uint8_t {
    one, ///< Rows aᵀx ≤ b, each one side
    two, ///< Rows l ≤ aᵀx ≤ u of a TwoSidedRows, each two sides
};

/**
 * @brief The constraints of a QP as the active set reads them: each a side aₛᵀx ≤ βₛ
 *
 * One-sided (Sided::one), side s is row s of A x ≤ b. Two-sided, a row of TwoSidedRows is two
 * sides, s = i its upper one and s = NI + i its lower one, −aᵢ with a coefficient of its own on
 * the last variable and the bound −lᵢ. References to the caller's data: nothing is copied.
 */
template<size_t NV, size_t NI_, typename T, Sided S>
struct QPSides {
    static constexpr bool   kTwoSided = (S == Sided::two); ///< Each row is two sides
    static constexpr size_t NI = NI_;                      ///< Rows
    static constexpr size_t NS = kTwoSided ? 2 * NI : NI;  ///< Sides
    static constexpr size_t last = NV - 1;                 ///< The column a row's two sides do not share
    using Row = qp_row_t<2 * NI>;                          ///< Holds a side's index, either way

    const Matrix<NI, NV, T>& A;                     ///< The rows
    const ColVec<NI, T>&     upper;                 ///< Their upper bounds
    const ColVec<NI, T>*     lower{nullptr};        ///< Their lower bounds (two-sided)
    const ColVec<NI, T>*     lower_offset{nullptr}; ///< The lower sides' offsets on the last variable (two-sided)

    /** @brief The lower side of row @p i on the last variable (two-sided), TwoSidedRows::lower_last. */
    [[nodiscard]] constexpr T lower_last(size_t i) const { return (*lower_offset)(i)-A(i, last); }

    /** @brief The row of side @p s. */
    [[nodiscard]] static constexpr size_t row(size_t s) { return (kTwoSided && s >= NI) ? s - NI : s; }

    /** @brief The bound βₛ of side @p s: uᵢ, or −lᵢ. */
    [[nodiscard]] constexpr T bound(size_t s) const {
        if constexpr (kTwoSided) {
            return (s >= NI) ? -(*lower)(s - NI) : upper(s);
        } else {
            return upper(s);
        }
    }

    /** @brief aₛ, the coefficients of side @p s. */
    constexpr ColVec<NV, T> normal(size_t s) const {
        const size_t  i = row(s);
        ColVec<NV, T> a{unfilled};
        if constexpr (kTwoSided) {
            const T sign = (s >= NI) ? T{-1} : T{1};
            for (size_t c = 0; c < NV; ++c) {
                a(c) = sign * A(i, c);
            }
            a(last) += (s >= NI) ? (*lower_offset)(i) : T{0};
        } else {
            for (size_t c = 0; c < NV; ++c) {
                a(c) = A(i, c);
            }
        }
        return a;
    }
};

/**
 * @brief Whether side @p p stands clear of the first @p k active ones as a row: the largest
 *        entry of aₚ − Σ rₐaₐ against @p tol of the largest column's terms
 *
 * Linear dependence does not depend on the metric. With r the coefficients of nₚ on the active
 * normals in the metric of H⁻¹, a row dependent on them leaves only roundoff here, formed from
 * the rows as given; a row that reaches a variable the active rows do not leaves that entry
 * whole, however heavily H weights the variable.
 */
template<typename Sides, size_t KMAX, typename T, typename Row>
[[nodiscard]] constexpr bool row_stands_clear(
    const Sides&                  sides,
    const damp::array<Row, KMAX>& active,
    const ColVec<KMAX, T>&        r,
    size_t                        k,
    size_t                        p,
    T                             tol
) {
    k = (k < KMAX) ? k : KMAX; // provable index bound for the optimizer
    ColVec<Sides::last + 1, T> rest{};
    ColVec<Sides::last + 1, T> size{};
    for (size_t j = 0; j <= k; ++j) { // aₚ, then each active row off it
        const auto n = sides.normal((j == 0) ? p : active[j - 1]);
        const T    weight = (j == 0) ? T{-1} : r(j - 1);
        for (size_t v = 0; v <= Sides::last; ++v) {
            const T term = weight * n(v);
            rest(v) -= term;
            size(v) += damp::abs(term);
        }
    }
    T res{0};
    T res_mag{0};
    for (size_t v = 0; v <= Sides::last; ++v) {
        res = damp::max(res, damp::abs(rest(v)));
        res_mag = damp::max(res_mag, size(v));
    }
    return res > tol * res_mag;
}

/**
 * @brief Farkas certificate that candidate side @p p cannot be met with the active ones
 *
 * With r the coefficients of nₚ on the first @p k active normals, all at or below the ratio
 * test's floor, y = (−r, 1) ≥ 0 on (active, p). The rows are infeasible when Σ yᵢaᵢ ≈ 0 (the
 * row does not stand clear of the active ones by clear_tol(), row_stands_clear) and
 * Σ yᵢbᵢ < 0 past the roundoff of its terms, the bounds given negated, as the iteration holds
 * them: @p beta the active sides', @p beta_p side @p p's. Without it the normal is only close to dependent in the metric of
 * H⁻¹, and the problem may have a solution.
 */
template<typename Sides, size_t KMAX, typename T, typename Row>
[[nodiscard]] constexpr bool farkas_infeasible(
    const Sides&                  sides,
    const damp::array<Row, KMAX>& active,
    const ColVec<KMAX, T>&        r,
    const ColVec<KMAX, T>&        beta,
    T                             beta_p,
    size_t                        k,
    size_t                        p
) {
    constexpr T gap_tol = static_cast<T>(Sides::last + 2) * T{64} * eps<T>();
    k = (k < KMAX) ? k : KMAX; // provable index bound for the optimizer
    T gap = beta_p;
    T gap_mag = damp::abs(gap);
    for (size_t a = 0; a < k; ++a) {
        const T term = r(a) * beta(a);
        gap -= term;
        gap_mag += damp::abs(term);
    }
    return !row_stands_clear(sides, active, r, k, p, clear_tol<KMAX, T>()) && (gap > gap_tol * gap_mag);
}

/**
 * @brief The Cholesky factor of a QP's Hessian, H = LLᵀ, with the reciprocals of its diagonal in the
 *        diagonal's place
 *
 * The substitutions of a solve multiply by the reciprocals and never read L(i, i), so a factor kept across
 * solves (WarmStartActiveSetSolver) divides when it is set, never on a tick.
 */
template<size_t NV, typename T>
struct HessianFactor {
    Matrix<NV, NV, T> L{}; ///< Lower triangular, H = LLᵀ, but on its diagonal 1/L(i, i)

    /** @brief The factor in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr HessianFactor<NV, U> as() const {
        return convert<T, U>(*this);
    }

    /** @brief L⁻¹·@p rhs, by forward substitution */
    constexpr ColVec<NV, T> forward(const ColVec<NV, T>& rhs) const {
        ColVec<NV, T> out{};
        for (size_t i = 0; i < NV; ++i) {
            T sum = rhs(i);
            for (size_t j = 0; j < i; ++j) {
                sum -= L(i, j) * out(j);
            }
            out(i) = sum * L(i, i);
        }
        return out;
    }

    /** @brief L⁻ᵀ·@p rhs, by backward substitution on the rows of L */
    constexpr ColVec<NV, T> backward(const ColVec<NV, T>& rhs) const {
        ColVec<NV, T> out{};
        for (size_t ii = NV; ii > 0; --ii) {
            const size_t i = ii - 1;
            T            sum = rhs(i);
            for (size_t j = i + 1; j < NV; ++j) {
                sum -= L(j, i) * out(j);
            }
            out(i) = sum * L(i, i);
        }
        return out;
    }
};

/**
 * @brief The factor of the identity, for a QP whose Hessian is I (project_affine): its
 *        substitutions return their argument, which the compiler sees, so a solve on it factors
 *        nothing and does no triangular solve.
 */
template<size_t NV, typename T>
struct IdentityFactor {
    /** @brief I⁻¹·`rhs`: @p rhs */
    constexpr ColVec<NV, T> forward(const ColVec<NV, T>& rhs) const { return rhs; }

    /** @brief I⁻ᵀ·`rhs`: @p rhs */
    constexpr ColVec<NV, T> backward(const ColVec<NV, T>& rhs) const { return rhs; }
};

/** @brief The factor of @p H, or none when H does not factor. */
template<size_t NV, typename T>
[[nodiscard]] constexpr damp::optional<HessianFactor<NV, T>> factor_hessian(const Matrix<NV, NV, T>& H) {
    const auto L = mat::cholesky(H);
    if (!L) {
        return damp::nullopt;
    }
    HessianFactor<NV, T> out{.L = L.value()};
    for (size_t i = 0; i < NV; ++i) {
        out.L(i, i) = T{1} / out.L(i, i);
    }
    return out;
}

/**
 * @brief A power of two p with p·v ≤ max/8, and 2p·v above it: max/8 over @p v, rounded down to a
 *        power of two, with no division
 *
 * For v = m·2ᵉ, 1 ≤ m < 2, and max = (2 − ulp)·2ᴱ, p = 2^(E − 3 − e): p·v = m·2^(E − 3) is exact, and
 * at most (2 − ulp)·2^(E − 3) = max/8. The exponent fields subtract. p is a normal number for every v ≥ 1.
 *
 * @param v Finite, ≥ 1
 */
template<typename T>
[[nodiscard]] constexpr T eighth_of_max_over(T v) {
    if constexpr (sizeof(T) == 4 || sizeof(T) == 8) {
        using Bits = damp::conditional_t<sizeof(T) == 4, uint32_t, uint64_t>;
        constexpr Bits one = damp::bit_cast<Bits>(T{1});
        constexpr Bits exponent = one | damp::bit_cast<Bits>(T{2});                                  // the exponent field: 0b0111…1 and 0b1000…0, their fractions 0
        constexpr Bits top = damp::bit_cast<Bits>(damp::numeric_limits<T>::max() / T{8}) & exponent; // 2^(E − 3)
        return damp::bit_cast<T>((top + one) - (damp::bit_cast<Bits>(v) & exponent));
    } else {
        return (damp::numeric_limits<T>::max() / T{8}) / v;
    }
}

/**
 * @brief What a QP's scan reads of A that does not change with x: each row's roundoff weight, and
 *        the largest x the rows can be read at
 *
 * The weight of row i is (NV+1)·ε·‖aᵢ‖₁, the factor of ‖x‖∞ in its tolerance (gi_active_set). x_limit
 * holds what makes every slack bᵢ − aᵢᵀx finite without testing one: A finite, tested here by the
 * bits of its rows' norms, and ‖x‖∞ no larger than max/8 over the largest of them, rounded down to a
 * power of two (eighth_of_max_over), so no product or sum overflows. A row that is not finite leaves
 * it at −1, which no x meets.
 */
template<size_t NI, typename T>
struct QPRows {
    ColVec<NI, T> weight{};    ///< (NV+1)·ε·‖aᵢ‖₁: the factor of ‖x‖∞ in row i's tolerance, the larger of its two sides'
    T             x_limit{-1}; ///< The largest ‖x‖∞ every row's slack is finite at; −1 when a row is not finite

    /** @brief The rows of @p sides. */
    template<typename Sides>
    [[nodiscard]] static constexpr QPRows of(const Sides& sides) {
        constexpr T c_weight = static_cast<T>(Sides::last + 2) * eps<T>();
        QPRows      out{};
        T           largest{1}; // at least 1: x itself stays below max/8
        bool        finite = true;
        for (size_t i = 0; i < NI; ++i) {
            T norm = damp::abs(sides.A(i, Sides::last));
            if constexpr (Sides::NS > NI) {
                const T low = damp::abs(sides.lower_last(i));
                finite &= damp::isfinite(low);
                norm = damp::max(norm, low);
            }
            finite &= damp::isfinite(sides.A(i, Sides::last)); // by its bits: a max may drop a NaN
            for (size_t c = 0; c < Sides::last; ++c) {
                norm += damp::abs(sides.A(i, c));
            }
            finite &= damp::isfinite(norm);
            out.weight(i) = c_weight * norm;
            largest = damp::max(largest, norm);
        }
        if (finite) {
            out.x_limit = eighth_of_max_over(largest);
        }
        return out;
    }
};

/** @brief The most violated side a pass found: NS, with a slack of 0, when none is violated. */
template<typename T>
struct ViolatedSide {
    size_t side{};   ///< Its index, or NS
    T      slack{0}; ///< Its slack βₛ − aₛᵀx, < 0
};

/**
 * @brief Whether a side whose slack is @p s is violated past the roundoff of its own terms
 *        (gi_active_set): @p floor is the part of its tolerance that needs no x,
 *        slack_tol·|β| + weight·‖x‖∞, and the products' part, slack_tol·Σ|A(i,c)·x(c)|, is formed here
 */
template<typename Sides, size_t NV, typename T>
[[nodiscard]] constexpr bool side_violated(const Sides& sides, size_t i, T a_last, const ColVec<NV, T>& x, T s, T floor) {
    constexpr T slack_tol = static_cast<T>(NV + 1) * T{64} * eps<T>();
    T           size = damp::abs(a_last * x(Sides::last));
    for (size_t c = 0; c < Sides::last; ++c) {
        size += damp::abs(sides.A(i, c) * x(c));
    }
    return s < -(floor + (slack_tol * size));
}

/**
 * @brief The most violated of the first @p count sides @p list names, at @p x with ‖x‖∞ = @p x_max:
 *        the hinted ones, those already active passed over (@p in_active), or the active ones
 *        themselves (nullptr)
 */
template<typename Sides, size_t NV, size_t KMAX, typename T, typename Row>
[[nodiscard]] constexpr ViolatedSide<T> most_violated_listed(
    const Sides&                        sides,
    const ColVec<Sides::NI, T>&         weight,
    const damp::array<Row, KMAX>&       list,
    size_t                              count,
    const damp::array<bool, Sides::NS>* in_active,
    const ColVec<NV, T>&                x,
    T                                   x_max
) {
    constexpr T     skip = unbounded_bound<T>() / T{4};
    constexpr T     slack_tol = static_cast<T>(NV + 1) * T{64} * eps<T>();
    ViolatedSide<T> out{.side = Sides::NS};
    for (size_t g = 0; g < count && g < KMAX; ++g) {
        const size_t side = list[g];
        const T      beta = sides.bound(side);
        if (!(beta < skip) || (in_active != nullptr && (*in_active)[side])) {
            continue;
        }
        const auto a = sides.normal(side);
        T          s = beta;
        T          size = damp::abs(beta);
        for (size_t c = 0; c < NV; ++c) {
            const T term = a(c) * x(c);
            s -= term;
            size += damp::abs(term);
        }
        if (s < damp::min(out.slack, -((slack_tol * size) + (weight(Sides::row(side)) * x_max)))) {
            out = {side, s};
        }
    }
    return out;
}

/**
 * @brief The most violated side that is not active, at @p x with ‖x‖∞ = @p x_max
 *
 * Each row forms aᵢᵀx once, a multiply-add per column, for both of its sides. A side's slack is
 * first compared with the worst found so far and with the part of its tolerance that needs no
 * product; only one past both forms its products' part (side_violated). So a point that meets every
 * row costs one product per entry of A, and a side never costs more than its two passes.
 */
template<typename Sides, size_t NV, typename T>
[[nodiscard]] constexpr ViolatedSide<T> most_violated(
    const Sides& sides, const ColVec<Sides::NI, T>& weight, const damp::array<bool, Sides::NS>& in_active, const ColVec<NV, T>& x, T x_max
) {
    constexpr size_t last = Sides::last;
    constexpr T      skip = unbounded_bound<T>() / T{4};
    constexpr T      slack_tol = static_cast<T>(NV + 1) * T{64} * eps<T>();
    ViolatedSide<T>  out{.side = Sides::NS};
    for (size_t i = 0; i < Sides::NI; ++i) {
        // A sentinel side is not tested: its bound is finite (tested by its bits before the first scan).
        const T    u = sides.upper(i);
        const bool test_u = (u < skip) && !in_active[i];
        bool       test_l = false;
        if constexpr (Sides::NS > Sides::NI) {
            test_l = ((*sides.lower)(i) > -skip) && !in_active[Sides::NI + i];
        }
        if (!test_u && !test_l) {
            continue;
        }
        T ax{0};
        for (size_t c = 0; c < last; ++c) {
            ax += sides.A(i, c) * x(c);
        }
        const T roundoff = weight(i) * x_max;
        if (test_u) {
            const T s_u = (u - ax) - (sides.A(i, last) * x(last));
            const T floor_u = (slack_tol * damp::abs(u)) + roundoff;
            if (s_u < damp::min(out.slack, -floor_u) && side_violated(sides, i, sides.A(i, last), x, s_u, floor_u)) {
                out = {i, s_u};
            }
        }
        if constexpr (Sides::NS > Sides::NI) {
            if (test_l) {
                const T l = (*sides.lower)(i);
                const T a_last = sides.lower_last(i);
                const T s_l = (ax - l) - (a_last * x(last));
                const T floor_l = (slack_tol * damp::abs(l)) + roundoff;
                if (s_l < damp::min(out.slack, -floor_l) && side_violated(sides, i, a_last, x, s_l, floor_l)) {
                    out = {Sides::NI + i, s_l};
                }
            }
        }
    }
    return out;
}

/** @brief What the active-set iteration moves: the point, in y = Lᵀx and in x, and the active sides with the factors of their normals. */
template<size_t NV, size_t KMAX, typename T, typename Row>
struct ActiveSetIterate {
    ColVec<NV, T>              y0{};         ///< −L⁻¹f: the unconstrained minimizer, in y
    ColVec<NV, T>              y{};          ///< The point, Lᵀx
    ColVec<NV, T>              x{};          ///< The point
    ActiveNormals<NV, KMAX, T> normals;      ///< The factors of the active normals; normals.k of them
    damp::array<Row, KMAX>     active{};     ///< The active sides, in the factors' order
    damp::array<T, KMAX>       lam{};        ///< Their multipliers
    size_t                     iterations{}; ///< Active-set changes
};

/**
 * @brief The result of a solve that ended as @p status at @p it: for any but NonFinite the point,
 *        its objective and the active sides with their multipliers
 *
 * With y = Lᵀx and f = −L·y₀, ½xᵀHx + fᵀx = ½yᵀy − y₀ᵀy: the objective costs NV products,
 * where H's would take NV².
 */
template<size_t NV, size_t KMAX, typename T, typename Row>
constexpr ActiveSetResult<NV, KMAX, T> qp_finish(QPStatus status, const ActiveSetIterate<NV, KMAX, T, Row>& it) {
    ActiveSetResult<NV, KMAX, T> result{};
    result.iterations = it.iterations;
    result.status = status;
    if (status == QPStatus::NonFinite) {
        return result; // no solution: x, the objective and the active set stay empty
    }
    result.active = (it.normals.k < KMAX) ? it.normals.k : KMAX;
    for (size_t a = 0; a < result.active; ++a) {
        result.rows[a] = it.active[a];
        result.lambda[a] = it.lam[a];
    }
    result.x = it.x;
    T obj = T{0};
    for (size_t v = 0; v < NV; ++v) {
        obj += it.y(v) * ((static_cast<T>(0.5) * it.y(v)) - it.y0(v));
    }
    result.objective = obj;
    result.success = (status == QPStatus::Success);
    return result;
}

/** @brief What a solve does with the sides of its hint. */
enum class HintUse : uint8_t {
    order, ///< Tries them first, from the unconstrained minimizer: any sides will do
    hold,  ///< Starts with them active: the active set of a solve that differs in other rows' bounds alone
};

/**
 * @brief Start an iteration with the first @p count sides of @p hint active (HintUse::hold)
 *
 * The dual method goes on from any active set whose multipliers are nonnegative, at the minimizer on its
 * face. That is the last point of a solve that a new row then cuts off, as a branch cuts off its
 * parent's relaxation, so what is left are the few changes that row asks for. The factors are formed
 * afresh, a triangular solve and a split per side, with no scan, ratio test, or step, and the multipliers
 * from them: y − y₀ = Ñλ gives λ = R⁻¹Q(y − y₀).
 *
 * @return Whether the sides can be held. False leaves @p it at the unconstrained minimizer with none
 *         active: a side is dependent on those before it, or a multiplier is negative past the dependence
 *         floor of its terms, so the point is not a minimizer the method can go on from.
 */
template<size_t NV, size_t KMAX, typename T, typename Row, typename Factor, typename Sides>
constexpr bool hold_sides(
    const Factor&                       L,
    const Sides&                        sides,
    const damp::array<Row, KMAX>&       hint,
    size_t                              count,
    ActiveSetIterate<NV, KMAX, T, Row>& it,
    damp::array<T, KMAX>&               length,
    ColVec<KMAX, T>&                    beta
) {
    constexpr T dep_tol = dependence_tol<KMAX, T>();
    bool        holds = count <= KMAX;
    for (size_t a = 0; holds && a < count && a < KMAX; ++a) {
        const ColVec<NV, T> v = L.forward(ColVec<NV, T>(-sides.normal(hint[a])));
        const auto          split = it.normals.split(v);
        const T             size = dot(v, v);
        const T             free = dot(split.free, split.free);
        holds = free > dep_tol * dep_tol * size;
        if (holds) {
            it.normals.append(split, free);
        }
        length[a] = damp::sqrt(size);
        beta(a) = -sides.bound(hint[a]);
        it.active[a] = hint[a];
    }
    if (holds) {
        it.y = it.normals.nearest(it.y0, beta);
        const ColVec<NV, T> moved = it.y - it.y0;
        const auto          lam = it.normals.coefficients(it.normals.split(moved));
        const T             floor = dep_tol * damp::sqrt(dot(moved, moved));
        for (size_t a = 0; a < count; ++a) {
            holds = holds && lam(a) * length[a] >= -floor;
            it.lam[a] = damp::max(lam(a), T{0});
        }
    }
    if (!holds) {
        it.normals.k = 0;
        it.y = it.y0;
    }
    it.x = L.backward(it.y);
    return holds;
}

/**
 * @brief Goldfarb–Idnani dual active-set core with a pre-factored Hessian
 *
 * Shared by solve_qp() (cold: factors H per call, empty hint),
 * WarmStartActiveSetSolver (caches the factor and seeds the hint from the
 * previous solve), and branch_and_bound() (one factor for every node, each
 * started from its parent's active set).
 *
 * The method. From the unconstrained minimizer, each iteration picks a violated constraint p
 * and steps toward it along the part of H⁻¹nₚ that keeps the active constraints tight, in the
 * primal and in the multipliers together. The step stops where p becomes tight (a full step: p
 * joins the active set) or, sooner, where a multiplier reaches zero (a partial step: that
 * constraint leaves, and the step goes on). The multipliers stay nonnegative throughout; the
 * point is primal feasible only at Success.
 *
 * The linear algebra is in y = Lᵀx (H = LLᵀ), where the metric of H⁻¹ is the Euclidean one, on
 * an orthogonal factorization of the active normals (ActiveNormals):
 *
 * - The dependence test is on the sine of the angle between ñₚ = L⁻¹nₚ and the span of the
 *   active normals, the length of its free part over ‖ñₚ‖. Above clear_tol() the normal is
 *   independent, at or below dependence_tol() dependent. In between the row decides
 *   (row_stands_clear): aₚ − Σ rₐaₐ, formed from the rows as given, is roundoff for a dependent
 *   row whatever the conditioning of L, and whole for a row that reaches a variable the active
 *   rows do not. A dependent normal has no primal direction, and its step is in the multipliers
 *   alone.
 * - The step length to p is −sₚ over the squared length of that free part: a sum of squares,
 *   never a difference of two products.
 * - After a full step the point is not the sum of the steps taken. It is recomputed as the
 *   minimizer on the active face (ActiveNormals::nearest), then corrected once on the active
 *   rows evaluated in x (one step of iterative refinement, which removes the cond(L)·ε the
 *   back substitution to x leaves). Each active constraint is then met to the roundoff of its
 *   own terms, and the point carries no error from one iteration to the next. The multipliers
 *   are accumulated along the steps, as in the paper: each step adds a multiple of
 *   ñₚ − Ñ·r to their combination, so stationarity holds to ε of its largest term.
 *
 * What it guards against. A constraint that can only be met by moving a heavily weighted
 * variable has a normal close to the span of the active ones in the metric of H⁻¹, though far
 * from it as a row. A soft-constrained MPC is the case: its slack carries the weight ρ = 10⁵
 * against move weights of 10⁻², and once the moves are pinned by their limits a further row is
 * met through the slack alone. On a double integrator (NP = 30, NC = 10, 11 variables) the sine
 * of such a normal is 2·10⁻⁴ to 10⁻², its square 5·10⁻⁸ to 10⁻⁴. A Cholesky factor of the Gram
 * matrix NᵀH⁻¹N holds the square, computed by cancellation, against a pivot floor of 2·10⁻⁴ in
 * single precision: the float solve ended Degenerate on 17 to 35 of that loop's 300 ticks
 * (the count depends on the optimization flags), and from a start 13 times farther out on 295
 * of them, or reported Infeasible on all 300. The orthogonal factors hold the sine itself,
 * against a floor of 10⁻⁵.
 *
 * Limits. A normal within dependence_tol() of the active span is still taken as dependent:
 * in single precision at 11 variables a sine of 1.1·10⁻⁵. The solve then ends Degenerate when no
 * active constraint can leave and there is no Farkas certificate. In the case above the sine
 * falls as 1/√ρ: a slack weight of 10⁷ is on the floor (it still solves on every tick), and at
 * 10⁸ some ticks end Degenerate. The minimizer on a face whose normals meet
 * at the sine s is known to about ε/s of the constraint data, and its multipliers to ε/s of the
 * largest, so a nearly dependent active set costs digits in proportion. ñ = L⁻¹n carries the
 * forward error of the triangular solve, which grows with the conditioning of L: a dependent
 * normal then reads above dependence_tol(), and the row test is what refuses it. Against an
 * enumeration of the active sets on QPs of 4 variables with exactly dependent rows, every
 * answer is right in both precisions with L graded by up to 10; graded by 100, a double solve
 * in 3000 returns Success on an infeasible problem, and single precision is past cond(H)·ε.
 * Success means every row met, active or not, by one test (the active ones refined, then
 * tested like the others); the multipliers are nonnegative by the ratio test and are not
 * tested again.
 *
 * At the budget: a solve whose last allowed iteration completes it is Success. A MaxIterations
 * point is the minimizer on the last complete active set, moved along the partial steps taken
 * since.
 *
 * Non-finite data. A NaN or ±Inf bᵢ is refused before the first step, by its bits: the skip
 * test bᵢ ≥ max/4 that follows reads a NaN as unbounded under -ffinite-math-only (clang folds
 * it so), which dropped the row and reported Success. H and f reach x, tested by its bits before
 * every scan, and A is tested once where its rows are read (QPRows), every row, one a sentinel
 * bound leaves out too. With A, b and x finite a slack can only overflow, which a comparison of
 * ‖x‖∞ with the rows' norms rules out for all of them at once (QPRows::x_limit), so no slack
 * is tested. A NonFinite result holds no solution: x, λ and the objective zero.
 *
 * The scan. Side s is violated when its slack βₛ − aₛᵀx is below −tolₛ, the roundoff of
 * its own terms, slack_tol·(|βₛ| + Σ|aₛ(c)x(c)|), plus (NV+1)·ε·‖aₛ‖₁‖x‖∞ for the error the
 * whole solve leaves in x, so a state pinned at 0 by an equal pair of limits does not read its
 * other side as violated; that term stays ε-sized, since slack_tol·‖x‖∞ accepted real violations
 * in float on a small variable beside a large one, and so Σ|aₛ(c)x(c)| is not replaced by its bound
 * ‖aₛ‖₁‖x‖∞, which would save its pass. The pass is saved where it decides nothing instead
 * (most_violated): the rest of tolₛ is a lower bound of it, and a side whose slack is above
 * minus that, or above the worst found, is settled without it. The pick is the most violated
 * side, the first scanned among equals.
 *
 * The hint restricts each constraint pick to the most-violated *hinted* side
 * while any hinted side is violated, falling back to the full most-violated
 * scan — with a good hint (the previous solve's active set) the pick costs
 * O(hint·NV) instead of O(NI·NV). Any violated constraint is a valid pick, so
 * a stale or wrong hint affects speed, never correctness. HintUse::hold starts with
 * the hint's sides active instead (hold_sides), and orders the picks by them where they cannot be held.
 *
 * @tparam Use  What the hint is for (HintUse)
 * @param L     The factor of H: HessianFactor, its substitutions multiplying by the reciprocals
 *              of its diagonal
 * @param f     The linear cost
 * @param sides The constraints (QPSides): rows aᵀx ≤ b, or two-sided ones
 * @param rows  The weights of the rows of `sides` and the x they can be read at (QPRows::of)
 * @param max_iterations The active-set changes allowed
 * @param hint  Sides to try first, the first @p hint_count entries; its size is the active set's room
 * @param hint_count The hint's sides
 * @param it    Where the iteration runs: the last point and active set, for qp_finish
 * @return How it ended
 *
 * @see "A numerically stable dual method for solving strictly convex quadratic programs"
 *      (Goldfarb & Idnani, 1983), Mathematical Programming 27: the dual algorithm, and its
 *      implementation on the orthogonal factors of the active set
 * @see "Numerical Optimization" (Nocedal & Wright, 2006), §16.2: the null-space method, the
 *      minimizer on a set of active constraints
 * @see "Accuracy and Stability of Numerical Algorithms" (Higham, 2002), ch. 12: iterative
 *      refinement in fixed precision
 */
template<HintUse Use = HintUse::order, size_t NV, size_t NI, typename T, Sided S, size_t KMAX, typename Factor>
constexpr QPStatus gi_iterate(
    const Factor&                                                       L,
    const ColVec<NV, T>&                                                f,
    const QPSides<NV, NI, T, S>&                                        sides,
    const QPRows<NI, T>&                                                rows,
    size_t                                                              max_iterations,
    const damp::array<typename QPSides<NV, NI, T, S>::Row, KMAX>&       hint,
    size_t                                                              hint_count,
    ActiveSetIterate<NV, KMAX, T, typename QPSides<NV, NI, T, S>::Row>& it
) {
    using Sides = QPSides<NV, NI, T, S>;
    using Row = Sides::Row;
    static_assert(KMAX <= NV, "At most NV independent normals are active at once.");
    // All tests below are relative to the magnitudes that form the tested
    // quantity, so scaling H, f, or a constraint row (aᵢ, bᵢ) never changes the
    // active-set path.
    constexpr T dep_tol = dependence_tol<KMAX, T>();
    constexpr T clear = clear_tol<KMAX, T>();
    constexpr T row_tol = static_cast<T>(KMAX + 1) * T{64} * eps<T>();
    constexpr T big = unbounded_bound<T>();

    // Per active constraint, beside its side and its multiplier: ‖ñₐ‖ and βₐ.
    auto&                        normals = it.normals;
    auto&                        active = it.active;
    auto&                        lam = it.lam;
    auto&                        iterations = it.iterations;
    damp::array<T, KMAX>         length{};
    ColVec<KMAX, T>              beta{};
    damp::array<bool, Sides::NS> in_active{};

    bool finite = true; // every bound, by its bits: one branch, not one per row
    for (size_t i = 0; i < NI; ++i) {
        finite &= damp::isfinite(sides.upper(i));
        if constexpr (Sides::kTwoSided) {
            finite &= damp::isfinite((*sides.lower)(i));
        }
    }

    // y = Lᵀx. The unconstrained minimizer is y₀ = −L⁻¹f, x₀ = L⁻ᵀy₀.
    auto&       y = it.y;
    auto&       x = it.x;
    const auto& y0 = it.y0;
    it.y0 = -L.forward(f);
    y = y0;
    x = L.backward(y0);
    if constexpr (Use == HintUse::hold) {
        if (hold_sides(L, sides, hint, hint_count, it, length, beta)) {
            for (size_t a = 0; a < hint_count; ++a) {
                in_active[hint[a]] = true;
            }
        }
    }

    while (true) {
        // With b, A and x finite and ‖x‖∞ inside the rows' limit, every slack below is finite.
        T x_max{0};
        for (size_t v = 0; v < NV; ++v) {
            finite &= damp::isfinite(x(v));
            x_max = damp::max(x_max, damp::abs(x(v)));
        }
        const size_t k = (normals.k < KMAX) ? normals.k : KMAX; // provable index bound for the optimizer
        if (!finite || x_max > rows.x_limit) {
            return QPStatus::NonFinite; // before any comparison a NaN could pass
        }

        // Pick a violated constraint: most-violated among the hinted sides first (an O(hint·NV)
        // scan — at steady state the hint is the whole active set), falling back to every row.
        // With none violated, Success is every side met: the active ones, each refined after the
        // last step, take the same test. One that fails it was stepped to on a free part at
        // roundoff, and the active set cannot be held at this precision.
        ViolatedSide<T> pick = most_violated_listed(sides, rows.weight, hint, hint_count, &in_active, x, x_max);
        if (pick.side == Sides::NS) {
            pick = most_violated(sides, rows.weight, in_active, x, x_max);
        }
        if (pick.side == Sides::NS) {
            const bool held = most_violated_listed(sides, rows.weight, active, k, static_cast<const damp::array<bool, Sides::NS>*>(nullptr), x, x_max).side == Sides::NS;
            return held ? QPStatus::Success : QPStatus::Degenerate;
        }
        if (iterations >= max_iterations) {
            return QPStatus::MaxIterations; // x: the minimizer on the last active set
        }
        const size_t p = pick.side;

        // Internal ≥ convention: nₚ = −aₚ, the bound −βₚ, slack sₚ = nₚᵀx + βₚ ≥ 0.
        const ColVec<NV, T> v_p = L.forward(ColVec<NV, T>(-sides.normal(p))); // ñₚ = L⁻¹nₚ
        T                   npup = T{0};                                      // ‖ñₚ‖² = nₚᵀH⁻¹nₚ
        for (size_t v = 0; v < NV; ++v) {
            npup += v_p(v) * v_p(v);
        }
        const T v_len = damp::sqrt(npup);
        auto    split = normals.split(v_p);
        const T beta_p = -sides.bound(p);
        T       s_p = pick.slack; // the slack of p, < 0: followed along the partial steps
        T       lam_p = T{0};

        // Inner loop: step toward constraint p, dropping blockers as needed.
        while (true) {
            const size_t          ka = (normals.k < KMAX) ? normals.k : KMAX;
            const ColVec<KMAX, T> r = normals.coefficients(split);
            // κ = ‖free‖² = nₚᵀ(I − projection)H⁻¹nₚ: at or below dep_tol²·‖ñₚ‖², nₚ is dependent
            // on the active normals and only a dual (drop) step is possible. With KMAX normals
            // active they span ℝ^NV and nothing is free.
            const T kappa = dot(split.free, split.free);
            bool    dependent = !(ka < KMAX && kappa > dep_tol * dep_tol * npup);
            if (!dependent && !(kappa > clear * clear * npup)) {
                // A small free part is a row a heavy weight of H hides, or the roundoff of a
                // dependent row, which grows with the conditioning of L. The row tells which.
                dependent = !row_stands_clear(sides, active, r, ka, p, row_tol);
            }
            const T t2 = dependent ? big : (-s_p / kappa);

            // The smallest λₐ/rₐ, num/den the smallest so far: compared cross-multiplied, every r in
            // it above its floor and so positive, and divided once.
            T       num{1};
            T       den{0};
            size_t  drop = KMAX;
            const T r_tol = dep_tol * v_len;
            for (size_t a = 0; a < ka; ++a) {
                // r_a carries units ‖ñₚ‖/‖ñ_a‖: compare in those units.
                if (r(a) * length[a] > r_tol && lam[a] * den < num * r(a)) {
                    num = lam[a];
                    den = r(a);
                    drop = a;
                }
            }
            const T t1 = (drop < KMAX) ? (num / den) : big;

            if (t1 >= big && t2 >= big) {
                // Dependent and nothing can leave: Infeasible with a Farkas certificate, else
                // nₚ is only nearly dependent in the metric of H⁻¹ and the active set cannot
                // grow at this precision: Degenerate.
                const QPStatus status = farkas_infeasible(sides, active, r, beta, beta_p, ka, p) ? QPStatus::Infeasible : QPStatus::Degenerate;
                return status;
            }

            // The step in the multipliers, of the shorter length. The ratio test keeps every one
            // at or above zero; the clamp takes the roundoff of the one that reaches it.
            const T t = (t1 < t2) ? t1 : t2;
            for (size_t a = 0; a < ka; ++a) {
                lam[a] = damp::max(lam[a] - (t * r(a)), T{0});
            }
            lam_p += t;
            ++iterations;

            if (t2 <= t1) {
                // Full step: p joins the active set, and x is the minimizer on the new face.
                if (ka >= KMAX) {
                    return QPStatus::Degenerate; // unreachable (t2 is finite only with k < KMAX): the index bound for the optimizer
                }
                normals.append(split, kappa);
                active[ka] = static_cast<Row>(p);
                lam[ka] = lam_p;
                length[ka] = v_len;
                beta(ka) = beta_p;
                in_active[p] = true;
                y = normals.nearest(y0, beta);
                x = L.backward(y);
                // One step of refinement on the active rows, in x: the back substitution left
                // each of them off by cond(L)·ε of x, and the correction, added to x, leaves
                // the roundoff of the row's own terms. In single precision the first is past the
                // tolerance the inactive rows are held to.
                ColVec<KMAX, T> miss{};
                for (size_t a = 0; a <= ka; ++a) {
                    const ColVec<NV, T> normal = sides.normal(active[a]);
                    T                   s = beta(a);
                    for (size_t col = 0; col < NV; ++col) {
                        s += normal(col) * x(col);
                    }
                    miss(a) = s;
                }
                const ColVec<NV, T> dy = normals.shortest(miss);
                const ColVec<NV, T> dx = L.backward(dy);
                for (size_t v = 0; v < NV; ++v) {
                    y(v) += dy(v);
                    x(v) += dx(v);
                }
                break;
            }

            // Partial step: the blocking constraint leaves. A dependent nₚ has no primal
            // direction (Goldfarb & Idnani's step in the dual alone): its computed free part is
            // roundoff, and the step length, a multiplier as large as the cost's weights, would
            // carry it into the point.
            if (!dependent) {
                for (size_t v = 0; v < NV; ++v) {
                    y(v) += t * split.free(v);
                }
                s_p += t * kappa;
            }
            in_active[active[drop]] = false;
            for (size_t a = drop; a + 1 < ka; ++a) {
                active[a] = active[a + 1];
                lam[a] = lam[a + 1];
                length[a] = length[a + 1];
                beta(a) = beta(a + 1);
            }
            normals.remove(drop, split);
            if (iterations >= max_iterations) {
                x = L.backward(y);
                return QPStatus::MaxIterations;
            }
        }
    }
}

/**
 * @brief The solve on @p sides: gi_iterate() from the unconstrained minimizer, and its result
 * @return The point, its active set by side and the status (ActiveSetResult)
 */
template<HintUse Use = HintUse::order, size_t NV, size_t NI, typename T, Sided S, size_t KMAX, typename Factor>
constexpr ActiveSetResult<NV, KMAX, T> gi_active_set(
    const Factor&                                                 L,
    const ColVec<NV, T>&                                          f,
    const QPSides<NV, NI, T, S>&                                  sides,
    const QPRows<NI, T>&                                          rows,
    size_t                                                        max_iterations,
    const damp::array<typename QPSides<NV, NI, T, S>::Row, KMAX>& hint,
    size_t                                                        hint_count
) {
    ActiveSetIterate<NV, KMAX, T, typename QPSides<NV, NI, T, S>::Row> it; // no braces: they would zero-fill the factors, which append() writes
    const QPStatus                                                     status = gi_iterate<Use>(L, f, sides, rows, max_iterations, hint, hint_count, it);
    return qp_finish(status, it);
}

/**
 * @brief What the active set keeps from one tick's solve to the next: the last active set, which
 *        seeds the next, and what the scan reads of A (QPRows). The factor of H is the caller's:
 *        WarmStartActiveSetSolver::On holds a dense one beside it, damp::MHE the window's
 *        (WindowFactor).
 *
 * @tparam Rows Where what is read of A lives: a member (HeldValue), or a constant of the type (TypeConstant),
 *              a `constexpr` design's
 */
template<size_t NV, size_t NI, typename T, typename Rows = HeldValue<QPRows<NI, T>>>
class WarmStart {
public:
    static constexpr size_t KMAX = (NV < 2 * NI) ? NV : 2 * NI; ///< The sides active at once, at most

    /** @brief Form what the scan reads of the rows of @p sides, where it is missing. */
    template<Sided S>
    constexpr void prepare(const QPSides<NV, NI, T, S>& sides) {
        if constexpr (!Rows::constant) {
            if (!rows_known_) {
                rows_ = Rows{QPRows<NI, T>::of(sides)};
                rows_known_ = true;
            }
        }
    }

    /** @brief The solve on @p sides with the factor @p L of H, from the last one's active set, which its own replaces (prepare() first). */
    template<typename Factor, Sided S>
    constexpr ActiveSetResult<NV, KMAX, T> solve(const Factor& L, const ColVec<NV, T>& f, const QPSides<NV, NI, T, S>& sides, size_t max_iterations) {
        const auto result = gi_active_set(L, f, sides, rows_.value(), max_iterations, hint_, hint_count_);

        // The active set, its sides with a positive multiplier, is the next call's hint.
        hint_count_ = 0;
        for (size_t a = 0; a < result.active && a < KMAX; ++a) {
            if (result.lambda[a] > T{0}) {
                hint_[hint_count_] = static_cast<Row>(result.rows[a]);
                ++hint_count_;
            }
        }
        return result;
    }

    /** @brief Whether one of the rows from @p first up to @p last, itself left out, was active in the last solve, on either side and with a positive multiplier: the next one's hint. */
    [[nodiscard]] constexpr bool active_row(size_t first, size_t last) const {
        bool any = false;
        for (size_t a = 0; a < hint_count_; ++a) {
            const size_t side = hint_[a];
            const size_t row = (side < NI) ? side : side - NI;
            any = any || (row >= first && row < last);
        }
        return any;
    }

    /** @brief Take what @p other knows of its rows, another A of this size, and keep this one's last active set as the next hint. */
    constexpr void take_rows(const WarmStart& other) {
        rows_ = other.rows_;
        rows_known_ = other.rows_known_;
    }

    /**
     * @brief Moves the hint on by a period, where the rows are @p step for each period of a horizon and are written anew: what was active one
     *        period ahead is now, and the rows of the period that has passed drop out
     */
    constexpr void advance(size_t step) {
        size_t kept = 0;
        for (size_t a = 0; a < hint_count_; ++a) {
            const size_t side = hint_[a];
            if (((side < NI) ? side : side - NI) >= step) {
                hint_[kept] = static_cast<Row>(side - step);
                ++kept;
            }
        }
        hint_count_ = kept;
        rows_known_ = false;
    }

    /** @brief Drop the warm start and what is known of the rows (call when A changes). */
    constexpr void reset() {
        rows_known_ = false;
        hint_count_ = 0;
    }

private:
    using Row = qp_row_t<2 * NI>;

    using Known = Validity<Rows::constant ? Checked::where_declared : Checked::at_run_time>;

    [[no_unique_address]] Rows  rows_{}; // A's row weights, and the x its rows can be read at
    damp::array<Row, KMAX>      hint_{}; // previous solve's active set, by side
    size_t                      hint_count_{0};
    [[no_unique_address]] Known rows_known_{};
};

/** @brief The two-sided rows @p rows inside @p b as the active set reads them. */
template<size_t NV, size_t NI, typename T>
[[nodiscard]] constexpr QPSides<NV, NI, T, Sided::two> two_sided(const TwoSidedRows<NV, NI, T>& rows, const Bounds<NI, T>& b) {
    return {.A = rows.A, .upper = b.upper, .lower = &b.lower, .lower_offset = &rows.lower_offset};
}

/** @brief The minimizer of ½xᵀHx + fᵀx on @p sides from H itself, factored here, with no hint, and its active sides. */
template<size_t NV, size_t NI, typename T, Sided S>
constexpr auto cold_active_set(const Matrix<NV, NV, T>& H, const ColVec<NV, T>& f, const QPSides<NV, NI, T, S>& sides, size_t max_iterations) {
    using Sides = QPSides<NV, NI, T, S>;
    constexpr size_t KMAX = (NV < Sides::NS) ? NV : Sides::NS;
    const auto       factor = factor_hessian(H);
    if (!factor) {
        ActiveSetResult<NV, KMAX, T> failed{};
        failed.status = factor_failure(H);
        return failed;
    }
    constexpr damp::array<typename Sides::Row, KMAX> no_hint{};
    return gi_active_set(*factor, f, sides, QPRows<NI, T>::of(sides), max_iterations, no_hint, 0);
}

/** @brief The same solve on rows A x ≤ b, with a multiplier per row: design::solve_qp and ActiveSetSolver. */
template<size_t NV, size_t NI, typename T>
constexpr QPResult<NV, NI, T> cold_active_set(
    const Matrix<NV, NV, T>& H,
    const ColVec<NV, T>&     f,
    const Matrix<NI, NV, T>& A,
    const ColVec<NI, T>&     b,
    size_t                   max_iterations
) {
    return cold_active_set(H, f, QPSides<NV, NI, T, Sided::one>{.A = A, .upper = b}, max_iterations).template dense<NI>();
}

} // namespace detail

/** @brief What the one-shot solves design::solve_qp and design::solve_miqp call, under the designs' own detail. */
namespace design::detail {

using ::damp::detail::cold_active_set;
using ::damp::detail::factor_failure;
using ::damp::detail::factor_hessian;
using ::damp::detail::two_sided;

} // namespace design::detail

} // namespace damp
