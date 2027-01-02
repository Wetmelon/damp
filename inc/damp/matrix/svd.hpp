// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file svd.hpp
 * @brief Computes the singular value decomposition by one-sided Jacobi, and from it the rank, the pseudoinverse, and an orthonormal null space.
 *
 * The singular values of a matrix of any shape measure how far it is from losing rank: the ratio
 * of the largest to the smallest is its condition number, and the count above a tolerance is its
 * numerical rank. Which call for which question:
 * - the singular values alone, for a condition number or a rank: `mat::singular_values`, or
 *   `mat::rank` and `mat::two_norm`;
 * - the full decomposition A = U·Σ·Vᴴ: `mat::svd`;
 * - least squares that may lose rank, the minimum-norm solution: `mat::pseudo_inverse`;
 * - the directions A sends to zero: `mat::null_space`;
 * - several of these from one decomposition: `mat::svd` once, then `mat::rank_from_svd`,
 *   `mat::pseudo_inverse_from_svd`, and `mat::null_space_from_svd`.
 *
 * @par Example
 * @code
 * constexpr Matrix M{{1.0, 2.0}, {2.0, 4.0}}; // rank 1: the second row is twice the first
 * constexpr auto   s = mat::svd(M);           // s.singular_values: 5 and 0; s.singular_U, s.singular_V
 * static_assert(s.success && mat::rank_from_svd(s) == 1);
 * constexpr auto   ker = mat::null_space_from_svd(s); // ker->dim == 1: the last column of ker->vectors
 * @endcode
 *
 * A singular value counts as zero when it is at most `rel_tol` times the largest, max(M, N)·ε by
 * default, as NumPy's `matrix_rank` does. MATLAB®'s `rank` takes max(M, N)·eps(σₘₐₓ), the spacing of the
 * numbers at σₘₐₓ, which is up to twice smaller. Each call reports `success`, or returns an empty optional, for a NaN or
 * ±Inf entry or when the sweeps did not converge. The sweeps iterate, a number that depends on the
 * data, under a fixed cap: call these in a design or an analysis, not on a tick. The small singular
 * values of a graded matrix keep their relative accuracy, in float as in double, down to about 1e-31
 * of the largest in float and 1e-292 in double, below which one comes back 0.
 *
 * @par Algorithm
 * The one-sided Jacobi SVD is chosen over the bidiagonal Golub–Kahan SVD because it is simple,
 * constexpr-friendly, and computes small singular values with high relative accuracy, the property
 * that makes the rank, the null space, and the pseudoinverse robust. A tall matrix is first reduced
 * by Householder QR with sorted rows and pivoted columns, and the sweeps run on the triangular
 * factor. For the matrix sizes typical of control design (n ≲ 20) its O(n³) cost per sweep is
 * negligible.
 *
 * @see "Matrix Computations" (Golub & Van Loan, 2013), §8.6 (Jacobi SVD)
 * @see "Jacobi's method is more accurate than QR" (Demmel & Veselić, 1992), SIAM J. Matrix Anal.
 *      Appl. 13(4), https://doi.org/10.1137/0613074
 * @see "New Fast and Accurate Jacobi SVD Algorithm: I" (Drmač & Veselić, 2008), SIAM J. Matrix
 *      Anal. Appl. 29(4)
 */


#include "damp/backend.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/core.hpp"
#include "damp/matrix/decomposition.hpp" // householder_vector, is_finite_entry, prescale_exponent
#include "damp/matrix/matrix_traits.hpp"

namespace damp {

namespace mat {

/**
 * @brief Holds a full singular value decomposition A = U·Σ·Vᴴ.
 *
 * U (M×M) and V (N×N) are unitary; `singular_values` holds the min(M, N) diagonal
 * entries of Σ in non-increasing order. For real T, "unitary" means orthogonal
 * and Vᴴ = Vᵀ.
 */
template<size_t M, size_t N, typename T>
struct [[nodiscard]] SVDResult {
    Matrix<M, M, T>                                singular_U{};      ///< Left singular vectors
    damp::array<scalar_type_t<T>, (M < N ? M : N)> singular_values{}; ///< Descending, ≥ 0
    Matrix<N, N, T>                                singular_V{};      ///< Right singular vectors
    bool                                           success{false};    ///< Finite input, the Jacobi sweeps converged, and every σ fits in T

    /** @brief Returns `success`: finite input whose Jacobi sweeps converged to singular values that fit in T. */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Converts the decomposition to the scalar @p U (real matrices). */
    template<typename U>
        requires damp::is_floating_point_v<T>
    constexpr SVDResult<M, N, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Holds the singular values of a matrix, without U and V.
 *
 * Holds the min(M, N) singular values in non-increasing order, skipping the
 * accumulation of left and right singular vectors U and V.
 */
template<size_t M, size_t N, typename T>
struct [[nodiscard]] SingularValuesResult {
    damp::array<scalar_type_t<T>, (M < N ? M : N)> singular_values{}; ///< Descending, ≥ 0
    bool                                           success{false};    ///< Finite input, the Jacobi sweeps converged, and every σ fits in T

    /** @brief Returns `success`: finite input whose Jacobi sweeps converged to singular values that fit in T. */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Converts the singular values to the scalar @p U (real matrices). */
    template<typename U>
        requires damp::is_floating_point_v<T>
    constexpr SingularValuesResult<M, N, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {

/** @brief Default relative rank threshold max(M, N)·eps, NumPy's matrix_rank's. */
template<size_t M, size_t N, typename T>
[[nodiscard]] constexpr scalar_type_t<T> svd_default_rel_tol() {
    return static_cast<scalar_type_t<T>>(M > N ? M : N) * damp::eps<T>();
}

/**
 * @brief Direct one-sided Jacobi SVD kernel on a P×Q matrix (P ≥ Q).
 *
 * When @p Want is `skipped`, skips accumulating right rotations V and
 * completing the left unitary factor U, returning SingularValuesResult.
 *
 * Orthogonalizes the columns of A by a sequence of two-sided rotations; the
 * orthogonalized column norms are the singular values, the normalized columns
 * the (economy) left vectors, and the accumulated rotations the right vectors.
 * The left factor is then completed to a full P×P unitary by Gram–Schmidt so
 * the result is a genuine full SVD even when A is rank-deficient.
 *
 * A pair of columns is rotated while its cosine |⟨a_p, a_q⟩| / (‖a_p‖‖a_q‖)
 * exceeds √P·eps (Demmel–Veselić), so every nonzero column — however small —
 * ends orthogonal to working precision and becomes its own left vector.
 *
 * Nothing is squared. Each column is held as a unit vector times its norm (a scaled norm,
 * detail::scaled_norm2), the cosine is the inner product of the unit vectors, and the
 * Jacobi angle comes from the norm ratio ρ = min/max and the cosine c: @f$ |\zeta| = (1-\rho^2)/(2\rho|c|) @f$,
 * with @f$ t = 1/(|\zeta| + \sqrt{\zeta^2+1}) @f$ for |ζ| ≤ 1 and
 * @f$ t = u/(1 + \sqrt{1+u^2}) @f$, @f$ u = 1/|\zeta| @f$, beyond. A Gram sum ‖a‖² flushes
 * a column 10⁻²⁰ below the largest to zero in float, which cost a graded matrix its small
 * singular values. A is rescaled only when every entry is below one (up, so its largest entry
 * lies in [1, 2)) or the column norms could overflow (down, by the least power of two that
 * prevents it), so graded entries stay where they are; a column whose norm falls below min/eps
 * (absolute) is roundoff residue and is reported as zero. The scale is a power of two applied
 * entry by entry, so it is exact. A reciprocal 1/max|a| is not: past 1/min it is subnormal, and
 * -ffast-math flushed it to zero, which zeroed A and returned every σ = 0 as a success (float
 * diag(1e38, 1e37)); for subnormal max|a| it overflowed. A σ above the largest value of T fails
 * the SVD.
 *
 * @see "Jacobi's method is more accurate than QR" (Demmel & Veselić, 1992), SIAM J. Matrix Anal. Appl. 13(4)
 * @see "New fast and accurate Jacobi SVD algorithm I" (Drmač & Veselić, 2008), SIAM J. Matrix Anal. Appl. 29(4)
 */
template<Vectors Want, size_t P, size_t Q, typename T>
[[nodiscard]] constexpr damp::conditional_t<Want == Vectors::computed, SVDResult<P, Q, T>, SingularValuesResult<P, Q, T>>
jacobi_svd_core(const Matrix<P, Q, T>& A) {
    static_assert(P >= Q, "jacobi_svd_core requires P >= Q (transpose wide inputs)");
    using real_t = scalar_type_t<T>;
    using result_t = damp::conditional_t<Want == Vectors::computed, SVDResult<P, Q, T>, SingularValuesResult<P, Q, T>>;
    const real_t tol = damp::sqrt(static_cast<real_t>(P)) * damp::eps<T>();
    // Below min/eps a column norm has lost relative precision: its direction is noise.
    const real_t tiny = damp::numeric_limits<real_t>::min() / damp::eps<T>();

    const int       e = prescale_exponent(A);
    Matrix<P, Q, T> W = A;
    scale_entries(W, -e);

    // Fast path for a single column when only singular values are requested.
    if constexpr (Want == Vectors::skipped && Q == 1) {
        result_t     out;
        const real_t n = detail::scaled_norm2<real_t>(P, [&](size_t i) { return damp::abs(W(i, 0)); });
        const real_t s0 = (n >= tiny) ? scale_by_pow2(n, e) : real_t{0};
        out.singular_values[0] = s0;
        out.success = damp::isfinite(s0);
        return out;
    }

    Matrix<Q, Q, T> V{};
    if constexpr (Want == Vectors::computed) {
        V = Matrix<Q, Q, T>::identity();
    }

    // Column j of the working matrix is W(:, j)·d[j] with W(:, j) a unit vector (Drmač–Veselić):
    // cosines are plain inner products of unit vectors, with no reciprocal norms that fast-math
    // could hoist out of the sum as one overflowing or flushing product.
    damp::array<real_t, Q> d{};
    const auto             renormalize = [&](size_t j, real_t scale) {
        const real_t n = detail::scaled_norm2<real_t>(P, [&](size_t i) { return damp::abs(W(i, j)); });
        const real_t dj = scale * n;
        if (!(n > real_t{0}) || dj < tiny) {
            for (size_t i = 0; i < P; ++i) {
                W(i, j) = T{0};
            }
            d[j] = real_t{0};
            return;
        }
        const real_t inv = real_t{1} / n;
        for (size_t i = 0; i < P; ++i) {
            W(i, j) = W(i, j) * T{inv};
        }
        d[j] = dj;
    };
    for (size_t j = 0; j < Q; ++j) {
        renormalize(j, real_t{1});
    }

    // Sweep over column pairs, rotating each pair to mutual orthogonality. A
    // single column has no pairs and is already orthogonal; skipping the sweep
    // at compile time also keeps its out-of-range W(i, q) out of the instance.
    constexpr size_t max_sweeps = 60;
    bool             converged = (Q < 2);
    if constexpr (Q > 1) {
        for (size_t sweep = 0; sweep < max_sweeps; ++sweep) {
            bool rotated = false;
            for (size_t p = 0; p < Q; ++p) {
                for (size_t q = p + 1; q < Q; ++q) {
                    // A zero column (or roundoff residue below min/eps) has no direction.
                    if (d[p] == real_t{0} || d[q] == real_t{0}) {
                        continue;
                    }
                    T cosine = T{0};
                    for (size_t i = 0; i < P; ++i) {
                        cosine += damp::conj(W(i, p)) * W(i, q);
                    }
                    const real_t gmag = damp::abs(cosine);
                    if (gmag <= tol) {
                        continue; // already orthogonal
                    }
                    const bool   p_big = d[p] > d[q];
                    const real_t rho = p_big ? (d[q] / d[p]) : (d[p] / d[q]);
                    rotated = true;

                    // Real Jacobi angle that zeros the off-diagonal of the phase-aligned
                    // Gram block [[d_p², d_p d_q |c|], [d_p d_q |c|, d_q²]]:
                    // ζ = (d_q² − d_p²)/(2 d_p d_q |c|), smaller root t = −sign(ζ)/(|ζ| + √(ζ²+1)),
                    // written in ρ = min/max so nothing is squared or overflows.
                    const real_t zsign = p_big ? real_t{-1} : real_t{1};
                    const real_t gap = (real_t{1} - rho) * (real_t{1} + rho); // 1 − ρ²
                    const real_t two_rc = real_t{2} * rho * gmag;
                    real_t       t_abs = real_t{0};
                    real_t       t_over_rho = real_t{0}; // |t|/ρ, finite as ρ → 0
                    if (gap <= two_rc) {
                        const real_t az = gap / two_rc; // |ζ| ≤ 1, so ρ ≥ √2 − 1
                        t_abs = real_t{1} / (az + damp::sqrt((az * az) + real_t{1}));
                        t_over_rho = t_abs / rho;
                    } else {
                        const real_t u = two_rc / gap; // 1/|ζ| < 1
                        const real_t den = real_t{1} + damp::sqrt(real_t{1} + (u * u));
                        t_abs = u / den;
                        t_over_rho = (real_t{2} * gmag / gap) / den;
                    }
                    const real_t t = -zsign * t_abs;
                    const real_t c = real_t{1} / damp::sqrt(real_t{1} + (t * t));
                    const real_t sn = c * t;
                    // ph = e^{-i·arg(cosine)} folds the complex phase into the rotation;
                    // for real T it is simply ±1.
                    const T ph = damp::conj(cosine) / gmag;

                    // w_p ← c·w_p + ph·s·w_q, w_q ← −s·w_p + ph·c·w_q on w = W·d: in unit-vector
                    // form the cross terms carry s·d_q/d_p and s·d_p/d_q, both bounded by |c|·…
                    // since |s| ≈ ρ|c| whenever ρ is small. s/ρ comes from |t|/ρ, not sn/ρ, so it stays
                    // finite when ρ underflows: the small column then takes a Gram–Schmidt step
                    // against the large one, which is the limit of the rotation as ρ → 0.
                    const real_t s_over_rho = -zsign * c * t_over_rho;
                    const real_t sq_over_p = p_big ? (sn * rho) : s_over_rho; // s·d_q/d_p
                    const real_t sp_over_q = p_big ? s_over_rho : (sn * rho); // s·d_p/d_q
                    const T      phs = ph * T{sq_over_p};
                    const T      phc = ph * T{c};
                    for (size_t i = 0; i < P; ++i) {
                        const T wip = W(i, p);
                        const T wiq = W(i, q);
                        W(i, p) = (c * wip) + (phs * wiq);
                        W(i, q) = (-sp_over_q * wip) + (phc * wiq);
                    }
                    renormalize(p, d[p]);
                    renormalize(q, d[q]);
                    if constexpr (Want == Vectors::computed) {
                        for (size_t i = 0; i < Q; ++i) {
                            const T vip = V(i, p);
                            const T viq = V(i, q);
                            V(i, p) = (c * vip) + ((ph * T{sn}) * viq);
                            V(i, q) = (-sn * vip) + (phc * viq);
                        }
                    }
                }
            }
            if (!rotated) {
                converged = true;
                break;
            }
        }
    }

    // Singular values = column norms; economy U = the unit columns.
    result_t out;
    out.success = converged;
    for (size_t j = 0; j < Q; ++j) {
        out.singular_values[j] = d[j];
    }
    if constexpr (Want == Vectors::computed) {
        out.singular_V = V;
    }

    // Sort singular values descending, permuting Ue (= W) and V columns with them.
    for (size_t i = 0; i < Q; ++i) {
        size_t best = i;
        for (size_t j = i + 1; j < Q; ++j) {
            if (out.singular_values[j] > out.singular_values[best]) {
                best = j;
            }
        }
        if (best != i) {
            damp::swap(out.singular_values[i], out.singular_values[best]);
            if constexpr (Want == Vectors::computed) {
                for (size_t r = 0; r < P; ++r) {
                    damp::swap(W(r, i), W(r, best));
                }
                for (size_t r = 0; r < Q; ++r) {
                    damp::swap(out.singular_V(r, i), out.singular_V(r, best));
                }
            }
        }
    }

    if constexpr (Want == Vectors::computed) {
        // Every nonzero column is orthogonal to the others in the relative sense,
        // so it normalizes into a left singular vector (sorted: zeros trail).
        // Residue columns (norm below min/eps) were zeroed by renormalize and are not
        // orthogonal to the others; the completion below supplies their left vectors.
        size_t rank = 0;
        for (size_t j = 0; j < Q; ++j) {
            if (out.singular_values[j] > real_t{0}) {
                for (size_t i = 0; i < P; ++i) {
                    out.singular_U(i, j) = W(i, j);
                }
                ++rank;
            }
        }

        // Complete U to a full P×P unitary: repeatedly add the standard basis vector
        // with the largest residual against the columns chosen so far. The leading
        // `rank` columns (the reliable singular vectors) are kept fixed.
        for (size_t filled = rank; filled < P; ++filled) {
            damp::array<T, P> best_v{};
            real_t            best_norm = real_t{0};
            for (size_t k = 0; k < P; ++k) {
                damp::array<T, P> v{};
                v[k] = T{1};
                for (size_t j = 0; j < filled; ++j) {
                    T proj = T{0};
                    for (size_t i = 0; i < P; ++i) {
                        proj += damp::conj(out.singular_U(i, j)) * v[i];
                    }
                    for (size_t i = 0; i < P; ++i) {
                        v[i] -= proj * out.singular_U(i, j);
                    }
                }
                real_t nrm_sq = real_t{0};
                for (size_t i = 0; i < P; ++i) {
                    const real_t a = damp::abs(v[i]);
                    nrm_sq += a * a;
                }
                const real_t nrm = damp::sqrt(nrm_sq);
                if (nrm > best_norm) {
                    best_norm = nrm;
                    best_v = v;
                }
            }
            // One Gram–Schmidt pass leaves the winner ~filled·eps/best_norm off the span it was
            // projected against; a second pass restores eps ("twice is enough"). Its norm changes
            // only to second order in that residue.
            for (size_t j = 0; j < filled; ++j) {
                T proj = T{0};
                for (size_t i = 0; i < P; ++i) {
                    proj += damp::conj(out.singular_U(i, j)) * best_v[i];
                }
                for (size_t i = 0; i < P; ++i) {
                    best_v[i] -= proj * out.singular_U(i, j);
                }
            }
            for (size_t i = 0; i < P; ++i) {
                out.singular_U(i, filled) = best_v[i] / best_norm;
            }
        }
    }

    for (size_t j = 0; j < Q; ++j) {
        out.singular_values[j] = scale_by_pow2(out.singular_values[j], e);
        out.success = out.success && damp::isfinite(out.singular_values[j]); // σ above max: not representable
    }
    return out;
}

/**
 * @brief One-sided Jacobi SVD of a tall/square matrix A (P×Q, P ≥ Q) with QR preconditioning.
 *
 * A tall matrix (P > Q ≥ 2) is first reduced by Householder QR, @f$ P_r A \Pi = Q_1 R @f$, and
 * the Jacobi sweeps run on the Q×Q lower triangle @f$ R^H @f$ (Drmač & Veselić, 2008), which
 * takes fewer sweeps than R: @f$ O(Q^3) @f$ a sweep instead of @f$ O(P Q^2) @f$.
 *
 * The small singular values of a graded matrix survive the reduction:
 * - a reflector acts on each column alone, so its error is relative to that column's norm, and a
 *   grading of the columns costs nothing;
 * - a grading of the rows does: an unsorted QR adds roundoff of the largest row to the smallest.
 *   Rows sorted by their largest entry, with the columns pivoted, make the error relative to each
 *   row too (Cox & Higham, 1998, Theorem 2.5). Without the sort a 6×4 graded by 10^±8 lost every
 *   digit of its small singular values in float.
 *
 * With @p Want `computed`, the reflectors applied in reverse to @f$ \mathrm{blkdiag}(U_R, I) @f$
 * give the full P×P unitary U, with no Gram–Schmidt completion.
 *
 * @see "New Fast and Accurate Jacobi SVD Algorithm: I" (Drmač & Veselić, 2008),
 *      SIAM J. Matrix Anal. Appl. 29(4)
 * @see "Stability of Householder QR Factorization for Weighted Least Squares Problems"
 *      (Cox & Higham, 1998), §2
 */
template<Vectors Want, size_t P, size_t Q, typename T>
[[nodiscard]] constexpr damp::conditional_t<Want == Vectors::computed, SVDResult<P, Q, T>, SingularValuesResult<P, Q, T>>
jacobi_svd_tall(const Matrix<P, Q, T>& A) {
    static_assert(P >= Q, "jacobi_svd_tall requires P >= Q (transpose wide inputs)");
    if constexpr (P == Q || Q < 2) {
        return jacobi_svd_core<Want, P, Q, T>(A);
    } else {
        using real_t = scalar_type_t<T>;

        // Row i of W is row rows[i] of A/2^e, largest entry first.
        const int              e = prescale_exponent(A);
        damp::array<size_t, P> rows{};
        damp::array<real_t, P> row_max{};
        for (size_t i = 0; i < P; ++i) {
            real_t m = real_t{0};
            for (size_t j = 0; j < Q; ++j) {
                m = damp::max(m, damp::abs(A(i, j)));
            }
            size_t at = i;
            for (; at > 0 && row_max[at - 1] < m; --at) {
                row_max[at] = row_max[at - 1];
                rows[at] = rows[at - 1];
            }
            row_max[at] = m;
            rows[at] = i;
        }
        Matrix<P, Q, T> W{};
        for (size_t i = 0; i < P; ++i) {
            for (size_t j = 0; j < Q; ++j) {
                W(i, j) = A(rows[i], j);
            }
        }
        scale_entries(W, -e);

        // Column j of W is column cols[j] of A.
        damp::array<size_t, Q> cols{};
        for (size_t j = 0; j < Q; ++j) {
            cols[j] = j;
        }
        damp::array<damp::array<T, P>, Q> vs{};
        damp::array<real_t, Q>            betas{};
        for (size_t k = 0; k < Q; ++k) {
            size_t piv = k;
            real_t largest = real_t{0};
            for (size_t j = k; j < Q; ++j) {
                const real_t nrm = norm2<real_t>(P - k, [&](size_t i) { return real_t{damp::abs(W(k + i, j))}; });
                if (nrm > largest) {
                    largest = nrm;
                    piv = j;
                }
            }
            if (piv != k) {
                for (size_t i = 0; i < P; ++i) {
                    damp::swap(W(i, k), W(i, piv));
                }
                damp::swap(cols[k], cols[piv]);
            }
            betas[k] = detail::householder_vector(W, k, vs[k]);
            if (betas[k] != real_t{0}) {
                detail::apply_householder_left(W, vs[k], betas[k], k, k);
            }
        }

        Matrix<Q, Q, T> L{}; // Rᴴ
        for (size_t i = 0; i < Q; ++i) {
            for (size_t j = i; j < Q; ++j) {
                L(j, i) = damp::conj(W(i, j));
            }
        }
        const auto sl = jacobi_svd_core<Want, Q, Q, T>(L);

        damp::conditional_t<Want == Vectors::computed, SVDResult<P, Q, T>, SingularValuesResult<P, Q, T>> out;
        out.success = sl.success;
        for (size_t j = 0; j < Q; ++j) {
            out.singular_values[j] = scale_by_pow2(sl.singular_values[j], e);
            out.success = out.success && damp::isfinite(out.singular_values[j]);
        }

        if constexpr (Want == Vectors::computed) {
            // Rᴴ = U_L·Σ·V_Lᴴ ⇒ W = Q₁·V_L·Σ·U_Lᴴ, with V and U put back in A's order.
            Matrix<P, P, T> U{};
            for (size_t i = 0; i < P; ++i) {
                U(i, i) = T{1};
            }
            for (size_t i = 0; i < Q; ++i) {
                for (size_t j = 0; j < Q; ++j) {
                    out.singular_V(cols[i], j) = sl.singular_U(i, j);
                    U(i, j) = sl.singular_V(i, j);
                }
            }
            for (size_t k = Q; k-- > 0;) {
                if (betas[k] != real_t{0}) {
                    detail::apply_householder_left(U, vs[k], betas[k], k, 0);
                }
            }
            for (size_t i = 0; i < P; ++i) {
                for (size_t j = 0; j < P; ++j) {
                    out.singular_U(rows[i], j) = U(i, j);
                }
            }
        }
        return out;
    }
}

/** @brief Count singular values above rel_tol·σ_max; returns 0 on failure. */
template<size_t M, size_t N, typename T>
[[nodiscard]] constexpr size_t rank_from_values(
    const damp::array<scalar_type_t<T>, (M < N ? M : N)>& values,
    bool                                                  success,
    scalar_type_t<T>                                      rel_tol
) {
    if (!success) {
        return 0;
    }
    constexpr size_t       K = (M < N) ? M : N;
    const scalar_type_t<T> smax = (K > 0) ? values[0] : scalar_type_t<T>{0};
    const scalar_type_t<T> tol = smax * rel_tol;
    size_t                 r = 0;
    for (size_t k = 0; k < K; ++k) {
        if (values[k] > tol) {
            ++r;
        }
    }
    return r;
}

} // namespace detail

/**
 * @brief Computes the singular values of a matrix, without the singular vectors U and V.
 *
 * For a rank, a spectral norm, or a condition number σₘₐₓ/σₘᵢₙ, where only the singular values
 * are needed: the same algorithm as `svd()`, without accumulating the vectors.
 *
 * @code
 * constexpr Matrix A{{3.0, 0.0}, {0.0, 0.5}};
 * constexpr auto   sv = mat::singular_values(A); // 3 and 0.5: condition number 6
 * @endcode
 *
 * @note Compare with MATLAB®'s svd(A) (single output).
 * @warning Iterative (data-dependent sweep count): design-time analysis, not a tick.
 *
 * @tparam M Rows
 * @tparam N Columns
 * @tparam T Element type (float/double or damp::complex thereof)
 * @param A Input matrix (any shape)
 * @return SingularValuesResult with descending singular values; success is false
 *         for non-finite input, unconverged sweeps, or a singular value above max(T).
 */
template<size_t M, size_t N, typename T>
constexpr SingularValuesResult<M, N, T> singular_values(const Matrix<M, N, T>& A) {
    if (!mat::all_of(A, [](const T& v) { return detail::is_finite_entry(v); })) {
        return SingularValuesResult<M, N, T>{};
    }
    if constexpr (M >= N) {
        return detail::jacobi_svd_tall<detail::Vectors::skipped, M, N, T>(A);
    } else {
        const auto r = detail::jacobi_svd_tall<detail::Vectors::skipped, N, M, T>(A.conjugate_transpose());
        return SingularValuesResult<M, N, T>{r.singular_values, r.success};
    }
}

/**
 * @brief Computes the full singular value decomposition A = U·Σ·Vᴴ, by one-sided Jacobi.
 *
 * For a matrix of any shape: U is M × M and V is N × N, both unitary (orthogonal for real T), and
 * the min(M, N) singular values come in descending order. The columns of V past the rank span the
 * null space of A, and the columns of U up to the rank its range. Read `success` before the
 * factors: a NaN or ±Inf entry gives success = false with every factor zero, and a singular value
 * above the largest value of T gives success = false too. No NaN marks a failure.
 *
 * @note Compare with MATLAB®'s [U, S, V] = svd(A).
 * @warning Iterative (data-dependent sweep count): design-time analysis, not a tick.
 *
 * @tparam M Rows
 * @tparam N Columns
 * @tparam T Element type (float/double or damp::complex thereof)
 * @param A Input matrix (any shape).
 * @return SVDResult with unitary U (M×M), descending singular values, unitary V (N×N), and `success`
 *
 * @par Algorithm
 * One-sided Jacobi rotations of the columns. A tall A is first reduced by a row-sorted,
 * column-pivoted Householder QR, and the sweeps run on its triangular factor. A wide A (M < N) is
 * decomposed as Aᴴ and the factors swapped.
 */
template<size_t M, size_t N, typename T>
constexpr SVDResult<M, N, T> svd(const Matrix<M, N, T>& A) {
    if (!mat::all_of(A, [](const T& v) { return detail::is_finite_entry(v); })) {
        // The sweeps would zero a NaN column and report plausible singular values. The result
        // stays zero: a quiet_NaN() fill is poison under clang's -ffinite-math-only, and read 0.
        return SVDResult<M, N, T>{};
    }
    if constexpr (M >= N) {
        return detail::jacobi_svd_tall<detail::Vectors::computed, M, N, T>(A);
    } else {
        // A = (Aᴴ)ᴴ = (Uᵣ·Σ·Vᵣᴴ)ᴴ = Vᵣ·Σ·Uᵣᴴ ⇒ swap the factors.
        const auto r = detail::jacobi_svd_tall<detail::Vectors::computed, N, M, T>(A.conjugate_transpose());
        return SVDResult<M, N, T>{r.singular_V, r.singular_values, r.singular_U, r.success};
    }
}

/**
 * @brief Counts the singular values of an SVD above rel_tol·σₘₐₓ: the numerical rank.
 *
 * `mat::rank(A)` on a decomposition already made, for a caller that reads the same SVD for more.
 * Does not iterate.
 *
 * @param result SVD of the matrix.
 * @param rel_tol Singular values ≤ rel_tol·σₘₐₓ are treated as zero (default max(M, N)·ε).
 * @return The rank; 0 for a failed SVD (a non-finite entry, or the sweeps did not converge), so a
 *         full-rank test refuses it.
 */
template<size_t M, size_t N, typename T>
[[nodiscard]] constexpr size_t rank_from_svd(
    const SVDResult<M, N, T>& result,
    scalar_type_t<T>          rel_tol = detail::svd_default_rel_tol<M, N, T>()
) {
    return detail::rank_from_values<M, N, T>(result.singular_values, result.success, rel_tol);
}

/**
 * @brief Forms the Moore–Penrose pseudoinverse A⁺ from an SVD of A, as `pseudo_inverse(A)` does.
 *
 * For a caller that reads the same SVD for more (the rank, the null space). Does not iterate.
 *
 * @param s SVD of the matrix.
 * @param rel_tol Singular values ≤ rel_tol·σₘₐₓ are treated as zero (default max(M, N)·ε), as in `rank_from_svd`.
 * @return Pseudoinverse (N×M), or damp::nullopt for a failed SVD.
 */
template<size_t M, size_t N, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<N, M, T>> pseudo_inverse_from_svd(
    const SVDResult<M, N, T>& s,
    scalar_type_t<T>          rel_tol = detail::svd_default_rel_tol<M, N, T>()
) {
    using real_t = scalar_type_t<T>;
    constexpr size_t K = (M < N) ? M : N;

    if (!s.success) {
        return damp::nullopt;
    }
    const real_t smax = (K > 0) ? s.singular_values[0] : real_t{0};
    const real_t tol = smax * rel_tol;

    // Sp_Uh = Σ⁺·Uᴴ : an N×M matrix whose row k is (1/σ_k)·(Uᴴ row k) for the
    // first K rows with σ_k > tol, and zero elsewhere.
    const Matrix<M, M, T> Uh = s.singular_U.conjugate_transpose();
    Matrix<N, M, T>       Sp_Uh = Matrix<N, M, T>::zeros();
    for (size_t k = 0; k < K; ++k) {
        if (s.singular_values[k] > tol) {
            const T inv = T{1} / T{s.singular_values[k]};
            for (size_t c = 0; c < M; ++c) {
                Sp_Uh(k, c) = inv * Uh(k, c);
            }
        }
    }
    return Matrix<N, M, T>(s.singular_V * Sp_Uh);
}

/**
 * @brief Computes the Moore–Penrose pseudoinverse A⁺ of a matrix of any shape, by the SVD.
 *
 * A⁺ = V·Σ⁺·Uᴴ, where Σ⁺ inverts each singular value above the tolerance and zeros the rest.
 * x = A⁺·b is the least-squares solution of smallest norm: for an overdetermined system it
 * minimizes ‖A·x − b‖, and for an underdetermined one it is the solution of smallest norm. It
 * stays defined where A loses rank, where a solve on QR returns an empty optional. For a square
 * nonsingular A, `mat::solve` is cheaper and does not iterate.
 *
 * @code
 * constexpr Matrix A{{1.0, 0.0}, {1.0, 1.0}, {1.0, 2.0}};
 * constexpr ColVec y{1.0, 2.9, 5.1};
 * constexpr auto   Ap = mat::pseudo_inverse(A); // optional: 2 × 3
 * constexpr auto   c = Ap.value() * y;          // the least-squares line through the readings
 * @endcode
 *
 * @note Compare with MATLAB®'s pinv(A).
 * @warning Iterative (data-dependent sweep count): design-time analysis, not a tick.
 *
 * @param A Input matrix (any shape).
 * @param rel_tol Singular values ≤ rel_tol·σₘₐₓ are treated as zero (default max(M, N)·ε).
 * @return Pseudoinverse (N×M), or damp::nullopt when the SVD fails (a non-finite entry in A, or
 *         the sweeps did not converge).
 */
template<size_t M, size_t N, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<N, M, T>> pseudo_inverse(
    const Matrix<M, N, T>& A,
    scalar_type_t<T>       rel_tol = detail::svd_default_rel_tol<M, N, T>()
) {
    return pseudo_inverse_from_svd(svd(A), rel_tol);
}

/** @brief Holds an orthonormal basis of the null space (kernel) of a matrix: the last `dim` columns of `vectors`. */
template<size_t N, typename T>
struct [[nodiscard]] NullSpace {
    Matrix<N, N, T> vectors{}; ///< Kernel basis = the last `dim` columns
    size_t          dim = 0;   ///< Nullity (number of basis vectors)

    /** @brief Converts the basis to the scalar @p U (real matrices). */
    template<typename U>
        requires damp::is_floating_point_v<T>
    constexpr NullSpace<N, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Finds an orthonormal basis of the null space of a matrix from its SVD, as `null_space(A)` does.
 *
 * For a caller that reads the same SVD for more (the pseudoinverse). Does not iterate.
 *
 * @param s SVD of the matrix.
 * @param rel_tol Singular values ≤ rel_tol·σₘₐₓ are treated as zero (default max(M, N)·ε), as in `rank_from_svd`.
 * @return NullSpace whose last `dim` columns form an orthonormal kernel basis, or damp::nullopt for a failed SVD.
 */
template<size_t M, size_t N, typename T>
[[nodiscard]] constexpr damp::optional<NullSpace<N, T>> null_space_from_svd(
    const SVDResult<M, N, T>& s,
    scalar_type_t<T>          rel_tol = detail::svd_default_rel_tol<M, N, T>()
) {
    if (!s.success) {
        return damp::nullopt;
    }
    NullSpace<N, T> out;
    out.vectors = s.singular_V;
    out.dim = N - rank_from_svd(s, rel_tol);
    return out;
}

/**
 * @brief Finds an orthonormal basis of the null space {x : A·x = 0} of a matrix, by the SVD.
 *
 * The right singular vectors whose singular value counts as zero span the kernel. The singular
 * values come in descending order, so those vectors are the trailing columns of V: the basis is
 * the last `dim` columns of `vectors`, and `dim` is 0 when A has full column rank. For a real
 * eigenvalue λ of a square A, `null_space(A - lambda * I)` gives its eigenvectors.
 *
 * @note Compare with MATLAB®'s null(A) (which returns those columns directly).
 * @warning Iterative (data-dependent sweep count): design-time analysis, not a tick.
 *
 * @param A Input matrix (any shape).
 * @param rel_tol Singular values ≤ rel_tol·σₘₐₓ are treated as zero (default max(M, N)·ε).
 * @return NullSpace whose last `dim` columns form an orthonormal kernel basis, or damp::nullopt
 *         when the SVD fails (a non-finite entry in A, or the sweeps did not converge).
 */
template<size_t M, size_t N, typename T>
[[nodiscard]] constexpr damp::optional<NullSpace<N, T>> null_space(
    const Matrix<M, N, T>& A,
    scalar_type_t<T>       rel_tol = detail::svd_default_rel_tol<M, N, T>()
) {
    return null_space_from_svd(svd(A), rel_tol);
}

} // namespace mat

} // namespace damp
