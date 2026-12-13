// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/matrix/matrix.hpp"

/**
 * @file svd.hpp
 * @brief Singular value decomposition via the one-sided Jacobi method, plus the
 *        two routines it underpins: the Moore–Penrose pseudoinverse and an
 *        orthonormal null-space basis. Works for real and complex matrices of
 *        any shape (tall, wide, square, rank-deficient).
 *
 * The one-sided Jacobi SVD is chosen over the bidiagonal Golub–Kahan SVD because
 * it is simple, constexpr-friendly, and computes small singular values with high
 * relative accuracy — exactly the property that makes rank, null-space, and
 * pseudoinverse robust. For the matrix sizes typical of control design (n ≲ 20)
 * its O(n³) per sweep cost is negligible.
 *
 * @see Golub & Van Loan, "Matrix Computations" (4th ed., 2013), §8.6 (Jacobi SVD)
 * @see J. Demmel, K. Veselić, "Jacobi's method is more accurate than QR,"
 *      SIAM J. Matrix Anal. Appl. 13(4), 1992,
 *      https://doi.org/10.1137/0613074
 */


#include "damp/backend.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/core.hpp"
#include "damp/matrix/eigen.hpp" // scale_by_pow2
#include "damp/matrix/matrix_traits.hpp"

namespace damp {

namespace mat {

/**
 * @brief Result of a full singular value decomposition A = U·Σ·Vᴴ.
 *
 * U (M×M) and V (N×N) are unitary; singular_values holds the min(M,N) diagonal
 * entries of Σ in non-increasing order. For real T, "unitary" means orthogonal
 * and Vᴴ = Vᵀ.
 */
template<size_t M, size_t N, typename T>
struct [[nodiscard]] SVDResult {
    Matrix<M, M, T>                                singular_U{};      ///< Left singular vectors.
    damp::array<scalar_type_t<T>, (M < N ? M : N)> singular_values{}; ///< Descending, ≥ 0.
    Matrix<N, N, T>                                singular_V{};      ///< Right singular vectors.
    bool                                           success{false};    ///< Finite input, the Jacobi sweeps converged, and every σ fits in T.

    /** @brief True for finite input whose Jacobi sweeps converged to singular values that fit in T. */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }
};

namespace detail {

/** @brief Default relative rank threshold max(M, N)·eps (MATLAB® rank / pinv / null). */
template<size_t M, size_t N, typename T>
[[nodiscard]] constexpr scalar_type_t<T> svd_default_rel_tol() {
    return static_cast<scalar_type_t<T>>(M > N ? M : N) * damp::eps<T>();
}

/**
 * @brief One-sided Jacobi SVD of a tall/square matrix A (P×Q, P ≥ Q).
 *
 * Orthogonalizes the columns of A by a sequence of two-sided rotations; the
 * orthogonalized column norms are the singular values, the normalized columns
 * the (economy) left vectors, and the accumulated rotations the right vectors.
 * The left factor is then completed to a full P×P unitary by Gram–Schmidt so
 * the result is a genuine full SVD even when A is rank-deficient.
 *
 * A pair of columns is rotated while its cosine |⟨a_p, a_q⟩| / (‖a_p‖‖a_q‖)
 * exceeds P·eps (Demmel–Veselić), so every nonzero column — however small —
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
template<size_t P, size_t Q, typename T>
[[nodiscard]] constexpr SVDResult<P, Q, T> jacobi_svd_tall(const Matrix<P, Q, T>& A) {
    static_assert(P >= Q, "jacobi_svd_tall requires P >= Q (transpose wide inputs)");
    using real_t = scalar_type_t<T>;
    const real_t tol = static_cast<real_t>(P) * damp::eps<T>();
    // Below min/eps a column norm has lost relative precision: its direction is noise.
    const real_t tiny = damp::numeric_limits<real_t>::min() / damp::eps<T>();
    // A column norm can reach √P·max|a|; past this, rescale before taking norms.
    const real_t big = damp::numeric_limits<real_t>::max() / (real_t{2} * static_cast<real_t>(P));

    real_t amax = real_t{0};
    for (size_t i = 0; i < P; ++i) {
        for (size_t j = 0; j < Q; ++j) {
            amax = damp::max(amax, damp::abs(A(i, j)));
        }
    }
    // Rescale only when needed: up when every entry is below one (none is pushed toward
    // underflow), down when a norm could overflow. Otherwise a graded A keeps its entries.
    // W = A/2^e, scaled exactly: no reciprocal of amax, which flushes or overflows near the ends.
    int e = 0;
    if (amax > real_t{0} && amax < real_t{1}) {
        e = detail::binary_exponent(amax); // largest entry of W in [1, 2)
    } else if (amax > big) {
        e = detail::binary_exponent(amax) - detail::binary_exponent(big) + 1; // below big
    }
    const auto pow2 = [](T x, int k) {
        if constexpr (damp::is_floating_point_v<T>) {
            return scale_by_pow2(x, k);
        } else {
            return T{scale_by_pow2(x.real(), k), scale_by_pow2(x.imag(), k)};
        }
    };
    Matrix<P, Q, T> W = A;
    if (e != 0) {
        for (size_t i = 0; i < P; ++i) {
            for (size_t j = 0; j < Q; ++j) {
                W(i, j) = pow2(A(i, j), -e);
            }
        }
    }
    Matrix<Q, Q, T> V = Matrix<Q, Q, T>::identity();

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
                    for (size_t i = 0; i < Q; ++i) {
                        const T vip = V(i, p);
                        const T viq = V(i, q);
                        V(i, p) = (c * vip) + ((ph * T{sn}) * viq);
                        V(i, q) = (-sn * vip) + (phc * viq);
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
    SVDResult<P, Q, T> out;
    out.singular_V = V;
    out.success = converged;
    for (size_t j = 0; j < Q; ++j) {
        out.singular_values[j] = d[j];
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
            for (size_t r = 0; r < P; ++r) {
                damp::swap(W(r, i), W(r, best));
            }
            for (size_t r = 0; r < Q; ++r) {
                damp::swap(out.singular_V(r, i), out.singular_V(r, best));
            }
        }
    }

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

    for (size_t j = 0; j < Q; ++j) {
        out.singular_values[j] = scale_by_pow2(out.singular_values[j], e);
        out.success = out.success && damp::isfinite(out.singular_values[j]); // σ above max: not representable
    }
    return out;
}

} // namespace detail

/**
 * @brief Full singular value decomposition A = U·Σ·Vᴴ (one-sided Jacobi).
 *
 * @tparam M Rows, @tparam N Columns, @tparam T float/double or damp::complex.
 * @param A Input matrix (any shape).
 * @return SVDResult with unitary U (M×M), descending singular values, unitary
 *         V (N×N). Wide inputs (M < N) are handled by decomposing Aᴴ internally.
 *         A NaN or ±Inf entry returns success = false with every factor zero; a singular
 *         value above the largest value of T returns success = false too, that value not
 *         finite. success is the test: no NaN marks a failure.
 *
 * @note Compare with MATLAB®'s [U, S, V] = svd(A).
 */
template<size_t M, size_t N, typename T>
[[nodiscard]] constexpr SVDResult<M, N, T> svd(const Matrix<M, N, T>& A) {
    const bool finite = mat::all_of(A, [](const T& v) {
        if constexpr (damp::is_floating_point_v<T>) {
            return damp::isfinite(v);
        } else {
            return damp::isfinite(v.real()) && damp::isfinite(v.imag());
        }
    });
    if (!finite) {
        // The sweeps would zero a NaN column and report plausible singular values. The result
        // stays zero: a quiet_NaN() fill is poison under clang's -ffinite-math-only, and read 0.
        return SVDResult<M, N, T>{};
    }
    if constexpr (M >= N) {
        return detail::jacobi_svd_tall<M, N, T>(A);
    } else {
        // A = (Aᴴ)ᴴ = (Uᵣ·Σ·Vᵣᴴ)ᴴ = Vᵣ·Σ·Uᵣᴴ ⇒ swap the factors.
        const auto r = detail::jacobi_svd_tall<N, M, T>(A.conjugate_transpose());
        return SVDResult<M, N, T>{r.singular_V, r.singular_values, r.singular_U, r.success};
    }
}

/**
 * @brief Numerical rank from a precomputed SVD result.
 * @param result SVD of the matrix.
 * @param rel_tol Singular values ≤ rel_tol·σ_max are treated as zero (default max(M, N)·eps, as MATLAB®).
 * @return The rank; 0 for a failed SVD (a non-finite entry, or the sweeps did not converge), so a
 *         full-rank test refuses it.
 */
template<size_t M, size_t N, typename T>
[[nodiscard]] constexpr size_t rank_from_svd(
    const SVDResult<M, N, T>& result,
    scalar_type_t<T>          rel_tol = detail::svd_default_rel_tol<M, N, T>()
) {
    if (!result.success) {
        return 0;
    }
    constexpr size_t       K = (M < N) ? M : N;
    const scalar_type_t<T> smax = (K > 0) ? result.singular_values[0] : scalar_type_t<T>{0};
    const scalar_type_t<T> tol = smax * rel_tol;
    size_t                 r = 0;
    for (size_t k = 0; k < K; ++k) {
        if (result.singular_values[k] > tol) {
            ++r;
        }
    }
    return r;
}

/**
 * @brief Moore–Penrose pseudoinverse A⁺ from a precomputed SVD result of A: as pseudo_inverse(A),
 *        for a caller that reads the same SVD for more (the rank, the null space).
 * @param s SVD of the matrix.
 * @param rel_tol Singular values ≤ rel_tol·σ_max are treated as zero (default max(M, N)·eps, as MATLAB®): rank_from_svd's.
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
 * @brief Moore–Penrose pseudoinverse A⁺ via SVD.
 *
 * A⁺ = V·Σ⁺·Uᴴ, where Σ⁺ inverts each singular value above the tolerance and
 * zeros the rest. Gives the least-squares minimum-norm solution: for an
 * overdetermined system x = A⁺·b minimizes ‖A·x − b‖; for an underdetermined
 * one it returns the smallest-norm solution. Reduces to A⁻¹ when A is square and
 * nonsingular.
 *
 * @param A Input matrix (any shape).
 * @param rel_tol Singular values ≤ rel_tol·σ_max are treated as zero (default max(M, N)·eps, as MATLAB®).
 * @return Pseudoinverse (N×M), or damp::nullopt when the SVD fails (a non-finite entry in A, or
 *         the sweeps did not converge).
 *
 * @note Compare with MATLAB®'s pinv(A).
 */
template<size_t M, size_t N, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<N, M, T>> pseudo_inverse(
    const Matrix<M, N, T>& A,
    scalar_type_t<T>       rel_tol = detail::svd_default_rel_tol<M, N, T>()
) {
    return pseudo_inverse_from_svd(svd(A), rel_tol);
}

/** @brief Orthonormal basis for the null space (kernel) of a matrix. */
template<size_t N, typename T>
struct [[nodiscard]] NullSpace {
    Matrix<N, N, T> vectors{}; ///< Kernel basis = the last `dim` columns.
    size_t          dim = 0;   ///< Nullity (number of basis vectors).
};

/**
 * @brief Orthonormal basis for the null space of a matrix from a precomputed SVD result of it: as
 *        null_space(A), for a caller that reads the same SVD for more (the pseudoinverse).
 * @param s SVD of the matrix.
 * @param rel_tol Singular values ≤ rel_tol·σ_max are treated as zero (default max(M, N)·eps, as MATLAB®): rank_from_svd's.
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
 * @brief Orthonormal basis for the null space {x : A·x = 0} via SVD.
 *
 * The right singular vectors with zero singular value span the kernel. Because
 * the singular values are sorted descending, those vectors are the trailing
 * columns of V — so the basis is the last `dim` columns of the returned matrix.
 *
 * @param A Input matrix (any shape).
 * @param rel_tol Singular values ≤ rel_tol·σ_max are treated as zero (default max(M, N)·eps, as MATLAB®).
 * @return NullSpace whose last `dim` columns form an orthonormal kernel basis, or damp::nullopt
 *         when the SVD fails (a non-finite entry in A, or the sweeps did not converge).
 *
 * @note Compare with MATLAB®'s null(A) (which returns those columns directly).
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
