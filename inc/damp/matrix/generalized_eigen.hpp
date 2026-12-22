// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file generalized_eigen.hpp
 * @brief Computes the generalized eigenvalues of a real square pencil A − λB by the QZ algorithm.
 *
 * The generalized eigenvalues are the λ with det(A − λB) = 0. They are the poles of a descriptor
 * model E ẋ = A x, where E may be singular and E⁻¹A does not exist, and the eigenvalues of A when
 * B = I. A singular B gives eigenvalues at infinity, generically one for each rank it loses: they
 * are counted, not stored.
 *
 * @par Example
 * @code
 * constexpr Matrix A{{1.0, 2.0, 0.0}, {0.0, 3.0, 1.0}, {1.0, 0.0, 2.0}};
 * constexpr Matrix B{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 0.0}};
 * constexpr auto   ev = mat::generalized_eigenvalues(A, B);
 * static_assert(ev.success && ev.n_finite == 2); // B has rank 2: one eigenvalue at infinity
 * @endcode
 *
 * The pencil must be regular, det(A − λB) not zero for every λ. The QZ iteration runs a number of
 * sweeps that depends on the data: call it in a design or an analysis, not on a tick.
 *
 * @par Algorithm
 * The pencil is reduced to Hessenberg–triangular form (A upper Hessenberg, B upper triangular)
 * by Householder reflections and plane rotations, then the implicit double-shift QZ iteration
 * drives A to quasi-triangular form while B stays triangular. Every transformation is
 * orthogonal, so the computed eigenvalues are exact for a pencil within a few ε of (A, B) in
 * norm. The arithmetic is real, as in `mat::compute_eigenvalues`: a complex conjugate pair comes
 * out of a 2×2 diagonal block as an exact conjugate pair.
 *
 * A zero (or negligible) diagonal entry of B is an infinite eigenvalue. It is chased to the
 * bottom of the active block by rotations and deflated there, so the finite eigenvalues are
 * computed from a pencil whose B part is safely nonsingular. A diagonal entry of B counts as
 * zero when it is at most @f$ n \varepsilon \|B\|_F @f$: a perturbation of that size, which the
 * backward error of the reduction already allows, makes it exactly zero. The converse does not
 * hold: rounding in the reduction and the sweeps can leave the diagonal entry of an exactly
 * singular B some ten to a hundred times @f$ \varepsilon \|B\|_F @f$. That infinite eigenvalue
 * then comes out finite, with |λ| of order ‖A‖/(ε‖B‖) or more, as with LAPACK's xGGEV.
 *
 * @see "An Algorithm for Generalized Matrix Eigenvalue Problems" (Moler & Stewart, 1973), SIAM J.
 *      Numer. Anal. 10(2)
 * @see "Matrix Computations" (Golub & Van Loan, 2013), §7.7 (the QZ method)
 */


#include "damp/backend.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/core.hpp"
#include "damp/matrix/decomposition.hpp" // full_qr, reduction_roundoff, scale_entries
#include "damp/matrix/solve.hpp"         // lu_solve

namespace damp {
namespace mat {

/**
 * @brief Holds the finite generalized eigenvalues of A − λB, and how many there are.
 *
 * The finite eigenvalues are the first `n_finite` entries of `values`, in the order of their
 * diagonal position in the generalized Schur form, top first; the entries past them are zero. The
 * other N − `n_finite` eigenvalues are infinite (B singular). A complex pair occupies two
 * consecutive entries, positive imaginary part first.
 *
 * @tparam N Pencil dimension
 * @tparam T Floating-point scalar type
 */
template<size_t N, typename T = double>
struct [[nodiscard]] GeneralizedEigenResult {
    damp::array<damp::complex<T>, N> values{};       ///< Finite eigenvalues λ with det(A − λB) = 0, the first n_finite entries
    size_t                           n_finite{0};    ///< Number of finite eigenvalues; the other N − n_finite are infinite
    bool                             success{false}; ///< The pencil is finite and every eigenvalue deflated within the iteration budget

    /** @brief Returns `success`: whether the eigenvalues were found. */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Converts the eigenvalues to the scalar @p U. */
    template<typename U>
    constexpr GeneralizedEigenResult<N, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {

/** @brief A plane rotation [c s; −s c]. */
template<typename T>
struct PlaneRotation {
    T c{1}; ///< Cosine
    T s{0}; ///< Sine
};

/** @brief The rotation G with G·[f; g] = [r; 0], r = ‖(f, g)‖ (the identity when both are zero). */
template<typename T>
[[nodiscard]] constexpr PlaneRotation<T> rotation_onto_first(T f, T g) {
    const T scale = damp::max(damp::abs(f), damp::abs(g));
    if (!(scale > T{0})) {
        return {};
    }
    const T fs = opaque_value(f / scale); // squared below
    const T gs = opaque_value(g / scale);
    const T r = damp::sqrt((fs * fs) + (gs * gs));
    return {fs / r, gs / r};
}

/** @brief Rows i, i+1 of M on the columns [c0, c1) ← G·(rows i, i+1). */
template<size_t N, typename T>
constexpr void rotate_rows(Matrix<N, N, T>& M, size_t i, size_t c0, size_t c1, const PlaneRotation<T>& g) {
    for (size_t j = c0; j < c1; ++j) {
        const T x = M(i, j);
        const T y = M(i + 1, j);
        M(i, j) = (g.c * x) + (g.s * y);
        M(i + 1, j) = (g.c * y) - (g.s * x);
    }
}

/**
 * @brief Columns j, j+1 of M on the rows [r0, r1) ← (columns j, j+1)·Gᵀ
 *
 * With g = rotation_onto_first(q, p) this maps a row's pair [p, q] to [0, r]: it zeroes the
 * entry in column j.
 */
template<size_t N, typename T>
constexpr void rotate_cols(Matrix<N, N, T>& M, size_t j, size_t r0, size_t r1, const PlaneRotation<T>& g) {
    for (size_t i = r0; i < r1; ++i) {
        const T x = M(i, j);
        const T y = M(i, j + 1);
        M(i, j) = (g.c * x) - (g.s * y);
        M(i, j + 1) = (g.s * x) + (g.c * y);
    }
}

/** @brief A Householder reflector H = I − β·u·uᵀ on three consecutive indices. */
template<typename T>
struct Reflector3 {
    damp::array<T, 3> u{};     ///< Householder vector, scaled to its largest entry
    T                 beta{0}; ///< 2/(uᵀu), or 0 for the identity
};

/** @brief The reflector with H·(x₀, x₁, x₂) = ∓‖x‖·e_t, the sign chosen so u_t does not cancel. */
template<typename T>
[[nodiscard]] constexpr Reflector3<T> reflector3(T x0, T x1, T x2, size_t t) {
    Reflector3<T> h{};
    const T       scale = damp::max(damp::abs(x0), damp::max(damp::abs(x1), damp::abs(x2)));
    if (!(scale > T{0})) {
        return h;
    }
    h.u = {opaque_value(x0 / scale), opaque_value(x1 / scale), opaque_value(x2 / scale)};
    const T nrm = damp::sqrt((h.u[0] * h.u[0]) + (h.u[1] * h.u[1]) + (h.u[2] * h.u[2]));
    const T ut = h.u[t];
    h.u[t] = ut + damp::copysign(nrm, ut);
    h.beta = T{1} / (nrm * (nrm + damp::abs(ut)));
    return h;
}

/** @brief Rows k … k+2 of M on the columns [c0, c1) ← H·(rows k … k+2). */
template<size_t N, typename T>
constexpr void reflect_rows3(Matrix<N, N, T>& M, const Reflector3<T>& h, size_t k, size_t c0, size_t c1) {
    for (size_t j = c0; j < c1; ++j) {
        const T w = h.beta * ((h.u[0] * M(k, j)) + (h.u[1] * M(k + 1, j)) + (h.u[2] * M(k + 2, j)));
        M(k, j) -= w * h.u[0];
        M(k + 1, j) -= w * h.u[1];
        M(k + 2, j) -= w * h.u[2];
    }
}

/** @brief Columns k … k+2 of M on the rows [r0, r1) ← (columns k … k+2)·H. */
template<size_t N, typename T>
constexpr void reflect_cols3(Matrix<N, N, T>& M, const Reflector3<T>& h, size_t k, size_t r0, size_t r1) {
    for (size_t i = r0; i < r1; ++i) {
        const T w = h.beta * ((M(i, k) * h.u[0]) + (M(i, k + 1) * h.u[1]) + (M(i, k + 2) * h.u[2]));
        M(i, k) -= w * h.u[0];
        M(i, k + 1) -= w * h.u[1];
        M(i, k + 2) -= w * h.u[2];
    }
}

/**
 * @brief What a QZ step transforms beside its window [l, h]
 *
 * The eigenvalues need the window alone. The generalized Schur form needs every row transform on
 * the columns right of the window too, every column transform on the rows above it, and the column
 * transforms accumulated in Z.
 */
template<size_t N, typename T>
struct QzReach {
    size_t           top{0};     ///< First row a column transform reaches
    size_t           right{0};   ///< One past the last column a row transform reaches
    Matrix<N, N, T>* z{nullptr}; ///< Right Schur vectors, or null for the eigenvalues alone

    /** @brief The reach over the window [l, h] of an n×n pencil. */
    [[nodiscard]] static constexpr QzReach of(size_t l, size_t h, size_t n, Matrix<N, N, T>* z) {
        return (z != nullptr) ? QzReach{0, n, z} : QzReach{l, h + 1, nullptr};
    }
};

/** @brief rotate_cols on every row of @p z, or nothing without it. */
template<size_t N, typename T>
constexpr void accumulate(Matrix<N, N, T>* z, size_t j, const PlaneRotation<T>& g) {
    if (z != nullptr) {
        rotate_cols(*z, j, 0, N, g);
    }
}

/**
 * @brief Reduce the leading n×n block of the pencil (A, B) to Hessenberg–triangular form
 *
 * B = QR by Householder reflections (Qᵀ applied to A), then for each column of A the entries
 * below the subdiagonal are rotated out from the bottom up. Each row rotation fills in one
 * entry under B's diagonal, which a column rotation removes again.
 *
 * @see "Matrix Computations" (Golub & Van Loan, 2013), Algorithm 7.7.1
 */
template<size_t N, typename T>
constexpr void hessenberg_triangular(Matrix<N, N, T>& A, Matrix<N, N, T>& B, size_t n, Matrix<N, N, T>* z = nullptr) {
    damp::array<T, N> u{};
    for (size_t j = 0; j + 1 < n; ++j) {
        T scale = T{0};
        for (size_t i = j; i < n; ++i) {
            scale = damp::max(scale, damp::abs(B(i, j)));
        }
        if (!(scale > T{0})) {
            continue;
        }
        T nrm_sq = T{0};
        for (size_t i = j; i < n; ++i) {
            u[i] = opaque_value(B(i, j) / scale);
            nrm_sq += u[i] * u[i];
        }
        const T nrm = damp::sqrt(nrm_sq);
        const T ut = u[j];
        u[j] = ut + damp::copysign(nrm, ut);
        const T    beta = T{1} / (nrm * (nrm + damp::abs(ut)));
        const auto reflect = [&](Matrix<N, N, T>& M, size_t c0) {
            for (size_t c = c0; c < n; ++c) {
                T w = T{0};
                for (size_t i = j; i < n; ++i) {
                    w += u[i] * M(i, c);
                }
                w *= beta;
                for (size_t i = j; i < n; ++i) {
                    M(i, c) -= w * u[i];
                }
            }
        };
        reflect(B, j);
        reflect(A, 0);
        for (size_t i = j + 1; i < n; ++i) {
            B(i, j) = T{0};
        }
    }
    //! A 2×2 pencil is already Hessenberg; compiling the rotations only for N ≥ 3 keeps their
    //! indices out of instantiations where they cannot run (a -Warray-bounds false positive).
    if constexpr (N >= 3) {
        for (size_t j = 0; j + 2 < n; ++j) {
            for (size_t i = n - 1; i >= j + 2; --i) {
                const auto row = rotation_onto_first(A(i - 1, j), A(i, j));
                rotate_rows(A, i - 1, j, n, row);
                rotate_rows(B, i - 1, i - 1, n, row);
                A(i, j) = T{0};
                const auto col = rotation_onto_first(B(i, i), B(i, i - 1));
                rotate_cols(B, i - 1, 0, i + 1, col);
                rotate_cols(A, i - 1, 0, n, col);
                accumulate(z, i - 1, col);
                B(i, i - 1) = T{0};
            }
        }
    }
}

/** @brief The two eigenvalues of a 2×2 block of a Hessenberg–triangular pencil. */
template<typename T>
struct PencilPair {
    damp::complex<T> first{};  ///< Positive imaginary part for a complex pair
    damp::complex<T> second{}; ///< Conjugate of first for a complex pair
};

/**
 * @brief Roots of det(A₂ − λB₂) for A₂ = [a₀₀ a₀₁; a₁₀ a₁₁], B₂ = [b₀₀ b₀₁; 0 b₁₁], b₀₀b₁₁ ≠ 0
 *
 * A₂ and B₂ are divided by their largest entries, and the roots are found relative to a shift
 * σ: the diagonal ratio s₀ = a₀₀/b₀₀ or s₁ = a₁₁/b₁₁ nearer zero, so that A₂ − σB₂ rounds least.
 * For σ = s₀ the (0, 0) entry of A₂ − σB₂ is zero up to a rounding of a₀₀, which is dropped as
 * a backward error, and μ = λ − σ solves
 * @f[ \mu^2 - 2p\mu - q = 0,\quad p = \tfrac12\bigl(s_1 - s_0 - \hat s\, b_{01}\bigr),\quad
 *     q = \hat s\,(a_{01} - \sigma b_{01}),\quad \hat s = \frac{a_{10}}{b_{00} b_{11}} @f]
 * (for σ = s₁, exchange s₀ and s₁ in p). p is half the gap between the two ratios, less
 * ŝb₀₁/2, so the discriminant @f$ p^2 + q @f$ is a square plus a product: no difference of
 * large squares. Two close eigenvalues keep their digits, and whether they are real is
 * decided by comparing |p| with √(−q), not by the sign of a quantity that cancelled. The
 * unshifted quadratic in λ loses ε·λ²/gap instead, enough to report a complex pair with a
 * small imaginary part as real.
 *
 * Neither p² nor q is formed, so a small block does not underflow in float:
 * @f$ \sqrt{|q|} = \sqrt{|\hat s|}\,\sqrt{|a_{01} - \sigma b_{01}|} @f$, and
 * @f$ \sqrt{p^2 + q} @f$ is the scaled norm of (p, √q) for q ≥ 0 and
 * @f$ \sqrt{|p| - \sqrt{|q|}}\,\sqrt{|p| + \sqrt{|q|}} @f$ for q < 0. A real pair takes
 * @f$ \mu = p + \operatorname{sign}(p)\sqrt{p^2 + q} @f$, which does not cancel, and the other
 * root as @f$ -q/\mu @f$. Adding σ back can still cancel in the eigenvalue of smaller magnitude;
 * when it is less than half the other, it is taken as det A₂/(b₀₀b₁₁) over the other instead,
 * so a small b₀₀ or b₁₁ gives one large eigenvalue without costing the other its digits.
 *
 * @see LAPACK xLAG2, whose shifted formulation it credits to C. Van Loan
 */
template<typename T>
[[nodiscard]] constexpr PencilPair<T> pencil_2x2_eigenvalues(T a00, T a01, T a10, T a11, T b00, T b01, T b11) {
    const T a_max = damp::max(damp::max(damp::abs(a00), damp::abs(a01)), damp::max(damp::abs(a10), damp::abs(a11)));
    const T b_max = damp::max(damp::max(damp::abs(b00), damp::abs(b01)), damp::abs(b11));
    if (!(a_max > T{0})) {
        return {};
    }
    //! Divisors clamped to [min, 1/min] keep their reciprocals normal under -freciprocal-math.
    constexpr T lo = damp::numeric_limits<T>::min();
    const T     sa = damp::clamp(a_max, lo, T{1} / lo);
    const T     sb = damp::clamp(b_max, lo, T{1} / lo);
    a00 /= sa;
    a01 /= sa;
    a10 /= sa;
    a11 /= sa;
    b00 /= sb;
    b01 /= sb;
    b11 /= sb;
    const T    s0 = a00 / b00;
    const T    s1 = a11 / b11;
    const T    s_hat = (a10 / b00) / b11;
    const bool shift_by_s0 = damp::abs(s0) <= damp::abs(s1);
    const T    sigma = shift_by_s0 ? s0 : s1;
    const T    other = shift_by_s0 ? s1 : s0;
    const T    p = static_cast<T>(0.5) * ((other - sigma) - (s_hat * b01));
    const T    a01_shifted = a01 - (sigma * b01);
    const T    root_q = damp::sqrt(damp::abs(s_hat)) * damp::sqrt(damp::abs(a01_shifted)); // √|q|
    const bool q_negative = (root_q > T{0}) && ((s_hat < T{0}) != (a01_shifted < T{0}));
    const T    abs_p = damp::abs(p);
    const T    unit = sa / sb;
    if (q_negative && abs_p < root_q) {
        const T re = sigma + p;
        const T im = damp::sqrt(root_q - abs_p) * damp::sqrt(root_q + abs_p);
        return {damp::complex<T>{re * unit, im * unit}, damp::complex<T>{re * unit, -im * unit}};
    }
    const T r = q_negative ? (damp::sqrt(abs_p - root_q) * damp::sqrt(abs_p + root_q))
                           : detail::scaled_norm2<T>(2, [&](size_t k) { return (k == 0) ? abs_p : root_q; });
    const T mu_far = p + damp::copysign(r, p);
    T       mu_near = T{0}; // −q/μ_far; μ_far is zero only when p and q both are
    if (mu_far != T{0}) {
        const T q_over_mu = root_q * (root_q / mu_far);
        mu_near = q_negative ? q_over_mu : -q_over_mu;
    }
    T big = sigma + mu_far;
    T small = sigma + mu_near;
    if (damp::abs(small) > damp::abs(big)) {
        damp::swap(big, small);
    }
    if (damp::abs(small) < static_cast<T>(0.5) * damp::abs(big)) {
        small = ((((a00 * a11) - (a01 * a10)) / b00) / b11) / big;
    }
    return {damp::complex<T>{big * unit, T{0}}, damp::complex<T>{small * unit, T{0}}};
}

/**
 * @brief Move the zero at B(j, j) to B(h, h) and deflate it as an infinite eigenvalue at h
 *
 * A row rotation on rows k, k+1 zeroes B(k+1, k+1); the entry it fills in at A(k+1, k−1) is
 * removed by a column rotation on columns k−1, k, which also restores B(k−1, k−1), the zero the
 * step before started from. At the bottom a column rotation zeroes A(h, h−1) and restores
 * B(h−1, h−1), leaving the eigenvalue (A(h, h), 0) split off.
 *
 * @see "Matrix Computations" (Golub & Van Loan, 2013), §7.7.5 (deflation of a zero bᵢᵢ)
 */
template<size_t N, typename T>
constexpr void chase_infinite_eigenvalue(Matrix<N, N, T>& A, Matrix<N, N, T>& B, size_t l, size_t h, size_t j, const QzReach<N, T>& reach) {
    B(j, j) = T{0};
    for (size_t k = j; k < h; ++k) {
        const auto row = rotation_onto_first(B(k, k + 1), B(k + 1, k + 1));
        rotate_rows(B, k, k + 1, reach.right, row);
        rotate_rows(A, k, (k > l) ? k - 1 : l, reach.right, row);
        B(k + 1, k + 1) = T{0};
        if (k > l) {
            const auto col = rotation_onto_first(A(k + 1, k), A(k + 1, k - 1));
            rotate_cols(A, k - 1, reach.top, k + 2, col);
            rotate_cols(B, k - 1, reach.top, k + 1, col);
            accumulate(reach.z, k - 1, col);
            A(k + 1, k - 1) = T{0};
        }
    }
    if (h > l) {
        const auto col = rotation_onto_first(A(h, h), A(h, h - 1));
        rotate_cols(A, h - 1, reach.top, h + 1, col);
        rotate_cols(B, h - 1, reach.top, h + 1, col);
        accumulate(reach.z, h - 1, col);
        A(h, h - 1) = T{0};
    }
}

/**
 * @brief One implicit double-shift QZ sweep on the unreduced window [l, h] (h ≥ l + 2)
 *
 * The shifts are the eigenvalues of the trailing 2×2 block of M = A·B⁻¹, and the sweep starts
 * from the first column of (M − σ₁I)(M − σ₂I), which has three nonzero entries. M is never
 * formed: the entries needed follow from M·B = A by back substitution on B's leading 2×2 and
 * trailing 3×3 blocks. An exceptional sweep takes the pair c ± i·0.66e instead, c = m_hh + 0.75e,
 * e = |m_{h,h−1}| + |m_{h−1,h−2}|. The bulge is chased down by a reflector on three rows of the
 * pencil, then a reflector and a rotation on columns that restore B's triangle.
 *
 * @see "Matrix Computations" (Golub & Van Loan, 2013), Algorithm 7.7.2
 */
template<size_t N, typename T>
constexpr void qz_sweep(Matrix<N, N, T>& A, Matrix<N, N, T>& B, size_t l, size_t h, bool exceptional, const QzReach<N, T>& reach) {
    // Leading entries of M = A·B⁻¹.
    const T m00 = A(l, l) / B(l, l);
    const T m10 = A(l + 1, l) / B(l, l);
    const T m01 = (A(l, l + 1) - (m00 * B(l, l + 1))) / B(l + 1, l + 1);
    const T m11 = (A(l + 1, l + 1) - (m10 * B(l, l + 1))) / B(l + 1, l + 1);
    const T m21 = A(l + 2, l + 1) / B(l + 1, l + 1);
    // Trailing 2×2 of M (rows and columns h−1, h) and the entry left of it.
    const T mpq = A(h - 1, h - 2) / B(h - 2, h - 2);
    const T mpp = (A(h - 1, h - 1) - (mpq * B(h - 2, h - 1))) / B(h - 1, h - 1);
    const T mpr = (A(h - 1, h) - (mpq * B(h - 2, h)) - (mpp * B(h - 1, h))) / B(h, h);
    const T mrp = A(h, h - 1) / B(h - 1, h - 1);
    const T mrr = (A(h, h) - (mrp * B(h - 1, h))) / B(h, h);
    T       x{0};
    T       y{0};
    T       z = m21 * m10;
    if (exceptional) {
        const T e = damp::abs(mrp) + damp::abs(mpq);
        const T c = mrr + (static_cast<T>(0.75) * e);
        const T s = T{2} * c;
        const T t = (c * c) + (static_cast<T>(0.4375) * e * e);
        x = (m00 * (m00 - s)) + t + (m01 * m10);
        y = m10 * (m00 + m11 - s);
    } else {
        x = ((m00 - mpp) * (m00 - mrr)) - (mpr * mrp) + (m01 * m10);
        y = m10 * ((m00 - mpp) + (m11 - mrr));
    }
    for (size_t k = l; k + 2 <= h; ++k) {
        if (k > l) {
            x = A(k, k - 1);
            y = A(k + 1, k - 1);
            z = A(k + 2, k - 1);
        }
        const auto q = reflector3(x, y, z, 0);
        reflect_rows3(A, q, k, (k > l) ? k - 1 : l, reach.right);
        reflect_rows3(B, q, k, k, reach.right);
        if (k > l) {
            A(k + 1, k - 1) = T{0};
            A(k + 2, k - 1) = T{0};
        }
        const size_t a_rows = (k + 4 < h + 1) ? k + 4 : h + 1;
        const auto   z1 = reflector3(B(k + 2, k), B(k + 2, k + 1), B(k + 2, k + 2), 2);
        reflect_cols3(A, z1, k, reach.top, a_rows);
        reflect_cols3(B, z1, k, reach.top, k + 3);
        if (reach.z != nullptr) {
            reflect_cols3(*reach.z, z1, k, 0, N);
        }
        B(k + 2, k) = T{0};
        B(k + 2, k + 1) = T{0};
        const auto z2 = rotation_onto_first(B(k + 1, k + 1), B(k + 1, k));
        rotate_cols(A, k, reach.top, a_rows, z2);
        rotate_cols(B, k, reach.top, k + 2, z2);
        accumulate(reach.z, k, z2);
        B(k + 1, k) = T{0};
    }
    const auto q = rotation_onto_first(A(h - 1, h - 2), A(h, h - 2));
    rotate_rows(A, h - 1, h - 2, reach.right, q);
    rotate_rows(B, h - 1, h - 1, reach.right, q);
    A(h, h - 2) = T{0};
    const auto z2 = rotation_onto_first(B(h, h), B(h, h - 1));
    rotate_cols(A, h - 1, reach.top, h + 1, z2);
    rotate_cols(B, h - 1, reach.top, h + 1, z2);
    accumulate(reach.z, h - 1, z2);
    B(h, h - 1) = T{0};
}

/**
 * @brief Divide the leading n×n block of @p M by 2^e, e the binary exponent of its largest entry
 *
 * The largest entry then lies in [1, 2). Powers of two scale exactly, short of the subnormal range.
 *
 * @return e (0 for a zero block)
 */
template<size_t N, typename T>
constexpr int scale_to_unit_max(Matrix<N, N, T>& M, size_t n) {
    T m_max = T{0};
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j < n; ++j) {
            m_max = damp::max(m_max, damp::abs(M(i, j)));
        }
    }
    const int e = detail::binary_exponent(m_max);
    scale_entries(M, -e, 0, n);
    return e;
}

/**
 * @brief Make x = (x₀, x₁) the first column of the pair (j, j+1), and triangularize both 2×2 blocks
 *
 * x spans a right deflating subspace of the 2×2 pencil, A₂x ∥ B₂x. A column rotation brings it to
 * column j and a row rotation, taken from the longer of A₂x and B₂x, zeroes both entries under the
 * diagonal there. Both transforms are rotations, so the step is backward stable at any x.
 */
template<size_t N, typename T>
constexpr void deflate_to_front(Matrix<N, N, T>& A, Matrix<N, N, T>& B, Matrix<N, N, T>& Z, size_t j, T x0, T x1) {
    const auto turn = rotation_onto_first(x0, -x1);
    rotate_cols(A, j, 0, j + 2, turn);
    rotate_cols(B, j, 0, j + 2, turn);
    rotate_cols(Z, j, 0, N, turn);
    const bool from_a = damp::max(damp::abs(A(j, j)), damp::abs(A(j + 1, j))) > damp::max(damp::abs(B(j, j)), damp::abs(B(j + 1, j)));
    const auto row = from_a ? rotation_onto_first(A(j, j), A(j + 1, j)) : rotation_onto_first(B(j, j), B(j + 1, j));
    rotate_rows(A, j, j, N, row);
    rotate_rows(B, j, j, N, row);
    A(j + 1, j) = T{0};
    B(j + 1, j) = T{0};
}

/** @brief Split the 2×2 block at j, B upper triangular, with the real eigenvalue λ into two 1×1 blocks. */
template<size_t N, typename T>
constexpr void split_real_pair(Matrix<N, N, T>& A, Matrix<N, N, T>& B, Matrix<N, N, T>& Z, size_t j, T lambda) {
    //! x is orthogonal to the longer row of αB₂ − βA₂, (α, β) ∝ (λ, 1) with max(|α|, |β|) = 1.
    const T beta = T{1} / damp::max(T{1}, damp::abs(lambda));
    const T alpha = damp::clamp(lambda, T{-1}, T{1});
    const T m00 = (beta * A(j, j)) - (alpha * B(j, j));
    const T m01 = (beta * A(j, j + 1)) - (alpha * B(j, j + 1));
    const T m10 = beta * A(j + 1, j);
    const T m11 = (beta * A(j + 1, j + 1)) - (alpha * B(j + 1, j + 1));
    if (damp::max(damp::abs(m00), damp::abs(m01)) > damp::max(damp::abs(m10), damp::abs(m11))) {
        deflate_to_front(A, B, Z, j, m01, -m00);
    } else {
        deflate_to_front(A, B, Z, j, m11, -m10);
    }
}

/**
 * @brief QZ sweeps on the leading n×n block (2 ≤ n ≤ N) of a Hessenberg–triangular pencil (A, B), overwritten
 *
 * A subdiagonal entry of A deflates when it is at most ε(|a_{k−1,k−1}| + |a_kk|) (ε‖A‖_F when
 * both are zero), or at most @p floor; a diagonal entry of B at most n·ε·‖B‖_F is an infinite
 * eigenvalue (chase_infinite_eigenvalue).
 * A converged 1×1 block gives a_hh/b_hh, a 2×2 block pencil_2x2_eigenvalues. Every tenth sweep
 * on the same eigenvalue is exceptional, and 30n + 30 sweeps in total bound the work. Without
 * @p z only the window is transformed and the eigenvalues are all that is kept. With it, A and B
 * end as the generalized real Schur form QᵀAZ, QᵀBZ (generalized_schur()): a 2×2 block with real
 * eigenvalues is split, so each one left is a complex pair, and every entry below the form is an
 * exact zero.
 *
 * @param z Right Schur vectors, accumulated onto what it holds, or null
 * @param lambda Eigenvalue at each position, valid where @p finite is set
 * @param finite Whether the eigenvalue at each position is finite
 * @param floor 0, or reduction_roundoff on the second pass of qz_eigenvalues
 * @return true if every eigenvalue deflated within the budget
 */
template<size_t N, typename T>
constexpr bool qz_iterate(
    Matrix<N, N, T>&                  A,
    Matrix<N, N, T>&                  B,
    size_t                            n,
    damp::array<damp::complex<T>, N>& lambda,
    damp::array<bool, N>&             finite,
    Matrix<N, N, T>*                  z,
    T                                 floor
) {
    const T      a_norm = A.norm();
    const T      b_tol = static_cast<T>(n) * eps<T>() * B.norm();
    const size_t max_its = (30 * n) + 30;
    size_t       its = 0;
    size_t       its_here = 0;
    size_t       active = n; // eigenvalues at positions [active, n) are found
    while (active > 0) {
        const size_t h = active - 1;
        size_t       l = h;
        while (l > 0) {
            T local = damp::abs(A(l - 1, l - 1)) + damp::abs(A(l, l));
            if (local == T{0}) {
                local = a_norm;
            }
            if (damp::abs(A(l, l - 1)) <= damp::max(floor, eps<T>() * local)) {
                A(l, l - 1) = T{0};
                break;
            }
            --l;
        }
        size_t zero_at = n;
        for (size_t j = l; j <= h && zero_at == n; ++j) {
            if (damp::abs(B(j, j)) <= b_tol) {
                zero_at = j;
            }
        }
        const auto reach = QzReach<N, T>::of(l, h, n, z);
        if (zero_at < n) {
            chase_infinite_eigenvalue(A, B, l, h, zero_at, reach);
            finite[h] = false;
            active = h;
            its_here = 0;
        } else if (l == h) {
            lambda[h] = damp::complex<T>{A(h, h) / B(h, h), T{0}};
            finite[h] = true;
            active = h;
            its_here = 0;
        } else if (l + 1 == h) {
            const auto pair = pencil_2x2_eigenvalues(A(l, l), A(l, h), A(h, l), A(h, h), B(l, l), B(l, h), B(h, h));
            lambda[l] = pair.first;
            lambda[h] = pair.second;
            if (z != nullptr && pair.first.imag() == T{0}) {
                split_real_pair(A, B, *z, l, pair.first.real());
            }
            finite[l] = true;
            finite[h] = true;
            active = l;
            its_here = 0;
        } else if constexpr (N >= 3) { // a window of three or more: only N ≥ 3 has one
            if (its >= max_its) {
                return false;
            }
            ++its;
            ++its_here;
            qz_sweep(A, B, l, h, its_here % 10 == 0, reach);
        }
    }
    return true;
}

/**
 * @brief QZ eigenvalues of the leading n×n block (2 ≤ n ≤ N) of the pencil (A, B), overwritten
 *
 * Hessenberg–triangular reduction, then qz_iterate, whose parameters these are. As schur_reduce
 * does, an iteration that runs out of sweeps starts again from the reduced pencil and also takes a
 * subdiagonal entry of A within the reduction's roundoff as zero (reduction_roundoff): a pencil
 * with several Jordan blocks at one eigenvalue splits there.
 *
 * @return true if every eigenvalue deflated within the budget of either pass
 */
template<size_t N, typename T>
constexpr bool qz_eigenvalues(
    Matrix<N, N, T>&                  A,
    Matrix<N, N, T>&                  B,
    size_t                            n,
    damp::array<damp::complex<T>, N>& lambda,
    damp::array<bool, N>&             finite,
    Matrix<N, N, T>*                  z = nullptr
) {
    hessenberg_triangular(A, B, n, z);
    const Matrix<N, N, T> A_start = A;
    const Matrix<N, N, T> B_start = B;
    const Matrix<N, N, T> Z_start = (z != nullptr) ? *z : Matrix<N, N, T>{};
    if (qz_iterate(A, B, n, lambda, finite, z, T{0})) {
        return true;
    }
    A = A_start;
    B = B_start;
    if (z != nullptr) {
        *z = Z_start;
    }
    return qz_iterate(A, B, n, lambda, finite, z, reduction_roundoff(A_start.norm(), n));
}

/**
 * @brief Eigenvalues of the leading n×n block of the pencil (A, B), overwritten by the iteration
 *
 * A and B are first divided by the powers of two that bring their largest entries into [1, 2)
 * (scale_to_unit_max), and every eigenvalue is multiplied back by 2^(e_A − e_B). The scaling is
 * exact, so it changes no digit of a pencil that was safe already. It is needed because the
 * first column of the double-shift polynomial is quadratic in A·B⁻¹ (qz_sweep): on the pencil
 * as given it overflowed or underflowed once ‖A‖/‖B‖ left about [2⁻⁶⁰, 2⁶⁰] in float
 * ([2⁻⁴⁹⁷, 2⁵⁰⁸] in double), and products of small entries flushed near the bottom of the
 * range. The eigenvalues are then found by qz_eigenvalues (n ≥ 2) or as a₀₀/b₀₀ (n = 1).
 *
 * @param lambda Eigenvalue at each position, valid where @p finite is set
 * @param finite Whether the eigenvalue at each position is finite
 * @return true if every eigenvalue deflated within the budget and every finite one is within the
 *         range of T (an eigenvalue of magnitude above its largest value is lost, not clamped)
 */
template<size_t N, typename T>
constexpr bool pencil_eigenvalues(
    Matrix<N, N, T>&                  A,
    Matrix<N, N, T>&                  B,
    size_t                            n,
    damp::array<damp::complex<T>, N>& lambda,
    damp::array<bool, N>&             finite
) {
    n = (n < N) ? n : N;
    const int e_a = scale_to_unit_max(A, n);
    const int e_b = scale_to_unit_max(B, n);
    bool      converged = true;
    if constexpr (N == 1) { // a 1×1 pencil: no iteration, and no 2×2 block indices to compile
        if (n == 1 && B(0, 0) != T{0}) {
            lambda[0] = damp::complex<T>{A(0, 0) / B(0, 0), T{0}};
            finite[0] = true;
        }
    } else {
        converged = qz_eigenvalues(A, B, n, lambda, finite);
    }
    bool representable = true;
    for (size_t i = 0; i < n; ++i) {
        if (finite[i]) {
            const T re = scale_by_pow2(lambda[i].real(), e_a - e_b);
            const T im = scale_by_pow2(lambda[i].imag(), e_a - e_b);
            lambda[i] = damp::complex<T>{re, im};
            representable = representable && damp::isfinite(re) && damp::isfinite(im);
        }
    }
    return converged && representable;
}

/**
 * @brief Generalized real Schur form of a pencil: QᵀAZ = S, QᵀBZ = P, each up to a power of two
 *
 * S is upper quasi-triangular, its 2×2 blocks complex pairs, and P upper triangular; an infinite
 * eigenvalue has a zero on P's diagonal. Q is not kept: a right deflating subspace is leading
 * columns of Z.
 */
template<size_t N, typename T>
struct GeneralizedSchur {
    Matrix<N, N, T> S{};            ///< QᵀAZ/2^a, its largest entry of order one
    Matrix<N, N, T> P{};            ///< QᵀBZ/2^b, its largest entry of order one
    Matrix<N, N, T> Z{};            ///< Right Schur vectors, orthogonal
    int             exponent{0};    ///< a − b: an eigenvalue of the pencil is 2^(a−b)·sᵢᵢ/pᵢᵢ
    bool            success{false}; ///< Every eigenvalue deflated within the budget, from finite input
};

/**
 * @brief The generalized real Schur form of A − λB by QZ (qz_eigenvalues() with its vectors)
 * @see "An Algorithm for Generalized Matrix Eigenvalue Problems" (Moler & Stewart, 1973)
 */
template<size_t N, typename T>
[[nodiscard]] constexpr GeneralizedSchur<N, T> generalized_schur(const Matrix<N, N, T>& A, const Matrix<N, N, T>& B) {
    static_assert(N >= 2, "generalized_schur: a 1×1 pencil is its own form");
    GeneralizedSchur<N, T> out{.S = A, .P = B, .Z = Matrix<N, N, T>::identity()};
    const auto             finite_entry = [](T v) { return damp::isfinite(v); };
    if (!mat::all_of(A, finite_entry) || !mat::all_of(B, finite_entry)) {
        return out;
    }
    const int e_a = scale_to_unit_max(out.S, N);
    const int e_b = scale_to_unit_max(out.P, N);
    out.exponent = e_a - e_b;
    damp::array<damp::complex<T>, N> lambda{};
    damp::array<bool, N>             finite{};
    out.success = qz_eigenvalues(out.S, out.P, N, lambda, finite, &out.Z);
    return out;
}

/** @brief Bases of a pair of deflating subspaces of a W×W pencil, L dimensions each: A·right and B·right lie in left's span. */
template<size_t W, size_t L, typename T>
struct DeflatingSubspaces {
    Matrix<W, L, T> right{}; ///< The right one
    Matrix<W, L, T> left{};  ///< The left one
};

/**
 * @brief The deflating subspaces of the second diagonal block, L×L, of a block upper triangular
 *        pencil (A, B) whose first is K×K: [R; I] and [X; I] (swap_generalized_blocks)
 * @return nullopt when the blocks share an eigenvalue
 */
template<size_t K, size_t L, typename T>
[[nodiscard]] constexpr damp::optional<DeflatingSubspaces<K + L, L, T>> second_block_subspaces(const Matrix<K + L, K + L, T>& A, const Matrix<K + L, K + L, T>& B) {
    constexpr size_t          KL = K * L;
    Matrix<2 * KL, 2 * KL, T> M{};
    Matrix<2 * KL, 1, T>      rhs{};
    for (size_t c = 0; c < L; ++c) {
        for (size_t r = 0; r < K; ++r) {
            const size_t eq = r + (c * K);
            rhs(eq, 0) = -A(r, K + c);
            rhs(KL + eq, 0) = -B(r, K + c);
            for (size_t k = 0; k < K; ++k) {
                M(eq, k + (c * K)) = A(r, k);
                M(KL + eq, k + (c * K)) = B(r, k);
            }
            for (size_t k = 0; k < L; ++k) {
                M(eq, KL + r + (k * K)) = -A(K + k, K + c);
                M(KL + eq, KL + r + (k * K)) = -B(K + k, K + c);
            }
        }
    }
    const auto sol = mat::lu_solve(M, rhs);
    if (!sol || !mat::all_of(*sol, [](T v) { return damp::isfinite(v); })) {
        return damp::nullopt;
    }
    DeflatingSubspaces<K + L, L, T> out{};
    for (size_t c = 0; c < L; ++c) {
        for (size_t r = 0; r < K; ++r) {
            out.right(r, c) = (*sol)(r + (c * K), 0);
            out.left(r, c) = (*sol)(KL + r + (c * K), 0);
        }
        out.right(K + c, c) = T{1};
        out.left(K + c, c) = T{1};
    }
    return out;
}

/**
 * @brief Swap the adjacent diagonal blocks of sizes K and L at j of a generalized real Schur form
 *
 * With the blocks (A₁₁, B₁₁), (A₂₂, B₂₂), and their coupling (A₁₂, B₁₂), the second block's right
 * deflating subspace in the window is spanned by [R; I] and its left one by [X; I], where
 * @f[ A_{11} R - X A_{22} = -A_{12},\quad B_{11} R - X B_{22} = -B_{12} @f]
 * (a linear system of at most eight unknowns). Orthonormal bases that start with the two subspaces
 * exchange the blocks. Two 1×1 blocks take a rotation each side instead (deflate_to_front), which
 * no conditioning can spoil.
 *
 * The exchange is tried on a copy of the window and refused when a block that must vanish is above
 * @p tau: close eigenvalues with a large coupling make R and X huge. Both bases are orthogonal to
 * ε, so what is zeroed is the whole backward error of the exchange.
 *
 * @return false, with nothing changed, for blocks that share an eigenvalue or a refused exchange
 * @see "Computing Eigenspaces with Specified Eigenvalues of a Regular Matrix Pair (A, B) and
 *      Condition Estimation: Theory, Algorithms and Software" (Kågström & Poromaa, 1996), §2
 */
template<size_t K, size_t L, size_t N, typename T>
constexpr bool swap_generalized_blocks(GeneralizedSchur<N, T>& f, size_t j, T tau) {
    constexpr size_t W = K + L;
    if constexpr (W > N) {
        return false; //! the pair does not fit in N; the run-time dispatch never asks
    } else if constexpr (K == 1 && L == 1) {
        const T a = f.S(j + 1, j + 1);
        const T b = f.P(j + 1, j + 1);
        // (bS − aP)x = 0 on the window: only its first row is nonzero.
        const T m0 = (b * f.S(j, j)) - (a * f.P(j, j));
        const T m1 = (b * f.S(j, j + 1)) - (a * f.P(j, j + 1));
        if (m0 == T{0}) {
            return false; //! equal eigenvalues: nothing to order
        }
        deflate_to_front(f.S, f.P, f.Z, j, m1, -m0);
        return true;
    } else {
        const Matrix<W, W, T> A = mat::block<W, W>(f.S, j, j);
        const Matrix<W, W, T> B = mat::block<W, W>(f.P, j, j);
        const auto            second = second_block_subspaces<K, L>(A, B);
        if (!second) {
            return false;
        }
        const Matrix<W, W, T> Zw = mat::full_qr(second->right).Q;
        const Matrix<W, W, T> Qt = mat::full_qr(second->left).Q.transpose();
        const Matrix<W, W, T> As = Qt * A * Zw;
        const Matrix<W, W, T> Bs = Qt * B * Zw;
        for (size_t r = L; r < W; ++r) {
            for (size_t c = 0; c < L; ++c) {
                if (!(damp::max(damp::abs(As(r, c)), damp::abs(Bs(r, c))) <= tau)) {
                    return false;
                }
            }
        }

        const auto exchange = [&](Matrix<N, N, T>& pencil) {
            const Matrix<W, N, T> rows = mat::block<W, N>(pencil, j, 0);
            mat::block<W, N>(pencil, j, 0) = Qt * rows;
            const Matrix<N, W, T> cols = mat::block<N, W>(pencil, 0, j);
            mat::block<N, W>(pencil, 0, j) = cols * Zw;
            for (size_t r = L; r < W; ++r) {
                for (size_t c = 0; c < L; ++c) {
                    pencil(j + r, j + c) = T{0};
                }
            }
        };
        exchange(f.S);
        exchange(f.P);
        const Matrix<N, W, T> z_cols = mat::block<N, W>(f.Z, 0, j);
        mat::block<N, W>(f.Z, 0, j) = z_cols * Zw;

        //! P is full on each 2×2 block now: a column rotation makes it triangular again.
        const auto triangularize = [&](size_t at) {
            const auto col = rotation_onto_first(f.P(at + 1, at + 1), f.P(at + 1, at));
            rotate_cols(f.P, at, 0, at + 2, col);
            rotate_cols(f.S, at, 0, at + 2, col);
            rotate_cols(f.Z, at, 0, N, col);
            f.P(at + 1, at) = T{0};
        };
        if constexpr (L == 2) {
            triangularize(j);
        }
        if constexpr (K == 2) {
            triangularize(j + L);
        }
        return true;
    }
}

/**
 * @brief Reorder a generalized real Schur form so the eigenvalues inside the unit circle lead
 *
 * Each block with |λ| < 1 is exchanged upward past the blocks before it that are not. The test is
 * |det S₂| < |det P₂| on a block, in the pencil's own scale, so an infinite eigenvalue needs no special case. The exchange of
 * two blocks is refused past 10·W·ε of the pencil's scale (swap_generalized_blocks()), the order of
 * QZ's own backward error.
 *
 * @return How many eigenvalues reached the front, a complex pair counting as two. A block an
 *         exchange was refused for is not counted: a count short of the number inside the circle
 *         means their subspace was not isolated.
 */
template<size_t N, typename T>
constexpr size_t order_inside_unit_circle(GeneralizedSchur<N, T>& f) {
    const auto pair_at = [&f](size_t i) { return i + 1 < N && f.S(i + 1, i) != T{0}; };
    const T    scale = damp::max(f.S.norm(), f.P.norm());
    const T    tau = T{40} * eps<T>() * scale; // 10·W·ε, W ≤ 4
    size_t     top = 0;
    size_t     i = 0;
    while (i < N) {
        const size_t size = pair_at(i) ? 2 : 1;
        const T      num = (size == 2) ? ((f.S(i, i) * f.S(i + 1, i + 1)) - (f.S(i, i + 1) * f.S(i + 1, i))) : f.S(i, i);
        const T      den = (size == 2) ? (f.P(i, i) * f.P(i + 1, i + 1)) : f.P(i, i);
        if (damp::abs(scale_by_pow2(num, static_cast<int>(size) * f.exponent)) < damp::abs(den)) {
            size_t at = i;
            bool   moved = true;
            while (moved && at > top) {
                const size_t above = (at >= top + 2 && pair_at(at - 2)) ? 2 : 1;
                const size_t to = at - above;
                if (above == 1) {
                    moved = (size == 1) ? swap_generalized_blocks<1, 1>(f, to, tau) : swap_generalized_blocks<1, 2>(f, to, tau);
                } else {
                    moved = (size == 1) ? swap_generalized_blocks<2, 1>(f, to, tau) : swap_generalized_blocks<2, 2>(f, to, tau);
                }
                at = moved ? to : at;
            }
            top += moved ? size : 0;
        }
        i += size;
    }
    return top;
}

} // namespace detail

/**
 * @brief Computes the generalized eigenvalues of the real pencil A − λB, the λ with det(A − λB) = 0.
 *
 * The finite eigenvalues are returned with their count; the rest are infinite, generically one for
 * each rank B loses. With B = I they are the eigenvalues of A. A diagonal entry of B's triangular
 * form at most @f$ n \varepsilon \|B\|_F @f$ counts as zero and gives an infinite eigenvalue;
 * rounding can leave that entry of an exactly singular B larger, and its eigenvalue then comes out
 * finite, near ‖A‖/(ε‖B‖) or larger. Treat a finite eigenvalue of that size as infinite.
 *
 * The pencil must be regular (det(A − λB) not identically zero): for a singular pencil every λ
 * makes A − λB singular, and the values returned are not determined by it. A and B are each scaled
 * by a power of two (exact), so any finite pencil whose eigenvalues fit in T can be solved,
 * whatever ‖A‖/‖B‖. No balancing is applied, so the accuracy is relative to ‖A‖ and ‖B‖.
 *
 * @note Compare with MATLAB®'s eig(A, B), which runs the QZ algorithm of its qz(A, B) (MATLAB®
 *       reports an infinite eigenvalue as Inf; here it is counted, not stored).
 * @warning Iterative (data-dependent iteration count): design-time analysis, not a tick.
 * @see "An Algorithm for Generalized Matrix Eigenvalue Problems" (Moler & Stewart, 1973), SIAM J.
 *      Numer. Anal. 10(2)
 * @see "Matrix Computations" (Golub & Van Loan, 2013), §7.7
 *
 * @param A Left matrix of the pencil
 * @param B Right matrix of the pencil
 * @return GeneralizedEigenResult; success is false for a non-finite entry, when the iteration
 *         budget runs out (the eigenvalues found by then are kept), or when a finite eigenvalue
 *         is too large for T
 *
 * @par Algorithm
 * Hessenberg–triangular reduction by reflections and rotations, then the implicit double-shift QZ
 * iteration; each infinite eigenvalue is chased to the bottom of the active block and deflated
 * there. An iteration that runs out of steps starts again and also deflates an entry within the
 * roundoff of the reduction, as `mat::compute_eigenvalues` does.
 */
template<size_t N, typename T = double>
    requires damp::is_floating_point_v<T> // the real QZ: real A and B only
constexpr GeneralizedEigenResult<N, T> generalized_eigenvalues(const Matrix<N, N, T>& A, const Matrix<N, N, T>& B) {
    GeneralizedEigenResult<N, T> out{};
    const auto                   finite_entry = [](T v) { return damp::isfinite(v); };
    if (!mat::all_of(A, finite_entry) || !mat::all_of(B, finite_entry)) {
        return out;
    }
    Matrix<N, N, T>                  H = A;
    Matrix<N, N, T>                  R = B;
    damp::array<damp::complex<T>, N> lambda{};
    damp::array<bool, N>             finite{};
    out.success = detail::pencil_eigenvalues(H, R, N, lambda, finite);
    for (size_t i = 0; i < N; ++i) {
        if (finite[i]) {
            out.values[out.n_finite] = lambda[i];
            ++out.n_finite;
        }
    }
    return out;
}

} // namespace mat
} // namespace damp
