// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file eigen.hpp
 * @brief Computes the eigenvalues and the Schur vectors of a real square matrix, and the eigenvalues and eigenvectors of a symmetric one.
 *
 * Eigenvalues answer the questions of analysis: where a model's poles are, whether a closed loop
 * is stable, how fast its slowest mode decays, whether a covariance or a Gramian is positive
 * definite. Which call for which matrix:
 * - any real square A, such as a model's A or a closed loop's A − BK: `mat::eigenvalues`,
 *   complex values in conjugate pairs;
 * - a symmetric (Hermitian) A, such as a covariance, a Gramian, or a Hessian:
 *   `mat::symmetric_eigen` for real eigenvalues, ascending, with orthonormal eigenvectors, or
 *   `mat::symmetric_eigenvalues` without the vectors;
 * - a pencil A − λB, where B may be singular: `mat::generalized_eigenvalues`;
 * - singular values, the rank, the pseudoinverse, and the null space: the SVD below.
 *
 * @par Example
 * @code
 * constexpr Matrix A{{0.0, 1.0}, {-2.0, -3.0}};
 * constexpr auto   ev = mat::eigenvalues(A); // ev.values: −1 and −2, as complex<double>
 * static_assert(ev.success);
 *
 * constexpr Matrix P{{2.0, 1.0}, {1.0, 2.0}};
 * constexpr auto   pe = mat::symmetric_eigen(P); // pe.values: 1, 3; pe.vectors: their axes
 * @endcode
 *
 * No call returns the eigenvectors of a nonsymmetric matrix. For a real eigenvalue λ they span
 * the null space of A − λI: `mat::null_space(A - lambda * I)`. Each call reports `success`,
 * false for a NaN or ±Inf entry or when the iteration did not converge; test it before reading
 * the values. The eigenvalue routines iterate, a number of sweeps that depends on the data, under a
 * fixed cap: call them in a design or an analysis, not on a tick. They work in float and in double;
 * for a symmetric matrix in mixed units, `symmetric_eigen` keeps the small eigenvalues that
 * `eigenvalues` loses below ε‖A‖.
 *
 * @par Algorithm
 * `eigenvalues` balances A (a permutation that isolates the eigenvalues it exposes, then a
 * diagonal similarity by powers of two), brings it to a safe scale, reduces it to Hessenberg form
 * by Householder reflections, and runs Francis double-shift QR, deflating a subdiagonal entry by
 * the Ahues–Tisseur criterion, or, where that stalls, by the roundoff of the reduction.
 * `symmetric_eigen` runs cyclic Jacobi rotations, which keep the small eigenvalues of a positive
 * definite matrix accurate relative to their own size.
 *
 * @see "Balancing a Matrix for Calculation of Eigenvalues and Eigenvectors" (Parlett & Reinsch, 1969)
 * @see "Matrix Computations" (Golub & Van Loan, 2013), §7.4–7.5 (Hessenberg reduction, Francis QR) and §8.5 (Jacobi)
 * @see "A New Deflation Criterion for the QR Algorithm" (Ahues & Tisseur, 1997), LAPACK Working Note 122
 * @see "Jacobi's method is more accurate than QR" (Demmel & Veselić, 1992), SIAM J. Matrix Anal. Appl. 13(4)
 */


#include "damp/backend.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/core.hpp"
#include "damp/matrix/decomposition.hpp" // full_qr, is_finite_entry, prescale_exponent, reduction_roundoff
#include "damp/matrix/matrix_traits.hpp"
#include "damp/matrix/solve.hpp" // lu_solve

namespace damp {
namespace mat {

/**
 * @brief Holds the eigenvalues of a real square matrix and its Schur vectors.
 *
 * Returned by `eigenvalues()`. The eigenvalues are complex values in the order of the
 * diagonal of the real Schur form; a complex pair occupies two consecutive entries, positive
 * imaginary part first. `schur_vectors` is not a matrix of eigenvectors: it is the real Schur
 * basis D·Z of the balanced matrix mapped back to A, with unit columns. Its leading k columns span
 * an invariant subspace of A whenever k does not split a 2×2 block (a complex pair); it is
 * orthogonal only when A needed no balancing. Column 0 is an eigenvector only when `values[0]` is
 * real, and every column is an eigenvector when A is symmetric (the Schur form is then diagonal).
 *
 * The balance serves the eigenvalues. Where A holds entries that are only roundoff, such as 10⁻¹⁶
 * below the diagonal of a nearly triangular A, it scales them up, and the columns mapped back can
 * then be far from an invariant subspace of A although the eigenvalues are accurate.
 *
 * @tparam N Number of states
 * @tparam T Numeric type (default: double)
 */
template<size_t N, typename T = double>
struct [[nodiscard]] EigenResult {
    damp::array<damp::complex<T>, N> values{};        ///< Eigenvalues, in Schur-diagonal order
    Matrix<N, N, T>                  schur_vectors{}; ///< Real Schur basis D·Z with unit columns (nested invariant subspaces)
    bool                             success{false};  ///< Every eigenvalue deflated within the budget, from finite input

    /** @brief Returns `success`: whether every eigenvalue deflated, from finite input. */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Converts the eigenvalues and Schur vectors to the scalar @p U. */
    template<typename U>
    constexpr EigenResult<N, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {

/**
 * @brief One Parlett–Reinsch radix step on a row/column pair.
 *
 * @p c and @p r are the 2-norms of the column and the row, @p ca and @p ra the
 * matching max-norms. The returned exponent is log2(F) for the diagonal
 * similarity that multiplies the column by F and the row by 1/F. @c apply is
 * false when the step would not shrink c + r by the LAPACK factor 0.95.
 *
 * @see "Balancing a matrix for calculation of eigenvalues and eigenvectors" (Parlett & Reinsch, 1969); LAPACK xGEBAL (its scaling alone)
 */
template<typename T>
struct GebalStep {
    int  exp{0};       ///< log2 F: the column is multiplied by F and the row by 1/F
    bool apply{false}; ///< Whether to take it: it shrinks c + r to below 0.95 of its value
};

template<typename T>
[[nodiscard]] constexpr GebalStep<T> gebal_step(T c, T r, T ca, T ra) {
    GebalStep<T> step;
    if (!(c > T{0}) || !(r > T{0}) || !damp::isfinite(c + ca + r + ra)) {
        return step;
    }
    const T s = c + r;
    const T sfmin1 = damp::numeric_limits<T>::min() / eps<T>();
    const T sfmin2 = sfmin1 * T{2};
    const T sfmax2 = T{1} / sfmin2;

    T   f = T{1};
    T   g = r * static_cast<T>(0.5);
    int f_exp = 0;
    int guard = 0;
    while (c < g && damp::max(damp::max(f, c), ca) < sfmax2 && damp::min(damp::min(r, g), ra) > sfmin2
           && guard < 4096) {
        f *= T{2};
        c *= T{2};
        ca *= T{2};
        r *= static_cast<T>(0.5);
        g *= static_cast<T>(0.5);
        ra *= static_cast<T>(0.5);
        ++f_exp;
        ++guard;
    }
    g = c * static_cast<T>(0.5);
    guard = 0;
    while (g >= r && damp::max(r, ra) < sfmax2 && damp::min(damp::min(f, c), damp::min(g, ca)) > sfmin2
           && guard < 4096) {
        f *= static_cast<T>(0.5);
        c *= static_cast<T>(0.5);
        g *= static_cast<T>(0.5);
        ca *= static_cast<T>(0.5);
        r *= T{2};
        ra *= T{2};
        --f_exp;
        ++guard;
    }
    //! (c + r) still within 5% of its original value: xGEBAL skips the update.
    if ((c + r) >= static_cast<T>(0.95) * s || f_exp == 0) {
        return step;
    }
    step.exp = f_exp;
    step.apply = true;
    return step;
}

/**
 * @brief log2 of the xGEBAL scale factors of @p A.
 *
 * @p A is overwritten by D⁻¹ A D with D = diag(2^exp). The row and column norms
 * include whatever diagonal the caller leaves: balance_block clears it, as Parlett
 * and Reinsch do, and so does the Hamiltonian balance, as Benner's symplectic recipe
 * and SciPy's CARE do. Row and column norms are scaled
 * (detail::scaled_norm2), so entries anywhere in the finite range balance:
 * a plain sum of squares overflows past √max and flushes small rows to zero.
 *
 * Only the indices in [@p lo, @p hi] are scaled, and their norms count only that block, as after
 * permute_and_scale's isolation: the rest of A is triangular and its eigenvalues are already exact.
 * The max-norms that guard against overflow take the whole row and column, which the similarity
 * scales.
 *
 * @return false, with @p A and @p exp untouched, if @p A holds a non-finite entry.
 * @see LAPACK xGEBAL, JOB='S'
 * @see "Balancing a Matrix for Calculation of Eigenvalues and Eigenvectors" (Parlett & Reinsch, 1969)
 */
template<size_t M, typename T>
[[nodiscard]] constexpr bool gebal_log2_scale(Matrix<M, M, T>& A, damp::array<int, M>& exp, size_t lo = 0, size_t hi = M - 1) {
    if (!mat::all_of(A, [](T v) { return damp::isfinite(v); })) {
        return false;
    }
    if constexpr (M == 0) {
        return true; // hi = M − 1 wraps: nothing to scale
    }
    const T      sfmin1 = damp::numeric_limits<T>::min() / eps<T>();
    const T      sfmax1 = T{1} / sfmin1;
    const size_t width = hi - lo + 1;

    for (int sweep = 0; sweep < 64; ++sweep) {
        bool noconv = false;
        for (size_t i = lo; i <= hi; ++i) {
            T ca = T{0};
            T ra = T{0};
            for (size_t j = 0; j < M; ++j) {
                ra = damp::max(ra, damp::abs(A(i, j)));
                ca = damp::max(ca, damp::abs(A(j, i)));
            }
            const T    c = detail::scaled_norm2<T>(width, [&](size_t k) { return damp::abs(A(lo + k, i)); });
            const T    r = detail::scaled_norm2<T>(width, [&](size_t k) { return damp::abs(A(i, lo + k)); });
            const auto step = gebal_step(c, r, ca, ra);
            if (!step.apply) {
                continue;
            }
            const int f_exp = step.exp;
            if (f_exp < 0 && exp[i] < 0) {
                const T scale_now = scale_by_pow2(T{1}, exp[i]);
                const T f = scale_by_pow2(T{1}, f_exp);
                if (f * scale_now <= sfmin1) {
                    continue;
                }
            }
            if (f_exp > 0 && exp[i] > 0) {
                const T scale_now = scale_by_pow2(T{1}, exp[i]);
                const T f = scale_by_pow2(T{1}, f_exp);
                if (scale_now >= sfmax1 / f) {
                    continue;
                }
            }
            exp[i] += f_exp;
            noconv = true;
            for (size_t j = 0; j < M; ++j) {
                if (j == i) {
                    continue;
                }
                A(i, j) = scale_by_pow2(A(i, j), -f_exp);
                A(j, i) = scale_by_pow2(A(j, i), f_exp);
            }
        }
        if (!noconv) {
            break;
        }
    }
    return true;
}

/** @brief What a balanced matrix is reduced for, which decides when balance_block keeps D. */
enum class BalanceFor : uint8_t {
    matrix_result,  ///< A result mapped back through D (a matrix function, a basis): D only where it lowers that result's error bound
    balanced_units, ///< The eigenvalues, which no D moves, or a result certified on D⁻¹AD: D always
};

/**
 * @brief Move the magnitudes @p mag to the middle of T's range, so that no guard of gebal_step stops the balance short.
 *
 * Only where the largest entry is outside [√min/ε, ε/√min] (about [9·10⁻¹³, 1.1·10¹²] in float): the
 * largest and the smallest nonzero entry then go as far above one as below it. Exact, and D does
 * not depend on the overall scale.
 *
 * @return The power of two @p mag was multiplied by, 0 where it was left alone
 */
template<size_t M, typename T>
[[nodiscard]] constexpr int center_magnitudes(Matrix<M, M, T>& mag) {
    constexpr T small = damp::sqrt(damp::numeric_limits<T>::min()) / damp::eps<T>();
    T           top = T{0};
    for (size_t i = 0; i < M; ++i) {
        for (size_t j = 0; j < M; ++j) {
            top = damp::max(top, mag(i, j));
        }
    }
    if (!(top > T{0}) || (top >= small && top <= T{1} / small)) {
        return 0;
    }
    T bottom = top;
    for (size_t i = 0; i < M; ++i) {
        for (size_t j = 0; j < M; ++j) {
            bottom = (mag(i, j) > T{0}) ? damp::min(bottom, mag(i, j)) : bottom;
        }
    }
    const int shift = -(binary_exponent(top) + binary_exponent(bottom)) / 2;
    scale_entries(mag, shift);
    return shift;
}

/**
 * @brief Balance the block [@p lo, @p hi] of the magnitudes @p mag, keeping D as @p purpose says.
 *
 * The off-diagonal part is balanced to its norm optimum (gebal_log2_scale with the block's
 * diagonal cleared; D⁻¹AD leaves the diagonal as it is), which takes a grading out in full.
 *
 * For a result in balanced units D is always kept, the eigenvalues first. A computed eigenvalue is off by about κᵢ·ε·‖D⁻¹AD‖_F, κᵢ its
 * condition number in the balanced matrix, and nothing is mapped back, so κ(D) is not in the
 * bound. A slow companion matrix shows the difference: a sixth-order one with its poles near
 * 10⁻³ rad/s has κ(D) = 2⁴⁹ and a norm that falls by 530, so the test below drops D, and its
 * eigenvalues came out off by 10⁻⁶ in double where the bound is 10⁻¹⁷ (#670). A caller that maps a result back
 * through D may ask for it too if it certifies the result on D⁻¹AD, entry by entry or mode by mode: the
 * Lyapunov solvers, modal_form, and the stable model inverse do (#680), as for them the norm test below
 * dropped the D that a slow companion matrix needs.
 *
 * For a matrix result D is kept only when it lowers the bound on the backward error of a result
 * mapped back through it. For the balanced matrix that bound is κ(D)·‖D⁻¹AD‖_F/‖A‖_F units of roundoff (James,
 * Langou & Lowery, 2014, §4); for the matrix as it is, measured in the balanced units, it is
 * ‖A‖_F/‖D⁻¹AD‖_F. So D is kept when ρ² > κ(D), with ρ = ‖A‖_F/‖D⁻¹AD‖_F and
 * κ(D) = 2^(max e − min e). A graded matrix, whose norm falls by about κ(D), keeps its grading.
 * A matrix of one scale, whose D only evens out its rows, is left alone: a similarity of a 3×3
 * Jordan block takes κ(D) = 16 for ρ = 1.16, and its square root lost up to 9× with that D.
 *
 * Counting the diagonal in the row and column norms, as xGEBAL has since LAPACK 3.5.0, also
 * avoids the second case but stops short on the first: a 3×3 graded by 2^±10 kept a spread of
 * 16, and its float logm lost 8×.
 *
 * @p mag is scratch. @p e must start at zero, and stays zero when D is not kept.
 * @return false, with @p e untouched, if @p mag holds a non-finite entry.
 * @see "Matrix Computations" (Golub & Van Loan, 2013), §7.2.2 (the condition of an eigenvalue) and §7.5.7 (balancing)
 * @see "On pre-conditioning of matrices" (Osborne, 1960)
 * @see "On matrix balancing and eigenvector computation" (James, Langou & Lowery, 2014), §4
 */
template<size_t M, typename T>
[[nodiscard]] constexpr bool balance_block(Matrix<M, M, T>& mag, damp::array<int, M>& e, BalanceFor purpose, size_t lo = 0, size_t hi = M - 1) {
    if (!mat::all_of(mag, [](T v) { return damp::isfinite(v); })) {
        return false;
    }
    if constexpr (M == 0) {
        return true; // hi = M − 1 wraps: nothing to scale
    }
    const int    shift = center_magnitudes(mag);
    const size_t width = hi - lo + 1;
    const auto   block_norm = [&] {
        return detail::scaled_norm2<T>(width * width, [&](size_t k) { return mag(lo + (k / width), lo + (k % width)); });
    };
    const T           before = block_norm();
    damp::array<T, M> diag{};
    for (size_t i = lo; i <= hi; ++i) {
        diag[i] = mag(i, i);
        mag(i, i) = T{0};
    }
    damp::array<int, M> trial{};
    (void)gebal_log2_scale(mag, trial, lo, hi); // finite: checked above
    if (shift != 0) {
        //! Back at A's own scale, D may push a coupling to the isolated rows past the largest number: no D then.
        Matrix<M, M, T> at_scale = mag;
        scale_entries(at_scale, -shift);
        if (!mat::all_of(at_scale, [](T v) { return damp::isfinite(v); })) {
            return true;
        }
    }
    if (purpose == BalanceFor::balanced_units) {
        e = trial;
        return true;
    }
    for (size_t i = lo; i <= hi; ++i) {
        mag(i, i) = diag[i];
    }
    int emin = trial[lo];
    int emax = trial[lo];
    for (size_t i = lo; i <= hi; ++i) {
        emin = damp::min(emin, trial[i]);
        emax = damp::max(emax, trial[i]);
    }
    //! ρ > √κ(D) as ‖A‖ > 2^(spread/2)·‖D⁻¹AD‖, the odd half power as √2, so nothing overflows
    const int spread = emax - emin;
    T         bound = scale_by_pow2(block_norm(), spread / 2);
    if ((spread % 2) != 0) {
        bound *= static_cast<T>(1.4142135623730951);
    }
    if (before > bound) {
        e = trial;
    }
    return true;
}

/**
 * @brief xGEBAL scaling exponents of `A`: D = diag(2^e) with D⁻¹ A D balanced.
 *
 * Off-diagonal row and column 2-norms of the balanced matrix agree to within a factor of
 * two. A similarity transform, so the eigenvalues are unchanged, but the QR iteration then
 * computes them to a relative accuracy that does not depend on the units of each state. D is
 * kept as @p purpose says: see balance_block, which also says why the norms leave out the
 * diagonal, unlike xGEBAL's since LAPACK 3.5.0.
 *
 * Scaling only, over the whole matrix: the conditioning step for rank and pencil tests that do
 * not reduce A itself. A Schur reduction balances with permute_and_scale (real_schur), which
 * first isolates the eigenvalues a permutation exposes; with nothing to isolate the two agree.
 *
 * @see "Balancing a Matrix for Calculation of Eigenvalues and Eigenvectors" (Parlett & Reinsch, 1969)
 * @see "On matrix balancing and eigenvector computation" (James, Langou & Lowery, 2014), §2–4
 * @see LAPACK xGEBAL (JOB = 'S'); MATLAB®'s balance
 */
template<size_t N, typename T>
[[nodiscard]] constexpr damp::array<int, N> balance_exponents(const Matrix<N, N, T>& A, BalanceFor purpose = BalanceFor::matrix_result) {
    Matrix<N, N, scalar_type_t<T>> mag{}; // a complex A by its magnitudes
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = 0; j < N; ++j) {
            mag(i, j) = damp::abs(A(i, j));
        }
    }
    damp::array<int, N> e{};
    if (!balance_block(mag, e, purpose)) {
        return damp::array<int, N>{}; // a non-finite entry: leave A unscaled
    }
    return e;
}

/** @brief D⁻¹ A D for D = diag(2^e); exact (powers of two). */
template<size_t N, typename T>
constexpr Matrix<N, N, T> balanced(const Matrix<N, N, T>& A, const damp::array<int, N>& e) {
    Matrix<N, N, T> out{};
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = 0; j < N; ++j) {
            out(i, j) = scale_by_pow2(A(i, j), e[j] - e[i]);
        }
    }
    return out;
}

/**
 * @brief A permutation P and a diagonal D = diag(2^e) with B = D⁻¹·Pᵀ·A·P·D balanced.
 *
 * B is upper triangular outside the block [lo, hi]: its rows below hi and its columns left of
 * lo hold an eigenvalue of A on the diagonal, exactly. D scales only the block (e is 0 outside).
 */
template<size_t N>
struct Balancing {
    damp::array<size_t, N> perm{}; ///< Row and column k of B are row and column perm[k] of A
    damp::array<int, N>    e{};    ///< log2 of D, by the index of B
    size_t                 lo{0};  ///< First index of the block the QR iteration must reduce
    size_t                 hi{0};  ///< Last index of that block
};

/** @brief Exchange indices i and j of the similarity: rows and columns of @p M, and @p perm. */
template<size_t N, typename T>
constexpr void swap_indices(Matrix<N, N, T>& M, damp::array<size_t, N>& perm, size_t i, size_t j) {
    if (i == j) {
        return;
    }
    for (size_t k = 0; k < N; ++k) {
        const T t = M(i, k);
        M(i, k) = M(j, k);
        M(j, k) = t;
    }
    for (size_t k = 0; k < N; ++k) {
        const T t = M(k, i);
        M(k, i) = M(k, j);
        M(k, j) = t;
    }
    const size_t t = perm[i];
    perm[i] = perm[j];
    perm[j] = t;
}

/** @brief True when row (@p column false) or column @p k of @p M is zero on [lo, hi] off the diagonal. */
template<size_t N, typename T>
[[nodiscard]] constexpr bool isolated_index(const Matrix<N, N, T>& M, size_t k, size_t lo, size_t hi, bool column) {
    for (size_t j = lo; j <= hi; ++j) {
        if (j != k && (column ? M(j, k) : M(k, j)) != T{0}) {
            return false;
        }
    }
    return true;
}

/**
 * @brief Isolate the eigenvalues a permutation exposes, then scale the rest (xGEBAL, JOB = 'B').
 *
 * A row whose entries left of column hi are zero off the diagonal holds an eigenvalue on its
 * diagonal: it is exchanged to position hi and the search repeats on the leading hi × hi part.
 * Then a column whose entries in rows [lo, hi] are zero off the diagonal moves to position lo, and
 * the search repeats on [lo + 1, hi]. No column found then can turn a row into an isolated one: an
 * isolated column has no nonzero in a row of the block. Each search moves one index or ends, so
 * each takes at most N passes. The block [lo, hi] is then scaled (balance_block).
 *
 * The exchanges are exact, so a triangular A, or one a permutation makes triangular (a cascade,
 * an integrator appended to a plant), keeps every eigenvalue exact: the Hessenberg reduction and
 * the QR iteration never touch those rows. Scaling alone mixes them, and a graded triangular
 * matrix then loses its small eigenvalues (and the sign of one).
 *
 * @see "Balancing a Matrix for Calculation of Eigenvalues and Eigenvectors" (Parlett & Reinsch, 1969), §2 (permutation)
 * @see EISPACK `balanc`; LAPACK xGEBAL (JOB = 'B')
 */
template<size_t N, typename T>
[[nodiscard]] constexpr Balancing<N> permute_and_scale(const Matrix<N, N, T>& A, BalanceFor purpose = BalanceFor::matrix_result) {
    Balancing<N> out{};
    if constexpr (N == 0) {
        return out;
    }
    Matrix<N, N, T> mag{};
    for (size_t i = 0; i < N; ++i) {
        out.perm[i] = i;
        for (size_t j = 0; j < N; ++j) {
            mag(i, j) = damp::abs(A(i, j));
        }
    }
    size_t hi = N - 1;
    for (size_t pass = 0; pass < N && hi > 0; ++pass) {
        size_t found = N;
        for (size_t i = hi + 1; i-- > 0;) {
            if (isolated_index(mag, i, 0, hi, false)) {
                found = i;
                break;
            }
        }
        if (found == N) {
            break;
        }
        swap_indices(mag, out.perm, found, hi);
        --hi;
    }
    size_t lo = 0;
    for (size_t pass = 0; pass < N && lo < hi; ++pass) {
        size_t found = N;
        for (size_t j = lo; j <= hi; ++j) {
            if (isolated_index(mag, j, lo, hi, true)) {
                found = j;
                break;
            }
        }
        if (found == N) {
            break;
        }
        swap_indices(mag, out.perm, found, lo);
        ++lo;
    }
    out.lo = lo;
    out.hi = hi;
    if (lo < hi && !balance_block(mag, out.e, purpose, lo, hi)) {
        out.e = damp::array<int, N>{}; // a non-finite entry: leave the block unscaled
    }
    return out;
}

/**
 * @brief Reduce a square matrix to upper Hessenberg form by Householder reflections.
 *
 * On return @p H is upper Hessenberg and @p Z holds the orthogonal similarity
 * transform with Zᵀ·A·Z = H (eigenvalues preserved). @p Z is seeded with the
 * identity and accumulates the reflections, so the subsequent Francis sweeps can
 * continue accumulating Schur vectors into the same matrix.
 *
 * @see EISPACK `orthes` / `ortran`
 */
template<typename T, size_t N>
constexpr void hessenberg_reduce(Matrix<N, N, T>& H, Matrix<N, N, T>& Z) {
    Z = Matrix<N, N, T>::identity();
    if constexpr (N > 2) {
        damp::array<T, N> ort{};
        for (size_t m = 1; m + 1 < N; ++m) {
            T scale = T{0};
            for (size_t i = m; i < N; ++i) {
                scale += damp::abs(H(i, m - 1));
            }
            if (scale == T{0}) {
                continue;
            }
            // Build the Householder vector for column m-1 below the subdiagonal.
            T h = T{0};
            for (size_t i = N; i-- > m;) {
                ort[i] = opaque_value(H(i, m - 1) / scale);
                h += ort[i] * ort[i];
            }
            T g = damp::sqrt(h);
            if (ort[m] > T{0}) {
                g = -g;
            }
            h -= ort[m] * g;
            ort[m] -= g;
            // H ← (I − v·vᵀ/h)·H   (left)
            for (size_t j = m; j < N; ++j) {
                T f = T{0};
                for (size_t i = N; i-- > m;) {
                    f += ort[i] * H(i, j);
                }
                f /= h;
                for (size_t i = m; i < N; ++i) {
                    H(i, j) -= f * ort[i];
                }
            }
            // H ← H·(I − v·vᵀ/h)   (right)
            for (size_t i = 0; i < N; ++i) {
                T f = T{0};
                for (size_t j = N; j-- > m;) {
                    f += ort[j] * H(i, j);
                }
                f /= h;
                for (size_t j = m; j < N; ++j) {
                    H(i, j) -= f * ort[j];
                }
            }
            // Z ← Z·(I − v·vᵀ/h)   (accumulate Schur vectors)
            for (size_t i = 0; i < N; ++i) {
                T f = T{0};
                for (size_t j = N; j-- > m;) {
                    f += ort[j] * Z(i, j);
                }
                f /= h;
                for (size_t j = m; j < N; ++j) {
                    Z(i, j) -= f * ort[j];
                }
            }
            H(m, m - 1) = scale * g;
            for (size_t i = m + 1; i < N; ++i) {
                H(i, m - 1) = T{0};
            }
        }
    }
}

/** @brief Eigenvalues of a standardized 2×2 Schur block (wi = 0 for a real pair). */
template<typename T>
struct SchurBlockEigenvalues {
    T wr0{T{0}}; ///< Real part, leading position
    T wi0{T{0}}; ///< Imaginary part, leading position (positive for a complex pair)
    T wr1{T{0}}; ///< Real part, trailing position
    T wi1{T{0}}; ///< Imaginary part, trailing position
};

/**
 * @brief Apply the rotation G = [[c, −s], [s, c]] as Gᵀ·H·G on rows/columns i, i+1.
 *
 * H is upper quasi-triangular outside the 2×2 block at i, so the rows are rotated from
 * column i on and the columns down to row i+1. The Schur vectors take Z·G.
 */
template<typename T, size_t N>
constexpr void rotate_schur_pair(Matrix<N, N, T>& H, Matrix<N, N, T>& Z, size_t i, T c, T s) {
    for (size_t j = i; j < N; ++j) {
        const T h0 = H(i, j);
        const T h1 = H(i + 1, j);
        H(i, j) = (c * h0) + (s * h1);
        H(i + 1, j) = (c * h1) - (s * h0);
    }
    for (size_t r = 0; r <= i + 1; ++r) {
        const T h0 = H(r, i);
        const T h1 = H(r, i + 1);
        H(r, i) = (c * h0) + (s * h1);
        H(r, i + 1) = (c * h1) - (s * h0);
    }
    for (size_t r = 0; r < N; ++r) {
        const T z0 = Z(r, i);
        const T z1 = Z(r, i + 1);
        Z(r, i) = (c * z0) + (s * z1);
        Z(r, i + 1) = (c * z1) - (s * z0);
    }
}

/**
 * @brief √(|b|·|c|) without forming the product: max·√(min/max).
 *
 * The imaginary part of a standardized 2×2 block, @f$ \sqrt{|b|}\sqrt{|c|} @f$, is no safer
 * written that way: -ffast-math rewrites it into @f$ \sqrt{|bc|} @f$, whose product overflows past
 * √max and flushes to zero below √min (about 1.8·10¹⁹ and 1.1·10⁻¹⁹ in float). The quotient here
 * is at most 1 and underflows only when the result is below max·√min, negligible beside max.
 */
template<typename T>
[[nodiscard]] constexpr T sqrt_abs_product(T b, T c) {
    const T hi = damp::max(damp::abs(b), damp::abs(c));
    const T lo = damp::min(damp::abs(b), damp::abs(c));
    if (!(hi > T{0})) {
        return T{0};
    }
    return hi * damp::sqrt(lo / hi);
}

/**
 * @brief Bring the 2×2 diagonal block at @p i to the standard real Schur form.
 *
 * A block with real eigenvalues is triangularized; one with a complex pair is rotated to
 * equal diagonal entries with off-diagonal entries of opposite sign, so its eigenvalues are
 * @f$ m \pm i\sqrt{|b|}\sqrt{|c|} @f$. Both are orthogonal similarities on rows and columns
 * i, i+1, accumulated into @p Z.
 *
 * For @f$ \bigl[\begin{smallmatrix} a & b \\ c & d \end{smallmatrix}\bigr] @f$ the
 * eigenvalues are real when @f$ p^2 + bc \ge 0 @f$, @f$ p = (a-d)/2 @f$, evaluated on the
 * entries divided by @f$ \max(|p|, |b|, |c|) @f$ so it cannot overflow. A real pair comes
 * from the root @f$ z = p + \operatorname{sign}(p)\sqrt{p^2+bc} @f$, which never cancels:
 * @f$ \lambda_0 = a + (b/z)c @f$, @f$ \lambda_1 = d - (b/z)c @f$, and the rotation whose first
 * column is the eigenvector @f$ [z, c] @f$ zeroes c. Taking @f$ (a+d)/2 \pm \sqrt{\cdot} @f$
 * instead would lose a small eigenvalue next to a large one. A complex pair takes the
 * rotation by θ with @f$ (\cos 2\theta, \sin 2\theta) \propto (b+c,\, d-a) @f$, chosen with
 * @f$ \cos 2\theta \ge 0 @f$ so @f$ \cos\theta \ge 1/\sqrt 2 @f$; it equalizes the diagonal
 * and leaves @f$ b - c @f$, the skew part, unchanged.
 *
 * A lower triangular block (b = 0) is exchanged by the exact permutation G = [[0, −1], [1, 0]]
 * to @f$ \bigl[\begin{smallmatrix} d & -c \\ 0 & a \end{smallmatrix}\bigr] @f$: the real-root
 * path would form a as @f$ d + (a - d) @f$, which cancels when |a| ≪ |d|. No entry is squared:
 * the rotations take damp::hypot, the imaginary part sqrt_abs_product, so the block's
 * eigenvalues do not overflow or flush to zero with its scale.
 *
 * @see "Matrix Computations" (Golub & Van Loan, 2013), §7.4.1 (real Schur form)
 * @see "On swapping diagonal blocks in real Schur form" (Bai & Demmel, 1993), §2 (standardized blocks)
 *
 * @return The block's eigenvalues; a complex pair has wi0 > 0 and wi1 = −wi0.
 */
template<typename T, size_t N>
constexpr SchurBlockEigenvalues<T> standardize_schur_block(Matrix<N, N, T>& H, Matrix<N, N, T>& Z, size_t i) {
    SchurBlockEigenvalues<T> ev{};
    const T                  a = H(i, i);
    const T                  b = H(i, i + 1);
    const T                  c = H(i + 1, i);
    const T                  d = H(i + 1, i + 1);
    if (c == T{0}) {
        ev.wr0 = a;
        ev.wr1 = d;
        return ev;
    }
    if (b == T{0}) {
        rotate_schur_pair(H, Z, i, T{0}, T{1});
        H(i, i) = d;
        H(i + 1, i + 1) = a;
        H(i + 1, i) = T{0};
        ev.wr0 = d;
        ev.wr1 = a;
        return ev;
    }
    const T p = static_cast<T>(0.5) * (a - d);
    const T scale = damp::max(damp::abs(p), damp::max(damp::abs(b), damp::abs(c)));
    const T ps = opaque_value(p / scale);
    const T disc = (ps * ps) + (opaque_value(b / scale) * opaque_value(c / scale)); // (p² + bc) / scale²
    if (disc >= T{0}) {
        const T root = scale * damp::sqrt(disc);
        const T z = p + damp::copysign(root, p);
        const T move = (z != T{0}) ? ((b / z) * c) : T{0}; // z = 0 only when a = d and bc/scale² flushes
        const T l0 = a + move;                             // = d + z, which cancels where |a| ≪ |d|
        const T l1 = d - move;
        const T r = damp::hypot(z, c);
        rotate_schur_pair(H, Z, i, z / r, c / r);
        H(i, i) = l0;
        H(i + 1, i + 1) = l1;
        H(i + 1, i) = T{0};
        ev.wr0 = l0;
        ev.wr1 = l1;
        return ev;
    }
    // Complex pair: equalize the diagonal.
    T       c2 = b + c;
    T       s2 = d - a;
    const T r2 = damp::hypot(c2, s2);
    if (r2 > T{0}) {
        if (c2 < T{0}) {
            c2 = -c2;
            s2 = -s2;
        }
        const T cs = damp::sqrt(static_cast<T>(0.5) * (T{1} + (c2 / r2)));
        const T sn = (s2 / r2) / (T{2} * cs);
        rotate_schur_pair(H, Z, i, cs, sn);
    }
    const T m = static_cast<T>(0.5) * (H(i, i) + H(i + 1, i + 1));
    H(i, i) = m;
    H(i + 1, i + 1) = m;
    const T b1 = H(i, i + 1);
    const T c1 = H(i + 1, i);
    const T g = sqrt_abs_product(b1, c1); // √|b₁|·√|c₁|
    if ((b1 > T{0} && c1 < T{0}) || (b1 < T{0} && c1 > T{0})) {
        ev.wr0 = m;
        ev.wr1 = m;
        ev.wi0 = g;
        ev.wi1 = -g;
        return ev;
    }
    // Rounding left a (nearly) double real eigenvalue: triangularize about m with the
    // eigenvector [√|b₁|, sign(c₁)√|c₁|] of m + √|b₁c₁|, of norm √(|b₁| + |c₁|).
    const T sb = damp::sqrt(damp::abs(b1));
    const T sc = damp::sqrt(damp::abs(c1));
    const T r = damp::sqrt(damp::abs(b1) + damp::abs(c1));
    if (r > T{0}) {
        rotate_schur_pair(H, Z, i, sb / r, damp::copysign(sc, c1) / r);
    }
    H(i, i) = m + g;
    H(i + 1, i + 1) = m - g;
    H(i + 1, i) = T{0};
    ev.wr0 = H(i, i);
    ev.wr1 = H(i + 1, i + 1);
    return ev;
}

/**
 * @brief Francis double-shift QR on an upper Hessenberg matrix.
 *
 * Reduces @p H to real Schur (quasi-triangular) form in place, accumulating the
 * orthogonal transforms into @p Z, and writes the eigenvalues to @p wr (real
 * parts) and @p wi (imaginary parts). Complex eigenvalues emerge as conjugate
 * pairs from the surviving 2×2 diagonal blocks. The implicit double shift makes
 * this robust for complex and equal-magnitude spectra that unshifted QR cannot
 * deflate.
 *
 * A subdiagonal entry is taken as zero by the Ahues–Tisseur criterion: the usual
 * @f$ |h_{k,k-1}| \le \epsilon(|h_{k-1,k-1}| + |h_{kk}|) @f$, and then also
 * @f$ |h_{k,k-1}|\,|h_{k-1,k}| \le \epsilon\,|h_{kk}|\,|h_{k-1,k-1} - h_{kk}| @f$, the
 * product that actually moves the eigenvalue. The first test alone deflates too early on a
 * graded matrix and costs a small eigenvalue all its digits. Exceptional shifts come every
 * ten sweeps on the current eigenvalue (the count restarts at each deflation); a separate
 * count bounds the total work. A converged 2×2 block is standardized
 * (standardize_schur_block).
 *
 * Outside the block [@p lo, @p hi] H must be upper triangular (permute_and_scale isolates such
 * rows): their eigenvalues are read off the diagonal, and the iteration and its shifts touch only
 * the block, so they stay exact. The shift products are of entries in the block, which
 * schur_reduce brings into a range where a product of two cannot overflow; under -ffast-math a
 * local scale factor would not help, since the compiler folds (x·k)(y·k) back into x·y·k².
 *
 * @param floor A subdiagonal entry at most this is also taken as zero: 0, or reduction_roundoff on
 *              the second pass of schur_reduce
 * @return true if every eigenvalue deflated within the iteration budget.
 * @see "Matrix Computations" (Golub & Van Loan, 2013), §7.5; EISPACK `hqr2`
 * @see "A New Deflation Criterion for the QR Algorithm" (Ahues & Tisseur, 1997), LAPACK Working Note 122
 *
 * Indexing: EISPACK/Golub–Van Loan use a signed active-block cursor that
 * counts down through −1 as the exit condition. Accesses cast to size_t; the
 * conversion is intentional and bounded (nn starts at hi and only decreases).
 */
#if defined(__GNUC__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wsign-conversion"
#endif
template<typename T, size_t N>
constexpr bool francis_qr(
    Matrix<N, N, T>&   H,
    Matrix<N, N, T>&   Z,
    damp::array<T, N>& wr,
    damp::array<T, N>& wi,
    size_t             lo = 0,
    size_t             hi = N - 1,
    T                  floor = T{0}
) {
    constexpr T  eps = damp::eps<T>();
    constexpr T  smlnum = damp::numeric_limits<T>::min() * (static_cast<T>(N) / eps);
    constexpr T  quotient_guard = T{8} / damp::numeric_limits<T>::max(); // |x|·guard < |y| ⇒ |x/y| < max/8
    const T      drop = damp::max(smlnum, floor);
    const size_t max_its = (30 * N) + 30;
    const int    first = static_cast<int>(lo);

    T anorm = T{0};
    for (size_t i = 0; i < N; ++i) {
        if (i < lo || i > hi) {
            wr[i] = H(i, i); // isolated: the eigenvalue is on the diagonal
            wi[i] = T{0};
            continue;
        }
        for (size_t j = ((i > lo) ? i - 1 : lo); j <= hi; ++j) {
            anorm += damp::abs(H(i, j));
        }
    }

    int    nn = static_cast<int>(hi);
    T      t = T{0}; // accumulated shift
    bool   converged = true;
    size_t its = 0;      // total sweeps: the budget
    size_t its_here = 0; // sweeps on the current eigenvalue: the exceptional-shift schedule

    // Ahues–Tisseur: may H(l, l−1) be taken as zero? Diagonal entries carry −t.
    const auto negligible = [&](int l, int last) {
        const T h = damp::abs(H(l, l - 1));
        if (h <= drop) {
            return true;
        }
        const T hll = H(l, l) + t;
        const T hpp = H(l - 1, l - 1) + t;
        T       tst = damp::abs(hpp) + damp::abs(hll);
        if constexpr (N >= 3) {
            if (tst == T{0}) {
                if (l >= first + 2) {
                    tst += damp::abs(H(l - 1, l - 2));
                }
                if (l + 1 <= last) {
                    tst += damp::abs(H(l + 1, l));
                }
            }
        }
        if (tst == T{0}) {
            tst = anorm;
        }
        if (h > eps * tst) {
            return false;
        }
        const T up = damp::abs(H(l - 1, l));
        const T ab = damp::max(h, up);
        const T ba = damp::min(h, up);
        const T gap = damp::abs(hpp - hll);
        const T aa = damp::max(damp::abs(hll), gap);
        const T bb = damp::min(damp::abs(hll), gap);
        const T sc = aa + ab;
        return ba * (ab / sc) <= damp::max(smlnum, eps * (bb * (aa / sc)));
    };

    while (nn >= first) {
        bool deflated = false;
        while (!deflated) {
            // Locate the first small subdiagonal element (deflation point).
            int l = nn;
            while (l > first) {
                if (negligible(l, nn)) {
                    H(l, l - 1) = T{0};
                    break;
                }
                --l;
            }

            T x = H(nn, nn);
            if (l == nn) {
                // One real eigenvalue has converged. Restore the accumulated
                // shift to the diagonal so H stays a valid Schur form (the
                // recorded eigenvalue already carries t; the matrix must too).
                H(nn, nn) = x + t;
                wr[nn] = x + t;
                wi[nn] = T{0};
                --nn;
                its_here = 0;
                deflated = true;
                break;
            }

            T y = H(nn - 1, nn - 1);
            T w = H(nn, nn - 1) * H(nn - 1, nn);
            if (l == nn - 1) {
                // A 2×2 block has converged. Restore the accumulated shift to its diagonal
                // (off-diagonals are shift-invariant), then bring it to standard form.
                H(nn - 1, nn - 1) = y + t;
                H(nn, nn) = x + t;
                const auto ev = standardize_schur_block(H, Z, static_cast<size_t>(nn - 1));
                wr[nn - 1] = ev.wr0;
                wi[nn - 1] = ev.wi0;
                wr[nn] = ev.wr1;
                wi[nn] = ev.wi1;
                nn -= 2;
                its_here = 0;
                deflated = true;
                break;
            }

            // 1×1 and 2×2 active blocks always deflate via the two branches
            // above; only a 3×3-or-larger active window ever reaches the bulge
            // chase below. Guarding it with `if constexpr (N >= 3)` keeps the
            // H(nn-1, nn-2)-style indices out of the N<3 instantiations entirely
            // — they are unreachable there, but the optimizer cannot prove it
            // and would emit a -Warray-bounds false positive for N == 2.
            if constexpr (N >= 3) {
                if (its >= max_its) {
                    // Give up on this eigenvalue but keep going (honest convergence flag).
                    converged = false;
                    H(nn, nn) = x + t;
                    wr[nn] = x + t;
                    wi[nn] = T{0};
                    --nn;
                    deflated = true;
                    break;
                }

                // Exceptional shift every 10 sweeps on this eigenvalue to break out of cycles.
                if (its_here > 0 && its_here % 10 == 0) {
                    t += x;
                    for (int i = first; i <= nn; ++i) {
                        H(i, i) -= x;
                    }
                    T s = damp::abs(H(nn, nn - 1)) + damp::abs(H(nn - 1, nn - 2));
                    x = static_cast<T>(0.75) * s;
                    y = x;
                    w = static_cast<T>(-0.4375) * s * s;
                }
                ++its;
                ++its_here;

                // Find two consecutive small subdiagonals to start the bulge.
                int m = nn - 2;
                T   p = T{0};
                T   q = T{0};
                T   r = T{0};
                while (m >= l) {
                    T z2 = H(m, m);
                    r = x - z2;
                    T s = y - z2;
                    //! First column of (H − σ₁)(H − σ₂) from row m, divided by h₍ₘ₊₁,ₘ₎. Beside a
                    //! tiny h₍ₘ₊₁,ₘ₎ the quotient could overflow: then the column is kept undivided,
                    //! the same direction.
                    const T h21 = H(m + 1, m);
                    const T num = (r * s) - w;
                    q = H(m + 1, m + 1) - z2 - r - s;
                    r = H(m + 2, m + 1);
                    if (damp::abs(num) * quotient_guard < damp::abs(h21)) {
                        p = (num / h21) + H(m, m + 1);
                    } else {
                        p = num + (H(m, m + 1) * h21);
                        q *= h21;
                        r *= h21;
                    }
                    T s2 = damp::abs(p) + damp::abs(q) + damp::abs(r);
                    p /= s2;
                    q /= s2;
                    r /= s2;
                    if (m == l) {
                        break;
                    }
                    T u = damp::abs(H(m, m - 1)) * (damp::abs(q) + damp::abs(r));
                    T v = damp::abs(p) * (damp::abs(H(m - 1, m - 1)) + damp::abs(z2) + damp::abs(H(m + 1, m + 1)));
                    if (u <= eps * v) {
                        break;
                    }
                    --m;
                }
                for (int i = m + 2; i <= nn; ++i) {
                    H(i, i - 2) = T{0};
                    if (i != m + 2) {
                        H(i, i - 3) = T{0};
                    }
                }

                // Double-shift QR sweep: chase the bulge down the band, applying
                // the 3×3 (and trailing 2×2) Householder reflections to H rows, H
                // columns, and the Schur-vector accumulator Z.
                for (int k = m; k <= nn - 1; ++k) {
                    if (k != m) {
                        p = H(k, k - 1);
                        q = H(k + 1, k - 1);
                        r = (k != nn - 1) ? H(k + 2, k - 1) : T{0};
                        x = damp::abs(p) + damp::abs(q) + damp::abs(r);
                        if (x != T{0}) {
                            p = opaque_value(p / x);
                            q = opaque_value(q / x);
                            r = opaque_value(r / x);
                        }
                    }
                    T s = damp::copysign(damp::sqrt((p * p) + (q * q) + (r * r)), p);
                    if (s == T{0}) {
                        continue;
                    }
                    if (k == m) {
                        if (l != m) {
                            H(k, k - 1) = -H(k, k - 1);
                        }
                    } else {
                        H(k, k - 1) = -s * x;
                    }
                    //! The reflector I − τ·v·vᵀ, v = [1, q/p, r/p], τ = p/s, with p ← p + s: the row
                    //! factor (τ, τ·v₁, τ·v₂) is formed from v, not as [p, q, r]/s, so the
                    //! transform stays symmetric when -ffast-math turns x/s into x·(1/s). Divided
                    //! separately, square roots of 3×3 Jordan blocks lost about a quarter of their
                    //! accuracy in float and double.
                    p += s;
                    const T px = p / s;
                    const T qq = q / p;
                    const T rr = r / p;
                    const T qx = qq * px;
                    const T rx = rr * px;
                    // Row modification.
                    for (int j = k; j < static_cast<int>(N); ++j) {
                        p = H(k, j) + (qq * H(k + 1, j));
                        if (k != nn - 1) {
                            p += rr * H(k + 2, j);
                            H(k + 2, j) -= p * rx;
                        }
                        H(k + 1, j) -= p * qx;
                        H(k, j) -= p * px;
                    }
                    const int row_max = (nn < k + 3) ? nn : (k + 3);
                    // Column modification.
                    for (int i = 0; i <= row_max; ++i) {
                        p = (px * H(i, k)) + (qx * H(i, k + 1));
                        if (k != nn - 1) {
                            p += rx * H(i, k + 2);
                            H(i, k + 2) -= p * rr;
                        }
                        H(i, k + 1) -= p * qq;
                        H(i, k) -= p;
                    }
                    // Schur-vector accumulation.
                    for (int i = 0; i < static_cast<int>(N); ++i) {
                        p = (px * Z(i, k)) + (qx * Z(i, k + 1));
                        if (k != nn - 1) {
                            p += rx * Z(i, k + 2);
                            Z(i, k + 2) -= p * rr;
                        }
                        Z(i, k + 1) -= p * qq;
                        Z(i, k) -= p;
                    }
                }
            }
        }
    }
    // The bulge chase leaves entries below the subdiagonal that the reflections annihilated
    // in exact arithmetic but never stored as zero (EISPACK clears them only at the start of
    // the next sweep). The Schur form has structural zeros there.
    for (size_t i = 2; i < N; ++i) {
        for (size_t j = 0; j + 1 < i; ++j) {
            H(i, j) = T{0};
        }
    }
    return converged;
}
#if defined(__GNUC__)
#pragma GCC diagnostic pop
#endif

/**
 * @brief Even exponent σ with 2^−σ·max |hᵢⱼ| over the block [lo, hi] in [√min/ε, ε/√min].
 *
 * The range is LAPACK xGEEV's: a product of two entries there neither overflows nor flushes to
 * zero (about [9·10⁻¹³, 1.1·10¹²] in float, [7·10⁻¹³⁹, 1.5·10¹³⁸] in double). An even σ keeps
 * every square root exact under the scaling, so a matrix already inside (σ = 0) and one brought
 * there round alike.
 */
template<typename T, size_t N>
[[nodiscard]] constexpr int schur_prescale_exponent(const Matrix<N, N, T>& H, size_t lo, size_t hi) {
    constexpr T small = damp::sqrt(damp::numeric_limits<T>::min()) / damp::eps<T>();
    constexpr T big = T{1} / small;
    T           amax = T{0};
    for (size_t i = lo; i <= hi; ++i) {
        for (size_t j = lo; j <= hi; ++j) {
            amax = damp::max(amax, damp::abs(H(i, j)));
        }
    }
    int sigma = 0;
    for (int k = 0; k < 1024 && amax > big; ++k) {
        amax *= static_cast<T>(0.25);
        sigma += 2;
    }
    for (int k = 0; k < 1024 && amax > T{0} && amax < small; ++k) {
        amax *= T{4};
        sigma -= 2;
    }
    return sigma;
}

/**
 * @brief Real Schur form of @p H in place: Hessenberg reduction and Francis QR, at a safe scale.
 *
 * The block [lo, hi] is multiplied by 2^−σ (schur_prescale_exponent) before the reduction and its
 * Schur form, eigenvalues included, by 2^σ after, both exact. Only the block: outside it H must be
 * upper triangular, and the coupling rows and columns take orthogonal transforms computed from the
 * block alone, which do not depend on its scale. On return @p H is the standardized real Schur
 * form, Zᵀ·H₀·Z = H with @p Z orthogonal, and @p wr, @p wi hold the eigenvalues in its diagonal
 * order. Without the prescale a block whose entries pass √max (1.8·10¹⁹ in float) returns an
 * infinite imaginary part, and one below √min a complex pair as a real double eigenvalue.
 *
 * An iteration that runs out of sweeps starts again from the Hessenberg form, now taking a
 * subdiagonal entry within the reduction's own roundoff as the zero it stands for: see
 * reduction_roundoff, which says which matrices need it.
 *
 * @return true if every eigenvalue deflated within the iteration budget of either pass.
 * @see LAPACK xGEEV (scaling A into [SMLNUM, BIGNUM] before xGEBAL and xHSEQR)
 */
template<typename T, size_t N>
[[nodiscard]] constexpr bool schur_reduce(Matrix<N, N, T>& H, Matrix<N, N, T>& Z, damp::array<T, N>& wr, damp::array<T, N>& wi, size_t lo = 0, size_t hi = N - 1) {
    Z = Matrix<N, N, T>::identity();
    if constexpr (N == 0) {
        return true;
    } else if constexpr (N == 1) {
        wr[0] = H(0, 0);
        wi[0] = T{0};
        return true;
    } else {
        const int sigma = schur_prescale_exponent(H, lo, hi);
        scale_entries(H, -sigma, lo, hi + 1);
        hessenberg_reduce(H, Z);
        const Matrix<N, N, T> H0 = H;
        const Matrix<N, N, T> Z0 = Z;
        bool                  ok = francis_qr(H, Z, wr, wi, lo, hi);
        if (!ok) {
            H = H0;
            Z = Z0;
            const size_t n = hi - lo + 1;
            const T      norm = detail::scaled_norm2<T>(n * n, [&](size_t k) { return damp::abs(H0(lo + (k / n), lo + (k % n))); });
            ok = francis_qr(H, Z, wr, wi, lo, hi, reduction_roundoff(norm, n));
        }
        scale_entries(H, sigma, lo, hi + 1);
        for (size_t i = lo; sigma != 0 && i <= hi; ++i) {
            wr[i] = scale_by_pow2(wr[i], sigma);
            wi[i] = scale_by_pow2(wi[i], sigma);
        }
        return ok;
    }
}

/**
 * @brief Real Schur form of a balanced A: A = D·Z·T·Zᵀ·D⁻¹, D = diag(2^e), Z orthogonal.
 *
 * Every row of Z, and every entry of e, is indexed as A's; the permutation of the balance is
 * folded into Z, so Z stays orthogonal and D diagonal. T is in A's units.
 */
template<size_t N, typename T>
struct RealSchur {
    Matrix<N, N, T>     T_form{};       ///< Standardized real Schur form, quasi upper triangular
    Matrix<N, N, T>     Z{};            ///< Orthogonal Schur vectors of D⁻¹AD
    damp::array<int, N> e{};            ///< log2 of the balancing D
    damp::array<T, N>   wr{};           ///< Real parts of the eigenvalues, in T's diagonal order
    damp::array<T, N>   wi{};           ///< Imaginary parts, positive first within a pair
    bool                success{false}; ///< Finite A, every eigenvalue deflated, finite T
};

/** @brief D·M, D = diag(2^e), exact: a balanced Schur form's coordinates M = Z to the matrix's, or with −e the way there. */
template<size_t N, size_t M, typename T>
constexpr Matrix<N, M, T> scaled_rows(const Matrix<N, M, T>& X, const damp::array<int, N>& e) {
    Matrix<N, M, T> out{};
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = 0; j < M; ++j) {
            out(i, j) = scale_by_pow2(X(i, j), e[i]);
        }
    }
    return out;
}

/**
 * @brief Balance (permute_and_scale), reduce (schur_reduce), and map back, for every real Schur caller.
 *
 * The eigenvalues the permutation isolates are exact, the rest are accurate relative to the
 * balanced block, and neither depends on the overall scale of A from the smallest normal number
 * to the largest. A non-finite entry, a QR iteration that does not deflate, or a Schur form that
 * leaves the finite range on the way back (a true eigenvalue past the largest number) returns
 * converged = false.
 *
 * @see "Balancing a Matrix for Calculation of Eigenvalues and Eigenvectors" (Parlett & Reinsch, 1969)
 * @see LAPACK xGEEV (balance, scale, reduce, then undo the scaling and the balance)
 */
template<size_t N, typename T>
[[nodiscard]] constexpr RealSchur<N, T> real_schur(const Matrix<N, N, T>& A, BalanceFor purpose = BalanceFor::matrix_result) {
    RealSchur<N, T> out{};
    if (!mat::all_of(A, [](T v) { return damp::isfinite(v); })) {
        return out;
    }
    const Balancing<N> bal = permute_and_scale(A, purpose);
    Matrix<N, N, T>    H{};
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = 0; j < N; ++j) {
            H(i, j) = scale_by_pow2(A(bal.perm[i], bal.perm[j]), bal.e[j] - bal.e[i]);
        }
    }
    Matrix<N, N, T> Zb{};
    const bool      ok = schur_reduce(H, Zb, out.wr, out.wi, bal.lo, bal.hi);
    out.T_form = H;
    for (size_t i = 0; i < N; ++i) {
        out.e[bal.perm[i]] = bal.e[i];
        for (size_t j = 0; j < N; ++j) {
            out.Z(bal.perm[i], j) = Zb(i, j);
        }
    }
    out.success = ok && mat::all_of(H, [](T v) { return damp::isfinite(v); });
    for (size_t i = 0; i < N; ++i) {
        out.success = out.success && damp::isfinite(out.wr[i]) && damp::isfinite(out.wi[i]);
    }
    return out;
}

/**
 * @brief Swap two adjacent diagonal blocks of a real Schur form.
 *
 * Exchanges the P×P block A immediately above-left of the Q×Q block C at diagonal
 * offset @p j (so C's eigenvalues end up first), via an orthogonal similarity that
 * is accumulated into the Schur vectors @p Z. The C-invariant subspace within the
 * window is @f$ \mathrm{span}\bigl(\bigl[\begin{smallmatrix} X \\ I \end{smallmatrix}\bigr]\bigr) @f$,
 * where X solves the Sylvester equation A·X − X·C = −B (B the P×Q coupling block);
 * orthonormalizing it by QR and using it as the leading columns performs the swap.
 * The Sylvester system is tiny (≤ 4×4 via a Kronecker expansion). P,Q ∈ {1,2}.
 *
 * Two 1×1 blocks swap by the Givens rotation whose first column is [b, c − a], which is
 * unconditionally stable; its norm is damp::hypot, so the swap works at any scale. A swap involving a 2×2 block is computed on a copy of the S×S
 * window and kept only if it passes Bai and Demmel's two stability tests: the block that
 * must vanish, rows Q… by columns …Q of GᵀWG, is at most τ (weak), and so is the window
 * rebuilt from the swapped form with that block zeroed, ‖W − G·W′·Gᵀ‖ (strong), entrywise.
 * τ = max(10·S·ε·max|W|, smallest normal): forming G·W′·Gᵀ to check it costs about
 * 2S·ε·max|W| by itself, so a 10·ε threshold would refuse sound swaps on its own rounding.
 * Nearly equal eigenvalues with a large coupling make X huge and the swap inaccurate; it is
 * then refused and the form is left as it was. An accepted swap stores the vanished block
 * as zero and re-standardizes its 2×2 blocks (standardize_schur_block).
 *
 * @return false if the Sylvester solve is singular (the blocks share an eigenvalue) or the
 *         swap fails a stability test; @p Tm and @p Z are then unchanged.
 * @see Golub & Van Loan §7.6.2
 * @see "On swapping diagonal blocks in real Schur form" (Bai & Demmel, 1993), §3 (stability tests)
 */
template<size_t P, size_t Q, size_t M, typename T>
constexpr bool swap_schur_blocks(Matrix<M, M, T>& Tm, Matrix<M, M, T>& Z, size_t j) {
    constexpr size_t S = P + Q;
    constexpr size_t PQ = P * Q;
    if constexpr (S > M) {
        return false; //! the pair does not fit in M; reorder_schur's run-time dispatch never asks
    } else if constexpr (P == 1 && Q == 1) {
        //! [[a, b], [0, c]] → [[c, b], [0, a]] by the rotation with first column ∝ [b, c − a].
        const T a = Tm(j, j);
        const T b = Tm(j, j + 1);
        const T c = Tm(j + 1, j + 1);
        if (a == c) {
            return false; //! equal eigenvalues: nothing to order
        }
        const T x0 = b;
        const T x1 = c - a;
        const T r = damp::hypot(x0, x1);
        if (!(r > T{0}) || !damp::isfinite(r)) {
            return false;
        }
        const T cs = x0 / r;
        const T sn = x1 / r;
        for (size_t k = j; k < M; ++k) {
            const T r0 = Tm(j, k);
            const T r1 = Tm(j + 1, k);
            Tm(j, k) = (cs * r0) + (sn * r1);
            Tm(j + 1, k) = (cs * r1) - (sn * r0);
        }
        for (size_t k = 0; k <= j + 1; ++k) {
            const T c0 = Tm(k, j);
            const T c1 = Tm(k, j + 1);
            Tm(k, j) = (cs * c0) + (sn * c1);
            Tm(k, j + 1) = (cs * c1) - (sn * c0);
        }
        for (size_t k = 0; k < M; ++k) {
            const T z0 = Z(k, j);
            const T z1 = Z(k, j + 1);
            Z(k, j) = (cs * z0) + (sn * z1);
            Z(k, j + 1) = (cs * z1) - (sn * z0);
        }
        Tm(j, j) = c;
        Tm(j + 1, j + 1) = a;
        Tm(j + 1, j) = T{0};
        return true;
    } else {
        const Matrix<P, P, T> A = mat::block<P, P>(Tm, j, j);
        const Matrix<Q, Q, T> C = mat::block<Q, Q>(Tm, j + P, j + P);
        const Matrix<P, Q, T> B = mat::block<P, Q>(Tm, j, j + P);

        //! Sylvester A·X − X·C = −B via Kronecker: [(I_Q⊗A) − (Cᵀ⊗I_P)]·vec(X) = −vec(B)
        //! (column-major vec). PQ ≤ 4 — a tiny dense LU solve.
        Matrix<PQ, PQ, T> K = Matrix<PQ, PQ, T>::zeros();
        Matrix<PQ, 1, T>  rhs{};
        for (size_t cc = 0; cc < Q; ++cc) {
            for (size_t rr = 0; rr < P; ++rr) {
                const size_t out = rr + (cc * P);
                rhs(out, 0) = -B(rr, cc);
                for (size_t k = 0; k < P; ++k) {
                    K(out, k + (cc * P)) += A(rr, k);
                }
                for (size_t k = 0; k < Q; ++k) {
                    K(out, rr + (k * P)) -= C(k, cc);
                }
            }
        }
        const auto x_opt = mat::lu_solve(K, rhs);
        if (!x_opt || !mat::all_of(*x_opt, [](T v) { return damp::isfinite(v); })) {
            return false;
        }

        //! Orthonormal basis of the C-invariant subspace [[X];[I_Q]] (S×Q) via QR.
        Matrix<S, Q, T> Mq{};
        for (size_t cc = 0; cc < Q; ++cc) {
            for (size_t rr = 0; rr < P; ++rr) {
                Mq(rr, cc) = x_opt.value()(rr + (cc * P), 0);
            }
            Mq(P + cc, cc) = T{1};
        }
        const Matrix<S, S, T> G = mat::full_qr(Mq).Q;

        //! Bai–Demmel: try the swap on the window before touching Tm and Z.
        const Matrix<S, S, T> W = mat::block<S, S>(Tm, j, j);
        T                     wmax = T{0};
        for (size_t r = 0; r < S; ++r) {
            for (size_t c = 0; c < S; ++c) {
                wmax = damp::max(wmax, damp::abs(W(r, c)));
            }
        }
        const T         tau = damp::max(T{10} * static_cast<T>(S) * eps<T>() * wmax, damp::numeric_limits<T>::min());
        Matrix<S, S, T> Ws = G.transpose() * W * G;
        for (size_t r = Q; r < S; ++r) {
            for (size_t c = 0; c < Q; ++c) {
                if (!(damp::abs(Ws(r, c)) <= tau)) {
                    return false; //! weak stability: the swapped form is not block upper triangular
                }
                Ws(r, c) = T{0};
            }
        }
        const Matrix<S, S, T> back = G * Ws * G.transpose();
        for (size_t r = 0; r < S; ++r) {
            for (size_t c = 0; c < S; ++c) {
                if (!(damp::abs(back(r, c) - W(r, c)) <= tau)) {
                    return false; //! strong stability: the zeroed form is not similar to the window
                }
            }
        }

        //! Apply the similarity Gᵀ(·)G to the affected rows/columns, and G to Z.
        const Matrix<S, M, T> row_blk = mat::block<S, M>(Tm, j, 0);
        mat::block<S, M>(Tm, j, 0) = G.transpose() * row_blk;
        const Matrix<M, S, T> col_blk = mat::block<M, S>(Tm, 0, j);
        mat::block<M, S>(Tm, 0, j) = col_blk * G;
        const Matrix<M, S, T> z_blk = mat::block<M, S>(Z, 0, j);
        mat::block<M, S>(Z, 0, j) = z_blk * G;
        for (size_t r = Q; r < S; ++r) {
            for (size_t c = 0; c < Q; ++c) {
                Tm(j + r, j + c) = T{0};
            }
        }
        if constexpr (Q == 2) {
            static_cast<void>(standardize_schur_block(Tm, Z, j));
        }
        if constexpr (P == 2) {
            static_cast<void>(standardize_schur_block(Tm, Z, j + Q));
        }
        return true;
    }
}

/**
 * @brief True when T(i+1, i) is a genuine Schur subdiagonal, not roundoff.
 *
 * Compares against the block's own entries, so the answer does not depend on the units:
 * the Francis iteration, the 2×2 standardization, and the block swap all store a vanished
 * subdiagonal as an exact zero, and what remains is either zero or part of a 2×2 block.
 */
template<size_t M, typename T>
constexpr bool schur_subdiagonal(const Matrix<M, M, T>& Tm, size_t i) {
    if (i + 1 >= M) {
        return false;
    }
    const T sub = damp::abs(Tm(i + 1, i));
    const T scale = damp::abs(Tm(i, i)) + damp::abs(Tm(i + 1, i + 1)) + damp::abs(Tm(i, i + 1));
    return sub > eps<T>() * scale || (scale == T{0} && sub > T{0});
}

/**
 * @brief Reorder a real Schur form so eigenvalues satisfying @p in_front lead.
 *
 * First standardizes the form (standardize_schur_block) so every remaining
 * 2×2 block is a genuine complex pair, then bubbles each block whose eigenvalue satisfies
 * the predicate to the top-left via adjacent-block swaps, keeping the Schur vectors @p Z
 * orthogonal. The predicate takes the block's eigenvalue as a damp::complex (the one with
 * Im λ ≥ 0 for a pair). For the CARE Hamiltonian it selects the stable spectrum (Re λ < 0),
 * collecting the stabilizing invariant subspace into the leading columns; for a discrete
 * split it selects |λ| < 1.
 *
 * @return Number of eigenvalues (counting a complex pair as two) that actually
 *         reached the leading block. A swap that fails, or that would reach back
 *         into the already settled prefix, leaves the block where it is and does
 *         not count it — the caller must not treat a short prefix as the invariant
 *         subspace.
 *
 * @see LAPACK dtrsen / dtrexc
 */
template<size_t M, typename T, typename Pred>
constexpr size_t reorder_schur(Matrix<M, M, T>& Tm, Matrix<M, M, T>& Z, Pred in_front) {
    //! Pass 1: standardize — real 2×2 blocks become two 1×1 blocks.
    for (size_t i = 0; i + 1 < M;) {
        if (schur_subdiagonal(Tm, i)) {
            static_cast<void>(standardize_schur_block(Tm, Z, i));
            i += schur_subdiagonal(Tm, i) ? size_t{2} : size_t{1};
        } else {
            ++i;
        }
    }

    //! Pass 2: bubble selected eigenvalues to the front. Invariant: [0, top) holds
    //! the selected blocks that reached the front; [top, i) holds blocks already
    //! passed that were not selected.
    size_t top = 0;
    size_t i = 0;
    while (i < M) {
        const size_t b = schur_subdiagonal(Tm, i) ? 2 : 1;
        const T      re = (b == 2) ? (static_cast<T>(0.5) * (Tm(i, i) + Tm(i + 1, i + 1))) : Tm(i, i);
        const T      im = (b == 2) ? sqrt_abs_product(Tm(i, i + 1), Tm(i + 1, i)) : T{0};
        if (in_front(damp::complex<T>{re, im})) {
            size_t cur = i;
            bool   reached = true;
            while (cur > top) {
                const size_t pa = (cur >= 2 && schur_subdiagonal(Tm, cur - 2)) ? 2 : 1;
                const size_t jj = cur - pa;
                if (jj < top) {
                    reached = false;
                    break;
                }
                bool ok = true;
                if (pa == 1 && b == 1) {
                    ok = swap_schur_blocks<1, 1>(Tm, Z, jj);
                } else if (pa == 1 && b == 2) {
                    ok = swap_schur_blocks<1, 2>(Tm, Z, jj);
                } else if (pa == 2 && b == 1) {
                    ok = swap_schur_blocks<2, 1>(Tm, Z, jj);
                } else {
                    ok = swap_schur_blocks<2, 2>(Tm, Z, jj);
                }
                if (!ok) {
                    reached = false;
                    break;
                }
                cur = jj;
            }
            if (reached) {
                top += b;
            }
        }
        i += b;
    }
    return top;
}

} // namespace detail

/**
 * @brief Computes the eigenvalues of a real square matrix, and its Schur vectors.
 *
 * Returns every eigenvalue, real or in a complex-conjugate pair, as a complex value. An
 * eigenvalue of a triangular A, a cascade, or an appended integrator is the diagonal entry itself,
 * exactly. The others are accurate relative to the norm of the balanced A, not to its largest
 * entry, so a state in metres next to one in counts does not cost the small eigenvalues their
 * digits, nor does a companion matrix of slow poles, whose last entries are tiny; the overall scale of A, anywhere in the floating-point range, costs nothing either.
 * `success` is false for a NaN or ±Inf entry, an eigenvalue past the largest finite number, or a
 * QR iteration that ran out of steps.
 *
 * `schur_vectors` holds nested invariant subspaces of A, the eigenvectors when A is symmetric;
 * it does not hold the eigenvectors of a general A, and it is less accurate than the eigenvalues
 * where A holds entries that are only roundoff (`EigenResult`). For a real eigenvalue λ, those span
 * `mat::null_space(A - lambda * I)`. For a symmetric A, `symmetric_eigen()` is more accurate.
 *
 * @code
 * constexpr Matrix A{{0.0, 1.0}, {-1.0, 0.0}};
 * constexpr auto   ev = mat::eigenvalues(A); // ev.values: +i and −i, the positive imaginary part first
 * @endcode
 *
 * @note Compare with MATLAB®'s eig(A). Its [U, T] = schur(A) returns an orthogonal U and the
 *       Schur matrix T; `schur_vectors` is the Schur basis of the balanced A mapped back, with unit
 *       columns, and T is not returned.
 * @warning Iterative (data-dependent iteration count, under a cap that scales with N): design-time
 *          analysis, not a tick.
 *
 * @param A Real square matrix
 * @return `EigenResult` with the complex eigenvalues, the Schur vectors, and `success`
 *
 * @par Algorithm
 * A 1×1 A is its own eigenvalue. A larger A is balanced (a permutation that isolates the
 * eigenvalues it exposes, then a diagonal similarity by powers of two, whatever its condition: an
 * eigenvalue needs no mapping back), brought to a safe scale,
 * reduced to Hessenberg form, and run through Francis double-shift QR; a 2×2 block deflates at once
 * through the cancellation-free quadratic. A subdiagonal entry deflates by the local Ahues–Tisseur
 * criterion, so no tolerance is taken. Where that runs out of steps, as it can on a matrix with
 * several Jordan blocks at one eigenvalue, a second pass from the Hessenberg form also deflates an
 * entry within the roundoff of the reduction, n²·ε‖A‖. The Schur vectors are the real Schur basis Z
 * of the balanced matrix mapped back, x = D·x_b, and normalized to unit columns.
 */
template<size_t N, typename T = double>
    requires damp::is_floating_point_v<T> // the real Schur form: real A only
constexpr EigenResult<N, T> eigenvalues(const Matrix<N, N, T>& A) {
    using Cplx = damp::complex<T>;
    EigenResult<N, T> result;

    if (!mat::all_of(A, [](T v) { return damp::isfinite(v); })) {
        result.success = false;
        return result;
    }

    if constexpr (N == 1) {
        // Scalar: the lone entry is the eigenvalue.
        result.values[0] = Cplx{A(0, 0), T{0}};
        result.schur_vectors(0, 0) = T{1};
        result.success = true;
    } else {
        // N == 2 deflates immediately through the stable 2×2 branch of
        // francis_qr (its bulge chase is compiled only for N ≥ 3).
        const auto rs = detail::real_schur(A, detail::BalanceFor::balanced_units);
        result.success = rs.success;

        for (size_t i = 0; i < N; ++i) {
            result.values[i] = Cplx{rs.wr[i], rs.wi[i]};
            // Schur vectors of A are D·Z; renormalize each column (D may span many decades).
            for (size_t j = 0; j < N; ++j) {
                result.schur_vectors(j, i) = detail::scale_by_pow2(rs.Z(j, i), rs.e[j]);
            }
            const T nrm = detail::scaled_norm2<T>(N, [&](size_t j) { return damp::abs(result.schur_vectors(j, i)); });
            const T inv = (nrm > T{0}) ? (T{1} / nrm) : T{1};
            for (size_t j = 0; j < N; ++j) {
                result.schur_vectors(j, i) *= inv;
            }
        }
    }
    return result;
}

/**
 * @brief Holds the eigenvalues and orthonormal eigenvectors of a symmetric (Hermitian) matrix, A = V·diag(λ)·Vᴴ.
 * @tparam N Dimension
 * @tparam T Element type (float, double, or damp::complex of one)
 */
template<size_t N, typename T = double>
struct [[nodiscard]] SymmetricEigenResult {
    damp::array<scalar_type_t<T>, N> values{};       ///< Eigenvalues, ascending
    Matrix<N, N, T>                  vectors{};      ///< Orthonormal eigenvectors, column i for values[i]
    bool                             success{false}; ///< Finite input, and the rotations converged to values that fit in T

    /** @brief Returns `success`: whether the eigenvalues were found. */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Converts the decomposition to the scalar @p U (real matrices). */
    template<typename U>
        requires damp::is_floating_point_v<T>
    constexpr SymmetricEigenResult<N, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Holds the eigenvalues of a symmetric (Hermitian) matrix, without the eigenvectors.
 * @tparam N Dimension
 * @tparam T Element type (float, double, or damp::complex of one)
 */
template<size_t N, typename T = double>
struct [[nodiscard]] SymmetricEigenvaluesResult {
    damp::array<scalar_type_t<T>, N> values{};       ///< Eigenvalues, ascending
    bool                             success{false}; ///< Finite input, and the rotations converged to values that fit in T

    /** @brief Returns `success`: whether the eigenvalues were found. */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Converts the eigenvalues to the scalar @p U (real matrices). */
    template<typename U>
        requires damp::is_floating_point_v<T>
    constexpr SymmetricEigenvaluesResult<N, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {

/**
 * @brief The tangent of the Jacobi rotation that zeroes a pair's off-diagonal entry, of magnitude
 *        @p mag, its diagonal entries @p gap apart: the smaller root of t² + 2ζt − 1 = 0, ζ = gap/(2·mag)
 */
template<typename T>
[[nodiscard]] constexpr T jacobi_tangent(T gap, T mag) {
    const T twice = T{2} * mag;
    const T zeta_sign = (gap < T{0}) ? T{-1} : T{1};
    if (damp::abs(gap) <= twice) {
        const T z = opaque_value(damp::abs(gap) / twice);
        return zeta_sign / (z + damp::sqrt(T{1} + (z * z)));
    }
    const T u = opaque_value(twice / gap); // 1/ζ, signed
    return u / (T{1} + damp::sqrt(T{1} + (u * u)));
}

/**
 * @brief Cyclic Jacobi eigenvalue iteration on a Hermitian matrix, its lower triangle read alone
 *
 * Each rotation zeroes one pair a_qp, a_pq. With the phase @f$ \varphi = a_{qp}/|a_{qp}| @f$ taken
 * into column q, the pair's 2×2 block is real and its rotation the smaller root
 * @f$ t = \tan\theta @f$ of @f$ t^2 + 2\zeta t - 1 = 0 @f$,
 * @f$ \zeta = (a_{qq} - a_{pp})/(2|a_{qp}|) @f$, taken from ζ or 1/ζ, whichever is at most 1, so
 * nothing is squared that could overflow. The diagonal moves by @f$ t\,|a_{qp}| @f$.
 *
 * A pair is done when @f$ |a_{qp}| \le \varepsilon\sqrt{|a_{pp} a_{qq}|} @f$ (Demmel & Veselić),
 * not when it is small beside ‖A‖: a positive definite matrix in mixed units D·H·D then gets each
 * eigenvalue to a relative accuracy of κ(H)·ε, however large κ(A). Householder tridiagonalization
 * with the symmetric QR iteration takes about half the operations from 10 states on and as many
 * at 4, but its error is ε‖A‖: on float covariances over 12 decades it lost three digits or more,
 * and the sign, of the small eigenvalues.
 *
 * @see "Matrix Computations" (Golub & Van Loan, 2013), §8.5 (Jacobi methods)
 * @see "Jacobi's method is more accurate than QR" (Demmel & Veselić, 1992), SIAM J. Matrix Anal. Appl. 13(4)
 */
template<Vectors Want, size_t N, typename T>
[[nodiscard]] constexpr damp::conditional_t<Want == Vectors::computed, SymmetricEigenResult<N, T>, SymmetricEigenvaluesResult<N, T>>
jacobi_eigen(const Matrix<N, N, T>& A) {
    using real_t = scalar_type_t<T>;
    constexpr int max_sweeps = 60;

    damp::conditional_t<Want == Vectors::computed, SymmetricEigenResult<N, T>, SymmetricEigenvaluesResult<N, T>> out;
    // The whole Hermitian matrix, from A's lower triangle.
    Matrix<N, N, T> W{};
    bool            finite = true;
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = 0; j <= i; ++j) {
            finite = finite && is_finite_entry(A(i, j));
            W(i, j) = A(i, j);
            W(j, i) = damp::conj(A(i, j));
        }
    }
    if (!finite) {
        return out;
    }
    const int e = prescale_exponent(W);
    scale_entries(W, -e);
    const auto diag = [&W](size_t i) {
        if constexpr (damp::is_floating_point_v<T>) {
            return W(i, i);
        } else {
            return W(i, i).real();
        }
    };
    damp::array<real_t, N> d{};
    for (size_t i = 0; i < N; ++i) {
        d[i] = diag(i);
    }
    Matrix<N, N, T> V{};
    if constexpr (Want == Vectors::computed) {
        V = Matrix<N, N, T>::identity();
    }
    T* const w = W.data(); // through storage: g++'s constant evaluator counts every call of operator()
    T* const v = V.data();

    for (int sweep = 0; sweep < max_sweeps && !out.success; ++sweep) {
        out.success = true;
        for (size_t p = 0; p < N; ++p) {
            for (size_t q = p + 1; q < N; ++q) {
                const T      g = w[(q * N) + p];
                const real_t mag = damp::abs(g);
                if (mag <= damp::max(damp::eps<T>() * sqrt_abs_product(d[p], d[q]), damp::numeric_limits<real_t>::min())) {
                    continue;
                }
                out.success = false;
                const T      phase = g / mag;
                const real_t t = jacobi_tangent(d[q] - d[p], mag);
                const real_t c = real_t{1} / damp::sqrt(real_t{1} + (t * t));
                const real_t s = t * c;
                const T      ps = phase * T{s};
                const T      pc = phase * T{c};
                // Columns p, q ← (c·a_p − s·φ·a_q, s·a_p + c·φ·a_q), and the rows as their conjugates.
                for (size_t k = 0; k < N; ++k) {
                    if (k == p || k == q) {
                        continue;
                    }
                    const T akp = w[(k * N) + p];
                    const T akq = w[(k * N) + q];
                    const T np = (T{c} * akp) - (ps * akq);
                    const T nq = (T{s} * akp) + (pc * akq);
                    w[(k * N) + p] = np;
                    w[(k * N) + q] = nq;
                    w[(p * N) + k] = damp::conj(np);
                    w[(q * N) + k] = damp::conj(nq);
                }
                d[p] -= t * mag;
                d[q] += t * mag;
                w[(q * N) + p] = T{0};
                w[(p * N) + q] = T{0};
                if constexpr (Want == Vectors::computed) {
                    for (size_t k = 0; k < N; ++k) {
                        const T vp = v[(k * N) + p];
                        const T vq = v[(k * N) + q];
                        v[(k * N) + p] = (T{c} * vp) - (ps * vq);
                        v[(k * N) + q] = (T{s} * vp) + (pc * vq);
                    }
                }
            }
        }
    }

    // Ascending, the vectors with them.
    damp::array<size_t, N> order{};
    for (size_t i = 0; i < N; ++i) {
        size_t at = i;
        for (; at > 0 && d[order[at - 1]] > d[i]; --at) {
            order[at] = order[at - 1];
        }
        order[at] = i;
    }
    for (size_t i = 0; i < N; ++i) {
        out.values[i] = scale_by_pow2(d[order[i]], e);
        out.success = out.success && damp::isfinite(out.values[i]);
        if constexpr (Want == Vectors::computed) {
            for (size_t k = 0; k < N; ++k) {
                out.vectors(k, i) = V(k, order[i]);
            }
        }
    }
    return out;
}

} // namespace detail

/**
 * @brief Computes the eigenvalues and orthonormal eigenvectors of a symmetric (Hermitian) matrix.
 *
 * Real eigenvalues in ascending order and a unitary V with A = V·diag(λ)·Vᴴ: the principal axes of
 * a covariance, the modes of a Gramian. Repeated eigenvalues keep an orthonormal basis. A positive
 * definite matrix in mixed units keeps the digits and the sign of its small eigenvalues, which
 * `eigenvalues()` loses below ε‖A‖.
 *
 * Reads only the lower triangle and assumes the upper mirrors it, as `cholesky()` and `ldlt()` do;
 * `mat::is_symmetric_or_hermitian` tells whether it does.
 *
 * @code
 * constexpr Matrix J{{2.0, 1.0}, {1.0, 2.0}};
 * constexpr auto   principal = mat::symmetric_eigen(J); // λ = 1, 3 and their axes
 * @endcode
 *
 * @note Compare with MATLAB®'s [V, D] = eig(A) of a symmetric A.
 * @warning Iterative (data-dependent sweep count): design-time analysis, not a tick.
 *
 * @param A Symmetric or Hermitian matrix
 * @return SymmetricEigenResult; success is false for a non-finite entry or an eigenvalue past the
 *         largest finite number
 *
 * @par Algorithm
 * Cyclic Jacobi rotations, accumulated into V.
 */
template<size_t N, typename T>
constexpr SymmetricEigenResult<N, T> symmetric_eigen(const Matrix<N, N, T>& A) {
    return detail::jacobi_eigen<detail::Vectors::computed>(A);
}

/**
 * @brief Computes the eigenvalues of a symmetric (Hermitian) matrix, ascending, without the eigenvectors.
 *
 * `symmetric_eigen()` without accumulating the vectors. A definiteness test alone is cheaper with
 * `cholesky()`, which does not iterate.
 *
 * @note Compare with MATLAB®'s eig(A) of a symmetric A.
 * @warning Iterative (data-dependent sweep count): design-time analysis, not a tick.
 *
 * @param A Symmetric or Hermitian matrix; only its lower triangle is read
 * @return SymmetricEigenvaluesResult; success is false for a non-finite entry or an eigenvalue past
 *         the largest finite number
 */
template<size_t N, typename T>
constexpr SymmetricEigenvaluesResult<N, T> symmetric_eigenvalues(const Matrix<N, N, T>& A) {
    return detail::jacobi_eigen<detail::Vectors::skipped>(A);
}

} // namespace mat
} // namespace damp