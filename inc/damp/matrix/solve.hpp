// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file solve.hpp
 * @brief Solves the linear system AX = B: `mat::solve` picks Cholesky or LU, and the Cholesky, LDLᵀ, LU, and triangular solves can be called by name.
 *
 * Use a solve wherever a formula has an inverse in it. @f$ A^{-1} b @f$ is a solve, not an
 * inverse and a product: the solve does less work and loses fewer digits. Solve, don't invert.
 * Which call for which problem:
 * - a square A: `mat::solve(A, B)`, which takes Cholesky when A is symmetric positive definite
 *   and LU with partial pivoting otherwise;
 * - a symmetric positive definite A, such as a covariance or a cost Hessian:
 *   `mat::cholesky_solve(A, B)`, about half the work of LU;
 * - a symmetric A that is not definite, such as a KKT system: `mat::ldlt_solve(A, B)`;
 * - many right-hand sides that arrive at different times: factor once with `mat::cholesky` or
 *   `mat::lu_decomposition`, then solve each with the substitutions, `mat::forward_substitute`
 *   and `mat::backward_substitute_transpose` on a Cholesky factor;
 * - more equations than unknowns, in the least-squares sense: `mat::qr_decompose(A)`, then
 *   `mat::solve(qr.R.upper_triangle(), qr.Q.transpose() * b)`, or `mat::pseudo_inverse(A)` when
 *   A may lose rank.
 *
 * @par Example
 * @code
 * constexpr Matrix K{{4.0, 1.0}, {1.0, 3.0}};
 * constexpr ColVec b{1.0, 2.0};
 * constexpr auto   x = mat::solve(K, b);          // optional: empty where K is singular
 * constexpr auto   xc = mat::cholesky_solve(K, b); // K symmetric positive definite: half the work
 * static_assert(x.has_value() && xc.has_value());
 *
 * // A line y = c0 + c1·t through three readings, in the least-squares sense
 * constexpr Matrix A{{1.0, 0.0}, {1.0, 1.0}, {1.0, 2.0}};
 * constexpr ColVec y{1.0, 2.9, 5.1};
 * constexpr auto   qr = mat::qr_decompose(A);
 * constexpr auto   c = mat::solve(qr.R.upper_triangle(), qr.Q.transpose() * y); // optional: c0, c1
 * @endcode
 *
 * Every solve returns a `damp::optional`, empty when A is singular to working precision or holds
 * a NaN or ±Inf: test it with `if (x)` before reading `x.value()`. No solve returns a matrix of
 * NaN. The solves do not iterate: each runs a fixed number of steps set by the sizes, so they are
 * as safe on a tick as in a design, in float, double, or `damp::complex`. `mat::inverse` is there
 * for the rare case where the inverse matrix itself is the result.
 */

#include "damp/backend.hpp"
#include "damp/math/complex.hpp"
#include "damp/matrix/core.hpp"
#include "damp/matrix/decomposition.hpp"
#include "damp/matrix/matrix_traits.hpp"

namespace damp {

namespace mat {

namespace detail {

/**
 * @brief An optional holding the matrix @p fill writes, built in the optional's own storage
 *
 * `return X;` from a function returning optional<Matrix> has to copy X in: the types differ, so no
 * return elision applies. One return of one variable of the return type does not copy. @p fill must
 * write every entry before reading it.
 */
template<typename M, typename Fill>
[[nodiscard]] constexpr damp::optional<M> built_in_place(const Fill& fill) {
    damp::optional<M> out{damp::in_place, unfilled};
    fill(*out);
    return out;
}

} // namespace detail

/**
 * @brief Solves Lx = b by forward substitution, without checking L's diagonal.
 *
 * For a factor already accepted: the L of `mat::cholesky`, or the unit lower-triangular L of
 * `mat::lu_decomposition`. Only the lower triangle and the diagonal are read. A zero diagonal entry
 * divides by zero; when the factor may be singular, call `mat::solve(L.lower_triangle(), b)`,
 * which returns an empty optional instead.
 *
 * @param L Nonsingular lower-triangular factor
 * @param b Right-hand side
 * @return x with Lx = b
 */
template<size_t N, typename T>
constexpr ColVec<N, T> forward_substitute(const Matrix<N, N, T>& L, const ColVec<N, T>& b) {
    ColVec<N, T>   x{detail::unfilled}; // every entry written before it is read
    const T* const lp = L.data();       // storage, as detail::forward_solved() reads it
    const T* const bp = b.data();
    T* const       xp = x.data();

    for (size_t i = 0; i < N; ++i) {
        const T* const lrow = lp + (i * N);
        T              sum = bp[i];
        for (size_t j = 0; j < i; ++j) {
            sum -= lrow[j] * xp[j];
        }

        xp[i] = sum / lrow[i]; // unit-diagonal LU (1/1) or Cholesky diagonal
    }

    return x;
}

/**
 * @brief Solves Lᴴx = b (Lᵀx = b for real T) by backward substitution on a lower factor L, without checking its diagonal.
 *
 * Reads Lᴴ(i, j) as `conj(L(j, i))`, so no transposed copy is made. With `forward_substitute()`
 * it solves L Lᴴ x = b on a Cholesky factor, one right-hand side at a time:
 * @code
 * constexpr Matrix P{{4.0, 1.0}, {1.0, 3.0}};
 * constexpr auto   L = mat::cholesky(P); // factor once
 * constexpr ColVec b{1.0, 2.0};
 * constexpr auto   x = mat::backward_substitute_transpose(L.value(), mat::forward_substitute(L.value(), b)); // P x = b
 * @endcode
 * L must come from a successful `mat::cholesky`: a zero diagonal entry divides by zero.
 *
 * @param L Nonsingular lower-triangular factor
 * @param b Right-hand side
 * @return x with Lᴴx = b
 */
template<size_t N, typename T>
constexpr ColVec<N, T> backward_substitute_transpose(const Matrix<N, N, T>& L, const ColVec<N, T>& b) {
    ColVec<N, T>   x{detail::unfilled}; // every entry written before it is read
    const T* const lp = L.data();       // storage, as detail::forward_solved() reads it
    const T* const bp = b.data();
    T* const       xp = x.data();

    for (size_t i = N; i-- > 0;) {
        T sum = bp[i];
        for (size_t j = i + 1; j < N; ++j) {
            sum -= damp::conj(lp[(j * N) + i]) * xp[j];
        }

        xp[i] = sum / damp::conj(lp[(i * N) + i]);
    }

    return x;
}

namespace detail {

/** @brief Whether every diagonal entry of a triangular factor @p D is finite and nonzero: the pivots a substitution divides by. */
template<size_t N, typename Tri>
[[nodiscard]] constexpr bool usable_pivots(const Tri& D) {
    for (size_t i = 0; i < N; ++i) {
        if (!is_finite_entry(D(i, i)) || !(damp::abs(D(i, i)) > 0)) {
            return false;
        }
    }
    return true;
}

/**
 * @brief X with L X = B by forward substitution, built in its optional: one variable and one return, for pivots already accepted.
 *
 * L, B, and X are read through their storage, not their operator(): g++'s constant evaluator
 * inlines nothing and counts every call, and the calls cost a design's LU solves more than the
 * arithmetic. At run time both are the same loads.
 */
template<size_t N, size_t M, typename T, typename VT = damp::remove_const_t<T>>
[[nodiscard]] constexpr damp::optional<Matrix<N, M, VT>> forward_solved(const LowerTriangle<N, T>& L, const Matrix<N, M, VT>& B) {
    damp::optional<Matrix<N, M, VT>> out{damp::in_place, unfilled};
    const VT* const                  lp = L.storage_first();
    const VT* const                  bp = B.data();
    VT* const                        xp = out->data();
    for (size_t col = 0; col < M; ++col) {
        for (size_t i = 0; i < N; ++i) {
            const VT* const lrow = lp + (i * N);
            VT              sum = bp[(i * M) + col];
            for (size_t j = 0; j < i; ++j) {
                sum -= lrow[j] * xp[(j * M) + col];
            }
            xp[(i * M) + col] = sum / lrow[i];
        }
    }
    return out;
}

/** @brief X with U X = B by backward substitution, built in its optional, for pivots already accepted; reads storage as forward_solved() does. */
template<size_t N, size_t M, typename T, typename VT = damp::remove_const_t<T>>
[[nodiscard]] constexpr damp::optional<Matrix<N, M, VT>> backward_solved(const UpperTriangle<N, T>& U, const Matrix<N, M, VT>& B) {
    damp::optional<Matrix<N, M, VT>> out{damp::in_place, unfilled};
    const VT* const                  up = U.storage_first();
    const VT* const                  bp = B.data();
    VT* const                        xp = out->data();
    for (size_t col = 0; col < M; ++col) {
        for (size_t i = N; i-- > 0;) {
            const VT* const urow = up + (i * N);
            VT              sum = bp[(i * M) + col];
            for (size_t j = i + 1; j < N; ++j) {
                sum -= urow[j] * xp[(j * M) + col];
            }
            xp[(i * M) + col] = sum / urow[i];
        }
    }
    return out;
}

/**
 * @brief cholesky_swept() under constant evaluation: the same sweeps, the same arithmetic in the same
 *        order, into @p X through the storage of @p L, @p B, and @p X
 *
 * g++'s constant evaluator inlines nothing and counts every call, as in forward_solved(). At run
 * time GCC makes better code of the operator() form (on storage the codegen budget's ESKF update
 * grew by 1.3% at -O2), so a tick keeps that. A change to one copy goes into both:
 * tests/test_decomposition.cpp ("cholesky kernels agree") runs the two on the same matrices.
 */
template<Reciprocals Recips, size_t N, size_t M, typename T, typename R>
constexpr void cholesky_swept_stored(const Matrix<N, N, T>& L, const damp::array<R, N>& inv, const Matrix<N, M, T>& B, Matrix<N, M, T>& X) {
    const T* const lp = L.data();
    const T* const bp = B.data();
    T* const       xp = X.data();
    for (size_t col = 0; col < M; ++col) { // L Y = B, Y into X
        for (size_t i = 0; i < N; ++i) {
            const T* const lrow = lp + (i * N);
            T              sum = bp[(i * M) + col];
            for (size_t j = 0; j < i; ++j) {
                sum -= lrow[j] * xp[(j * M) + col];
            }
            if constexpr (Recips == Reciprocals::kept) {
                xp[(i * M) + col] = sum * inv[i];
            } else {
                xp[(i * M) + col] = sum / lrow[i];
            }
        }
    }
    for (size_t col = 0; col < M; ++col) { // Lᴴ X = Y, in place
        for (size_t i = N; i-- > 0;) {
            T sum = xp[(i * M) + col];
            for (size_t j = i + 1; j < N; ++j) {
                sum -= damp::conj(lp[(j * N) + i]) * xp[(j * M) + col];
            }
            if constexpr (Recips == Reciprocals::kept) {
                xp[(i * M) + col] = sum * inv[i];
            } else {
                xp[(i * M) + col] = sum / damp::conj(lp[(i * N) + i]);
            }
        }
    }
}

/** @brief X with L Lᴴ X = B: L Y = B swept into X, then Lᴴ X = Y in place, reading L(j, i) for Lᴴ(i, j), built in its optional. */
template<Reciprocals Recips, size_t N, size_t M, typename T, typename R>
[[nodiscard]] constexpr damp::optional<Matrix<N, M, T>> cholesky_swept(const Matrix<N, N, T>& L, const damp::array<R, N>& inv, const Matrix<N, M, T>& B) {
    damp::optional<Matrix<N, M, T>> out{damp::in_place, unfilled};
    Matrix<N, M, T>&                X = *out;
    if (damp::is_constant_evaluated()) {
        cholesky_swept_stored<Recips>(L, inv, B, X);
        return out;
    }
    for (size_t col = 0; col < M; ++col) { // L Y = B, Y into X
        for (size_t i = 0; i < N; ++i) {
            T sum = B(i, col);
            for (size_t j = 0; j < i; ++j) {
                sum -= L(i, j) * X(j, col);
            }
            if constexpr (Recips == Reciprocals::kept) {
                X(i, col) = sum * inv[i];
            } else {
                X(i, col) = sum / L(i, i);
            }
        }
    }
    for (size_t col = 0; col < M; ++col) { // Lᴴ X = Y, in place
        for (size_t i = N; i-- > 0;) {
            T sum = X(i, col);
            for (size_t j = i + 1; j < N; ++j) {
                sum -= damp::conj(L(j, i)) * X(j, col);
            }
            if constexpr (Recips == Reciprocals::kept) {
                X(i, col) = sum * inv[i];
            } else {
                X(i, col) = sum / damp::conj(L(i, i));
            }
        }
    }
    return out;
}

/**
 * @brief cholesky_solve() for a tick: the sweeps multiply by the pivots' reciprocals, taken once
 *        with the factor, instead of dividing twice per entry of X
 *
 * N(N+1)/2 divisions in all, those of the factor itself, against N(N−1)/2 + 2·N·M: 6 against 93
 * for a Kalman gain of 15 states on 3 readings. The reciprocal rounds once more than a division,
 * and a solve on the result compounds it: on a design (an MPC's closed form against its QP), it
 * took the gap between two computations of one law from 10 to 164 ulps, past the Hessian's
 * condition. A tick that solves once for a gain it applies (detail::joseph_update) does not
 * compound it, and trades each of those divisions for a multiply.
 */
template<size_t N, size_t M, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<N, M, T>> cholesky_solve_by_reciprocals(const Matrix<N, N, T>& A, const Matrix<N, M, T>& B) {
    Matrix<N, N, T>                  L{unfilled}; // its strict upper triangle is neither written nor read
    damp::array<scalar_type_t<T>, N> inv{};
    if (!cholesky_lower<Reciprocals::kept>(A, L, inv)) {
        return damp::nullopt;
    }
    return cholesky_swept<Reciprocals::kept>(L, inv, B);
}

} // namespace detail

/**
 * @brief Solves LX = B for a lower-triangular L by forward substitution.
 *
 * Pass the lower triangle of a named matrix as `M.lower_triangle()`: only the lower triangle and
 * the diagonal are read. On a temporary, `lower_triangle()` returns a full copy, which the general
 * `solve(A, B)` takes instead. Returns damp::nullopt when a diagonal entry is zero or not finite,
 * under -ffast-math too.
 *
 * @param L Lower-triangular view, `M.lower_triangle()`
 * @param B Right-hand sides, one per column
 * @return X, or damp::nullopt for a zero or non-finite diagonal entry
 */
template<size_t N, size_t M, typename T>
constexpr damp::optional<Matrix<N, M, damp::remove_const_t<T>>>
solve(const LowerTriangle<N, T>& L, const Matrix<N, M, damp::remove_const_t<T>>& B) {
    // The pivots are tested on their bits, which -ffinite-math-only cannot fold away, and the result
    // is built in its optional, with no zero-fill. Each entry is divided by its pivot, not multiplied
    // by the pivot's reciprocal as cholesky_solve() does on a tick: x·(1/d) rounds twice, and the
    // back substitutions of an LU solve compound it, as in expm()'s Padé solve in float, where it
    // took sinh and cosh past the double angle's error. A Cholesky factor's pivots are square
    // roots, whose reciprocals a tick's solve reads N·M times.
    if (!detail::usable_pivots<N>(L)) {
        return damp::nullopt;
    }
    return detail::forward_solved(L, B);
}

/**
 * @brief Solves UX = B for an upper-triangular U by backward substitution.
 *
 * Pass the upper triangle of a named matrix as `M.upper_triangle()`, such as the R of
 * `mat::qr_decompose`: only the upper triangle and the diagonal are read. On a temporary,
 * `upper_triangle()` returns a full copy, which the general `solve(A, B)` takes instead. Returns
 * damp::nullopt when a diagonal entry is zero or not finite, under -ffast-math too.
 *
 * @param U Upper-triangular view, `M.upper_triangle()`
 * @param B Right-hand sides, one per column
 * @return X, or damp::nullopt for a zero or non-finite diagonal entry
 */
template<size_t N, size_t M, typename T>
constexpr damp::optional<Matrix<N, M, damp::remove_const_t<T>>>
solve(const UpperTriangle<N, T>& U, const Matrix<N, M, damp::remove_const_t<T>>& B) {
    // As solve() on a LowerTriangle: pivots tested on their bits, each entry divided by its pivot.
    if (!detail::usable_pivots<N>(U)) {
        return damp::nullopt;
    }
    return detail::backward_solved(U, B);
}

/**
 * @brief Solves AX = B for a symmetric (Hermitian) positive definite A, by Cholesky, A = L Lᴴ.
 *
 * About half the work of `lu_solve()`, for a covariance, a Gramian, or a cost Hessian. Only the
 * lower triangle of A is read. Returns damp::nullopt when `cholesky()` refuses A: not positive
 * definite to working precision, or a NaN or ±Inf entry.
 *
 * @note Prefer this over forming @f$ A^{-1} @f$ then multiplying.
 * @see cholesky(), solve()
 *
 * @param A Symmetric (Hermitian) positive definite matrix
 * @param B Right-hand sides, one per column
 * @return X, or damp::nullopt when A is not positive definite
 */
template<size_t N, size_t M, typename T>
constexpr damp::optional<Matrix<N, M, T>> cholesky_solve(const Matrix<N, N, T>& A, const Matrix<N, M, T>& B) {
    // L Y = B is swept into the result, then Lᴴ X = Y in place, reading L(j, i) for Lᴴ(i, j): one
    // N × M array, built in its optional, and no copy of L. Every pivot cholesky() accepts is
    // positive and finite, so neither sweep tests it again. Each entry is divided by its pivot; a
    // tick's gain multiplies by the pivots' reciprocals instead (detail::cholesky_solve_by_reciprocals(),
    // which says what that costs a design).
    Matrix<N, N, T>                  L{detail::unfilled}; // its strict upper triangle is neither written nor read
    damp::array<scalar_type_t<T>, N> inv{};
    if (!detail::cholesky_lower<detail::Reciprocals::skipped>(A, L, inv)) {
        return damp::nullopt;
    }
    return detail::cholesky_swept<detail::Reciprocals::skipped>(L, inv, B);
}

/**
 * @brief Solves AX = B for a symmetric (Hermitian) A that need not be definite, by pivoted LDLᴴ.
 *
 * For the symmetric matrices `cholesky_solve()` refuses: saddle-point and KKT systems
 * @f$ \begin{bmatrix} H & A^\top \\ A & -E \end{bmatrix} @f$, and any other nonsingular
 * indefinite matrix. Only the lower triangle of A is read. Returns damp::nullopt when `ldlt()`
 * refuses A: singular to working precision, or a NaN or ±Inf entry.
 *
 * @note Prefer this over forming @f$ A^{-1} @f$ then multiplying.
 * @see ldlt(), solve()
 *
 * @param A Symmetric (Hermitian) nonsingular matrix
 * @param B Right-hand sides, one per column
 * @return X, or damp::nullopt when A is singular or not finite
 *
 * @par Algorithm
 * A is factored as P·A·Pᵀ = L·D·Lᴴ (`ldlt()`). Each column of B is permuted, swept through L, D
 * (a 2×2 block solved scaled by its off-diagonal), and Lᴴ, and permuted back.
 */
template<size_t N, size_t M, typename T>
constexpr damp::optional<Matrix<N, M, T>> ldlt_solve(const Matrix<N, N, T>& A, const Matrix<N, M, T>& B) {
    const auto f = ldlt(A);
    if (!f) {
        return damp::nullopt;
    }
    using Result = Matrix<N, M, T>;
    // D's 2×2 blocks, each scaled by its off-diagonal once for every column.
    damp::array<detail::LDLTBlock<T>, N> block{};
    for (size_t i = 0; i + 1 < N;) {
        if (f->e[i] != T{0}) {
            block[i] = detail::LDLTBlock<T>::of(f->d[i], f->d[i + 1], f->e[i]);
            i += 2;
        } else {
            i += 1;
        }
    }
    return detail::built_in_place<Result>([&](Result& X) {
        for (size_t col = 0; col < M; ++col) {
            damp::array<T, N> y{};
            for (size_t i = 0; i < N; ++i) { // L y = P b
                y[i] = B(f->perm[i], col);
                for (size_t j = 0; j < i; ++j) {
                    y[i] -= f->L(i, j) * y[j];
                }
            }
            for (size_t i = 0; i < N;) { // D z = y, block by block
                if (i + 1 < N && f->e[i] != T{0}) {
                    block[i].solve(y[i], y[i + 1]);
                    i += 2;
                } else {
                    y[i] = y[i] / f->d[i];
                    i += 1;
                }
            }
            for (size_t r = N; r-- > 0;) { // Lᴴ v = z, then x = Pᵀ v
                for (size_t j = r + 1; j < N; ++j) {
                    y[r] -= damp::conj(f->L(j, r)) * y[j];
                }
                X(f->perm[r], col) = y[r];
            }
        }
    });
}

namespace detail {

/**
 * @brief lu_solve() on the factors @p lu of A (lu_decomposition()): X with A X = B, B's rows
 *        permuted, then the two substitutions
 *
 * One factorization for several right-hand sides that are not at hand together, as each step of
 * damp::detail::dare_sda() solves with one matrix for two.
 *
 * The factors are lu_decomposition()'s, which accepted every pivot of U (finite, and above its
 * floor) and gave L a unit diagonal, so neither substitution tests its pivots again, and the result
 * always holds X. B is permuted through its storage, as the substitutions read theirs, and L Y = P B
 * is solved without dividing by L's diagonal: x / 1 is x, so Y is forward_solved()'s, bit for bit.
 * Y is a matrix of its own: solved in place in P B, the sweep vectorized otherwise at -O3
 * -ffast-math on x86-64-v3 and moved a design made at run time by an ulp or two.
 */
template<size_t N, size_t M, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<N, M, T>> lu_solved(
    const damp::tuple<Matrix<N, N, T>, Matrix<N, N, T>, damp::array<size_t, N>>& lu,
    const Matrix<N, M, T>&                                                       B
) {
    // damp::get, not a structured binding: that needs std::tuple_size, absent under ETL_NO_STL.
    const auto& L = damp::get<0>(lu);
    const auto& U = damp::get<1>(lu);
    const auto& piv = damp::get<2>(lu);

    Matrix<N, M, T> B_perm{detail::unfilled}; // P B: every entry written
    const T* const  bp = B.data();
    T* const        pp = B_perm.data();
    for (size_t r = 0; r < N; ++r) {
        const T* const row = bp + (piv[r] * M);
        for (size_t c = 0; c < M; ++c) {
            pp[(r * M) + c] = row[c];
        }
    }
    Matrix<N, M, T> Y{detail::unfilled}; // L Y = P B: every entry written before it is read
    const T* const  lp = L.data();
    T* const        yp = Y.data();
    for (size_t col = 0; col < M; ++col) {
        for (size_t i = 0; i < N; ++i) {
            const T* const lrow = lp + (i * N);
            T              sum = pp[(i * M) + col];
            for (size_t j = 0; j < i; ++j) {
                sum -= lrow[j] * yp[(j * M) + col];
            }
            yp[(i * M) + col] = sum;
        }
    }
    return detail::backward_solved(U.upper_triangle(), Y); // U X = Y
}

/**
 * @brief (zI − A)⁻¹ B for a real A at a complex point z, or nullopt where z is an eigenvalue of A to
 *        working precision; @p det, where given, is multiplied by det(zI − A), to a positive factor
 *
 * One point of a frequency response, which a design takes at hundreds of them: Gaussian elimination in
 * place, with lu_decomposition()'s pivoting and floors. An entry is measured by |Re| + |Im|, within
 * √2 of its magnitude and without a square root, and an exact zero below a pivot is skipped: a
 * companion form, a chain of delays, and blocks in series are mostly zeros. A and P are read through
 * their storage, as in forward_solved().
 */
template<size_t N, size_t M, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<N, M, damp::complex<T>>>
resolvent_solved(const Matrix<N, N, T>& A, const Matrix<N, M, damp::complex<T>>& B, damp::complex<T> z, damp::complex<T>* det = nullptr) {
    using Cplx = damp::complex<T>;
    constexpr T                        rel = static_cast<T>(N) * T{64} * eps<T>();
    damp::optional<Matrix<N, M, Cplx>> out{B};
    Matrix<N, N, Cplx>                 P{};   // zI − A, then its upper triangle
    Matrix<N, N, T>                    mag{}; // the size of the terms behind each entry of P
    const T* const                     a = A.data();
    Cplx* const                        p = P.data();
    T* const                           m = mag.data();
    Cplx* const                        x = out->data();
    const auto                         size = [](const Cplx& v) { return damp::abs(v.real()) + damp::abs(v.imag()); };
    T                                  total{0};
    for (size_t k = 0; k < N * N; ++k) {
        p[k] = (k % (N + 1) == 0) ? Cplx{z.real() - a[k], z.imag()} : Cplx{-a[k]};
        m[k] = size(p[k]);
        total += m[k];
    }
    if (!damp::isfinite(total)) {
        return damp::nullopt; // an entry of A or z that is not finite
    }
    for (size_t i = 0; i < N; ++i) {
        const T bound = T{16} * static_cast<T>(i + 1) * eps<T>();
        size_t  row = N;
        T       pivot{0};
        for (size_t r = i; r < N; ++r) {
            const T v = size(p[(r * N) + i]);
            if (v > pivot && v > bound * m[(r * N) + i]) {
                pivot = v;
                row = r;
            }
        }
        if (row == N || !damp::isfinite(pivot) || !(pivot > rel * m[(row * N) + i])) {
            return damp::nullopt;
        }
        Cplx* const pi = p + (i * N);
        if (row != i) {
            for (size_t c = i; c < N; ++c) {
                damp::swap(pi[c], p[(row * N) + c]);
                damp::swap(m[(i * N) + c], m[(row * N) + c]);
            }
            for (size_t c = 0; c < M; ++c) {
                damp::swap(x[(i * M) + c], x[(row * M) + c]);
            }
        }
        if (det != nullptr) {
            const Cplx d = *det * ((row != i) ? -pi[i] : pi[i]);
            *det = d / damp::max(damp::abs(d.real()), damp::abs(d.imag())); // no product of many small pivots
        }
        for (size_t j = i + 1; j < N; ++j) {
            Cplx* const pj = p + (j * N);
            const T     v = size(pj[i]);
            if (v == T{0} || (v > pivot && !(v > bound * m[(j * N) + i]))) {
                continue; // a zero, or an entry of rounding larger than the pivot, taken as one
            }
            const Cplx factor = pj[i] / pi[i];
            const T    growth = size(factor);
            for (size_t c = i + 1; c < N; ++c) {
                pj[c] -= factor * pi[c];
                m[(j * N) + c] += growth * size(pi[c]);
            }
            for (size_t c = 0; c < M; ++c) {
                x[(j * M) + c] -= factor * x[(i * M) + c];
            }
        }
    }
    for (size_t i = N; i-- > 0;) {
        for (size_t c = 0; c < M; ++c) {
            Cplx sum = x[(i * M) + c];
            for (size_t j = i + 1; j < N; ++j) {
                sum -= p[(i * N) + j] * x[(j * M) + c];
            }
            x[(i * M) + c] = sum / p[(i * N) + i];
        }
    }
    return out;
}

} // namespace detail

/**
 * @brief Solves AX = B for a square A by LU with partial pivoting.
 *
 * Takes any square A, symmetric or not. Returns damp::nullopt when `lu_decomposition()` refuses
 * A: singular to working precision, or a NaN or ±Inf entry.
 *
 * @note Prefer this over forming @f$ A^{-1} @f$ then multiplying.
 * @see lu_decomposition(), solve()
 *
 * @param A Square matrix
 * @param B Right-hand sides, one per column
 * @return X, or damp::nullopt when A is singular or not finite
 */
template<size_t N, size_t M, typename T>
constexpr damp::optional<Matrix<N, M, T>> lu_solve(const Matrix<N, N, T>& A, const Matrix<N, M, T>& B) {
    const auto lu = lu_decomposition(A);
    if (!lu) {
        return damp::nullopt;
    }
    return detail::lu_solved(*lu, B);
}

/**
 * @brief Solves AX = B for a square A, by Cholesky when A is symmetric (Hermitian) and by LU otherwise.
 *
 * The one call for a square system. Use it wherever a formula reads @f$ A^{-1} B @f$: it is
 * cheaper and more accurate than `inverse()` and a product. B holds one right-hand side per
 * column, a `ColVec` for one. Returns damp::nullopt when A is singular to working precision or
 * holds a NaN or ±Inf.
 *
 * @code
 * constexpr Matrix A{{2.0, 1.0}, {1.0, 3.0}};
 * constexpr ColVec b{3.0, 5.0};
 * constexpr auto   x = mat::solve(A, b); // optional: x = (0.8, 1.4)
 * static_assert(x.has_value());
 * @endcode
 *
 * @note Compare with MATLAB®'s mldivide(A, B) and linsolve(A, B).
 * @see cholesky_solve(), lu_solve()
 *
 * @param A Square matrix
 * @param B Right-hand sides, one per column
 * @return X, or damp::nullopt if both factorizations refuse A
 *
 * @par Algorithm
 * Cholesky reads only the lower triangle, so its backward error includes the asymmetry of A. The
 * Cholesky path is therefore taken only when each pair aᵢⱼ, conj(aⱼᵢ) agrees to 4·ε of its
 * scale (the tolerance of `is_symmetric_or_hermitian()` is N·64·ε, meant for validating inputs);
 * any other A goes to LU, which is backward stable. A symmetric A that Cholesky refuses falls back
 * to LU. An A symmetric only to N·64·ε (a product such as C·P·Cᵀ + R) that LU refuses falls back
 * to Cholesky, whose per-pivot floor 16·(i+1)·ε is up to 4N times looser than LU's N·64·ε; its
 * backward error is then bounded by that asymmetry.
 */
template<size_t N, size_t M, typename T>
constexpr damp::optional<Matrix<N, M, T>> solve(const Matrix<N, N, T>& A, const Matrix<N, M, T>& B) {
    if (detail::is_hermitian_within(A, scalar_type_t<T>{4} * eps<T>())) {
        auto Xopt = cholesky_solve(A, B);
        if (Xopt) {
            return Xopt;
        }
        return lu_solve(A, B);
    }
    auto Xopt = lu_solve(A, B);
    if (!Xopt && is_symmetric_or_hermitian(A)) {
        return cholesky_solve(A, B);
    }
    return Xopt;
}

/**
 * @brief Inverts a square matrix by solving AX = I.
 *
 * Solves @f$ A X = I @f$ as `solve()` does: Cholesky when A is symmetric positive definite, else
 * LU with partial pivoting. Prefer `solve()` (or `cholesky_solve()` and `lu_solve()`) wherever
 * the inverse is only a step to a product, @f$ A^{-1} b @f$ or @f$ A^{-1} B @f$: a solve is
 * cheaper and more accurate than forming the inverse and multiplying by it. Use this only when the
 * inverse matrix itself is the result.
 *
 * @param A Square matrix
 * @return A⁻¹, or damp::nullopt if both factorizations refuse A (A singular or not finite)
 * @note Compare with MATLAB®'s inv(A).
 * @see solve(), cholesky_solve(), lu_solve()
 */
template<size_t N, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<N, N, T>> inverse(const Matrix<N, N, T>& A) {
    return mat::solve(A, Matrix<N, N, T>::identity());
}

} // namespace mat

} // namespace damp
