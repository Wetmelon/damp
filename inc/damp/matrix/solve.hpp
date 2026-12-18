// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file solve.hpp
 * @brief Solves linear systems on the factorizations of decomposition.hpp: triangular substitution, Cholesky, LDLᵀ, and LU solves, and a solve() that picks one.
 *
 * @par Example
 * @code
 * constexpr Matrix K{{4.0, 1.0}, {1.0, 3.0}};
 * constexpr ColVec b{1.0, 2.0};
 * constexpr auto   x = mat::solve(K, b);          // optional: empty where K is singular
 * constexpr auto   xc = mat::cholesky_solve(K, b); // K symmetric positive definite: half the work
 * @endcode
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
 * @brief Forward substitution for Lx = b
 *
 * Assumes a nonsingular lower-triangular @f$ L @f$ (unit diagonal from LU, or
 * positive diagonal from Cholesky). Does not check pivots — use the
 * optional-returning solve(const LowerTriangle&) overload when the factor
 * may be singular. Call only after a successful factorization.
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
 * @brief Backward substitution for Lᴴx = b (Lᵀx = b for real T)
 *
 * Solves using the lower factor stored in @p L by walking the conjugate-transpose
 * pattern (@c conj(L(j,i)) for @c j > i), so it pairs with forward_substitute() to
 * solve LLᴴx = b on a Cholesky factor. Caller must ensure nonzero diagonal
 * (post-Cholesky).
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
template<bool Reciprocals, size_t N, size_t M, typename T, typename R>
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
            if constexpr (Reciprocals) {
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
            if constexpr (Reciprocals) {
                xp[(i * M) + col] = sum * inv[i];
            } else {
                xp[(i * M) + col] = sum / damp::conj(lp[(i * N) + i]);
            }
        }
    }
}

/** @brief X with L Lᴴ X = B: L Y = B swept into X, then Lᴴ X = Y in place, reading L(j, i) for Lᴴ(i, j), built in its optional. */
template<bool Reciprocals, size_t N, size_t M, typename T, typename R>
[[nodiscard]] constexpr damp::optional<Matrix<N, M, T>> cholesky_swept(const Matrix<N, N, T>& L, const damp::array<R, N>& inv, const Matrix<N, M, T>& B) {
    damp::optional<Matrix<N, M, T>> out{damp::in_place, unfilled};
    Matrix<N, M, T>&                X = *out;
    if (damp::is_constant_evaluated()) {
        cholesky_swept_stored<Reciprocals>(L, inv, B, X);
        return out;
    }
    for (size_t col = 0; col < M; ++col) { // L Y = B, Y into X
        for (size_t i = 0; i < N; ++i) {
            T sum = B(i, col);
            for (size_t j = 0; j < i; ++j) {
                sum -= L(i, j) * X(j, col);
            }
            if constexpr (Reciprocals) {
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
            if constexpr (Reciprocals) {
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
    if (!cholesky_lower<true>(A, L, inv)) {
        return damp::nullopt;
    }
    return cholesky_swept<true>(L, inv, B);
}

} // namespace detail

/**
 * @brief Solve lower-triangular system LX = B via forward substitution
 *
 * Requires nonsingular lower-triangular @p L. Returns damp::nullopt if any diagonal entry is
 * exactly zero or is not finite (tested on its bits, which -ffinite-math-only cannot fold away).
 * The result is built in its optional, with no zero-fill.
 *
 * Each entry is divided by its pivot, not multiplied by the pivot's reciprocal as
 * cholesky_solve() does: x·(1/d) rounds twice, and the back substitutions of an LU solve
 * compound it, as in expm()'s Padé solve in float, where it took sinh and cosh past the double
 * angle's error. A Cholesky factor's pivots are square roots, whose reciprocals the solve reads
 * N·M times on a tick.
 */
template<size_t N, size_t M, typename T>
constexpr damp::optional<Matrix<N, M, damp::remove_const_t<T>>>
solve(const LowerTriangle<N, T>& L, const Matrix<N, M, damp::remove_const_t<T>>& B) {
    if (!detail::usable_pivots<N>(L)) {
        return damp::nullopt;
    }
    return detail::forward_solved(L, B);
}

/**
 * @brief Solve upper-triangular system UX = B via backward substitution
 *
 * Returns damp::nullopt if any diagonal entry is exactly zero or is not finite (tested on its
 * bits, which -ffinite-math-only cannot fold away). The result is built in its optional, with no
 * zero-fill; each entry is divided by its pivot, as in solve() on a LowerTriangle.
 */
template<size_t N, size_t M, typename T>
constexpr damp::optional<Matrix<N, M, damp::remove_const_t<T>>>
solve(const UpperTriangle<N, T>& U, const Matrix<N, M, damp::remove_const_t<T>>& B) {
    if (!detail::usable_pivots<N>(U)) {
        return damp::nullopt;
    }
    return detail::backward_solved(U, B);
}

/**
 * @brief Solve AX = B via Cholesky (A = LLᴴ)
 *
 * @p A must be Hermitian positive definite. Returns damp::nullopt if Cholesky
 * fails (cholesky()'s test).
 *
 * L Y = B is swept into the result, then Lᴴ X = Y in place, reading L(j, i) for Lᴴ(i, j): one
 * N × M array, built in its optional, and no copy of L. Every pivot cholesky() accepts is
 * positive and finite, so neither sweep tests it again. Each entry is divided by its pivot; a
 * tick's gain multiplies by the pivots' reciprocals instead
 * (detail::cholesky_solve_by_reciprocals(), which says what that costs a design).
 *
 * @note Prefer this over forming @f$ A^{-1} @f$ then multiplying.
 * @see cholesky(), solve()
 */
template<size_t N, size_t M, typename T>
constexpr damp::optional<Matrix<N, M, T>> cholesky_solve(const Matrix<N, N, T>& A, const Matrix<N, M, T>& B) {
    Matrix<N, N, T>                  L{detail::unfilled}; // its strict upper triangle is neither written nor read
    damp::array<scalar_type_t<T>, N> inv{};
    if (!detail::cholesky_lower<false>(A, L, inv)) {
        return damp::nullopt;
    }
    return detail::cholesky_swept<false>(L, inv, B);
}

/**
 * @brief Solve AX = B via pivoted LDLᴴ (P·A·Pᵀ = L·D·Lᴴ, symmetric indefinite)
 *
 * For the symmetric matrices cholesky_solve() refuses: saddle-point / KKT systems
 * @f$ \begin{bmatrix} H & A^\top \\ A & -E \end{bmatrix} @f$ and any other nonsingular
 * indefinite matrix. Each column is permuted, swept through L, D (a 2×2 block solved scaled
 * by its off-diagonal) and Lᴴ, and permuted back. Returns damp::nullopt if ldlt() refuses A.
 *
 * @note Prefer this over forming @f$ A^{-1} @f$ then multiplying.
 * @see ldlt(), solve()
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

} // namespace detail

/**
 * @brief Solve AX = B via LU with partial pivoting
 *
 * Returns damp::nullopt if the factorization or a triangular solve fails.
 *
 * @note Prefer this over forming @f$ A^{-1} @f$ then multiplying.
 * @see lu_decomposition(), solve()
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
 * @brief Solve AX = B — Cholesky when Hermitian, else LU
 *
 * Primary entry for linear solves. Prefer this over inverse() when
 * the goal is @f$ A^{-1} B @f$ rather than the inverse matrix itself.
 *
 * Cholesky reads only the lower triangle, so its backward error includes the
 * asymmetry of A. The Cholesky path is therefore taken only when each pair
 * aᵢⱼ, conj(aⱼᵢ) agrees to 4·eps of its scale (the tolerance of
 * is_symmetric_or_hermitian() is N·64·eps, meant for validating inputs); any other
 * A goes to LU, which is backward stable. A Hermitian A that Cholesky refuses falls
 * back to LU. An A Hermitian only to N·64·eps (a product such as C·P·Cᵀ + R) that LU
 * refuses falls back to Cholesky, whose per-pivot floor 16·(i+1)·eps is up to 4N times
 * looser than LU's N·64·eps; its backward error is then bounded by that asymmetry.
 *
 * @return Solution X, or damp::nullopt if both factorizations refuse A
 * @note Compare with MATLAB®'s A \\ B.
 * @see cholesky_solve(), lu_solve()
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
 * @brief Inverse A⁻¹ of a square matrix, by mat::solve(A, I)
 *
 * Solves @f$ A X = I @f$: Cholesky when A is Hermitian positive definite, else LU with partial
 * pivoting, as solve() does. Prefer solve() (or cholesky_solve() and lu_solve()) wherever the
 * inverse is only a step to a product, @f$ A^{-1} b @f$ or @f$ A^{-1} B @f$: a solve is cheaper
 * and more accurate than forming the inverse and multiplying by it. Use this only when the
 * inverse matrix itself is the deliverable.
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
