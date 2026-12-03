// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/estimation/eskf.hpp"

/**
 * @file joseph.hpp
 * @brief The Joseph-form covariance update for a measurement matrix whose zeros and ones are known
 *        at compile time, shared by the filters that run on one
 */

#include "damp/backend.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/pattern_matrix.hpp"
#include "damp/matrix/solve.hpp"

namespace damp::detail {

/** @brief The columns any row of @p P reads, in order: pattern_read_columns as a list. */
template<const auto& P>
inline constexpr auto pattern_read_column_list = [] {
    using Pattern = damp::remove_cvref_t<decltype(P)>;
    struct Columns {
        size_t                               n{0};
        damp::array<size_t, Pattern::cols()> col{};
    };
    Columns out{};
    for (size_t c = 0; c < Pattern::cols(); ++c) {
        if (pattern_read_columns<P>[c]) {
            out.col[out.n] = c;
            ++out.n;
        }
    }
    return out;
}();

/** @brief Entry (@p i, @p l) of A P with A = I − K H: P(i, l) − Σₘ K(i, m) (H P)(m, l). */
template<size_t NX, size_t NY, typename T>
[[nodiscard]] constexpr T joseph_ap_entry(const Matrix<NX, NX, T>& P, const Matrix<NX, NY, T>& K, const Matrix<NY, NX, T>& HP, size_t i, size_t l) {
    T s = P(i, l);
    for (size_t m = 0; m < NY; ++m) {
        s -= K(i, m) * HP(m, l);
    }
    return s;
}

/** @brief Row @p i of A P past its diagonal, in the columns H reads (the @p I-th of them each): the only ones the result reads there. */
template<const auto& Pattern, size_t NX, size_t NY, typename T, size_t... I>
constexpr void joseph_ap_read_columns(
    const Matrix<NX, NX, T>& P,
    const Matrix<NX, NY, T>& K,
    const Matrix<NY, NX, T>& HP,
    T (&AP)[NX][NX],
    size_t i,
    damp::index_sequence<I...> /*read columns*/
) {
    constexpr auto& read = pattern_read_column_list<Pattern>;
    ((read.col[I] > i ? void(AP[i][read.col[I]] = joseph_ap_entry(P, K, HP, i, read.col[I])) : void()), ...);
}

/** @brief K = (S⁻¹ H P)ᵀ from S and H P by Cholesky on its pivots' reciprocals, into @p K: false if S is not positive definite, K then unchanged. */
template<size_t NX, size_t NY, typename T>
[[nodiscard]] constexpr bool joseph_gain(const Matrix<NY, NY, T>& S, const Matrix<NY, NX, T>& HP, Matrix<NX, NY, T>& K) {
    const auto K_opt = mat::detail::cholesky_solve_by_reciprocals(S, HP); // a gain applied once: no solve compounds the reciprocal's rounding
    if (!K_opt) {
        return false;
    }
    const auto& Kt = K_opt.value();
    for (size_t i = 0; i < NX; ++i) { // the transpose, in place: no temporary to copy
        for (size_t m = 0; m < NY; ++m) {
            K(i, m) = Kt(m, i);
        }
    }
    return true;
}

/** @brief d(m) = (K R)(i, m) − row m of H times row @p i of A P, for each reading @p M. */
template<const auto& Pattern, size_t NX, size_t NY, typename T, size_t... M>
constexpr void joseph_row_residual(
    const PatternMatrix<Pattern, T>& H,
    const Matrix<NX, NY, T>&         KR,
    const T (&ap_row)[NX],
    size_t i,
    T (&d)[NY],
    damp::index_sequence<M...> /*readings*/
) {
    ((d[M] = KR(i, M) - pattern_row_dot<M, 1>(H, ap_row)), ...);
}

/**
 * @brief P ← (I − K H) P (I − K H)ᵀ + K R Kᵀ with K = P Hᵀ S⁻¹ and S = H P Hᵀ + R, for an H whose
 *        zeros and ones are known at compile time
 *
 * The sum of two positive semidefinite terms, not the shorter P − K H P, which can lose symmetry and
 * positive definiteness to rounding. S is solved by Cholesky, multiplying by its pivots' reciprocals
 * (mat::detail::cholesky_solve_by_reciprocals). Only the entries of (I − K H) P that
 * the result reads are computed: its lower triangle, and past the diagonal the columns H reads. The
 * result is exactly symmetric.
 *
 * @param P Covariance, updated in place
 * @param H Measurement matrix on its pattern; its values may be constants or runtime values
 * @param R Covariance of the reading's noise
 * @param K The gain, every entry written on success (it may start unfilled)
 * @return false if S is not positive definite: P and K are unchanged
 *
 * @see "Optimal State Estimation" (Simon, 2006), §5.1, §7.6.2 (Joseph form)
 */
template<const auto& Pattern, size_t NX, size_t NY, typename T>
[[nodiscard]] constexpr bool joseph_update(Matrix<NX, NX, T>& P, const PatternMatrix<Pattern, T>& H, const Matrix<NY, NY, T>& R, Matrix<NX, NY, T>& K) {
    static_assert(PatternMatrix<Pattern, T>::NR == NY && PatternMatrix<Pattern, T>::NC == NX, "H is NY × NX.");
    const Matrix<NY, NX, T> HP = H * P;
    const Matrix<NY, NY, T> S = times_transpose(HP, H) + R;
    if (!joseph_gain(S, HP, K)) {
        return false;
    }

    const Matrix<NX, NY, T> KR = K * R;
    // A P with A = I − K H, row by row: its lower triangle, and past the diagonal only the columns H reads.
    T AP[NX][NX]; // written before it is read, only where the result reads it
    for (size_t i = 0; i < NX; ++i) {
        for (size_t l = 0; l <= i; ++l) {
            AP[i][l] = joseph_ap_entry(P, K, HP, i, l);
        }
        joseph_ap_read_columns<Pattern>(P, K, HP, AP, i, damp::make_index_sequence<pattern_read_column_list<Pattern>.n>{});
    }
    // P ← A P Aᵀ + K R Kᵀ, row by row: the part of each row that does not depend on the column once.
    for (size_t i = 0; i < NX; ++i) {
        T d[NY];
        joseph_row_residual(H, KR, AP[i], i, d, damp::make_index_sequence<NY>{});
        for (size_t j = 0; j <= i; ++j) {
            T s = AP[i][j];
            for (size_t m = 0; m < NY; ++m) {
                s += K(j, m) * d[m];
            }
            P(i, j) = s;
            P(j, i) = s;
        }
    }
    return true;
}

/**
 * @brief The Joseph-form update of joseph_update() above for a dense H: P ← (I − K H) P (I − K H)ᵀ +
 *        K R Kᵀ, H P formed once and S = H P Hᵀ + R taken from it
 *
 * The same sum of two positive semidefinite terms, row by row: (I − K H) P, then each row of the
 * result from it, so neither I − K H nor a triple product is formed. About 2.5·NX²·NY
 * multiply-adds against the NX³ of two quadratic forms on I − K H. The result is exactly symmetric.
 *
 * @param P Covariance, updated in place
 * @param H Measurement matrix
 * @param R Covariance of the reading's noise
 * @param K The gain, every entry written on success (it may start unfilled)
 * @return false if S is not positive definite: P and K are unchanged
 *
 * @see "Optimal State Estimation" (Simon, 2006), §5.1, §7.6.2 (Joseph form)
 */
template<size_t NX, size_t NY, typename T>
[[nodiscard]] constexpr bool joseph_update(Matrix<NX, NX, T>& P, const Matrix<NY, NX, T>& H, const Matrix<NY, NY, T>& R, Matrix<NX, NY, T>& K) {
    const Matrix<NY, NX, T> HP = H * P;
    Matrix<NY, NY, T>       S{detail::unfilled}; // H P Hᵀ + R from H P, exactly symmetric
    for (size_t i = 0; i < NY; ++i) {
        for (size_t j = 0; j <= i; ++j) {
            T s = R(i, j);
            for (size_t k = 0; k < NX; ++k) {
                s += HP(i, k) * H(j, k);
            }
            S(i, j) = s;
            S(j, i) = s;
        }
    }
    if (!joseph_gain(S, HP, K)) {
        return false;
    }
    const Matrix<NX, NY, T> KR = K * R;
    T                       AP[NX][NX]; // A P with A = I − K H, every entry written before it is read
    for (size_t i = 0; i < NX; ++i) {
        for (size_t l = 0; l < NX; ++l) {
            AP[i][l] = joseph_ap_entry(P, K, HP, i, l);
        }
    }
    for (size_t i = 0; i < NX; ++i) {
        T d[NY]; // (K R)(i, m) − row m of H times row i of A P
        for (size_t m = 0; m < NY; ++m) {
            T s = KR(i, m);
            for (size_t l = 0; l < NX; ++l) {
                s -= H(m, l) * AP[i][l];
            }
            d[m] = s;
        }
        for (size_t j = 0; j <= i; ++j) {
            T s = AP[i][j];
            for (size_t m = 0; m < NY; ++m) {
                s += K(j, m) * d[m];
            }
            P(i, j) = s;
            P(j, i) = s;
        }
    }
    return true;
}

} // namespace damp::detail
