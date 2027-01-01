// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/matrix/matrix.hpp"

/**
 * @file concat.hpp
 * @brief Assembles matrices from entries and blocks, the sizes deduced: diag, blkdiag, hcat, and vcat.
 *
 * Use these to write a weight, a noise covariance, or an augmented plant as you would on paper,
 * with no size spelled. `diag` puts entries on a diagonal, and `blkdiag` puts matrices on one.
 * `hcat` puts matrices side by side, and `vcat` stacks them. Each returns a `Matrix` whose size the
 * compiler adds up from its arguments, so a block of the wrong size does not compile. They work in
 * a `constexpr` design and at run time, and come with `control.hpp`, so firmware has them too.
 *
 * @par Example
 * @code
 * constexpr auto Q = diag(1.0, 10.0);           // 2×2 weights
 * constexpr auto W = blkdiag(Q, Matrix{{0.5}}); // 3×3, the sizes deduced
 *
 * // A plant with an integrator on its output: [A 0; −C 0]
 * constexpr Matrix A{{0.0, 1.0}, {-2.0, -3.0}};
 * constexpr Matrix C{{1.0, 0.0}};
 * constexpr auto   Aa = vcat(hcat(A, Matrix<2, 1>{}), hcat(-C, Matrix<1, 1>{})); // 3×3
 * @endcode
 *
 * An argument is a `Matrix`, a vector, or a view, all of one scalar: a float block and a double
 * one do not compile, as for the operators. `kron(A, B)` places a copy of B scaled by each entry of
 * A, the Kronecker product. The entry-wise product of two matrices is `hadamard(A, B)`, and
 * `mat::transform` applies a function to each entry of one.
 */


#include "damp/backend.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/core.hpp"
#include "damp/matrix/matrix_traits.hpp"

namespace damp {
namespace detail {

template<typename T>
concept diag_scalar = is_matrix_element_v<T> || damp::is_integral_v<T>;

template<typename Common>
using diag_scalar_t = damp::conditional_t<is_matrix_element_v<Common>, Common, double>;

/** @brief Whether the entry type @p A mixes with each of @p Ts without rounding: an integer, or of the same precision as each that is not one. */
template<typename A, typename... Ts>
inline constexpr bool diag_agrees_with = damp::is_integral_v<A> || ((damp::is_integral_v<Ts> || SamePrecision<A, Ts>) && ...);

/** @brief Whether diag's entries are of one precision: integers, and floating-point entries that SamePrecision lets mix. */
template<typename... Ts>
concept diag_one_precision = (diag_agrees_with<Ts, Ts...> && ...);

/** @brief The scalar of a concatenation of blocks of one precision: theirs, or its complex where a real block joins a complex one. */
template<typename T0, typename... Ts>
struct concat_scalar {
    using type = damp::remove_cv_t<T0>; ///< The scalar
};

/** @brief concat_scalar of three or more, folded from the left. */
template<typename T0, typename T1, typename... Ts>
struct concat_scalar<T0, T1, Ts...> : concat_scalar<common_element_t<T0, T1>, Ts...> {};

/** @brief concat_scalar's type. */
template<typename... Ts>
using concat_scalar_t = concat_scalar<Ts...>::type;

template<size_t R, size_t C, typename T, MatrixLike M>
constexpr void copy_block(Matrix<R, C, T>& dest, size_t r0, size_t c0, const M& src) {
    for (size_t i = 0; i < M::rows(); ++i) {
        for (size_t j = 0; j < M::cols(); ++j) {
            dest(r0 + i, c0 + j) = static_cast<T>(src(i, j));
        }
    }
}

} // namespace detail

/**
 * @brief Builds a square diagonal matrix from its diagonal entries, `diag(10.0, 0.1, 100.0)`.
 * @ingroup linear_algebra
 *
 * The size is the number of arguments. Integer arguments give a double matrix, so
 * `diag(10, 1, 100)` is a valid Q, and beside a float they give a float one. A float and a double
 * do not mix: write both in one precision.
 *
 * @note Compare with MATLAB®'s diag([a b …]).
 */
template<detail::diag_scalar... Ts>
    requires(sizeof...(Ts) >= 1 && detail::diag_one_precision<Ts...>)
[[nodiscard]] constexpr auto diag(Ts... xs) noexcept {
    using T = detail::diag_scalar_t<damp::common_type_t<Ts...>>;
    constexpr size_t N = sizeof...(Ts);
    Matrix<N, N, T>  result{};
    const T          vals[N] = {static_cast<T>(xs)...};
    T* const         entry = result.data(); // not result(i, i): Matrix's rows_elements() says why
    for (size_t i = 0; i < N; ++i) {
        entry[(i * N) + i] = vals[i];
    }
    return result;
}

/**
 * @brief Builds a square diagonal matrix from a `damp::array` of its diagonal entries.
 * @ingroup linear_algebra
 *
 * @note Compare with MATLAB®'s diag(v).
 */
template<size_t N, typename T>
    requires is_matrix_element_v<T>
constexpr Matrix<N, N, T> diag(const damp::array<T, N>& d) noexcept {
    return Matrix<N, N, T>::diagonal(d);
}

/**
 * @brief Builds a square diagonal matrix from a column vector of two or more entries.
 * @ingroup linear_algebra
 *
 * A vector of one entry is a 1×1 matrix, which is square, so `diag` of it returns its diagonal:
 * the same one entry.
 *
 * @note Compare with MATLAB®'s diag(v).
 */
template<MatrixLike M>
    requires(M::cols() == 1 && M::rows() != 1)
[[nodiscard]] constexpr auto diag(const M& v) noexcept {
    using T = M::value_type;
    constexpr size_t N = M::rows();
    Matrix<N, N, T>  result{};
    for (size_t i = 0; i < N; ++i) {
        result(i, i) = v(i, 0);
    }
    return result;
}

/**
 * @brief Builds a square diagonal matrix from a row vector of two or more entries.
 * @ingroup linear_algebra
 *
 * @note Compare with MATLAB®'s diag(v).
 */
template<MatrixLike M>
    requires(M::rows() == 1 && M::cols() != 1)
[[nodiscard]] constexpr auto diag(const M& v) noexcept {
    using T = M::value_type;
    constexpr size_t N = M::cols();
    Matrix<N, N, T>  result{};
    for (size_t i = 0; i < N; ++i) {
        result(i, i) = v(0, i);
    }
    return result;
}

/**
 * @brief Returns the diagonal of a square matrix as a column vector, a copy.
 * @ingroup linear_algebra
 *
 * `A.diagonal()` is the same entries as a view, which writes them in place.
 *
 * @note Compare with MATLAB®'s diag(A).
 */
template<MatrixLike M>
    requires(M::rows() == M::cols())
[[nodiscard]] constexpr auto diag(const M& A) noexcept {
    constexpr size_t                  N = M::rows();
    ColVec<N, typename M::value_type> result{};
    for (size_t i = 0; i < N; ++i) {
        result[i] = A(i, i);
    }
    return result;
}

/**
 * @brief Places matrices along a diagonal, zeros elsewhere: `blkdiag(Q, R)` is [Q 0; 0 R].
 * @ingroup linear_algebra
 *
 * The blocks need not be square: the result has as many rows as theirs add up to, and as many
 * columns. The blocks share one scalar, as the operators' operands do: a float block and a double
 * one do not compile, so convert one with `.as<U>()`. A real block beside a complex one of its
 * precision gives a complex result.
 *
 * @note Compare with MATLAB®'s blkdiag.
 */
template<MatrixLike M0, MatrixLike... Ms>
    requires((SamePrecision<typename M0::value_type, typename Ms::value_type>) && ...)
[[nodiscard]] constexpr auto blkdiag(const M0& m0, const Ms&... ms) noexcept {
    constexpr size_t R = (M0::rows() + ... + Ms::rows());
    constexpr size_t C = (M0::cols() + ... + Ms::cols());
    using T = detail::concat_scalar_t<typename M0::value_type, typename Ms::value_type...>;
    Matrix<R, C, T> result{};
    size_t          r0 = 0;
    size_t          c0 = 0;
    auto            put = [&](const auto& m) {
        detail::copy_block(result, r0, c0, m);
        r0 += m.rows();
        c0 += m.cols();
    };
    put(m0);
    (put(ms), ...);
    return result;
}

/**
 * @brief Places matrices with the same number of rows side by side: `hcat(A, B)` is [A B].
 * @ingroup linear_algebra
 *
 * The blocks share one scalar, as for `blkdiag`.
 *
 * @note Compare with MATLAB®'s horzcat, or [A B].
 */
template<MatrixLike M0, MatrixLike... Ms>
    requires(((Ms::rows() == M0::rows()) && ...) && (SamePrecision<typename M0::value_type, typename Ms::value_type> && ...))
[[nodiscard]] constexpr auto hcat(const M0& m0, const Ms&... ms) noexcept {
    constexpr size_t R = M0::rows();
    constexpr size_t C = (M0::cols() + ... + Ms::cols());
    using T = detail::concat_scalar_t<typename M0::value_type, typename Ms::value_type...>;
    Matrix<R, C, T> result{};
    size_t          c0 = 0;
    auto            put = [&](const auto& m) {
        detail::copy_block(result, 0, c0, m);
        c0 += m.cols();
    };
    put(m0);
    (put(ms), ...);
    return result;
}

/**
 * @brief Stacks matrices with the same number of columns, the first on top: `vcat(A, B)` is [A; B].
 * @ingroup linear_algebra
 *
 * The blocks share one scalar, as for `blkdiag`.
 *
 * @note Compare with MATLAB®'s vertcat, or [A; B].
 */
template<MatrixLike M0, MatrixLike... Ms>
    requires(((Ms::cols() == M0::cols()) && ...) && (SamePrecision<typename M0::value_type, typename Ms::value_type> && ...))
[[nodiscard]] constexpr auto vcat(const M0& m0, const Ms&... ms) noexcept {
    constexpr size_t R = (M0::rows() + ... + Ms::rows());
    constexpr size_t C = M0::cols();
    using T = detail::concat_scalar_t<typename M0::value_type, typename Ms::value_type...>;
    Matrix<R, C, T> result{};
    size_t          r0 = 0;
    auto            put = [&](const auto& m) {
        detail::copy_block(result, r0, 0, m);
        r0 += m.rows();
    };
    put(m0);
    (put(ms), ...);
    return result;
}

/**
 * @brief Returns the Kronecker product A ⊗ B: each entry of A times the whole of B, a block each.
 * @ingroup linear_algebra
 *
 * An m × n A and a p × q B give an mp × nq `Matrix` whose block (i, j) is @f$a_{ij} B@f$. It
 * assembles the matrices of a lifted model: `kron(Matrix<N, N>::identity(), A)` repeats A down the
 * diagonal, and `kron(A, Matrix<2, 2>::identity())` gives each entry of A to two axes. A and B share
 * one scalar, as the operators' operands do.
 *
 * @code
 * constexpr Matrix A{{1.0, 2.0}, {3.0, 4.0}};
 * constexpr auto   K = kron(A, Matrix<2, 2>::identity()); // 4×4: [1·I 2·I; 3·I 4·I]
 * @endcode
 *
 * @note Compare with MATLAB®'s kron(A, B).
 */
template<MatrixLike A, MatrixLike B>
    requires SamePrecision<typename A::value_type, typename B::value_type>
[[nodiscard]] constexpr auto kron(const A& a, const B& b) noexcept {
    using T = detail::concat_scalar_t<typename A::value_type, typename B::value_type>;
    constexpr size_t                        P = B::rows();
    constexpr size_t                        Q = B::cols();
    Matrix<A::rows() * P, A::cols() * Q, T> result{detail::unfilled}; // every entry written
    for (size_t i = 0; i < A::rows(); ++i) {
        for (size_t j = 0; j < A::cols(); ++j) {
            const T aij = static_cast<T>(a(i, j));
            for (size_t k = 0; k < P; ++k) {
                for (size_t l = 0; l < Q; ++l) {
                    result((i * P) + k, (j * Q) + l) = aij * static_cast<T>(b(k, l));
                }
            }
        }
    }
    return result;
}

} // namespace damp
