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
 * An argument is a `Matrix`, a vector, or a view; give them one scalar. There is no entry-wise
 * product of two matrices and no Kronecker product yet: `mat::transform` covers a function of one
 * matrix's entries.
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
 * `diag(10, 1, 100)` is a valid Q.
 *
 * @note Compare with MATLAB®'s diag([a b …]).
 */
template<detail::diag_scalar... Ts>
    requires(sizeof...(Ts) >= 1)
[[nodiscard]] constexpr auto diag(Ts... xs) noexcept {
    using T = detail::diag_scalar_t<damp::common_type_t<Ts...>>;
    constexpr size_t N = sizeof...(Ts);
    Matrix<N, N, T>  result{};
    const T          vals[N] = {static_cast<T>(xs)...};
    for (size_t i = 0; i < N; ++i) {
        result(i, i) = vals[i];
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
 * columns.
 *
 * @note Compare with MATLAB®'s blkdiag.
 */
template<MatrixLike... Ms>
    requires(sizeof...(Ms) >= 1)
[[nodiscard]] constexpr auto blkdiag(const Ms&... ms) noexcept {
    constexpr size_t R = (Ms::rows() + ...);
    constexpr size_t C = (Ms::cols() + ...);
    using T = damp::common_type_t<typename Ms::value_type...>;
    Matrix<R, C, T> result{};
    size_t          r0 = 0;
    size_t          c0 = 0;
    auto            put = [&](const auto& m) {
        detail::copy_block(result, r0, c0, m);
        r0 += m.rows();
        c0 += m.cols();
    };
    (put(ms), ...);
    return result;
}

/**
 * @brief Places matrices with the same number of rows side by side: `hcat(A, B)` is [A B].
 * @ingroup linear_algebra
 *
 * @note Compare with MATLAB®'s horzcat, or [A B].
 */
template<MatrixLike M0, MatrixLike... Ms>
    requires((Ms::rows() == M0::rows()) && ...)
[[nodiscard]] constexpr auto hcat(const M0& m0, const Ms&... ms) noexcept {
    constexpr size_t R = M0::rows();
    constexpr size_t C = (M0::cols() + ... + Ms::cols());
    using T = damp::common_type_t<typename M0::value_type, typename Ms::value_type...>;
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
 * @note Compare with MATLAB®'s vertcat, or [A; B].
 */
template<MatrixLike M0, MatrixLike... Ms>
    requires((Ms::cols() == M0::cols()) && ...)
[[nodiscard]] constexpr auto vcat(const M0& m0, const Ms&... ms) noexcept {
    constexpr size_t R = (M0::rows() + ... + Ms::rows());
    constexpr size_t C = M0::cols();
    using T = damp::common_type_t<typename M0::value_type, typename Ms::value_type...>;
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

} // namespace damp
