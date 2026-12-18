// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/matrix/matrix.hpp"

/**
 * @file colvec.hpp
 * @brief Holds a column vector, ColVec<N, T>. */

#include "damp/backend.hpp"
#include "damp/matrix/core.hpp"
#include "damp/matrix/matrix_traits.hpp"

namespace damp {

/**
 * @brief Holds a column of N entries on the stack: an N×1 Matrix indexed by one subscript.
 * @ingroup linear_algebra
 *
 * A literal gives every entry and deduces the size and the scalar: `ColVec{1.0, 2.0}` is a
 * `ColVec<2, double>`, and integers give double. A state, an input, and a reading are each one.
 * It is an N×1 `Matrix` and has every member of one, and an N×1 matrix of the same scalar
 * converts to it implicitly, so `ColVec x_next = A * x + B * u;` reads as written.
 *
 * @par Example
 * @code
 * ColVec x{1.0, 2.0, 3.0};
 * x[0] = 0.5;                          // or x(0)
 * x.segment<2>(1) = ColVec{4.0, 5.0};  // writes x(1) and x(2) in place
 * const auto   p = x.head<2>();        // a view of x(0) and x(1)
 * const double n = x.norm();           // the Euclidean length
 * const auto   u = x.normalized();
 * const auto   c = x.cross(ColVec{0.0, 0.0, 1.0});
 * @endcode
 *
 * | Member | What it is |
 * | --- | --- |
 * | ColVec{a, b, …} | the vector of its entries, the size and the scalar deduced |
 * | x(i), x[i] | entry i, counted from 0; writable on a vector that is not const |
 * | x.size() | the number of entries, N |
 * | x.segment<L>(i), x.head<L>(), x.tail<L>() | views of L entries: from entry i, the first L, and the last L |
 * | dot(x, y), x.norm() | the inner product, x conjugated; the Euclidean length |
 * | x.cross(y) | the cross product, for N = 3 |
 * | x.normalized() | x over its length, or x itself where the length is 0 |
 * | x.as<U>() | a copy in the scalar U |
 *
 * @tparam N Number of entries
 * @tparam T Scalar, double by default
 */
template<size_t N, typename T = double>
struct [[nodiscard]] ColVec : public detail::VectorEntries<Matrix<N, 1, T>, T, damp::make_index_sequence<N>> {
    using Base = detail::VectorEntries<Matrix<N, 1, T>, T, damp::make_index_sequence<N>>; ///< Its Matrix, with the constructor from every entry
    using Base::Base;
    /** @brief Makes a vector of zeros. */
    constexpr ColVec() = default;

    /** @brief No zero-fill at run time. Not API: see detail::Unfilled. */
    constexpr explicit ColVec(const detail::Unfilled& tag) : Base(detail::Passthrough{}, tag) {}
    /** @brief Copies every entry. */
    constexpr ColVec(const ColVec&) = default;
    constexpr ColVec& operator=(const ColVec&) = default;
    /** @brief Copies every entry, as the copy does. */
    constexpr ColVec(ColVec&&) = default;
    constexpr ColVec& operator=(ColVec&&) = default;

    /** @brief Ends the vector, which owns nothing but its entries. */
    constexpr ~ColVec() = default;

    // ColVec<N>{a, b, …} is VectorEntries': exactly N entries. A one-element vector reads its
    // scalar, implicitly, as Matrix<1, 1>'s: a SISO bound reads `.lower = -12.0`.

    // Constructor from damp::array<T, N> - enables CTAD
    constexpr ColVec(const damp::array<T, N>& arr) : Base(detail::Passthrough{}, arr) {}

    /**
     * @brief Makes a vector from a C array of exactly N entries, implicitly.
     *
     * It takes `T[N]` and not a pointer, so a buffer of another length does not compile. Implicit,
     * so a `float abc[3]` passes where a `ColVec<3, float>` is expected.
     */
    // C-array wrap. Constrained as a function template so ColVec<0> never forms
    // the ill-formed zero-length array type T[0] (ISO C++ / -Wpedantic).
    template<size_t M>
        requires(M == N && M > 0)
    constexpr ColVec(const T (&arr)[M]) : Base(detail::Passthrough{}, Matrix<N, 1, T>::flat_elements_of(arr)) {}

    // Same-precision wrap of an N×1 matrix is a no-op (identical shape and
    // storage), so it is implicit — matrix expressions like A*x + B*u flow back
    // into a ColVec naturally. Cross-precision conversions stay explicit below,
    // matching the library's "no silent float↔double" rule (use .as\<U\>()).
    constexpr ColVec(const Matrix<N, 1, T>& other) : Base(detail::Passthrough{}, other) {}

    // Same-precision N×1 view (block, column view, …) copies implicitly too, so
    // `ColVec<3> p = x.block<3, 1>(0, 0);` reads like the matrix expression; any
    // other element type converts explicitly.
    template<MatrixLike V>
        requires(V::rows() == N && V::cols() == 1 && !damp::is_base_of_v<Matrix<N, 1, T>, V>)
    explicit(!damp::is_same_v<typename V::value_type, T>) constexpr ColVec(const V& view) : Base(detail::Passthrough{}, view) {}

    template<typename U>
    explicit constexpr ColVec(const ColVec<N, U>& other) : Base(detail::Passthrough{}, other) {}

    template<typename U>
    explicit constexpr ColVec(const Matrix<N, 1, U>& other) : Base(detail::Passthrough{}, other) {}

    template<typename U>
        requires ConvertsExactly<U, T>
    constexpr ColVec& operator=(const Matrix<N, 1, U>& other) {
        Matrix<N, 1, T>::operator=(other);
        return *this;
    }

    // Bring base class operator() into scope (single-arg overload hides it otherwise)
    using Matrix<N, 1, T>::operator();

    /**
     * @brief Returns entry `idx`.
     * @param idx The entry, from 0
     * @return A reference to the entry, read-only
     */
    constexpr const T& operator[](size_t idx) const { return this->data_[idx]; }
    /** @brief Returns entry @p idx, as operator[] does. */
    constexpr const T& operator()(size_t idx) const { return this->data_[idx]; }

    /**
     * @brief Returns entry `idx`, to read or write: `x[0] = 1.0;`.
     * @param idx The entry, from 0
     * @return A reference to the entry
     */
    constexpr T& operator[](size_t idx) { return this->data_[idx]; }
    /** @brief Returns entry @p idx, writable, as operator[] does. */
    constexpr T& operator()(size_t idx) { return this->data_[idx]; }

    /**
     * @brief Returns the inner product of two column vectors, the first conjugated.
     *
     * @f[ \langle u, v\rangle = \textstyle\sum_i \overline{u_i}\, v_i @f]
     *
     * It is conjugate-linear in the first argument; on a real vector the conjugate is nothing, and
     * it is the sum of @f$u_i v_i@f$.
     *
     * @param vec1 First vector, conjugated
     * @param vec2 Second vector
     * @return The inner product
     */
    [[nodiscard]] friend constexpr T dot(const ColVec<N, T>& vec1, const ColVec<N, T>& vec2) {
        T result = T{0};
        for (size_t i = 0; i < N; ++i) {
            result += damp::conj(vec1.data_[i]) * vec2.data_[i];
        }
        return result;
    }

    // Cross product for 3D vectors
    template<size_t D = N>
    /**
     * @brief Returns the cross product of this 3-vector and `other`.
     * @param other The other 3-vector
     * @return This × other
     */
    constexpr ColVec<3, T> cross(const ColVec<3, T>& other) const
        requires(D == 3)
    {
        return ColVec<3, T>{
            this->data_[1] * other.data_[2] - this->data_[2] * other.data_[1],
            this->data_[2] * other.data_[0] - this->data_[0] * other.data_[2],
            this->data_[0] * other.data_[1] - this->data_[1] * other.data_[0],
        };
    }

    /**
     * @brief Returns the vector scaled to length 1, or the vector itself where its length is 0.
     *
     * It costs one square root and one reciprocal where the sum of squares is in range, and no
     * square overflows or underflows elsewhere. `norm()` is the length.
     *
     * @return The unit vector along this one
     */
    constexpr ColVec normalized() const { return detail::normalized_vector(*this); }

    /** @brief Returns the number of entries, N. */
    [[nodiscard]] constexpr size_t size() const { return N; }

    /**
     * @brief Returns a view of the Len entries from `start`, which reads and writes them in place.
     *
     * The same view as `block<Len, 1>(start, 0)`. `start + Len` must be at most N. On a temporary
     * it returns a copy, since a view would dangle.
     *
     * @tparam Len Number of entries
     * @param start The first entry, from 0
     * @return A Len × 1 `Block` of this vector
     */
    template<size_t Len>
    [[nodiscard]] constexpr Block<Len, 1, 1, T> segment(size_t start) & {
        static_assert(Len <= N, "segment length exceeds vector dimension");
        return Block<Len, 1, 1, T>(this->data_.data(), start);
    }

    /**
     * @brief Returns a read-only view of the Len entries from `start`.
     *
     * @tparam Len Number of entries
     * @param start The first entry, from 0
     * @return A read-only Len × 1 `Block` of this vector
     */
    template<size_t Len>
    [[nodiscard]] constexpr Block<Len, 1, 1, const T> segment(size_t start) const& {
        static_assert(Len <= N, "segment length exceeds vector dimension");
        return Block<Len, 1, 1, const T>(this->data_.data(), start);
    }

    /** @brief Returns a copy of the Len entries, since a view of a temporary would dangle at the end of the full expression. */
    template<size_t Len>
    constexpr ColVec<Len, T> segment(size_t start) const&& {
        return ColVec<Len, T>{static_cast<const ColVec&>(*this).template segment<Len>(start)};
    }

    /** @brief Converts to the scalar U, a `ColVec<N, U>`: the one way to change precision. */
    template<typename U>
    constexpr ColVec<N, U> as() const {
        return ColVec<N, U>(*this);
    }

    // Type-preserving compound assignment (base returns Matrix&)
    /** @brief Adds a vector, a matrix, or a view of the same shape, in place. */
    template<MatrixLike M>
        requires ConvertsExactly<typename M::value_type, T>
    constexpr ColVec& operator+=(const M& other) {
        Matrix<N, 1, T>::operator+=(other);
        return *this;
    }

    /** @brief Subtracts a vector, a matrix, or a view of the same shape, in place. */
    template<MatrixLike M>
        requires ConvertsExactly<typename M::value_type, T>
    constexpr ColVec& operator-=(const M& other) {
        Matrix<N, 1, T>::operator-=(other);
        return *this;
    }

    /** @brief Adds `scalar` to every entry, in place. */
    constexpr ColVec& operator+=(T scalar) {
        Matrix<N, 1, T>::operator+=(scalar);
        return *this;
    }

    /** @brief Subtracts `scalar` from every entry, in place. */
    constexpr ColVec& operator-=(T scalar) {
        Matrix<N, 1, T>::operator-=(scalar);
        return *this;
    }

    /** @brief Multiplies every entry by `scalar`, in place. */
    constexpr ColVec& operator*=(T scalar) {
        Matrix<N, 1, T>::operator*=(scalar);
        return *this;
    }

    /** @brief Divides every entry by `scalar`, in place. */
    constexpr ColVec& operator/=(T scalar) {
        Matrix<N, 1, T>::operator/=(scalar);
        return *this;
    }
};

/**
 * @brief Multiplies a column vector by a matrix of the same precision, giving a column vector.
 */
template<size_t Rows, size_t Cols, typename T, typename U>
    requires SamePrecision<T, U>
[[nodiscard]] constexpr auto operator*(const Matrix<Rows, Cols, T>& mat, const ColVec<Cols, U>& vec) {
    using R = detail::common_element_t<T, U>;
    ColVec<Rows, R> result{detail::unfilled};
    for (size_t i = 0; i < Rows; ++i) {
        R sum{};
        for (size_t k = 0; k < Cols; ++k) {
            sum += static_cast<R>(mat(i, k)) * static_cast<R>(vec[k]);
        }
        result[i] = sum;
    }
    return result;
}

// Deduce ColVec<N, T> from variadic constructor arguments, e.g. ColVec vec{1.0f, 2.0f, 3.0f};
// Integer literals deduce to double
template<typename T, typename... Args>
    requires(damp::is_integral_v<T> && (damp::is_integral_v<Args> && ...))
ColVec(T, Args...) -> ColVec<1 + sizeof...(Args), double>;

template<typename T, typename... Args>
    requires(!damp::is_integral_v<T> || !(damp::is_integral_v<Args> && ...))
ColVec(T, Args...) -> ColVec<1 + sizeof...(Args), T>;

template<typename U, size_t M>
ColVec(Matrix<M, 1, U>) -> ColVec<M, U>;

template<typename T, size_t N>
ColVec(const damp::array<T, N>&) -> ColVec<N, T>;

template<typename T, size_t N>
ColVec(const T (&)[N]) -> ColVec<N, T>;

// Common aliases
template<typename T>
using Vec2 = ColVec<2, T>;

template<typename T>
using Vec3 = ColVec<3, T>;

template<typename T>
using Vec4 = ColVec<4, T>;

} // namespace damp