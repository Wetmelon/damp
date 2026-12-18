// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/matrix/matrix.hpp"

/**
 * @file rowvec.hpp
 * @brief Holds a row vector, RowVec<N, T>. */

#include "damp/backend.hpp"
#include "damp/matrix/core.hpp"
#include "damp/matrix/matrix_traits.hpp"

namespace damp {

/**
 * @brief Holds a row of N entries on the stack: a 1×N Matrix indexed by one subscript.
 * @ingroup linear_algebra
 *
 * A literal gives every entry and deduces the size and the scalar: `RowVec{1.0, 2.0}` is a
 * `RowVec<2, double>`, and integers give double. The gain of a plant with one input,
 * @f$u = -K x@f$, is one. It is a 1×N `Matrix` and has every member of one, and a 1×N matrix of
 * the same scalar converts to it implicitly, so `RowVec r = x.transpose();` reads as written.
 *
 * @par Example
 * @code
 * RowVec k{2.0, 0.5, 0.1};
 * k[2] = 0.2;                         // or k(2)
 * const ColVec x{1.0, 0.0, -1.0};
 * const double u = -(k * x)(0, 0);    // a 1×1 product
 * k.segment<2>(0) = RowVec{1.0, 1.5}; // writes k(0) and k(1) in place
 * const RowVec r = x.transpose();     // a column's transpose, as a row
 * @endcode
 *
 * | Member | What it is |
 * | --- | --- |
 * | RowVec{a, b, …} | the vector of its entries, the size and the scalar deduced |
 * | x(i), x[i] | entry i, counted from 0; writable on a vector that is not const |
 * | x.size() | the number of entries, N |
 * | x.segment<L>(i), x.head<L>(), x.tail<L>() | views of L entries: from entry i, the first L, and the last L |
 * | dot(x, y), x.norm() | the inner product, x conjugated; the Euclidean length |
 * | x * A | a row times a matrix, a row |
 * | x.cross(y) | the cross product, for N = 3 |
 * | x.normalized() | x over its length, or x itself where the length is 0 |
 * | x.as<U>() | a copy in the scalar U |
 *
 * @tparam N Number of entries
 * @tparam T Scalar, double by default
 */
template<size_t N, typename T = double>
struct [[nodiscard]] RowVec : public detail::VectorEntries<Matrix<1, N, T>, T, damp::make_index_sequence<N>> {
    using Base = detail::VectorEntries<Matrix<1, N, T>, T, damp::make_index_sequence<N>>; ///< Its Matrix, with the constructor from every entry
    using Base::Base;
    /** @brief Makes a vector of zeros. */
    constexpr RowVec() = default;

    /** @brief No zero-fill at run time. Not API: see detail::Unfilled. */
    constexpr explicit RowVec(const detail::Unfilled& tag) : Base(detail::Passthrough{}, tag) {}
    /** @brief Copies every entry. */
    constexpr RowVec(const RowVec&) = default;
    constexpr RowVec& operator=(const RowVec&) = default;

    /** @brief Copies every entry, as the copy does. */
    constexpr RowVec(RowVec&&) = default;
    constexpr RowVec& operator=(RowVec&&) = default;
    /** @brief Ends the vector, which owns nothing but its entries. */
    constexpr ~RowVec() = default;

    // RowVec<N>{a, b, …} is VectorEntries': exactly N entries.

    /** @brief Makes a vector from a `damp::array` of its N entries, the size and the scalar deduced. */
    constexpr RowVec(const damp::array<T, N>& arr) : Base(detail::Passthrough{}, arr) {}

    /**
     * @brief Makes a vector from a C array of exactly N entries, implicitly.
     *
     * It takes `T[N]` and not a pointer, so a buffer of another length does not compile.
     */
    // Constrained as a function template so RowVec<0> never forms the zero-length array T[0].
    template<size_t M>
        requires(M == N && M > 0)
    constexpr RowVec(const T (&arr)[M]) : Base(detail::Passthrough{}, Matrix<1, N, T>::flat_elements_of(arr)) {}

    // Same-precision wrap of a 1×N matrix is a no-op (identical shape and
    // storage), so it is implicit. Cross-precision conversions stay explicit
    // below, matching the library's "no silent float↔double" rule (use .as\<U\>()).
    constexpr RowVec(const Matrix<1, N, T>& other) : Base(detail::Passthrough{}, other) {}

    // Same-precision 1×N view (block, row view, …) copies implicitly too; any
    // other element type converts explicitly.
    template<MatrixLike V>
        requires(V::rows() == 1 && V::cols() == N && !damp::is_base_of_v<Matrix<1, N, T>, V>)
    explicit(!damp::is_same_v<typename V::value_type, T>) constexpr RowVec(const V& view) : Base(detail::Passthrough{}, view) {}

    template<typename U>
    explicit constexpr RowVec(const RowVec<N, U>& other) : Base(detail::Passthrough{}, other) {}

    template<typename U>
    explicit constexpr RowVec(const Matrix<1, N, U>& other) : Base(detail::Passthrough{}, other) {}

    template<typename U>
        requires ConvertsExactly<U, T>
    constexpr RowVec& operator=(const Matrix<1, N, U>& other) {
        Matrix<1, N, T>::operator=(other);
        return *this;
    }

    // Bring base class operator() into scope (single-arg overload hides it otherwise)
    using Matrix<1, N, T>::operator();

    /**
     * @brief Returns entry `idx`.
     * @param idx The entry, from 0
     * @return A reference to the entry, read-only
     */
    constexpr const T& operator[](size_t idx) const { return this->data_[idx]; }
    /** @brief Returns entry @p idx, as operator[] does. */
    constexpr const T& operator()(size_t idx) const { return this->data_[idx]; }

    /**
     * @brief Returns entry `idx`, to read or write: `k[0] = 1.0;`.
     * @param idx The entry, from 0
     * @return A reference to the entry
     */
    constexpr T& operator[](size_t idx) { return this->data_[idx]; }
    /** @brief Returns entry @p idx, writable, as operator[] does. */
    constexpr T& operator()(size_t idx) { return this->data_[idx]; }

    /**
     * @brief Returns the inner product of two row vectors, the first conjugated.
     *
     * @f[ \langle u, v\rangle = \textstyle\sum_i \overline{u_i}\, v_i @f]
     *
     * On a real vector the conjugate is nothing, and it is the sum of @f$u_i v_i@f$.
     *
     * @param vec1 First vector, conjugated
     * @param vec2 Second vector
     * @return The inner product
     */
    [[nodiscard]] friend constexpr T dot(const RowVec<N, T>& vec1, const RowVec<N, T>& vec2) {
        T result = T{0};
        for (size_t i = 0; i < N; ++i) {
            result += damp::conj(vec1.data_[i]) * vec2.data_[i];
        }
        return result;
    }

    /**
     * @brief Returns the cross product of this 3-vector and `other`.
     * @param other The other 3-vector
     * @return This × other
     */
    constexpr RowVec<3, T> cross(const RowVec<3, T>& other) const
        requires(N == 3)
    {
        return RowVec<3, T>{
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
    constexpr RowVec normalized() const { return detail::normalized_vector(*this); }

    /** @brief Returns the number of entries, N. */
    [[nodiscard]] constexpr size_t size() const { return N; }

    /**
     * @brief Returns a view of the Len entries from `start`, which reads and writes them in place.
     *
     * The same view as `block<1, Len>(0, start)`. `start + Len` must be at most N. On a temporary
     * it returns a copy, since a view would dangle.
     *
     * @tparam Len Number of entries
     * @param start The first entry, from 0
     * @return A 1 × Len `Block` of this vector
     */
    template<size_t Len>
    [[nodiscard]] constexpr Block<1, Len, N, T> segment(size_t start) & {
        static_assert(Len <= N, "segment length exceeds vector dimension");
        return Block<1, Len, N, T>(this->data_.data(), start);
    }

    /**
     * @brief Returns a read-only view of the Len entries from `start`.
     *
     * @tparam Len Number of entries
     * @param start The first entry, from 0
     * @return A read-only 1 × Len `Block` of this vector
     */
    template<size_t Len>
    [[nodiscard]] constexpr Block<1, Len, N, const T> segment(size_t start) const& {
        static_assert(Len <= N, "segment length exceeds vector dimension");
        return Block<1, Len, N, const T>(this->data_.data(), start);
    }

    /** @brief Returns a copy of the Len entries, since a view of a temporary would dangle at the end of the full expression. */
    template<size_t Len>
    constexpr RowVec<Len, T> segment(size_t start) const&& {
        return RowVec<Len, T>{static_cast<const RowVec&>(*this).template segment<Len>(start)};
    }

    /** @brief Returns a view of the first Len entries, as `segment<Len>(0)` does. */
    template<size_t Len>
    [[nodiscard]] constexpr Block<1, Len, N, T> head() & {
        return segment<Len>(0);
    }

    /** @brief Returns a read-only view of the first Len entries. */
    template<size_t Len>
    [[nodiscard]] constexpr Block<1, Len, N, const T> head() const& {
        return segment<Len>(0);
    }

    /** @brief Returns a copy of the first Len entries, since a view of a temporary would dangle. */
    template<size_t Len>
    constexpr RowVec<Len, T> head() const&& {
        return static_cast<const RowVec&&>(*this).template segment<Len>(0);
    }

    /** @brief Returns a view of the last Len entries, as `segment<Len>(N - Len)` does. */
    template<size_t Len>
    [[nodiscard]] constexpr Block<1, Len, N, T> tail() & {
        static_assert(Len <= N, "tail length exceeds vector dimension");
        return segment<Len>(N - Len);
    }

    /** @brief Returns a read-only view of the last Len entries. */
    template<size_t Len>
    [[nodiscard]] constexpr Block<1, Len, N, const T> tail() const& {
        static_assert(Len <= N, "tail length exceeds vector dimension");
        return segment<Len>(N - Len);
    }

    /** @brief Returns a copy of the last Len entries, since a view of a temporary would dangle. */
    template<size_t Len>
    constexpr RowVec<Len, T> tail() const&& {
        static_assert(Len <= N, "tail length exceeds vector dimension");
        return static_cast<const RowVec&&>(*this).template segment<Len>(N - Len);
    }

    /** @brief Converts to the scalar U, a `RowVec<N, U>`: the one way to change precision. */
    template<typename U>
    constexpr RowVec<N, U> as() const {
        return RowVec<N, U>(*this);
    }

    // Type-preserving compound assignment (base returns Matrix&)
    /** @brief Adds a vector, a matrix, or a view of the same shape, in place. */
    template<MatrixLike M>
        requires ConvertsExactly<typename M::value_type, T>
    constexpr RowVec& operator+=(const M& other) {
        Matrix<1, N, T>::operator+=(other);
        return *this;
    }

    /** @brief Subtracts a vector, a matrix, or a view of the same shape, in place. */
    template<MatrixLike M>
        requires ConvertsExactly<typename M::value_type, T>
    constexpr RowVec& operator-=(const M& other) {
        Matrix<1, N, T>::operator-=(other);
        return *this;
    }

    /** @brief Adds `scalar` to every entry, in place. */
    constexpr RowVec& operator+=(T scalar) {
        Matrix<1, N, T>::operator+=(scalar);
        return *this;
    }

    /** @brief Subtracts `scalar` from every entry, in place. */
    constexpr RowVec& operator-=(T scalar) {
        Matrix<1, N, T>::operator-=(scalar);
        return *this;
    }

    /** @brief Multiplies every entry by `scalar`, in place. */
    constexpr RowVec& operator*=(T scalar) {
        Matrix<1, N, T>::operator*=(scalar);
        return *this;
    }

    /** @brief Divides every entry by `scalar`, in place. */
    constexpr RowVec& operator/=(T scalar) {
        Matrix<1, N, T>::operator/=(scalar);
        return *this;
    }
};

// RowVec * Matrix of the same precision returns RowVec
template<size_t N, size_t Cols, typename T, typename U>
    requires SamePrecision<T, U>
/** @brief Multiplies a row vector by a matrix, giving a row vector. */
[[nodiscard]] constexpr auto operator*(const RowVec<N, T>& vec, const Matrix<N, Cols, U>& mat) {
    using R = detail::common_element_t<T, U>;
    RowVec<Cols, R> result{detail::unfilled};
    for (size_t j = 0; j < Cols; ++j) {
        R sum{};
        for (size_t k = 0; k < N; ++k) {
            sum += static_cast<R>(vec[k]) * static_cast<R>(mat(k, j));
        }
        result[j] = sum;
    }
    return result;
}

// Deduce RowVec<N, T> from variadic constructor arguments, e.g. RowVec vec{1.0f, 2.0f, 3.0f};
// Integer literals deduce to double
template<typename T, typename... Args>
    requires(damp::is_integral_v<T> && (damp::is_integral_v<Args> && ...))
RowVec(T, Args...) -> RowVec<1 + sizeof...(Args), double>;

template<typename T, typename... Args>
    requires(!damp::is_integral_v<T> || !(damp::is_integral_v<Args> && ...))
RowVec(T, Args...) -> RowVec<1 + sizeof...(Args), T>;

template<typename U, size_t M>
RowVec(Matrix<1, M, U>) -> RowVec<M, U>;

template<typename T, size_t N>
RowVec(const damp::array<T, N>&) -> RowVec<N, T>;

template<typename T, size_t N>
RowVec(const T (&)[N]) -> RowVec<N, T>;

template<typename T>
using RowVec2 = RowVec<2, T>;

template<typename T>
using RowVec3 = RowVec<3, T>;

template<typename T>
using RowVec4 = RowVec<4, T>;

} // namespace damp