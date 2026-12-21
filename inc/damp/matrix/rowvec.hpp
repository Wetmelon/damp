// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/matrix/matrix.hpp"

/**
 * @file rowvec.hpp
 * @brief Row vector type
 */

#include "damp/backend.hpp"
#include "damp/matrix/core.hpp"
#include "damp/matrix/matrix_traits.hpp"

namespace damp {

/**
 * @brief Row vector specialization of Matrix<1, N, T>
 * @ingroup linear_algebra
 * @tparam N Vector dimension
 * @tparam T Element type
 */
template<size_t N, typename T = double>
struct RowVec : public detail::VectorEntries<Matrix<1, N, T>, T, damp::make_index_sequence<N>> {
    using Base = detail::VectorEntries<Matrix<1, N, T>, T, damp::make_index_sequence<N>>; ///< Its Matrix, with the constructor from every entry
    using Base::Base;
    /**
     * @brief Default constructor
     */
    constexpr RowVec() = default;

    /** @brief No zero-fill at run time. Not API: see detail::Unfilled. */
    constexpr explicit RowVec(const detail::Unfilled& tag) : Base(detail::Passthrough{}, tag) {}
    /**
     * @brief Copy constructor and assignment
     */
    constexpr RowVec(const RowVec&) = default;
    constexpr RowVec& operator=(const RowVec&) = default;

    /**
     * @brief Move constructor and assignment
     */
    constexpr RowVec(RowVec&&) = default;
    constexpr RowVec& operator=(RowVec&&) = default;
    /**
     * @brief Destructor
     */
    constexpr ~RowVec() = default;

    // RowVec<N>{a, b, …} is VectorEntries': exactly N entries.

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
     * @brief Element access operator
     * @param idx Vector index
     * @return Const reference to element
     */
    constexpr const T& operator[](size_t idx) const { return this->data_[idx]; }
    constexpr const T& operator()(size_t idx) const { return this->data_[idx]; }

    /**
     * @brief Element access operator
     * @param idx Vector index
     * @return Reference to element
     */
    constexpr T& operator[](size_t idx) { return this->data_[idx]; }
    constexpr T& operator()(size_t idx) { return this->data_[idx]; }

    /**
     * @brief Inner product of two row vectors
     *
     * For real vectors:    dot(u,v) = sum( u_i * v_i )
     * For complex vectors: dot(u,v) = sum( conj(u_i) * v_i )
     *
     * @param vec1 First vector (conjugated)
     * @param vec2 Second vector
     * @return Scalar inner product
     */
    [[nodiscard]] friend constexpr T dot(const RowVec<N, T>& vec1, const RowVec<N, T>& vec2) {
        T result = T{0};
        for (size_t i = 0; i < N; ++i) {
            result += damp::conj(vec1.data_[i]) * vec2.data_[i];
        }
        return result;
    }

    // Cross product for 3D vectors
    template<size_t D = N>
    /**
     * @brief 3D cross product with another 3D row vector
     * @param other The other 3D row vector
     * @return 3D cross product result
     */
    [[nodiscard]] constexpr RowVec<3, T> cross(const RowVec<3, T>& other) const
        requires(D == 3)
    {
        return RowVec<3, T>{
            this->data_[1] * other.data_[2] - this->data_[2] * other.data_[1],
            this->data_[2] * other.data_[0] - this->data_[0] * other.data_[2],
            this->data_[0] * other.data_[1] - this->data_[1] * other.data_[0],
        };
    }

    /**
     * @brief Normalized vector (unit length; Euclidean norm() is inherited), or the vector itself
     *        when its norm is zero: one square root and one reciprocal in the plain range
     *        (detail::normalized_vector)
     * @return Normalized vector
     */
    [[nodiscard]] constexpr RowVec normalized() const { return detail::normalized_vector(*this); }

    /**
     * @brief Contiguous subvector view (Eigen-style segment)
     *
     * Non-owning @c Block over @p Len elements starting at @p start. Equivalent
     * to @c block\<1, Len\>(0, start). Precondition: @c start + Len <= N.
     *
     * @tparam Len Segment length (compile-time)
     * @param start First index of the segment
     * @return Mutable block view of shape 1 × Len
     */
    template<size_t Len>
    [[nodiscard]] constexpr Block<1, Len, N, T> segment(size_t start) & {
        static_assert(Len <= N, "segment length exceeds vector dimension");
        return Block<1, Len, N, T>(this->data_.data(), start);
    }

    /**
     * @brief Contiguous subvector view (const; Eigen-style segment)
     *
     * @tparam Len Segment length (compile-time)
     * @param start First index of the segment
     * @return Const block view of shape 1 × Len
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

    template<MatrixLike M>
        requires ConvertsExactly<typename M::value_type, T>
    constexpr RowVec& operator-=(const M& other) {
        Matrix<1, N, T>::operator-=(other);
        return *this;
    }

    constexpr RowVec& operator+=(T scalar) {
        Matrix<1, N, T>::operator+=(scalar);
        return *this;
    }

    constexpr RowVec& operator-=(T scalar) {
        Matrix<1, N, T>::operator-=(scalar);
        return *this;
    }

    constexpr RowVec& operator*=(T scalar) {
        Matrix<1, N, T>::operator*=(scalar);
        return *this;
    }

    constexpr RowVec& operator/=(T scalar) {
        Matrix<1, N, T>::operator/=(scalar);
        return *this;
    }
};

// RowVec * Matrix of the same precision returns RowVec
template<size_t N, size_t Cols, typename T, typename U>
    requires SamePrecision<T, U>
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