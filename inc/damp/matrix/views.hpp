// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/matrix/matrix.hpp"

/**
 * @file views.hpp
 * @brief Views a matrix as its transpose, its diagonal, or a triangle, without a copy.
 *
 * The transpose view writes through: `A.t() = B` writes the transpose of B into A. The diagonal
 * takes a column, `P.diagonal() = ColVec{1.0, 2.0, 3.0}`, and `to_vector()` copies it out. The
 * triangles are read-only, and exist for `mat::solve(L, B)` and `mat::solve(U, B)`, which solve a
 * triangular system by substitution, as a Cholesky or an LU factor gives one (Factorizations and
 * linear solves):
 *
 * @code
 * constexpr Matrix L{{2.0, 0.0}, {1.0, 3.0}};
 * const auto       x = mat::solve(L.lower_triangle(), ColVec{2.0, 4.0}); // an optional: empty on a zero pivot
 * @endcode
 */

#include "damp/backend.hpp"
#include "damp/matrix/core.hpp"
#include "damp/matrix/matrix_traits.hpp"

namespace damp {

/**
 * @brief Reads and writes the diagonal of a square matrix in place, made by `A.diagonal()`.
 * @ingroup linear_algebra
 *
 * `d(i)` is entry (i, i). Assign a column of N entries to set the whole diagonal,
 * `P.diagonal() = ColVec{1.0, 2.0, 3.0}`, and copy it out with `to_vector()`. As a matrix it
 * reads as the diagonal matrix, 0 off the diagonal. It must not outlive its matrix.
 *
 * @tparam N Size of the square matrix
 * @tparam T Scalar, `const` for a read-only view
 */
template<size_t N, typename T>
struct Diagonal {
private:
    using Parent = damp::conditional_t<damp::is_const_v<T>, const Matrix<N, N, damp::remove_const_t<T>>, Matrix<N, N, damp::remove_const_t<T>>>; ///< const T: a read-only view
    Parent*               mat_ptr{};
    static constexpr bool is_const = damp::is_const_v<T>;

public:
    using value_type = damp::remove_const_t<T>;

    constexpr explicit Diagonal(Parent& mat) : mat_ptr(&mat) {}

    constexpr Diagonal(const Diagonal&) = default;
    constexpr Diagonal(Diagonal&&) noexcept = default;
    constexpr ~Diagonal() = default;

    /** @brief Copies the other diagonal's elements into this one (writes through; never rebinds). */
    constexpr Diagonal& operator=(const Diagonal& other) {
        static_assert(!is_const, "a const view is read-only");
        if (this == &other) {
            return *this;
        }
        for (size_t i = 0; i < N; ++i) {
            (*this)(i) = other(i);
        }
        return *this;
    }

    /** @brief Writes through, as the copy assignment does. */
    constexpr Diagonal& operator=(Diagonal&& other) noexcept {
        *this = static_cast<const Diagonal&>(other);
        return *this;
    }

    /** @brief Returns the number of rows, N. */
    [[nodiscard]] static constexpr size_t rows() { return N; }
    /** @brief Returns the number of columns, N. */
    [[nodiscard]] static constexpr size_t cols() { return N; }

    /** @brief Returns diagonal entry i, the matrix's (i, i), to read or write. */
    [[nodiscard]] constexpr auto& operator()(size_t i) {
        return mat_ptr->data()[(i * N) + i];
    }

    /** @brief Returns diagonal entry i, the matrix's (i, i). */
    [[nodiscard]] constexpr const value_type& operator()(size_t i) const {
        return mat_ptr->data()[(i * N) + i];
    }

    /** @brief Not API: entry (r, c) of the diagonal matrix, 0 off the diagonal, so the view reads as a matrix. */
    [[nodiscard]] constexpr value_type operator()(size_t r, size_t c) const {
        if (r == c) {
            return static_cast<value_type>(mat_ptr->data()[(r * N) + r]);
        }
        return value_type{};
    }

    [[nodiscard]] constexpr const value_type* storage_first() const { return mat_ptr->data(); }
    [[nodiscard]] constexpr const value_type* storage_last() const {
        if constexpr (N == 0) {
            return mat_ptr->data();
        }
        return mat_ptr->data() + ((N * N) - 1);
    }
    /** @brief Returns the number of diagonal entries, N. */
    [[nodiscard]] static constexpr size_t size() { return N; }
    /** @brief Copies the diagonal into a `ColVec` of its own. */
    constexpr ColVec<N, damp::remove_const_t<T>> to_vector() const {
        ColVec<N, damp::remove_const_t<T>> result;
        for (size_t i = 0; i < N; ++i) {
            result(i) = (*this)(i);
        }
        return result;
    }

    // Assignment from any MatrixLike with cols()==1 (column vector shape)
    template<MatrixLike M>
        requires(M::rows() == N && M::cols() == 1 && ConvertsExactly<typename M::value_type, damp::remove_const_t<T>>)
    constexpr Diagonal& operator=(const M& vec) {
        for (size_t i = 0; i < N; ++i) {
            (*this)(i) = static_cast<damp::remove_const_t<T>>(vec(i, 0));
        }
        return *this;
    }
};

/**
 * @brief Reads the upper triangle of a square matrix in place, made by `A.upper_triangle()`, for `mat::solve(U, B)`.
 * @ingroup linear_algebra
 *
 * `u(i, j)` is the matrix's entry on and above the diagonal, and 0 below it. It is read-only:
 * `mat::solve(U, B)` on it solves @f$U X = B@f$ by back substitution, with no copy and no
 * factorization. It must not outlive its matrix.
 *
 * @tparam N Size of the square matrix
 * @tparam T Scalar
 */
template<size_t N, typename T>
struct UpperTriangle {
private:
    const Matrix<N, N, damp::remove_const_t<T>>* mat_ptr{};

public:
    using value_type = damp::remove_const_t<T>;

    constexpr explicit UpperTriangle(const Matrix<N, N, damp::remove_const_t<T>>& mat) : mat_ptr(&mat) {}

    constexpr UpperTriangle(const UpperTriangle&) = default;
    constexpr UpperTriangle(UpperTriangle&&) noexcept = default;
    UpperTriangle& operator=(const UpperTriangle&) = delete; ///< Read-only view: neither rebinds nor writes through
    UpperTriangle& operator=(UpperTriangle&&) = delete;      ///< Read-only view: neither rebinds nor writes through
    constexpr ~UpperTriangle() = default;

    /** @brief Returns entry (r, c) on or above the diagonal, and 0 below it. */
    [[nodiscard]] constexpr value_type operator()(size_t r, size_t c) const {
        return r <= c ? mat_ptr->data()[(r * N) + c] : value_type{0};
    }

    /** @brief Returns the number of rows, N. */
    [[nodiscard]] static constexpr size_t rows() { return N; }
    /** @brief Returns the number of columns, N. */
    [[nodiscard]] static constexpr size_t cols() { return N; }

    [[nodiscard]] constexpr const value_type* storage_first() const { return mat_ptr->data(); }
    [[nodiscard]] constexpr const value_type* storage_last() const {
        if constexpr (N == 0) {
            return mat_ptr->data();
        }
        return mat_ptr->data() + ((N * N) - 1);
    }
};

/**
 * @brief Reads the lower triangle of a square matrix in place, made by `A.lower_triangle()`, for `mat::solve(L, B)`.
 * @ingroup linear_algebra
 *
 * `l(i, j)` is the matrix's entry on and below the diagonal, and 0 above it. It is read-only:
 * `mat::solve(L, B)` on it solves @f$L X = B@f$ by forward substitution, with no copy and no
 * factorization. It must not outlive its matrix.
 *
 * @tparam N Size of the square matrix
 * @tparam T Scalar
 */
template<size_t N, typename T>
struct LowerTriangle {
private:
    const Matrix<N, N, damp::remove_const_t<T>>* mat_ptr{};

public:
    using value_type = damp::remove_const_t<T>;

    constexpr explicit LowerTriangle(const Matrix<N, N, damp::remove_const_t<T>>& mat) : mat_ptr(&mat) {}

    constexpr LowerTriangle(const LowerTriangle&) = default;
    constexpr LowerTriangle(LowerTriangle&&) noexcept = default;
    LowerTriangle& operator=(const LowerTriangle&) = delete; ///< Read-only view: neither rebinds nor writes through
    LowerTriangle& operator=(LowerTriangle&&) = delete;      ///< Read-only view: neither rebinds nor writes through
    constexpr ~LowerTriangle() = default;

    /** @brief Returns entry (r, c) on or below the diagonal, and 0 above it. */
    [[nodiscard]] constexpr value_type operator()(size_t r, size_t c) const {
        return r >= c ? mat_ptr->data()[(r * N) + c] : value_type{0};
    }

    /** @brief Returns the number of rows, N. */
    [[nodiscard]] static constexpr size_t rows() { return N; }
    /** @brief Returns the number of columns, N. */
    [[nodiscard]] static constexpr size_t cols() { return N; }

    [[nodiscard]] constexpr const value_type* storage_first() const { return mat_ptr->data(); }
    [[nodiscard]] constexpr const value_type* storage_last() const {
        if constexpr (N == 0) {
            return mat_ptr->data();
        }
        return mat_ptr->data() + ((N * N) - 1);
    }
};

/**
 * @brief Reads and writes one row of a matrix in place, made by `A.row(i)`.
 *
 * `r(j)` and `r[j]` are entry j of the row. Assign a row or a column of Cols entries to write
 * it, `A.row(2) = RowVec{0.0, 0.0, 5.0}`, and copy it out with `to_vector()`. As a matrix it is
 * 1 × Cols. It must not outlive its matrix.
 */
template<size_t Rows, size_t Cols, typename T>
struct RowView {
private:
    using Parent = damp::conditional_t<damp::is_const_v<T>, const Matrix<Rows, Cols, damp::remove_const_t<T>>, Matrix<Rows, Cols, damp::remove_const_t<T>>>; ///< const T: a read-only view
    Parent*               mat_ptr{};
    size_t                row_index{};
    static constexpr bool is_const = damp::is_const_v<T>;

public:
    using value_type = damp::remove_const_t<T>;

    constexpr explicit RowView(Parent& mat, size_t row_idx)
        : mat_ptr(&mat), row_index(row_idx) {}

    constexpr RowView(const RowView&) = default;
    constexpr RowView(RowView&&) noexcept = default;
    constexpr ~RowView() = default;

    /** @brief Copies the other row's elements into this one (writes through; never rebinds). */
    constexpr RowView& operator=(const RowView& other) {
        static_assert(!is_const, "a const view is read-only");
        if (this == &other) {
            return *this;
        }
        this->template operator= <RowView>(other);
        return *this;
    }

    /** @brief Writes through, as the copy assignment does. */
    constexpr RowView& operator=(RowView&& other) noexcept {
        *this = static_cast<const RowView&>(other);
        return *this;
    }

    /** @brief Returns entry c of the row, to read or write. */
    [[nodiscard]] constexpr auto& operator()(size_t c) {
        return mat_ptr->data()[(row_index * Cols) + c];
    }

    /** @brief Returns entry c of the row. */
    [[nodiscard]] constexpr const value_type& operator()(size_t c) const {
        return mat_ptr->data()[(row_index * Cols) + c];
    }

    /** @brief Returns entry c of the row, to read or write, as `r(c)` does. */
    [[nodiscard]] constexpr auto& operator[](size_t c) { return (*this)(c); }
    /** @brief Returns entry c of the row, as `r(c)` does. */
    [[nodiscard]] constexpr auto& operator[](size_t c) const { return (*this)(c); }

    /** @brief Not API: entry c, whatever the row index, so the view reads as a 1 × Cols matrix. */
    [[nodiscard]] constexpr auto& operator()(size_t /*r*/, size_t c) {
        return operator()(c);
    }

    /** @brief Not API: entry c, whatever the row index, so the view reads as a 1 × Cols matrix. */
    [[nodiscard]] constexpr auto& operator()(size_t /*r*/, size_t c) const {
        return operator()(c);
    }

    /** @brief Returns a pointer to the row's first entry; the row's entries are contiguous. */
    [[nodiscard]] constexpr auto* data() { return mat_ptr->data() + (row_index * Cols); }
    /** @brief Returns a pointer to the row's first entry, read-only. */
    [[nodiscard]] constexpr const T* data() const { return mat_ptr->data() + (row_index * Cols); }

    [[nodiscard]] constexpr const value_type* storage_first() const { return mat_ptr->data() + (row_index * Cols); }
    [[nodiscard]] constexpr const value_type* storage_last() const {
        if constexpr (Cols == 0) {
            return storage_first();
        }
        return storage_first() + (Cols - 1);
    }
    /** @brief Returns the number of entries, Cols. */
    [[nodiscard]] static constexpr size_t size() { return Cols; }
    /** @brief Returns the number of rows, 1. */
    [[nodiscard]] static constexpr size_t rows() { return 1; }
    /** @brief Returns the number of columns, Cols. */
    [[nodiscard]] static constexpr size_t cols() { return Cols; }

    /** @brief Copies the row into a `RowVec` of its own. */
    constexpr RowVec<Cols, value_type> to_vector() const {
        RowVec<Cols, value_type> result;
        for (size_t i = 0; i < Cols; ++i) {
            result(i) = (*this)(i);
        }
        return result;
    }

    /** @brief Copies the row into a `ColVec` of its own, its transpose, for a product that takes a column. */
    constexpr ColVec<Cols, value_type> to_col_vector() const {
        ColVec<Cols, value_type> result;
        for (size_t i = 0; i < Cols; ++i) {
            result[i] = (*this)(i);
        }
        return result;
    }

    /** @brief Copies the row into a 1 × Cols `Matrix` of its own. */
    constexpr Matrix<1, Cols, value_type> to_matrix() const {
        Matrix<1, Cols, value_type> result;
        for (size_t i = 0; i < Cols; ++i) {
            result(0, i) = (*this)(i);
        }
        return result;
    }

    /** @brief Copies a row of Cols entries, a vector, a matrix, or a view, into this row. */
    template<MatrixLike M>
        requires(M::rows() == 1 && M::cols() == Cols && ConvertsExactly<typename M::value_type, value_type>)
    constexpr RowView& operator=(const M& vec) {
        if (detail::may_alias(storage_first(), storage_last(), vec)) {
            *this = Matrix<1, Cols, value_type>(vec);
            return *this;
        }
        for (size_t i = 0; i < Cols; ++i) {
            (*this)(i) = static_cast<value_type>(vec(0, i));
        }
        return *this;
    }

    /** @brief Copies a column of Cols entries into this row, as its transpose: `A.row(2) = A.col(0)`. */
    template<MatrixLike M>
        requires(M::rows() == Cols && M::cols() == 1 && !(M::rows() == 1 && M::cols() == Cols) && ConvertsExactly<typename M::value_type, value_type>)
    constexpr RowView& operator=(const M& col) {
        if (detail::may_alias(storage_first(), storage_last(), col)) {
            *this = Matrix<Cols, 1, value_type>(col); // e.g. A.row(2) = A.col(0)
            return *this;
        }
        for (size_t i = 0; i < Cols; ++i) {
            (*this)(i) = static_cast<value_type>(col(i, 0));
        }
        return *this;
    }
};

/**
 * @brief Reads and writes one column of a matrix in place, made by `A.col(j)`.
 *
 * `c(i)` and `c[i]` are entry i of the column. Assign a column or a row of Rows entries to write
 * it, `A.col(0) = ColVec{1.0, 2.0}`, and copy it out with `to_vector()`. As a matrix it is
 * Rows × 1. Its entries are a row apart in the matrix's storage. It must not outlive its matrix.
 */
template<size_t Rows, size_t Cols, typename T>
struct ColView {
private:
    using Parent = damp::conditional_t<damp::is_const_v<T>, const Matrix<Rows, Cols, damp::remove_const_t<T>>, Matrix<Rows, Cols, damp::remove_const_t<T>>>; ///< const T: a read-only view
    Parent*               mat_ptr{};
    size_t                col_index{};
    static constexpr bool is_const = damp::is_const_v<T>;

public:
    using value_type = damp::remove_const_t<T>;

    constexpr explicit ColView(Parent& mat, size_t col_idx)
        : mat_ptr(&mat), col_index(col_idx) {}

    constexpr ColView(const ColView&) = default;
    constexpr ColView(ColView&&) noexcept = default;
    constexpr ~ColView() = default;

    /** @brief Copies the other column's elements into this one (writes through; never rebinds). */
    constexpr ColView& operator=(const ColView& other) {
        static_assert(!is_const, "a const view is read-only");
        if (this == &other) {
            return *this;
        }
        this->template operator= <ColView>(other);
        return *this;
    }

    /** @brief Writes through, as the copy assignment does. */
    constexpr ColView& operator=(ColView&& other) noexcept {
        *this = static_cast<const ColView&>(other);
        return *this;
    }

    /** @brief Returns entry r of the column, to read or write. */
    [[nodiscard]] constexpr auto& operator()(size_t r) {
        return mat_ptr->data()[(r * Cols) + col_index];
    }

    /** @brief Returns entry r of the column. */
    [[nodiscard]] constexpr const value_type& operator()(size_t r) const {
        return mat_ptr->data()[(r * Cols) + col_index];
    }

    /** @brief Returns entry r of the column, to read or write, as `c(r)` does. */
    [[nodiscard]] constexpr auto& operator[](size_t r) { return (*this)(r); }
    /** @brief Returns entry r of the column, as `c(r)` does. */
    [[nodiscard]] constexpr auto& operator[](size_t r) const { return (*this)(r); }

    /** @brief Not API: entry r, whatever the column index, so the view reads as a Rows × 1 matrix. */
    [[nodiscard]] constexpr auto& operator()(size_t r, size_t /*c*/) {
        return operator()(r);
    }

    /** @brief Not API: entry r, whatever the column index, so the view reads as a Rows × 1 matrix. */
    [[nodiscard]] constexpr auto& operator()(size_t r, size_t /*c*/) const {
        return operator()(r);
    }

    /** @brief Returns the number of entries, Rows. */
    [[nodiscard]] static constexpr size_t size() { return Rows; }
    /** @brief Returns the number of rows, Rows. */
    [[nodiscard]] static constexpr size_t rows() { return Rows; }
    /** @brief Returns the number of columns, 1. */
    [[nodiscard]] static constexpr size_t cols() { return 1; }

    [[nodiscard]] constexpr const value_type* storage_first() const { return mat_ptr->data() + col_index; }
    [[nodiscard]] constexpr const value_type* storage_last() const {
        if constexpr (Rows == 0) {
            return storage_first();
        }
        return mat_ptr->data() + ((Rows - 1) * Cols) + col_index;
    }

    /** @brief Copies the column into a `ColVec` of its own. */
    constexpr ColVec<Rows, value_type> to_vector() const {
        ColVec<Rows, value_type> result;
        for (size_t i = 0; i < Rows; ++i) {
            result(i) = (*this)(i);
        }
        return result;
    }

    /** @brief Copies the column into a Rows × 1 `Matrix` of its own. */
    constexpr Matrix<Rows, 1, value_type> to_matrix() const {
        Matrix<Rows, 1, value_type> result;
        for (size_t i = 0; i < Rows; ++i) {
            result(i, 0) = (*this)(i);
        }
        return result;
    }

    /** @brief Copies a column of Rows entries, a vector, a matrix, or a view, into this column. */
    template<MatrixLike M>
        requires(M::rows() == Rows && M::cols() == 1 && ConvertsExactly<typename M::value_type, value_type>)
    constexpr ColView& operator=(const M& vec) {
        if (detail::may_alias(storage_first(), storage_last(), vec)) {
            *this = Matrix<Rows, 1, value_type>(vec);
            return *this;
        }
        for (size_t i = 0; i < Rows; ++i) {
            (*this)(i) = static_cast<value_type>(vec(i, 0));
        }
        return *this;
    }

    /** @brief Copies a row of Rows entries into this column, as its transpose: `A.col(2) = A.row(0)`. */
    template<MatrixLike M>
        requires(M::rows() == 1 && M::cols() == Rows && !(M::rows() == Rows && M::cols() == 1) && ConvertsExactly<typename M::value_type, value_type>)
    constexpr ColView& operator=(const M& row) {
        if (detail::may_alias(storage_first(), storage_last(), row)) {
            *this = Matrix<1, Rows, value_type>(row); // e.g. A.col(2) = A.row(0)
            return *this;
        }
        for (size_t i = 0; i < Rows; ++i) {
            (*this)(i) = static_cast<value_type>(row(0, i));
        }
        return *this;
    }
};

/**
 * @brief Reads and writes a matrix as its transpose, in place with no copy, made by `A.t()`.
 *
 * `t(i, j)` is the matrix's entry (j, i). It goes wherever a matrix is read, so `A.t() * B`
 * multiplies by the transpose without forming it, and assigning to it, `A.t() = B`, writes the
 * transpose of B into A. `to_matrix()` copies it out, as `A.transpose()` does. It must not outlive
 * its matrix.
 *
 * @tparam Rows Rows of the matrix it views, its number of columns
 * @tparam Cols Columns of the matrix it views, its number of rows
 * @tparam T    Scalar, `const` for a read-only view
 */
template<size_t Rows, size_t Cols, typename T>
struct TransposeView {
private:
    using Parent = damp::conditional_t<damp::is_const_v<T>, const Matrix<Rows, Cols, damp::remove_const_t<T>>, Matrix<Rows, Cols, damp::remove_const_t<T>>>; ///< const T: a read-only view
    Parent*               mat_ptr{};
    static constexpr bool is_const = damp::is_const_v<T>;

public:
    using value_type = damp::remove_const_t<T>;

    constexpr explicit TransposeView(Parent& mat) : mat_ptr(&mat) {}

    constexpr TransposeView(const TransposeView&) = default;
    constexpr TransposeView(TransposeView&&) noexcept = default;
    constexpr ~TransposeView() = default;

    /** @brief Copies the other transpose's elements into this one (writes through; never rebinds). */
    constexpr TransposeView& operator=(const TransposeView& other) {
        static_assert(!is_const, "a const view is read-only");
        if (this == &other) {
            return *this;
        }
        this->template operator= <TransposeView>(other);
        return *this;
    }

    /** @brief Writes through, as the copy assignment does. */
    constexpr TransposeView& operator=(TransposeView&& other) noexcept {
        *this = static_cast<const TransposeView&>(other);
        return *this;
    }

    /** @brief Returns the number of rows, the viewed matrix's number of columns. */
    [[nodiscard]] static constexpr size_t rows() { return Cols; }
    /** @brief Returns the number of columns, the viewed matrix's number of rows. */
    [[nodiscard]] static constexpr size_t cols() { return Rows; }

    /** @brief Returns entry (r, c) of the transpose, the matrix's (c, r), to read or write. */
    [[nodiscard]] constexpr auto& operator()(size_t r, size_t c) {
        return mat_ptr->data()[(c * Cols) + r];
    }

    /** @brief Returns entry (r, c) of the transpose, the matrix's (c, r). */
    [[nodiscard]] constexpr const value_type& operator()(size_t r, size_t c) const {
        return mat_ptr->data()[(c * Cols) + r];
    }

    /** @brief Copies the transpose into a `Matrix` of its own, as `A.transpose()` does. */
    constexpr Matrix<Cols, Rows, value_type> to_matrix() const {
        Matrix<Cols, Rows, value_type> result;
        for (size_t r = 0; r < Cols; ++r) {
            for (size_t c = 0; c < Rows; ++c) {
                result(r, c) = (*this)(r, c);
            }
        }
        return result;
    }

    [[nodiscard]] constexpr const value_type* storage_first() const { return mat_ptr->data(); }
    [[nodiscard]] constexpr const value_type* storage_last() const {
        if constexpr (Rows == 0 || Cols == 0) {
            return mat_ptr->data();
        }
        return mat_ptr->data() + ((Rows * Cols) - 1);
    }

    /** @brief Writes the transpose of a Cols × Rows matrix or view into the viewed matrix, also the matrix itself: `A.t() = A`. */
    template<MatrixLike M>
        requires(M::rows() == Cols && M::cols() == Rows && ConvertsExactly<typename M::value_type, value_type>)
    constexpr TransposeView& operator=(const M& mat) {
        if constexpr (Rows == 0 || Cols == 0) {
            return *this;
        }
        // A.t() = B writes through. A.t() = A shares this storage, so snapshot.
        const value_type* const dest_first = mat_ptr->data();
        const value_type* const dest_last = storage_last();
        if (detail::storage_overlaps(dest_first, dest_last, mat)) {
            Matrix<Cols, Rows, value_type> tmp{};
            for (size_t r = 0; r < Cols; ++r) {
                for (size_t c = 0; c < Rows; ++c) {
                    tmp(r, c) = static_cast<value_type>(mat(r, c));
                }
            }
            for (size_t r = 0; r < Cols; ++r) {
                for (size_t c = 0; c < Rows; ++c) {
                    (*this)(r, c) = tmp(r, c);
                }
            }
        } else {
            for (size_t r = 0; r < Cols; ++r) {
                for (size_t c = 0; c < Rows; ++c) {
                    (*this)(r, c) = static_cast<value_type>(mat(r, c));
                }
            }
        }
        return *this;
    }
};

} // namespace damp