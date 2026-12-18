// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/matrix/matrix.hpp"

/**
 * @file block.hpp
 * @brief Reads and writes a block, a row, or a column of a matrix in place, without a copy.
 *
 * A view is a small object that points into a matrix: reading it reads the matrix, and writing it
 * writes the matrix. Use one to fill a part of a larger matrix, such as an augmented plant or a
 * covariance with a block per sensor, to read a row or a column as a vector, or to read a matrix
 * as its transpose or a triangle without copying it. A call on the matrix makes each one:
 *
 * - `A.block<R, C>(i, j)`: the R × C block whose top-left entry is (i, j), a `Block`;
 * - `A.row(i)` and `A.col(j)`: one row or one column, a `RowView` or a `ColView`;
 * - `x.segment<L>(i)`, `A.head<R>()`, and `A.tail<R>()`: L entries of a vector, or the first or
 *   last R rows, each a `Block`;
 * - `A.diagonal()`: the diagonal of a square matrix, a `Diagonal`;
 * - `A.t()`: the transpose, a `TransposeView`;
 * - `A.lower_triangle()` and `A.upper_triangle()`: a `LowerTriangle` or an `UpperTriangle`, read-only.
 *
 * @par Example
 * @code
 * Matrix<3, 3> P{};
 * P.block<2, 2>(0, 0) = Matrix{{1.0, 0.1}, {0.1, 2.0}}; // writes into P, no copy
 * P.block<2, 2>(0, 0) += Matrix<2, 2>::identity();      // adds in place
 * P.row(2) = RowVec{0.0, 0.0, 5.0};                     // a row, or a column with col(j)
 * P.diagonal()(2) = 6.0;                                // P(2, 2), through the diagonal
 * const double p01 = P.t()(1, 0);                       // the transpose, read in place: P(0, 1)
 * const auto   top = P.block<2, 3>(0, 0).to_matrix();   // a copy of the first two rows
 * @endcode
 *
 * A view takes what its matrix takes: `v(i, j)` reads and writes an entry, `v = M` copies a matrix
 * of the same shape into it, and a view goes wherever a matrix is read (`A.t() * B`,
 * `x + A.col(0)`). A block also takes `+=`, `-=`, `*=`, and `/=`, and `= 0.0` sets every entry. A
 * row, a column, and the diagonal take one subscript, `v(i)`. `to_matrix()` copies a view into a
 * `Matrix` of its own.
 *
 * A view points into its matrix and must not outlive it. On a temporary, such as the result of
 * `A * B`, these calls return a copy instead of a view, so `(A * B).row(0)` is a `Matrix` that
 * owns its entries. A view of a `const` matrix is read-only.
 */

#include "damp/backend.hpp"
#include "damp/matrix/core.hpp"
#include "damp/matrix/matrix_traits.hpp"

namespace damp {

// Forward declarations for to_vector()
template<size_t N, typename T>
struct ColVec;
template<size_t N, typename T>
struct RowVec;

/**
 * @brief Reads and writes a Rows × Cols block of a matrix in place, made by `A.block<R, C>(i, j)`.
 * @ingroup linear_algebra
 *
 * `b(i, j)` is the block's entry (i, j), from its top-left corner. Assign a matrix of the same
 * shape to write it, add to it with `+=`, or set every entry with `b = 0.0`. `A.head<R>()`,
 * `A.tail<R>()`, and a vector's `x.segment<L>(i)` make one too. It must not outlive its matrix.
 *
 * @tparam Rows        Number of rows in the block
 * @tparam Cols        Number of columns in the block
 * @tparam ParentCols  Number of columns of the matrix it points into
 * @tparam T           Scalar, `const` for a read-only block
 */
template<size_t Rows, size_t Cols, size_t ParentCols, typename T>
struct Block {
private:
    T*     data_ptr{};
    size_t offset{};

public:
    using value_type = damp::remove_const_t<T>;
    // Create a block from a pointer to the parent data and an offset
    constexpr explicit Block(T* data_ptr_, size_t offset_ = 0)
        : data_ptr(data_ptr_), offset(offset_) {}

    constexpr Block(const Block&) = default;
    constexpr Block(Block&&) noexcept = default;
    constexpr ~Block() = default;

    /** @brief Copies the other block's elements into this one (writes through; never rebinds). */
    constexpr Block& operator=(const Block& other) {
        if constexpr (Rows == 0 || Cols == 0) {
            return *this;
        }
        if (this == &other) {
            return *this;
        }
        // Direct write when the rectangles do not share an element.
        // Overlap (A.block(0,0) = A.block(1,0)) reads through a snapshot.
        if (detail::rects_share_element(
                storage_first(), Rows, Cols, ParentCols, other.storage_first(), Rows, Cols, ParentCols
            )) {
            Matrix<Rows, Cols, value_type> tmp{};
            for (size_t i = 0; i < Rows; ++i) {
                for (size_t j = 0; j < Cols; ++j) {
                    tmp(i, j) = other(i, j);
                }
            }
            for (size_t i = 0; i < Rows; ++i) {
                for (size_t j = 0; j < Cols; ++j) {
                    (*this)(i, j) = tmp(i, j);
                }
            }
        } else {
            for (size_t i = 0; i < Rows; ++i) {
                for (size_t j = 0; j < Cols; ++j) {
                    (*this)(i, j) = other(i, j);
                }
            }
        }
        return *this;
    }

    /** @brief Writes through like copy assignment (a temporary block still views live storage). */
    constexpr Block& operator=(Block&& other) noexcept {
        *this = static_cast<const Block&>(other);
        return *this;
    }

    /** @brief Returns the block's entry (r, c), to read or write: an entry of the matrix it points into. */
    [[nodiscard]] constexpr T& operator()(size_t r, size_t c) {
        return data_ptr[offset + (r * ParentCols) + c];
    }

    /** @brief Returns the block's entry (r, c). */
    [[nodiscard]] constexpr const T& operator()(size_t r, size_t c) const {
        return data_ptr[offset + (r * ParentCols) + c];
    }

    /** @brief Copies a matrix of the same shape into the block. */
    constexpr Block& operator=(const Matrix<Rows, Cols, T>& mat) {
        for (size_t i = 0; i < Rows; ++i) {
            for (size_t j = 0; j < Cols; ++j) {
                (*this)(i, j) = mat(i, j);
            }
        }
        return *this;
    }

    /** @brief Copies a matrix or a view of the same shape into the block, also one that overlaps it. */
    template<MatrixLike M>
        requires(M::rows() == Rows && M::cols() == Cols && ConvertsExactly<typename M::value_type, value_type>)
    constexpr Block& operator=(const M& other) {
        if constexpr (Rows == 0 || Cols == 0) {
            return *this;
        } else if (aliases(other)) {
            Matrix<Rows, Cols, value_type> tmp{};
            for (size_t i = 0; i < Rows; ++i) {
                for (size_t j = 0; j < Cols; ++j) {
                    tmp(i, j) = static_cast<value_type>(other(i, j));
                }
            }
            return *this = tmp;
        } else {
            for (size_t i = 0; i < Rows; ++i) {
                for (size_t j = 0; j < Cols; ++j) {
                    (*this)(i, j) = static_cast<value_type>(other(i, j));
                }
            }
            return *this;
        }
    }

    /** @brief Sets every entry of the block to `scalar`: `P.block<2, 2>(0, 0) = 0.0;`. */
    constexpr Block& operator=(T scalar) {
        for (size_t i = 0; i < Rows; ++i) {
            for (size_t j = 0; j < Cols; ++j) {
                (*this)(i, j) = scalar;
            }
        }
        return *this;
    }

    /** @brief Returns a pointer to the block's first entry; its rows are ParentCols apart. */
    [[nodiscard]] constexpr T* data() { return data_ptr + offset; }
    /** @brief Returns a pointer to the block's first entry, read-only; its rows are ParentCols apart. */
    [[nodiscard]] constexpr const T* data() const { return data_ptr + offset; }

    /** @brief First element of this rectangle. */
    [[nodiscard]] constexpr const value_type* storage_first() const { return data_ptr + offset; }

    /**
     * @brief Last element of this rectangle (inclusive). The span includes gaps when
     * Cols < ParentCols.
     */
    [[nodiscard]] constexpr const value_type* storage_last() const {
        if constexpr (Rows == 0 || Cols == 0) {
            return data_ptr + offset;
        }
        return data_ptr + offset + ((Rows - 1) * ParentCols) + (Cols - 1);
    }
    /** @brief True when @p other may read this block's storage (conservative span test). */
    template<typename M>
    [[nodiscard]] constexpr bool aliases(const M& other) const {
        if constexpr (Rows == 0 || Cols == 0) {
            return false;
        } else {
            return detail::may_alias(storage_first(), storage_last(), other);
        }
    }

    /** @brief Returns the number of entries, Rows · Cols. */
    [[nodiscard]] static constexpr size_t size() { return Rows * Cols; }
    /** @brief Returns the number of rows. */
    [[nodiscard]] static constexpr size_t rows() { return Rows; }
    /** @brief Returns the number of columns. */
    [[nodiscard]] static constexpr size_t cols() { return Cols; }

    /** @brief Returns a view of a Brows × Bcols block of this block, at (start_row, start_col) from its top-left corner. */
    template<size_t Brows, size_t Bcols>
    [[nodiscard]] constexpr Block<Brows, Bcols, ParentCols, T> block(size_t start_row, size_t start_col) {
        static_assert(Brows <= Rows && Bcols <= Cols, "block larger than its parent");
        return Block<Brows, Bcols, ParentCols, T>(data_ptr, offset + (start_row * ParentCols) + start_col);
    }

    /** @brief Returns a read-only view of a Brows × Bcols block of this block. */
    template<size_t Brows, size_t Bcols>
    [[nodiscard]] constexpr Block<Brows, Bcols, ParentCols, const T> block(size_t start_row, size_t start_col) const {
        static_assert(Brows <= Rows && Bcols <= Cols, "block larger than its parent");
        return Block<Brows, Bcols, ParentCols, const T>(
            const_cast<T*>(data_ptr), offset + (start_row * ParentCols) + start_col
        );
    }

    /** @brief Copies the block into a `Matrix` of its own. */
    constexpr Matrix<Rows, Cols, value_type> to_matrix() const {
        Matrix<Rows, Cols, value_type> result;
        for (size_t i = 0; i < Rows; ++i) {
            for (size_t j = 0; j < Cols; ++j) {
                result(i, j) = (*this)(i, j);
            }
        }
        return result;
    }

    /** @brief Adds a matrix or a view of the same shape to the block, in place. */
    template<MatrixLike M>
        requires(M::rows() == Rows && M::cols() == Cols && ConvertsExactly<typename M::value_type, value_type>)
    constexpr Block& operator+=(const M& other) {
        if (aliases(other)) {
            return *this += Matrix<Rows, Cols, value_type>(other);
        }
        for (size_t i = 0; i < Rows; ++i) {
            for (size_t j = 0; j < Cols; ++j) {
                (*this)(i, j) += static_cast<T>(other(i, j));
            }
        }
        return *this;
    }

    /** @brief Subtracts a matrix or a view of the same shape from the block, in place. */
    template<MatrixLike M>
        requires(M::rows() == Rows && M::cols() == Cols && ConvertsExactly<typename M::value_type, value_type>)
    constexpr Block& operator-=(const M& other) {
        if (aliases(other)) {
            return *this -= Matrix<Rows, Cols, value_type>(other);
        }
        for (size_t i = 0; i < Rows; ++i) {
            for (size_t j = 0; j < Cols; ++j) {
                (*this)(i, j) -= static_cast<T>(other(i, j));
            }
        }
        return *this;
    }

    /** @brief Adds `scalar` to every entry of the block, in place. */
    constexpr Block& operator+=(T scalar) {
        for (size_t i = 0; i < Rows; ++i) {
            for (size_t j = 0; j < Cols; ++j) {
                (*this)(i, j) += scalar;
            }
        }
        return *this;
    }

    /** @brief Subtracts `scalar` from every entry of the block, in place. */
    constexpr Block& operator-=(T scalar) {
        for (size_t i = 0; i < Rows; ++i) {
            for (size_t j = 0; j < Cols; ++j) {
                (*this)(i, j) -= scalar;
            }
        }
        return *this;
    }

    /** @brief Multiplies every entry of the block by `scalar`, in place. */
    constexpr Block& operator*=(T scalar) {
        for (size_t i = 0; i < Rows; ++i) {
            for (size_t j = 0; j < Cols; ++j) {
                (*this)(i, j) *= scalar;
            }
        }
        return *this;
    }

    /** @brief Divides every entry of the block by `scalar`, in place. */
    constexpr Block& operator/=(T scalar) {
        for (size_t i = 0; i < Rows; ++i) {
            for (size_t j = 0; j < Cols; ++j) {
                (*this)(i, j) /= scalar;
            }
        }
        return *this;
    }

    /** @brief Copies a block of one column into a `ColVec` of its own. */
    template<size_t R = Rows, size_t C = Cols>
        requires(C == 1)
    constexpr ColVec<R, value_type> to_vector() const {
        ColVec<R, value_type> result;
        for (size_t i = 0; i < R; ++i) {
            result[i] = (*this)(i, 0);
        }
        return result;
    }

    /** @brief Copies a block of one row into a `RowVec` of its own. */
    template<size_t R = Rows, size_t C = Cols>
        requires(R == 1 && C > 1)
    constexpr RowVec<C, value_type> to_vector() const {
        RowVec<C, value_type> result;
        for (size_t i = 0; i < C; ++i) {
            result[i] = (*this)(0, i);
        }
        return result;
    }
};

} // namespace damp