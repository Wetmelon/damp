// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/matrix/matrix.hpp"

/**
 * @file const_matrix.hpp
 * @brief Holds a matrix known at compile time, whose product with a vector multiplies only its nonzeros.
 *
 * Use a `ConstMatrix` for a matrix you know when you compile, in a tick you write yourself. A
 * `constexpr` design's `Law` already stores its own matrices this way.
 */

#include "damp/backend.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/core.hpp"

namespace damp {

namespace detail {

/**
 * @brief The columns of row @p R of @p M whose entry is not its type's zero: their count and their
 *        indices. @p M is anything with rows(), cols(), and a constexpr operator(): a matrix, or a
 *        sparsity pattern.
 */
template<const auto& M, size_t R>
inline constexpr auto nonzero_columns = [] {
    using Stored = damp::remove_cvref_t<decltype(M)>;
    using Value = damp::remove_cvref_t<decltype(M(R, size_t{0}))>;
    struct Columns {
        size_t                              n{0};
        damp::array<size_t, Stored::cols()> col{};
    };
    Columns out{};
    for (size_t c = 0; c < Stored::cols(); ++c) {
        if (M(R, c) != Value{}) {
            out.col[out.n] = c;
            ++out.n;
        }
    }
    return out;
}();

/** @brief One entry of @p M, a constant in any build. */
template<const auto& M, size_t R, size_t C>
inline constexpr auto const_entry = M(R, C);

/**
 * @brief Row @p R of @p M times `x`: a sum over the nonzero entries @p I, with no term for the others.
 *
 * The fold has no initial zero, so no zero is added under IEEE rules, and its arity is one row's
 * nonzero count, never Rows·Cols. Its parameters are the data, so no product reads a closure's
 * captures through a pointer when the compiler leaves it out of line.
 */
template<const auto& M, size_t R, typename T, size_t N, size_t... I>
[[nodiscard]] constexpr T const_row_times(const ColVec<N, T>& x, damp::index_sequence<I...> /*nonzeros*/) {
    if constexpr (sizeof...(I) == 0) {
        static_cast<void>(x);
        return T{0};
    } else {
        return (... + (const_entry<M, R, nonzero_columns<M, R>.col[I]> * x[nonzero_columns<M, R>.col[I]]));
    }
}

/** @brief Rows @p R of @p M times @p x, into `out`: one const_row_times each, over its nonzero entries. */
template<const auto& M, typename T, size_t NR, size_t NC, size_t... R>
constexpr void const_rows_times(ColVec<NR, T>& out, const ColVec<NC, T>& x, damp::index_sequence<R...> /*rows*/) {
    ((out[R] = const_row_times<M, R>(x, damp::make_index_sequence<nonzero_columns<M, R>.n>{})), ...);
}

} // namespace detail

/**
 * @brief Holds a matrix known at compile time as a constant of its type, so a product with a vector has no term for an exact 0.
 *
 * Use it in a tick you write, in place of a `Matrix` member that never changes: a fixed
 * transform, a mixer, or a model. It reads the same, `A * x`, costs no RAM, and the compiler sees
 * every coefficient: a 0 is no code, and a 1 needs no multiply. Only exact zeros go; an entry of
 * 1e-20 from a matrix exponential is a term like any other. @p M is a `Matrix` with static
 * storage, usable in constant expressions. A matrix whose numbers change at run time on a fixed
 * shape is a `PatternMatrix`.
 *
 * It is not a `Matrix`: it multiplies a `ColVec`, and converts to the `Matrix` it holds for
 * anything else.
 *
 * @code
 * static constexpr Matrix kA{{1.0f, 0.5f, 0.0f}, {0.0f, 0.0f, 1.0f}};
 * ConstMatrix<kA> A;
 * const auto y = A * x; // y₀ = x₀ + 0.5·x₁, y₁ = x₂
 * @endcode
 *
 * @tparam M The matrix
 */
template<const auto& M>
struct ConstMatrix {
    using Stored = damp::remove_cvref_t<decltype(M)>; ///< The matrix's type
    using Scalar = Stored::value_type;                ///< Its scalar

    /** @brief Returns the number of rows. */
    [[nodiscard]] static constexpr size_t rows() { return Stored::rows(); }

    /** @brief Returns the number of columns. */
    [[nodiscard]] static constexpr size_t cols() { return Stored::cols(); }

    /** @brief Returns entry (r, c). */
    [[nodiscard]] constexpr Scalar operator()(size_t r, size_t c) const { return M(r, c); }

    /** @brief Reads as the matrix itself, for anything that takes a `Matrix`. */
    constexpr operator const Stored&() const { return M; } // NOLINT(google-explicit-constructor): reads as the matrix it is

    // Each store has a constant index, so a small result stays in registers.
    /** @brief Multiplies a vector by this matrix, with a term for each nonzero entry alone. */
    constexpr ColVec<Stored::rows(), Scalar> operator*(const ColVec<Stored::cols(), Scalar>& x) const {
        ColVec<Stored::rows(), Scalar> out{};
        detail::const_rows_times<M>(out, x, damp::make_index_sequence<Stored::rows()>{});
        return out;
    }
};

} // namespace damp
