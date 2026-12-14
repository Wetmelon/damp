// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file masked_gains.hpp
 * @brief The stores a law's tick multiplies its matrices by: a `constexpr` design's matrices on
 *        their sparsity patterns, the values members or constants of the type, and the reads and
 *        products every family takes them through
 *
 * A `constexpr` design's Law takes its structure from the design. Each matrix is a PatternMatrix,
 * and every product with one is the masked product (detail::sparse_mul), expanded at compile time
 * into a sum of its nonzero entries' terms and nothing else. Three stores share it:
 *
 * | Store | Pattern | Values |
 * | --- | --- | --- |
 * | `Law<kRes, T>::Dense` | none: a dense Matrix, every entry a term | members: every entry |
 * | `Law<kRes, T>::Tunable` | nonzero_pattern of the design's matrix: its zeros, every other entry a value | members: the nonzeros only (MaskedOf) |
 * | `Law<kRes, T>` | pattern_of the design's matrix: its zeros, its ones and its values | constants of the type, read as literals (ConstantMasked) |
 *
 * An entry the pattern knows is 0 is never written into the code. 0·x is NaN for an infinite x and
 * the sum of −0 and +0 is +0, so a compiler may drop a term of a zero coefficient only under
 * -ffinite-math-only and -fno-signed-zeros; a term that is not in the source needs no flag. A one
 * of a constant store is its column's entry, with no multiply, which needs no flag either: x·1 = x
 * under IEEE rules, NaN and −0 included. The ::Tunable keeps an exact 1 as a value, since a retune
 * may move it: a zero is the only structural promise a design makes.
 */

#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/core.hpp"
#include "damp/matrix/pattern_matrix.hpp"

namespace damp {
namespace detail {

/** @brief Every one of @p N columns: the column set of a whole row (store_row_times, store_times). */
template<size_t N>
inline constexpr auto every_column = [] {
    damp::array<bool, (N > 0) ? N : 1> c{};
    for (size_t j = 0; j < N; ++j) {
        c[j] = true;
    }
    return c;
}();

/**
 * @brief The nonzero columns of row @p R of @p P that @p Cols takes, in column order: the terms a
 *        product over part of the columns reads (a law's outer terms, or its others)
 *
 * @tparam Cols One flag per column, with static storage: whether the product reads that column
 */
template<const auto& P, const auto& Cols, size_t R>
inline constexpr auto pattern_row_columns = [] {
    using Pattern = damp::remove_cvref_t<decltype(P)>;
    struct Columns {
        size_t                                                           n{0};  ///< How many
        damp::array<size_t, (Pattern::cols() > 0) ? Pattern::cols() : 1> col{}; ///< The columns, in order
    };
    Columns out{};
    for (size_t k = 0; k < nonzero_columns<P, R>.n; ++k) {
        if (Cols[nonzero_columns<P, R>.col[k]]) {
            out.col[out.n] = nonzero_columns<P, R>.col[k];
            ++out.n;
        }
    }
    return out;
}();

/** @brief The columns of an @p NC-column dense matrix that @p Cols takes, in order: the terms of a dense row's product over part of the columns. */
template<const auto& Cols, size_t NC>
inline constexpr auto dense_row_columns = [] {
    struct Columns {
        size_t                                 n{0};  ///< How many
        damp::array<size_t, (NC > 0) ? NC : 1> col{}; ///< The columns, in order
    };
    Columns out{};
    for (size_t c = 0; c < NC; ++c) {
        if (Cols[c]) {
            out.col[out.n] = c;
            ++out.n;
        }
    }
    return out;
}();

/** @brief Row @p R of a dense @p m times `x` over the columns @p Columns lists, the @p I-th of them each (column_entry): their sum in column order, 0 for none. */
template<size_t R, const auto& Columns, size_t NR, size_t NC, typename T, typename X, size_t... I>
[[nodiscard]] constexpr T dense_terms(const Matrix<NR, NC, T>& m, const X& x, damp::index_sequence<I...> /*columns*/) {
    if constexpr (sizeof...(I) == 0) {
        static_cast<void>(m);
        static_cast<void>(x);
        return T{0};
    } else {
        return (... + (m(R, Columns.col[I]) * column_entry<Columns.col[I]>(x)));
    }
}

/**
 * @brief Row @p R of a gain store times @p x over the columns @p Cols takes: its nonzero entries'
 *        terms there, expanded at compile time as sparse_mul's are, and nothing else
 *
 * A store on a pattern reads its own pattern; a dense matrix every entry (the overload below). @p x
 * is a vector or a reader of one (column_entry), one entry per column. A row split over
 * complementary column sets is the row's terms, each once: a law's outer terms and its others.
 */
template<size_t R, const auto& Cols, const auto& P, typename T, typename V, typename X>
[[nodiscard]] constexpr T store_row_times(const PatternMatrix<P, T, V>& m, const X& x) {
    return pattern_terms<R, pattern_row_columns<P, Cols, R>, T>(m, x, damp::make_index_sequence<pattern_row_columns<P, Cols, R>.n>{});
}

/** @brief store_row_times of a dense matrix: every entry a term. */
template<size_t R, const auto& Cols, size_t NR, size_t NC, typename T, typename X>
[[nodiscard]] constexpr T store_row_times(const Matrix<NR, NC, T>& m, const X& x) {
    return dense_terms<R, dense_row_columns<Cols, NC>>(m, x, damp::make_index_sequence<dense_row_columns<Cols, NC>.n>{});
}

/** @brief Rows @p R of a gain store times @p x, into `out`: store_row_times over every column, one each. */
template<size_t NC, typename S, size_t NOut, typename T, typename X, size_t... R>
constexpr void store_rows_times(ColVec<NOut, T>& out, const S& m, const X& x, damp::index_sequence<R...> /*rows*/) {
    ((out[R] = store_row_times<R, every_column<NC>>(m, x)), ...);
}

/**
 * @brief A gain store times @p x, a vector or a reader of one (column_entry): every row's nonzero
 *        terms, as sparse_mul's, of a vector that need not be built (an observer's anchor, read in
 *        its two pieces)
 */
template<const auto& P, typename T, typename V, typename X>
[[nodiscard]] constexpr ColVec<PatternMatrix<P, T, V>::NR, T> store_times(const PatternMatrix<P, T, V>& m, const X& x) {
    ColVec<PatternMatrix<P, T, V>::NR, T> out{};
    store_rows_times<PatternMatrix<P, T, V>::NC>(out, m, x, damp::make_index_sequence<PatternMatrix<P, T, V>::NR>{});
    return out;
}

/** @brief store_times of a dense matrix: every entry a term. */
template<size_t NR, size_t NC, typename T, typename X>
[[nodiscard]] constexpr ColVec<NR, T> store_times(const Matrix<NR, NC, T>& m, const X& x) {
    ColVec<NR, T> out{};
    store_rows_times<NC>(out, m, x, damp::make_index_sequence<NR>{});
    return out;
}

/** @brief Entry (@p R, @p C) of a gain store, at indices the compiler knows: its value, or the 0 or 1 its pattern knows, with no load. */
template<size_t R, size_t C, const auto& P, typename T, typename V>
[[nodiscard]] constexpr T store_entry(const PatternMatrix<P, T, V>& m) {
    if constexpr (P(R, C) == PatternEntry::value) {
        return m.template at<R, C>();
    } else {
        static_cast<void>(m);
        return (P(R, C) == PatternEntry::one) ? T{1} : T{0};
    }
}

/** @brief store_entry of a dense matrix: the entry. */
template<size_t R, size_t C, size_t NR, size_t NC, typename T>
[[nodiscard]] constexpr T store_entry(const Matrix<NR, NC, T>& m) {
    return m(R, C);
}

/** @brief Law<kRes, T>::Tunable's store of the design's matrix `M`: its nonzeros, as members, an exact 1 among them (nonzero_pattern), and no storage where it has none. */
template<const auto& M>
using MaskedOf = PatternMatrix<nonzero_pattern<M>, typename damp::remove_cvref_t<decltype(M)>::value_type, StoreValues<nonzero_pattern<M>, typename damp::remove_cvref_t<decltype(M)>::value_type>>;

/** @brief Law<kRes, T>'s store of the design's matrix `M`: its zeros no code, its ones no multiply, and its other entries constants of the type (pattern_of). */
template<const auto& M>
using ConstantMasked = PatternMatrix<pattern_of<M>, typename damp::remove_cvref_t<decltype(M)>::value_type, ConstantValues<constant_values<M>>>;

/** @brief Whether the store @p S has entry (@p R, @p C) as a term: a store on a pattern where it is not a known 0, a dense one everywhere. */
template<typename S, size_t R, size_t C>
[[nodiscard]] constexpr bool store_holds() {
    if constexpr (is_pattern_matrix<S>) {
        return S::pattern(R, C) != PatternEntry::zero;
    } else {
        return true;
    }
}

/** @brief Whether the store @p S has any entry as a term: a store on a pattern that is all zeros is a product of no code. */
template<typename S>
[[nodiscard]] constexpr bool store_holds_any() {
    if constexpr (is_pattern_matrix<S>) {
        for (size_t i = 0; i < S::NR * S::NC; ++i) {
            if (S::pattern.entries[i] != PatternEntry::zero) {
                return true;
            }
        }
        return false;
    } else {
        return S::rows() * S::cols() > 0;
    }
}

/** @brief Entry @p I of @p v, less the column store @p p's, where @p p holds one. */
template<size_t I, typename S, size_t N, typename T>
constexpr void subtract_column_entry(ColVec<N, T>& v, const S& p) {
    if constexpr (store_holds<S, I, 0>()) {
        v(I) -= store_entry<I, 0>(p);
    } else {
        static_cast<void>(p);
    }
}

/** @brief Entry @p I of @p v, plus the column store @p p's, where @p p holds one. */
template<size_t I, typename S, size_t N, typename T>
constexpr void add_column_entry(ColVec<N, T>& v, const S& p) {
    if constexpr (store_holds<S, I, 0>()) {
        v(I) += store_entry<I, 0>(p);
    } else {
        static_cast<void>(p);
    }
}

/** @brief @p v less entry @p I of the column store @p p, where @p p holds one: @p v itself where it is a constant 0. */
template<size_t I, typename S, typename T>
[[nodiscard]] constexpr T less_column_entry(T v, const S& p) {
    if constexpr (store_holds<S, I, 0>()) {
        return v - store_entry<I, 0>(p);
    } else {
        static_cast<void>(p);
        return v;
    }
}

/** @brief Entry @p I of the column store @p p plus @p v, where @p p holds one: @p v itself where it is a constant 0. */
template<size_t I, typename S, typename T>
[[nodiscard]] constexpr T more_column_entry(T v, const S& p) {
    if constexpr (store_holds<S, I, 0>()) {
        return store_entry<I, 0>(p) + v;
    } else {
        static_cast<void>(p);
        return v;
    }
}

/** @brief subtract_column's entries @p I. */
template<typename S, size_t N, typename T, size_t... I>
constexpr void subtract_column_entries(ColVec<N, T>& v, const S& p, damp::index_sequence<I...> /*entries*/) {
    (subtract_column_entry<I>(v, p), ...);
}

/** @brief add_column's entries @p I. */
template<typename S, size_t N, typename T, size_t... I>
constexpr void add_column_entries(ColVec<N, T>& v, const S& p, damp::index_sequence<I...> /*entries*/) {
    (add_column_entry<I>(v, p), ...);
}

/**
 * @brief @p v − @p p, @p p a column store: a ColVec, every entry, or a column on its pattern (an
 *        operating point that is a constant of the type), whose entries the pattern knows are 0
 *        are no code under any floating-point flags. At constant indices up to
 *        kConstantIndexEntries (core.hpp) on a dense column, a loop past it.
 */
template<typename S, size_t N, typename T>
[[nodiscard]] constexpr ColVec<N, T> minus_column(ColVec<N, T> v, const S& p) {
    if constexpr (!is_pattern_matrix<S> && N > kConstantIndexEntries) {
        for (size_t i = 0; i < N; ++i) {
            v(i) -= p(i, 0);
        }
    } else {
        subtract_column_entries(v, p, damp::make_index_sequence<N>{});
    }
    return v;
}

/** @brief @p v + @p p, @p p a column store, as minus_column. */
template<typename S, size_t N, typename T>
[[nodiscard]] constexpr ColVec<N, T> plus_column(ColVec<N, T> v, const S& p) {
    if constexpr (!is_pattern_matrix<S> && N > kConstantIndexEntries) {
        for (size_t i = 0; i < N; ++i) {
            v(i) += p(i, 0);
        }
    } else {
        add_column_entries(v, p, damp::make_index_sequence<N>{});
    }
    return v;
}

/** @brief A store as the dense matrix it is: a Matrix itself. */
template<size_t R, size_t C, typename T>
[[nodiscard]] constexpr const Matrix<R, C, T>& dense_of(const Matrix<R, C, T>& m) {
    return m;
}

/** @brief A store as the dense matrix it is: a store on a pattern's to_matrix(). */
template<const auto& P, typename T, typename V>
[[nodiscard]] constexpr auto dense_of(const PatternMatrix<P, T, V>& m) {
    return m.to_matrix();
}

/** @brief Whether @p m can be stored in the store `S`: every entry finite, and on a store on a pattern every entry it knows exactly that (PatternMatrix::fits). */
template<typename S, size_t R, size_t C, typename T>
[[nodiscard]] constexpr bool store_admits(const Matrix<R, C, T>& m) {
    if constexpr (is_pattern_matrix<S>) {
        return S::fits(m);
    } else {
        return mat::all_of(m, [](T v) { return damp::isfinite(v); });
    }
}

/** @brief The leading @p R × @p C block of a dense @p m times @p x. */
template<size_t R, size_t C, size_t NR, size_t NC, typename T>
[[nodiscard]] constexpr ColVec<R, T> leading_times(const Matrix<NR, NC, T>& m, const ColVec<C, T>& x) {
    return ColVec<R, T>(m.template block<R, C>(0, 0) * x);
}

/** @brief The leading @p R × @p C block of a store on a pattern times @p x, over its nonzero entries (sparse_mul_leading). */
template<size_t R, size_t C, const auto& P, typename T, typename V>
[[nodiscard]] constexpr ColVec<R, T> leading_times(const PatternMatrix<P, T, V>& m, const ColVec<C, T>& x) {
    return sparse_mul_leading<R, C>(m, x);
}

} // namespace detail
} // namespace damp
