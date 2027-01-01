// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/matrix/matrix.hpp"

/**
 * @file pattern_matrix.hpp
 * @brief Holds a matrix whose zeros and ones are known at compile time, so a product with it skips them.
 *
 * Use a `PatternMatrix` for a matrix whose numbers change at run time but whose shape does not: a
 * filter's Jacobian, such as an error-state transition that depends on the attitude, or a
 * measurement matrix that reads a few states. A `SparsityPattern` says at compile time which
 * entries are exactly 0, which are exactly 1, and which are values; the matrix stores the values
 * alone. A product then has no term for a 0 and no multiply for a 1, under any floating-point
 * flags, and neither costs RAM.
 *
 * @par Example
 * @code
 * // F = [1 dt; 0 1], a constant-velocity model whose period dt is measured each tick
 * inline constexpr auto kF = SparsityPattern<2, 2>::identity().value_diagonal(0, 1, 1);
 *
 * PatternMatrix<kF, float> F; // one float of storage, F(0, 1)
 * F.at<0, 1>() = dt;
 * const auto x1 = F * x;                // x₀ + dt·x₁ and x₁: one multiply
 * const auto P1 = quadratic_form(F, P); // F P Fᵀ, exactly symmetric
 * @endcode
 *
 * Pass one where a filter takes a matrix it multiplies by: `eskf.predict(F, dt)`,
 * `eskf.update_innovation(nu, H, R)`, `kf.predict(u, Phi)`, `kf.update(y, C, R)`, or an EKF
 * measurement whose `jacobian(x, u)` returns one. A `ConstMatrix`, whose values are known at compile
 * time too, goes there as well. The pattern must have static storage, such as an `inline constexpr`
 * at namespace scope, since the matrix's type names it. `F(i, j)` and `dense()` read entries
 * for a check or a display, not in a tick.
 *
 * @par Algorithm
 * The product with a vector is expanded at compile time over each row's nonzero entries: a 1 is
 * its column's entry, a value is a load (or a literal) times it, and a 0 is no code. A row with no
 * nonzero entry is exactly 0, even where the vector holds an ∞ or a NaN in the columns it does not
 * read. `quadratic_form(F, S)` forms @f$W = F S@f$ only where @f$F S F^\top@f$ reads it, then the
 * lower triangle of @f$W F^\top@f$, mirrored; a unit row of F copies a row of S.
 */

#include "damp/backend.hpp"
#include "damp/detail/named_constant.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/core.hpp"

namespace damp {

/** @brief Says what an entry of a sparsity pattern is known to be at compile time. */
enum class PatternEntry : uint8_t {
    zero,  ///< Exactly 0: no term
    one,   ///< Exactly 1: no multiply
    value, ///< Known only at run time: one number in the matrix's storage
};

namespace detail {

/** @brief Whether a block fits inside a pattern. One that does not is no constant expression at compile time; at run time the pattern is left as it is. */
[[nodiscard]] constexpr bool pattern_block_inside(size_t r0, size_t c0, size_t nr, size_t nc, size_t rows, size_t cols) {
    if (r0 > rows || nr > rows - r0 || c0 > cols || nc > cols - c0) {
        detail::refuse_initializer_overflow();
        return false;
    }
    return true;
}

} // namespace detail

/**
 * @brief Says which entries of an R × C matrix are exactly 0, exactly 1, or values known only at run time.
 *
 * Build one at compile time by chaining, from all zeros, `SparsityPattern<R, C>{}`, or from the
 * identity. Each call returns the pattern with a part changed:
 * @code
 * // 4 states: two positions, two velocities. F = [I  dt·I; A₂₁ I], dt and A₂₁ known at run time
 * inline constexpr auto kF = SparsityPattern<4, 4>::identity().value_diagonal(0, 2, 2).values(2, 0, 2, 2);
 * @endcode
 *
 * @tparam R Rows
 * @tparam C Columns
 */
template<size_t R, size_t C>
struct SparsityPattern {
    damp::array<PatternEntry, R * C> entries{}; ///< What each entry is, row by row

    /** @brief Returns the number of rows. */
    [[nodiscard]] static constexpr size_t rows() { return R; }
    /** @brief Returns the number of columns. */
    [[nodiscard]] static constexpr size_t cols() { return C; }

    /** @brief Returns what entry (r, c) is known to be. */
    [[nodiscard]] constexpr PatternEntry operator()(size_t r, size_t c) const { return entries[(r * C) + c]; }

    /** @brief Returns the identity's pattern: ones on the main diagonal, zeros elsewhere. */
    [[nodiscard]] static constexpr SparsityPattern identity() { return SparsityPattern{}.unit_diagonal(0, 0, (R < C) ? R : C); }

    /** @brief Returns this pattern with exact ones on @p n entries of a diagonal from (@p r0, @p c0). */
    [[nodiscard]] constexpr SparsityPattern unit_diagonal(size_t r0, size_t c0, size_t n) const {
        SparsityPattern p = *this;
        if (!detail::pattern_block_inside(r0, c0, n, n, R, C)) {
            return p;
        }
        for (size_t i = 0; i < n; ++i) {
            p.entries[((r0 + i) * C) + c0 + i] = PatternEntry::one;
        }
        return p;
    }

    /** @brief Returns this pattern with run-time values on @p n entries of a diagonal from (@p r0, @p c0). */
    [[nodiscard]] constexpr SparsityPattern value_diagonal(size_t r0, size_t c0, size_t n) const {
        SparsityPattern p = *this;
        if (!detail::pattern_block_inside(r0, c0, n, n, R, C)) {
            return p;
        }
        for (size_t i = 0; i < n; ++i) {
            p.entries[((r0 + i) * C) + c0 + i] = PatternEntry::value;
        }
        return p;
    }

    /** @brief Returns this pattern with run-time values on the whole @p nr × @p nc block at (@p r0, @p c0). */
    [[nodiscard]] constexpr SparsityPattern values(size_t r0, size_t c0, size_t nr, size_t nc) const {
        SparsityPattern p = *this;
        if (!detail::pattern_block_inside(r0, c0, nr, nc, R, C)) {
            return p;
        }
        for (size_t i = 0; i < nr; ++i) {
            for (size_t j = 0; j < nc; ++j) {
                p.entries[((r0 + i) * C) + c0 + j] = PatternEntry::value;
            }
        }
        return p;
    }

    /** @brief Returns this pattern with run-time values off the diagonal of the @p n × @p n block at (@p r0, @p c0), its diagonal as it was. */
    [[nodiscard]] constexpr SparsityPattern values_off_diagonal(size_t r0, size_t c0, size_t n) const {
        SparsityPattern p = *this;
        if (!detail::pattern_block_inside(r0, c0, n, n, R, C)) {
            return p;
        }
        for (size_t i = 0; i < n; ++i) {
            for (size_t j = 0; j < n; ++j) {
                if (i != j) {
                    p.entries[((r0 + i) * C) + c0 + j] = PatternEntry::value;
                }
            }
        }
        return p;
    }

    /** @brief Returns how many entries are run-time values: the numbers a `PatternMatrix` on it stores. */
    [[nodiscard]] constexpr size_t value_count() const {
        size_t n = 0;
        for (size_t i = 0; i < R * C; ++i) {
            n += (entries[i] == PatternEntry::value) ? size_t{1} : size_t{0};
        }
        return n;
    }

    /** @brief Returns whether row @p r is exactly the unit row eᵣ, so that row of F·P is row r of P. */
    [[nodiscard]] constexpr bool unit_row(size_t r) const {
        for (size_t c = 0; c < C; ++c) {
            if ((*this)(r, c) != ((c == r) ? PatternEntry::one : PatternEntry::zero)) {
                return false;
            }
        }
        return true;
    }
};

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

/**
 * @brief The layout of @p P's values: for each entry, by row, its place among the entries the pattern
 *        holds as values, which are numbered by row, then by column
 *
 * The one index map every PatternMatrix reads, whether its values are members or constants of the
 * type: the slot of entry (r, c) is pattern_slots<P>[r·C + c] where P(r, c) is a value, and means
 * nothing elsewhere. The columns a row reads are nonzero_columns<P, R>, in column order.
 */
template<const auto& P>
inline constexpr auto pattern_slots = [] {
    using Pattern = damp::remove_cvref_t<decltype(P)>;
    damp::array<size_t, Pattern::rows() * Pattern::cols()> slots{};
    size_t                                                 n = 0;
    for (size_t i = 0; i < Pattern::rows() * Pattern::cols(); ++i) {
        slots[i] = n;
        n += (P.entries[i] == PatternEntry::value) ? size_t{1} : size_t{0};
    }
    return slots;
}();

/** @brief The nonzero columns of row @p R of @p P before column @p NCol: a prefix of nonzero_columns<P, R>, which lists them in column order. */
template<const auto& P, size_t R, size_t NCol>
inline constexpr size_t pattern_row_leading = [] {
    size_t n = 0;
    for (size_t k = 0; k < nonzero_columns<P, R>.n; ++k) {
        n += (nonzero_columns<P, R>.col[k] < NCol) ? size_t{1} : size_t{0};
    }
    return n;
}();

/** @brief Whether each row of a square @p P is a unit row. */
template<const auto& P>
inline constexpr auto pattern_unit_rows = [] {
    using Pattern = damp::remove_cvref_t<decltype(P)>;
    damp::array<bool, Pattern::rows()> unit{};
    for (size_t r = 0; r < Pattern::rows(); ++r) {
        unit[r] = P.unit_row(r);
    }
    return unit;
}();

/** @brief Whether any row of @p P reads each column. */
template<const auto& P>
inline constexpr auto pattern_read_columns = [] {
    using Pattern = damp::remove_cvref_t<decltype(P)>;
    damp::array<bool, Pattern::cols()> read{};
    for (size_t r = 0; r < Pattern::rows(); ++r) {
        for (size_t c = 0; c < Pattern::cols(); ++c) {
            read[c] = read[c] || (P(r, c) != PatternEntry::zero);
        }
    }
    return read;
}();

/**
 * @brief The entries of W = F·S that F S Fᵀ reads, by row: W(i, l) for a unit row l (it is the
 *        result's entry (l, i)), and for the columns of every other row j ≤ i. A unit row of F has no W row.
 */
template<const auto& P>
inline constexpr auto pattern_sandwich_reads = [] {
    constexpr size_t         N = P.rows();
    constexpr auto&          unit = pattern_unit_rows<P>;
    damp::array<bool, N * N> reads{};
    for (size_t i = 0; i < N; ++i) {
        if (unit[i]) {
            continue;
        }
        for (size_t l = 0; l < N; ++l) {
            bool read = unit[l];
            for (size_t j = 0; j <= i; ++j) {
                read = read || (!unit[j] && (P(j, l) != PatternEntry::zero));
            }
            reads[(i * N) + l] = read;
        }
    }
    return reads;
}();

/**
 * @brief A PatternMatrix's values held as members: one number per entry @p P holds as a value, by
 *        row (one unused number when there are none). PatternMatrix's default.
 */
template<const auto& P, typename T>
using PatternValues = damp::array<T, (P.value_count() > 0) ? P.value_count() : 1>;

/** @brief No values and no storage: the members of a store whose pattern holds none (an all-zero gain, a feedthrough D = 0). */
struct NoValues {};

/** @brief A store's values as members (detail::MaskedOf): PatternValues, or NoValues where @p P holds none, so the store costs no RAM. */
template<const auto& P, typename T>
using StoreValues = damp::conditional_t<(P.value_count() > 0), PatternValues<P, T>, NoValues>;

/**
 * @brief A PatternMatrix's values as constants of the type: @p V's entries, which every product reads
 *        as literals. No storage, and nothing to set.
 *
 * @tparam V An array with static storage, usable in constant expressions: the entries the pattern holds as values, by row
 */
template<const auto& V>
struct ConstantValues {
    static constexpr const auto& all = V; ///< Every value, for a read at a run-time index

    static_assert(
        [] {
            for (const auto& v : V) {
                if (!damp::isfinite(v)) {
                    return false;
                }
            }
            return true;
        }(),
        "ConstMatrix, or Law<kRes, T>: an entry of the constant matrix (a matrix of the design) is not finite in its scalar T."
    );

    /** @brief Value @p K, a constant expression in any build. */
    template<size_t K>
    static constexpr auto entry = V[K];

    /** @brief Value @p k, read at a run-time index. */
    [[nodiscard]] constexpr auto operator[](size_t k) const { return V[k]; }
};

/** @brief Whether @p Values holds a PatternMatrix's values as constants of the type (ConstantValues). */
template<typename Values>
inline constexpr bool is_constant_values = false;

/** @brief ConstantValues. */
template<const auto& V>
inline constexpr bool is_constant_values<ConstantValues<V>> = true;

template<const auto& P, typename T = float, typename Values = PatternValues<P, T>>
struct PatternMatrix;

/**
 * @brief Entry @p C of `x`: x[C] of a vector, or x.at<C>() of a reader that forms the entry from
 *        the pieces it reads (a law's deviation from its reference, StateFeedbackCore's), so a masked
 *        product reads a vector that is never built
 */
template<size_t C, typename X>
[[nodiscard]] constexpr auto column_entry(const X& x) {
    if constexpr (requires { x.template at<C>(); }) {
        return x.template at<C>();
    } else {
        return x[C];
    }
}

/**
 * @brief Row @p R of @p m times `x`, over the columns @p Columns lists, the @p I-th of them each:
 *        their terms' sum in column order, with no initial zero (0 for none)
 *
 * Each term is PatternMatrix::times, so a one costs no multiply. A fold over the pattern in a
 * function whose parameters are the data, so no product reads a closure's captures through a
 * pointer when the compiler leaves it out of line.
 *
 * @tparam Columns A column list with static storage, `.n` columns in `.col`: nonzero_columns, or a part of one
 */
template<size_t R, const auto& Columns, typename T, typename M, typename X, size_t... I>
[[nodiscard]] constexpr T pattern_terms(const M& m, const X& x, damp::index_sequence<I...> /*columns*/) {
    if constexpr (sizeof...(I) == 0) {
        static_cast<void>(m);
        static_cast<void>(x);
        return T{0};
    } else {
        return (... + m.template times<R, Columns.col[I]>(column_entry<Columns.col[I]>(x)));
    }
}

/**
 * @brief Row @p R of @p m times @p x over its first @p NCol columns: the terms of its nonzero
 *        entries there in column order, with no term for any other entry and no initial zero. A
 *        row with none is 0, whatever @p x holds.
 */
template<size_t R, size_t NCol, const auto& P, typename T, typename V, typename X>
[[nodiscard]] constexpr T masked_row_times(const PatternMatrix<P, T, V>& m, const X& x) {
    return pattern_terms<R, nonzero_columns<P, R>, T>(m, x, damp::make_index_sequence<pattern_row_leading<P, R, NCol>>{});
}

/** @brief Rows @p R of the masked product over the first @p NCol columns, into `out`: one masked_row_times each. */
template<size_t NCol, size_t NOut, const auto& P, typename T, typename V, typename X, size_t... R>
constexpr void masked_rows(ColVec<NOut, T>& out, const PatternMatrix<P, T, V>& m, const X& x, damp::index_sequence<R...> /*rows*/) {
    ((out[R] = masked_row_times<R, NCol>(m, x)), ...);
}

/**
 * @brief The masked product: @p m times @p x, each row the sum of its nonzero entries' terms
 *
 * Expanded at compile time over the pattern's nonzero entries (nonzero_columns, pattern_slots), so
 * an entry that is exactly 0 is no code: no load, no multiply, no add, under any floating-point
 * flags. A one is its column's entry, with no multiply, and a value its value times it: a load of
 * a member, or a literal where the values are constants of the type. A row with no nonzero entry
 * is exactly 0, even where @p x has an ∞ or a NaN in the columns it does not read. Each store has a
 * constant index, so a small result stays in registers.
 *
 * The product with a vector of every PatternMatrix, and so of every matrix of a `constexpr`
 * design's Law and its ::Tunable (detail::MaskedOf, ConstMatrix).
 *
 * @param m The matrix on its pattern
 * @param x The vector, one entry per column
 */
template<const auto& P, typename T, typename V, size_t N>
constexpr ColVec<damp::remove_cvref_t<decltype(P)>::rows(), T> sparse_mul(const PatternMatrix<P, T, V>& m, const ColVec<N, T>& x) {
    using Pattern = damp::remove_cvref_t<decltype(P)>;
    static_assert(N == Pattern::cols(), "The masked product takes a vector with one entry per column.");
    ColVec<Pattern::rows(), T> out{};
    masked_rows<N>(out, m, x, damp::make_index_sequence<Pattern::rows()>{});
    return out;
}

/**
 * @brief The masked product of the leading @p NRow × @p NCol block: sparse_mul over the nonzero
 *        entries in the first @p NRow rows and @p NCol columns only (an observer's model on the
 *        law's states, without the disturbance's)
 */
template<size_t NRow, size_t NCol, const auto& P, typename T, typename V>
constexpr ColVec<NRow, T> sparse_mul_leading(const PatternMatrix<P, T, V>& m, const ColVec<NCol, T>& x) {
    using Pattern = damp::remove_cvref_t<decltype(P)>;
    static_assert(NRow <= Pattern::rows() && NCol <= Pattern::cols(), "The leading block is inside the matrix.");
    ColVec<NRow, T> out{};
    masked_rows<NCol>(out, m, x, damp::make_index_sequence<NRow>{});
    return out;
}

// The covariance products fold over the pattern's entries in function templates whose parameters
// are the data, not in lambdas: a fold a compiler leaves out of line then reads its operands as
// arguments, not as a closure's captures through a pointer, and none needs to be forced inline.
// A dense operand is read through a pointer to its first entry and a stride, so one function reads
// a vector, a row of a matrix (stride 1), or a column of one (stride: its column count).

/**
 * @brief Row @p R of @p F times the entries base[c·Stride] of its nonzero columns c, the @p I-th
 *        of them each: the sum of the row's nonzero terms and nothing else (0 for none)
 */
template<size_t R, size_t Stride, const auto& P, typename T, typename V, size_t... I>
[[nodiscard]] constexpr T pattern_row_terms(const PatternMatrix<P, T, V>& F, const T* base, damp::index_sequence<I...> /*nonzeros*/) {
    if constexpr (sizeof...(I) == 0) {
        static_cast<void>(F);
        static_cast<void>(base);
        return T{0};
    } else {
        return (... + F.template times<R, nonzero_columns<P, R>.col[I]>(base[nonzero_columns<P, R>.col[I] * Stride]));
    }
}

/** @brief Row @p R of @p F times base[c·Stride]: pattern_row_terms over the row's nonzero columns. */
template<size_t R, size_t Stride, const auto& P, typename T, typename V>
[[nodiscard]] constexpr T pattern_row_dot(const PatternMatrix<P, T, V>& F, const T* base) {
    return pattern_row_terms<R, Stride>(F, base, damp::make_index_sequence<nonzero_columns<P, R>.n>{});
}

/** @brief out[R·Stride] = row @p R of @p F times in[c·Stride], for each row R: F times a vector (Stride 1) or a column of a matrix. */
template<size_t Stride, const auto& P, typename T, typename V, size_t... R>
constexpr void pattern_rows_times(const PatternMatrix<P, T, V>& F, const T* in, T* out, damp::index_sequence<R...> /*rows*/) {
    ((out[R * Stride] = pattern_row_dot<R, Stride>(F, in)), ...);
}

/** @brief Entry (@p R, @p C) of @p F set to @p v where the pattern holds a runtime value there; nothing where it knows the entry. */
template<size_t R, size_t C, const auto& P, typename T, typename V>
constexpr void pattern_set_entry(PatternMatrix<P, T, V>& F, T v) {
    if constexpr (P(R, C) == PatternEntry::value) {
        mat::at<R, C>(F) = v;
    } else {
        static_cast<void>(F);
        static_cast<void>(v);
    }
}

/** @brief Row @p I of @p block into @p F at (@p R0, @p C0), its entries `J`: pattern_set_entry each. */
template<size_t R0, size_t C0, size_t I, const auto& P, typename T, typename V, size_t BR, size_t BC, size_t... J>
constexpr void pattern_set_block_row(PatternMatrix<P, T, V>& F, const Matrix<BR, BC, T>& block, damp::index_sequence<J...> /*columns*/) {
    (pattern_set_entry<R0 + I, C0 + J>(F, block(I, J)), ...);
}

/** @brief Rows @p I of @p block into @p F at (@p R0, @p C0). */
template<size_t R0, size_t C0, const auto& P, typename T, typename V, size_t BR, size_t BC, size_t... I>
constexpr void pattern_set_block(PatternMatrix<P, T, V>& F, const Matrix<BR, BC, T>& block, damp::index_sequence<I...> /*rows*/) {
    (pattern_set_block_row<R0, C0, I>(F, block, damp::make_index_sequence<BC>{}), ...);
}

/** @brief w(I, L) = row @p I of @p F times column @p L of @p S, where F S Fᵀ reads it (pattern_sandwich_reads). */
template<size_t I, size_t L, const auto& P, typename V, size_t N, typename T>
constexpr void sandwich_left_entry(const PatternMatrix<P, T, V>& F, const Matrix<N, N, T>& S, T (&w)[N][N]) {
    if constexpr (pattern_sandwich_reads<P>[(I * N) + L]) {
        w[I][L] = pattern_row_dot<I, N>(F, S.data() + L);
    } else {
        static_cast<void>(F);
        static_cast<void>(S);
        static_cast<void>(w);
    }
}

/** @brief Row @p I of W = F S, the entries @p L that F S Fᵀ reads. */
template<size_t I, const auto& P, typename V, size_t N, typename T, size_t... L>
constexpr void sandwich_left_row(const PatternMatrix<P, T, V>& F, const Matrix<N, N, T>& S, T (&w)[N][N], damp::index_sequence<L...> /*columns*/) {
    (sandwich_left_entry<I, L>(F, S, w), ...);
}

/** @brief The rows @p I of W = F S that F S Fᵀ reads. */
template<const auto& P, typename V, size_t N, typename T, size_t... I>
constexpr void sandwich_left(const PatternMatrix<P, T, V>& F, const Matrix<N, N, T>& S, T (&w)[N][N], damp::index_sequence<I...> /*rows*/) {
    (sandwich_left_row<I>(F, S, w, damp::make_index_sequence<N>{}), ...);
}

/** @brief Entry (@p I, @p J) of F S Fᵀ from W = F S, and its mirror, for J ≤ I; nothing where both rows are unit rows (it is S's own). */
template<size_t I, size_t J, const auto& P, typename V, size_t N, typename T>
constexpr void sandwich_entry(const PatternMatrix<P, T, V>& F, Matrix<N, N, T>& S, const T (&w)[N][N]) {
    constexpr auto& unit = pattern_unit_rows<P>;
    if constexpr (J <= I && !(unit[I] && unit[J])) {
        T v{};
        if constexpr (unit[I]) {
            v = w[J][I];
        } else if constexpr (unit[J]) {
            v = w[I][J];
        } else {
            v = pattern_row_dot<J, 1>(F, w[I]);
        }
        S(I, J) = v;
        if constexpr (J != I) {
            S(J, I) = v;
        }
    } else {
        static_cast<void>(F);
        static_cast<void>(S);
        static_cast<void>(w);
    }
}

/** @brief Row @p I of F S Fᵀ, its entries @p J. */
template<size_t I, const auto& P, typename V, size_t N, typename T, size_t... J>
constexpr void sandwich_row(const PatternMatrix<P, T, V>& F, Matrix<N, N, T>& S, const T (&w)[N][N], damp::index_sequence<J...> /*columns*/) {
    (sandwich_entry<I, J>(F, S, w), ...);
}

/** @brief Rows @p I of F S Fᵀ into S, from W = F S. */
template<const auto& P, typename V, size_t N, typename T, size_t... I>
constexpr void sandwich(const PatternMatrix<P, T, V>& F, Matrix<N, N, T>& S, const T (&w)[N][N], damp::index_sequence<I...> /*rows*/) {
    (sandwich_row<I>(F, S, w, damp::make_index_sequence<N>{}), ...);
}

/**
 * @brief The store that a damp::PatternMatrix is, on the pattern @p P: a user's by the name that holds
 *        its entries (named), and one of the library's own by its own name
 *
 * @tparam P      The pattern
 * @tparam T      Scalar
 * @tparam Values Where the values live: members, the default, or constants of the type (ConstantValues), as a `Law` holds them
 */
template<const auto& P, typename T, typename Values>
struct PatternMatrix {
    using Pattern = damp::remove_cvref_t<decltype(P)>; ///< The pattern's type
    using Scalar = T;                                  ///< The scalar

    static constexpr size_t NR = Pattern::rows(); ///< Rows
    static constexpr size_t NC = Pattern::cols(); ///< Columns
    static constexpr size_t NV = P.value_count(); ///< Entries the pattern holds as values

    static constexpr const Pattern& pattern = P; ///< The pattern

    /** @brief Says whether the values are constants of the type: no storage, nothing to set. */
    static constexpr bool constant = detail::is_constant_values<Values>;

    [[no_unique_address]] Values values{}; ///< The values, by row: members (one unused number when there are none), or constants of the type in no storage

    constexpr PatternMatrix() = default;

    /**
     * @brief Makes the matrix from a dense `m`, keeping the entries the pattern holds as values.
     *
     * An entry the pattern knows has no place: one of `m` that is not what the pattern says, 0 or
     * 1, does not compile when constant-evaluated, and is left out at run time. Check `fits(m)`
     * first, as a `set_gains` does.
     */
    constexpr explicit PatternMatrix(const Matrix<NR, NC, T>& m)
        requires(!constant)
    {
        for (size_t r = 0; r < NR; ++r) {
            for (size_t c = 0; c < NC; ++c) {
                if constexpr (NV > 0) {
                    if (P(r, c) == PatternEntry::value) {
                        values[detail::pattern_slots<P>[(r * NC) + c]] = m(r, c);
                        continue;
                    }
                }
                if (m(r, c) != known(r, c) && damp::is_constant_evaluated()) {
                    detail::refuse_initializer_overflow(); // an entry the pattern has no place for
                }
            }
        }
    }

    /** @brief Returns the number of rows. */
    [[nodiscard]] static constexpr size_t rows() { return NR; }

    /** @brief Returns the number of columns. */
    [[nodiscard]] static constexpr size_t cols() { return NC; }

    /** @brief Returns whether @p m can be stored here: every entry finite, and each entry the pattern knows exactly its 0 or 1. */
    [[nodiscard]] static constexpr bool fits(const Matrix<NR, NC, T>& m) {
        for (size_t r = 0; r < NR; ++r) {
            for (size_t c = 0; c < NC; ++c) {
                if (!damp::isfinite(m(r, c)) || (P(r, c) != PatternEntry::value && m(r, c) != known(r, c))) {
                    return false;
                }
            }
        }
        return true;
    }

    /** @brief Returns entry (@p R, @p C) to write, which must be a value of the pattern: `F.at<0, 1>() = dt;`. */
    template<size_t R, size_t C>
    [[nodiscard]] constexpr T& at()
        requires(!constant)
    {
        static_assert(R < NR && C < NC, "That entry is outside the pattern.");
        static_assert(P(R, C) == PatternEntry::value, "The pattern knows that entry: it has no storage.");
        return values[detail::pattern_slots<P>[(R * NC) + C]];
    }

    /** @brief Returns entry (@p R, @p C), which must be a value of the pattern: a constant expression where the values are constants of the type. */
    template<size_t R, size_t C>
    [[nodiscard]] constexpr T at() const {
        static_assert(R < NR && C < NC, "That entry is outside the pattern.");
        static_assert(P(R, C) == PatternEntry::value, "The pattern knows that entry: it has no value.");
        return value<detail::pattern_slots<P>[(R * NC) + C]>();
    }

    /** @brief Returns entry (r, c), read at run time, for a check or a display rather than a tick. */
    [[nodiscard]] constexpr T operator()(size_t r, size_t c) const {
        switch (P(r, c)) {
            case PatternEntry::zero:
                return T{0};
            case PatternEntry::one:
                return T{1};
            default:
                if constexpr (NV == 0) {
                    return T{0}; // no entry is a value
                } else {
                    return values[detail::pattern_slots<P>[(r * NC) + c]];
                }
        }
    }

    /** @brief Returns the whole matrix, dense, for a check or a display rather than a tick. */
    constexpr Matrix<NR, NC, T> dense() const {
        Matrix<NR, NC, T> m{};
        for (size_t r = 0; r < NR; ++r) {
            for (size_t c = 0; c < NC; ++c) {
                m(r, c) = (*this)(r, c);
            }
        }
        return m;
    }

    /** @brief Writes the values of the block at (@p R0, @p C0) from `block`, skipping the entries the pattern knows. */
    template<size_t R0, size_t C0, size_t BR, size_t BC>
    constexpr void set_block(const Matrix<BR, BC, T>& block)
        requires(!constant)
    {
        static_assert(R0 + BR <= NR && C0 + BC <= NC, "The block does not fit inside the pattern.");
        detail::pattern_set_block<R0, C0>(*this, block, damp::make_index_sequence<BR>{});
    }

    /** @brief Returns entry (@p R, @p C) times `v`: `v` itself for a 1, with no multiply, and 0 for a 0. */
    template<size_t R, size_t C>
    [[nodiscard]] constexpr T times(T v) const {
        static_assert(R < NR && C < NC, "That entry is outside the pattern.");
        if constexpr (P(R, C) == PatternEntry::zero) {
            return T{0};
        } else if constexpr (P(R, C) == PatternEntry::one) {
            return v;
        } else {
            return value<detail::pattern_slots<P>[(R * NC) + C]>() * v;
        }
    }

    /**
     * @brief Returns row @p R times a vector that `read` gives entry by entry: the sum of the row's nonzero terms alone.
     *
     * `read` is called with each column the row reads, as an `integral_constant`, so it can form
     * the entry from parts with no vector built.
     */
    template<size_t R, typename Read>
    [[nodiscard]] constexpr T row_dot(const Read& read) const {
        return row_read<R>(read, damp::make_index_sequence<detail::nonzero_columns<P, R>.n>{});
    }

    /** @brief Multiplies a vector by this matrix, with a term for each nonzero entry alone. */
    constexpr ColVec<NR, T> operator*(const ColVec<NC, T>& x) const { return detail::sparse_mul(*this, x); }

    /** @brief Multiplies a dense matrix by this one, column by column, with the pattern's terms alone. */
    template<size_t K>
    constexpr Matrix<NR, K, T> operator*(const Matrix<NC, K, T>& m) const {
        Matrix<NR, K, T> out{detail::unfilled}; // every entry written
        for (size_t l = 0; l < K; ++l) {
            detail::pattern_rows_times<K>(*this, m.data() + l, out.data() + l, damp::make_index_sequence<NR>{});
        }
        return out;
    }

private:
    /** @brief Value @p K, by the layout's numbering: a member's load, or a constant of the type. */
    template<size_t K>
    [[nodiscard]] constexpr T value() const {
        if constexpr (constant) {
            return Values::template entry<K>;
        } else {
            return values[K];
        }
    }

    /** @brief What the pattern knows entry (@p r, @p c) to be: 1 for a one, 0 otherwise. */
    [[nodiscard]] static constexpr T known(size_t r, size_t c) { return (P(r, c) == PatternEntry::one) ? T{1} : T{0}; }

    /** @brief row_dot over the row's nonzero columns @p I. */
    template<size_t R, typename Read, size_t... I>
    [[nodiscard]] constexpr T row_read(const Read& read, damp::index_sequence<I...> /*nonzeros*/) const {
        if constexpr (sizeof...(I) == 0) {
            static_cast<void>(read);
            return T{0};
        } else {
            return (... + times<R, detail::nonzero_columns<P, R>.col[I]>(read(damp::integral_constant<size_t, detail::nonzero_columns<P, R>.col[I]>{})));
        }
    }
};

} // namespace detail

/**
 * @brief Holds a matrix on a sparsity pattern, storing its values alone, so a product has no term for a 0 and no multiply for a 1.
 *
 * For a matrix whose numbers change every tick but whose shape does not: an error-state Jacobian
 * that depends on the attitude, or a measurement Jacobian. Set a value with `F.at<i, j>() = v`, or
 * a block of them with `set_block`; an entry the pattern knows has no storage to set. A matrix
 * whose numbers are known at compile time as well is a `ConstMatrix`. It is not a `Matrix`: it
 * multiplies a `ColVec` or a `Matrix` (`F * x`, `F * M`), and `dense()` gives the dense matrix
 * for anything else.
 *
 * @code
 * inline constexpr auto kF = SparsityPattern<2, 2>::identity().value_diagonal(0, 1, 1);
 * PatternMatrix<kF, float> F;
 * F.at<0, 1>() = dt;
 * const auto y = F * x; // y₀ = x₀ + dt·x₁, y₁ = x₁
 * @endcode
 *
 * A `constexpr` design's `Law` stores its matrices this way: the `Law` holds the design's nonzeros
 * as constants of its type, which every product reads as literals, and its `::Tunable` holds them
 * as members, which `set_gains` retunes.
 *
 * @tparam P The pattern, with static storage and usable in constant expressions
 * @tparam T Scalar, float by default
 */
template<const auto& P, typename T = float>
using PatternMatrix = detail::PatternMatrix<detail::named<P>(), T>;

/** @brief Returns A Hᵀ for a dense A and a `PatternMatrix` H, with H's terms alone. */
template<const auto& P, typename T, typename V, size_t K, size_t NC>
constexpr Matrix<K, detail::PatternMatrix<P, T, V>::NR, T> times_transpose(const Matrix<K, NC, T>& a, const detail::PatternMatrix<P, T, V>& h) {
    static_assert(NC == detail::PatternMatrix<P, T, V>::NC, "A Hᵀ needs A with as many columns as H.");
    constexpr size_t NR = detail::PatternMatrix<P, T, V>::NR;
    Matrix<K, NR, T> out{detail::unfilled}; // every entry written
    for (size_t i = 0; i < K; ++i) {
        detail::pattern_rows_times<1>(h, a.data() + (i * NC), out.data() + (i * NR), damp::make_index_sequence<NR>{});
    }
    return out;
}

/**
 * @brief Replaces a symmetric S with F S Fᵀ in place, skipping every multiply the pattern can.
 *
 * S must be exactly symmetric, as `quadratic_form`'s X: its entries are read from either triangle.
 * The result is exactly symmetric, and no copy of S is made.
 *
 * @par Algorithm
 * @f$W = F S@f$ is computed first, only where it is read, and only then is S written. A unit row
 * of F has no row of W: it is that row of S. Only the lower triangle is computed. An entry of the
 * result in a unit row l and another row i is @f$W_{il}@f$, which other rows usually read anyway,
 * and an entry in two unit rows is the one already there. That sharing is most of what a symbolic
 * common-subexpression pass finds.
 *
 * @tparam P F's pattern, square
 */
template<const auto& P, typename V, size_t N, typename T>
constexpr void quadratic_form_in_place(const detail::PatternMatrix<P, T, V>& F, Matrix<N, N, T>& S) {
    static_assert(P.rows() == N && P.cols() == N, "F S Fᵀ takes a square F of S's size.");
    T w[N][N]; // written before it is read, only where the result reads it
    detail::sandwich_left(F, S, w, damp::make_index_sequence<N>{});
    detail::sandwich(F, S, w, damp::make_index_sequence<N>{});
}

namespace detail {

/**
 * @brief The sparsity pattern of a constant matrix `M`: its exact zeros and ones, and every other
 *        entry a value. A −0 is 0; an entry of 1e-20 is a value like any other. The structure of a
 *        `constexpr` design's Law<kRes, T> (ConstMatrix).
 */
template<const auto& M>
inline constexpr auto pattern_of = [] {
    using Stored = damp::remove_cvref_t<decltype(M)>;
    using Value = Stored::value_type;
    SparsityPattern<Stored::rows(), Stored::cols()> p{};
    for (size_t r = 0; r < Stored::rows(); ++r) {
        for (size_t c = 0; c < Stored::cols(); ++c) {
            const Value v = M(r, c);
            p.entries[(r * Stored::cols()) + c] = (v == Value{0}) ? PatternEntry::zero : ((v == Value{1}) ? PatternEntry::one : PatternEntry::value);
        }
    }
    return p;
}();

/**
 * @brief The entries of a constant matrix `M` that are not exactly 0, every one a value: the
 *        structure of a `constexpr` design's Law<kRes, T>::Tunable (detail::MaskedOf)
 *
 * An exact 1 stays a value, because a retune may move it: a zero is the only structural promise a
 * design makes. A −0 is 0; an entry of 1e-20 is held like any other.
 */
template<const auto& M>
inline constexpr auto nonzero_pattern = [] {
    using Stored = damp::remove_cvref_t<decltype(M)>;
    using Value = Stored::value_type;
    SparsityPattern<Stored::rows(), Stored::cols()> p{};
    for (size_t r = 0; r < Stored::rows(); ++r) {
        for (size_t c = 0; c < Stored::cols(); ++c) {
            p.entries[(r * Stored::cols()) + c] = (M(r, c) == Value{0}) ? PatternEntry::zero : PatternEntry::value;
        }
    }
    return p;
}();

/** @brief The entries of a constant matrix `M` that pattern_of<M> holds as values, by row, then by column: the constants of its store (ConstMatrix). */
template<const auto& M>
inline constexpr auto constant_values = [] {
    using Stored = damp::remove_cvref_t<decltype(M)>;
    using Value = Stored::value_type;
    constexpr size_t                    N = pattern_of<M>.value_count();
    damp::array<Value, (N > 0) ? N : 1> out{};
    size_t                              k = 0;
    for (size_t r = 0; r < Stored::rows(); ++r) {
        for (size_t c = 0; c < Stored::cols(); ++c) {
            if (pattern_of<M>(r, c) == PatternEntry::value) {
                out[k] = M(r, c);
                ++k;
            }
        }
    }
    return out;
}();

/** @brief Whether M is a PatternMatrix, its values members or constants of the type. */
template<typename M>
inline constexpr bool is_pattern_matrix = false;

/** @brief A PatternMatrix. */
template<const auto& P, typename T, typename V>
inline constexpr bool is_pattern_matrix<PatternMatrix<P, T, V>> = true;

/** @brief An R × C PatternMatrix of scalar T, its values members or constants (a ConstMatrix): what a PatternMeasurement's jacobian(x, u) returns. */
template<typename M, size_t R, size_t C, typename T>
concept pattern_matrix_of = is_pattern_matrix<M> && damp::is_same_v<typename M::Scalar, T> && (M::NR == R) && (M::NC == C);

/**
 * @brief An R × C matrix of scalar T that a filter's tick takes from its caller and multiplies by: a
 *        PatternMatrix, a ConstMatrix, or whatever converts to the dense Matrix (a RowVec, a view)
 *
 * Every such argument is one function template on this concept, so a structured matrix goes wherever
 * a dense one does. The tick reads it as a tick_matrix_t.
 */
template<typename M, size_t R, size_t C, typename T>
concept tick_matrix_of = pattern_matrix_of<M, R, C, T> || damp::convertible_to<const M&, Matrix<R, C, T>>;

/** @brief What a tick's products read a tick_matrix_of as: a PatternMatrix as it is, and anything else as the dense Matrix. */
template<typename M, size_t R, size_t C, typename T>
using tick_matrix_t = damp::conditional_t<is_pattern_matrix<M>, M, Matrix<R, C, T>>;

} // namespace detail

/** @brief Returns F S Fᵀ for a symmetric S, exactly symmetric, as `quadratic_form_in_place` makes it on a copy. */
template<const auto& P, typename V, size_t N, typename T>
constexpr Matrix<N, N, T> quadratic_form(const detail::PatternMatrix<P, T, V>& F, const Matrix<N, N, T>& S) {
    Matrix<N, N, T> out = S;
    quadratic_form_in_place(F, out);
    return out;
}

} // namespace damp
