// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file masked_gains.hpp
 * @brief The masked product a law's tick multiplies its matrices by: a compile-time mask of the
 *        entries a store holds, sparse_mul folded over its set bits, and the stores on it, the
 *        values members or constants of the type
 *
 * A `constexpr` design's Law takes its structure from the design: the entries of each matrix
 * that are not exactly 0 (nonzero_mask). Every product with such a matrix is sparse_mul over that
 * mask, which is expanded at compile time into a sum of the held entries' terms and nothing else.
 * Three stores share it:
 *
 * | Store | Mask | Values |
 * | --- | --- | --- |
 * | `Law<kRes, T>::Dense` | every entry (a dense Matrix, whose product is the full mask's) | members: every entry |
 * | `Law<kRes, T>::Tunable` | nonzero_mask of the design's matrix | members: the held entries only (MaskedMatrix) |
 * | `Law<kRes, T>` | the same | constants of the type, read as literals (ConstantMasked) |
 *
 * An entry off the mask is never written into the code. 0·x is NaN for an infinite x and the sum
 * of −0 and +0 is +0, so a compiler may drop a term of a zero coefficient only under
 * -ffinite-math-only and -fno-signed-zeros; a term that is not in the source needs no flag. A
 * multiply by an exact 1 of a constant store needs none either: x·1 = x under IEEE rules, NaN
 * and −0 included.
 */

#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/core.hpp"

namespace damp {
namespace detail {

/**
 * @brief Which entries of an R × C matrix a gain store holds: one flag per entry, by row
 *
 * A mask is a promise about structure. An entry it leaves out is exactly 0, so the masked
 * product has no term for it and a store on it holds no number for it. A zero that comes from the
 * model (decoupled axes, a chain of integrators, a delay state) stays a zero on any redesign on
 * that model; a zero a weight happened to produce may not, and a store on the mask refuses a gain
 * that needs it.
 */
template<size_t R, size_t C>
struct GainMask {
    damp::array<bool, ((R * C) > 0) ? (R * C) : 1> set{}; ///< By row: whether entry (r, c) is held

    /** @brief Rows. */
    [[nodiscard]] static constexpr size_t rows() { return R; }

    /** @brief Columns. */
    [[nodiscard]] static constexpr size_t cols() { return C; }

    /** @brief Whether entry (@p r, @p c) is held. */
    [[nodiscard]] constexpr bool operator()(size_t r, size_t c) const { return set[(r * C) + c]; }

    /** @brief How many entries are held. */
    [[nodiscard]] constexpr size_t count() const {
        size_t n = 0;
        for (size_t i = 0; i < R * C; ++i) {
            n += set[i] ? size_t{1} : size_t{0};
        }
        return n;
    }

    /** @brief Every entry held: a dense matrix's mask. */
    [[nodiscard]] static constexpr GainMask full() {
        GainMask m{};
        for (size_t i = 0; i < R * C; ++i) {
            m.set[i] = true;
        }
        return m;
    }
};

/**
 * @brief The entries of @p M that are not exactly 0: the structure a `constexpr` design's Law
 *        takes from that matrix. A −0 is 0; an entry of 1e-20 is held like any other.
 *
 * @tparam M A Matrix with static storage, usable in constant expressions
 */
template<const auto& M>
inline constexpr auto nonzero_mask = [] {
    using Stored = damp::remove_cvref_t<decltype(M)>;
    using Value = Stored::value_type;
    GainMask<Stored::rows(), Stored::cols()> mask{};
    for (size_t r = 0; r < Stored::rows(); ++r) {
        for (size_t c = 0; c < Stored::cols(); ++c) {
            mask.set[(r * Stored::cols()) + c] = M(r, c) != Value{0};
        }
    }
    return mask;
}();

/** @brief Every entry of an R × C matrix held: the dense product as a masked one. */
template<size_t R, size_t C>
inline constexpr GainMask<R, C> full_mask = GainMask<R, C>::full();

/** @brief How many entries @p Mask holds: the values a store on it keeps. */
template<const auto& Mask>
inline constexpr size_t mask_count = Mask.count();

/**
 * @brief The index map of `Mask`: its held entries numbered by row, then by column, the order a
 *        store keeps their values in
 *
 * Row r's slots are row_begin[r] … row_begin[r + 1] − 1, in column order; col[k] is the column of
 * slot k; slot[r·C + c] is the slot of entry (r, c), or the count for an entry it does not hold.
 */
template<const auto& Mask>
inline constexpr auto mask_layout = [] {
    using MaskType = damp::remove_cvref_t<decltype(Mask)>;
    constexpr size_t NR = MaskType::rows();
    constexpr size_t NC = MaskType::cols();
    constexpr size_t N = Mask.count();
    struct IndexMap {
        damp::array<size_t, NR + 1>                          row_begin{};
        damp::array<size_t, (N > 0) ? N : 1>                 col{};
        damp::array<size_t, ((NR * NC) > 0) ? (NR * NC) : 1> slot{};
    };
    IndexMap out{};
    size_t   k = 0;
    for (size_t r = 0; r < NR; ++r) {
        out.row_begin[r] = k;
        for (size_t c = 0; c < NC; ++c) {
            if (Mask(r, c)) {
                out.col[k] = c;
                out.slot[(r * NC) + c] = k;
                ++k;
            } else {
                out.slot[(r * NC) + c] = N;
            }
        }
    }
    out.row_begin[NR] = k;
    return out;
}();

/** @brief The held entries of row @p R of @p Mask in its first @p NCol columns: a prefix of the row's slots, which are in column order. */
template<const auto& Mask, size_t R, size_t NCol>
inline constexpr size_t mask_row_leading = [] {
    size_t n = 0;
    for (size_t k = mask_layout<Mask>.row_begin[R]; k < mask_layout<Mask>.row_begin[R + 1]; ++k) {
        n += (mask_layout<Mask>.col[k] < NCol) ? size_t{1} : size_t{0};
    }
    return n;
}();

/**
 * @brief A store's values held as members: one number per entry its mask holds, by row, and no
 *        storage at all for a mask that holds none
 */
template<const auto& Mask, typename T, size_t N = mask_count<Mask>>
struct MaskValues {
    static constexpr bool constant = false; ///< The values are members: a set_gains replaces them
    damp::array<T, N>     values{};         ///< The held entries, by row, then by column
};

/** @brief No entry held: nothing to store (an all-zero matrix, a feedthrough D = 0). */
template<const auto& Mask, typename T>
struct MaskValues<Mask, T, 0> {
    static constexpr bool constant = false; ///< The values are members, of which there are none
};

/**
 * @brief A store's values as constants of the type: @p V's entries, which the product reads as
 *        literals. No storage, and nothing to set.
 *
 * @tparam V An array with static storage, usable in constant expressions: the held entries, by row
 */
template<const auto& V>
struct ConstantMaskValues {
    static constexpr bool        constant = true; ///< The values are the type's
    static constexpr const auto& all = V;         ///< Every held entry, for a read at a run-time index

    /** @brief Held entry @p K, a constant expression. */
    template<size_t K>
    static constexpr auto entry = V[K];
};

/** @brief Held entry @p K of a store's values: a constant expression on a constant store, a member's load otherwise. */
template<size_t K, typename Values>
    requires requires { Values::constant; }
[[nodiscard]] constexpr auto mask_value_at(const Values& v) {
    if constexpr (Values::constant) {
        static_cast<void>(v);
        return Values::template entry<K>;
    } else {
        return v.values[K];
    }
}

/** @brief Held entry @p K of a dense matrix, every entry held: the full mask's slots are its entries by row. */
template<size_t K, size_t R, size_t C, typename T>
[[nodiscard]] constexpr T mask_value_at(const Matrix<R, C, T>& m) {
    return m(K / C, K % C);
}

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
 * @brief The terms of held entries @p Begin + I of @p v, each times its column's entry of `x`:
 *        their sum in column order, with no initial zero (0 for none)
 *
 * A fold over the mask in a function whose parameters are the data, so no product reads a
 * closure's captures through a pointer when the compiler leaves it out of line.
 */
template<const auto& Mask, size_t Begin, typename Values, size_t N, typename T, size_t... I>
[[nodiscard]] constexpr T masked_terms(const Values& v, const ColVec<N, T>& x, damp::index_sequence<I...> /*held*/) {
    if constexpr (sizeof...(I) == 0) {
        static_cast<void>(v);
        static_cast<void>(x);
        return T{0};
    } else {
        return (... + (mask_value_at<Begin + I>(v) * x[mask_layout<Mask>.col[Begin + I]]));
    }
}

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
 * @brief The slots of row @p R of @p Mask in the columns @p Cols takes, in column order: the held
 *        entries a product over part of the columns reads (a law's outer terms, or its others)
 *
 * @tparam Cols One flag per column, with static storage: whether the product reads that column
 */
template<const auto& Mask, const auto& Cols, size_t R>
inline constexpr auto row_slots = [] {
    using MaskType = damp::remove_cvref_t<decltype(Mask)>;
    constexpr size_t NC = MaskType::cols();
    struct Slots {
        damp::array<size_t, (NC > 0) ? NC : 1> slot{};   ///< The slots, in column order
        size_t                                 count{0}; ///< How many
    };
    Slots out{};
    for (size_t k = mask_layout<Mask>.row_begin[R]; k < mask_layout<Mask>.row_begin[R + 1]; ++k) {
        if (Cols[mask_layout<Mask>.col[k]]) {
            out.slot[out.count] = k;
            ++out.count;
        }
    }
    return out;
}();

/** @brief The terms of the slots @p Slots lists, each times its column's entry of @p x (column_entry): their sum in column order, 0 for none. */
template<const auto& Mask, const auto& Slots, typename T, typename Values, typename X, size_t... I>
[[nodiscard]] constexpr T slot_terms(const Values& v, const X& x, damp::index_sequence<I...> /*listed*/) {
    if constexpr (sizeof...(I) == 0) {
        static_cast<void>(v);
        static_cast<void>(x);
        return T{0};
    } else {
        return (... + (mask_value_at<Slots.slot[I]>(v) * column_entry<mask_layout<Mask>.col[Slots.slot[I]]>(x)));
    }
}

/**
 * @brief Row @p R of the masked matrix whose held values are @p v, times @p x, over its first
 *        @p NCol columns: the sum of the held entries' terms in column order, with no term for any
 *        other entry and no initial zero. A row that holds none is 0, whatever @p x holds.
 */
template<const auto& Mask, size_t R, size_t NCol, typename Values, size_t N, typename T>
[[nodiscard]] constexpr T masked_row_times(const Values& v, const ColVec<N, T>& x) {
    return masked_terms<Mask, mask_layout<Mask>.row_begin[R]>(v, x, damp::make_index_sequence<mask_row_leading<Mask, R, NCol>>{});
}

/** @brief Rows @p R of the masked product over the first @p NCol columns, into `out`: one masked_row_times each. */
template<const auto& Mask, size_t NCol, typename Values, size_t NOut, size_t N, typename T, size_t... R>
constexpr void masked_rows(ColVec<NOut, T>& out, const Values& v, const ColVec<N, T>& x, damp::index_sequence<R...> /*rows*/) {
    ((out[R] = masked_row_times<Mask, R, NCol>(v, x)), ...);
}

/**
 * @brief The masked product: the matrix on @p Mask, its held entries' values @p v, times @p x
 *
 * Each row is the sum of its held entries' terms, expanded at compile time over the mask's set
 * bits, so an entry the mask leaves out is no code: no load, no multiply, no add, under any
 * floating-point flags. A row that holds none is exactly 0, even where @p x has an ∞ or a NaN in
 * the columns it does not hold. Each store has a constant index, so a small result stays in
 * registers.
 *
 * @tparam Mask The mask, with static storage (nonzero_mask, full_mask)
 * @param v The held entries' values, by row: a MaskValues (members) or a ConstantMaskValues
 * @param x The vector, one entry per column
 */
template<const auto& Mask, typename Values, size_t N, typename T>
[[nodiscard]] constexpr ColVec<damp::remove_cvref_t<decltype(Mask)>::rows(), T> sparse_mul(const Values& v, const ColVec<N, T>& x) {
    using MaskType = damp::remove_cvref_t<decltype(Mask)>;
    static_assert(N == MaskType::cols(), "The masked product takes a vector with one entry per column.");
    ColVec<MaskType::rows(), T> out{};
    masked_rows<Mask, N>(out, v, x, damp::make_index_sequence<MaskType::rows()>{});
    return out;
}

/**
 * @brief The masked product of the leading @p NRow × @p NCol block: sparse_mul over the held
 *        entries in the first @p NRow rows and @p NCol columns only (an observer's model on the
 *        law's states, without the disturbance's)
 */
template<size_t NRow, size_t NCol, const auto& Mask, typename Values, typename T>
[[nodiscard]] constexpr ColVec<NRow, T> sparse_mul_leading(const Values& v, const ColVec<NCol, T>& x) {
    using MaskType = damp::remove_cvref_t<decltype(Mask)>;
    static_assert(NRow <= MaskType::rows() && NCol <= MaskType::cols(), "The leading block is inside the matrix.");
    ColVec<NRow, T> out{};
    masked_rows<Mask, NCol>(out, v, x, damp::make_index_sequence<NRow>{});
    return out;
}

/**
 * @brief A matrix on a compile-time mask: the values of the entries it holds, and nothing for the
 *        others, which are exactly 0
 *
 * The store of a `constexpr` design's Law: Law<kRes, T>::Tunable holds the values as members (the
 * default @p Values, MaskValues), which a set_gains replaces with any matrix that fits(); Law<kRes, T>
 * holds them as constants of the type (ConstantMaskValues, ConstantMasked). Its product with a
 * vector is sparse_mul over the mask. There is deliberately no `value_type`, so the dense
 * `operator*` for MatrixLike operands cannot pick this up: a product is the masked one or it does
 * not compile.
 *
 * @tparam Mask   The mask (GainMask), with static storage
 * @tparam T      Scalar
 * @tparam Values Where the held values live: MaskValues (members) or ConstantMaskValues
 */
template<const auto& Mask, typename T, typename Values = MaskValues<Mask, T>>
struct MaskedMatrix {
    using MaskType = damp::remove_cvref_t<decltype(Mask)>; ///< The mask's type
    using Scalar = T;                                      ///< The scalar

    static constexpr size_t NR = MaskType::rows();       ///< Rows
    static constexpr size_t NC = MaskType::cols();       ///< Columns
    static constexpr size_t NV = mask_count<Mask>;       ///< Held entries: the values stored
    static constexpr bool   constant = Values::constant; ///< The values are constants of the type

    [[no_unique_address]] Values values{}; ///< The held entries' values, by row, then by column

    constexpr MaskedMatrix() = default;

    /**
     * @brief From `m`: its held entries. An entry of @p m off the mask has no place: one that is
     *        not 0 does not compile when constant-evaluated, and is left out at run time (check
     *        fits() first, as set_gains does).
     */
    constexpr explicit MaskedMatrix(const Matrix<NR, NC, T>& m)
        requires(!Values::constant)
    {
        for (size_t r = 0; r < NR; ++r) {
            for (size_t c = 0; c < NC; ++c) {
                if constexpr (NV > 0) {
                    if (Mask(r, c)) {
                        values.values[mask_layout<Mask>.slot[(r * NC) + c]] = m(r, c);
                        continue;
                    }
                }
                if (m(r, c) != T{0} && damp::is_constant_evaluated()) {
                    detail::refuse_initializer_overflow(); // an entry the mask has no place for
                }
            }
        }
    }

    /** @brief Rows. */
    [[nodiscard]] static constexpr size_t rows() { return NR; }

    /** @brief Columns. */
    [[nodiscard]] static constexpr size_t cols() { return NC; }

    /** @brief Whether entry (@p r, @p c) is held: off the mask it is exactly 0. */
    [[nodiscard]] static constexpr bool held(size_t r, size_t c) { return Mask(r, c); }

    /**
     * @brief Whether @p m can be stored here: every entry finite (damp::isfinite, on the bits) and
     *        every entry off the mask exactly 0
     */
    [[nodiscard]] static constexpr bool fits(const Matrix<NR, NC, T>& m) {
        for (size_t r = 0; r < NR; ++r) {
            for (size_t c = 0; c < NC; ++c) {
                if (!damp::isfinite(m(r, c)) || (!Mask(r, c) && m(r, c) != T{0})) {
                    return false;
                }
            }
        }
        return true;
    }

    /** @brief One entry: its value, or 0 off the mask. */
    [[nodiscard]] constexpr T operator()(size_t r, size_t c) const {
        if constexpr (NV == 0) {
            static_cast<void>(r);
            static_cast<void>(c);
            return T{0};
        } else {
            if (!Mask(r, c)) {
                return T{0};
            }
            const size_t k = mask_layout<Mask>.slot[(r * NC) + c];
            if constexpr (Values::constant) {
                return Values::all[k];
            } else {
                return values.values[k];
            }
        }
    }

    /** @brief The whole matrix, dense: zeros off the mask. */
    [[nodiscard]] constexpr Matrix<NR, NC, T> to_matrix() const {
        Matrix<NR, NC, T> m{};
        for (size_t r = 0; r < NR; ++r) {
            for (size_t c = 0; c < NC; ++c) {
                m(r, c) = (*this)(r, c);
            }
        }
        return m;
    }

    /** @brief The masked product: the held entries' terms and nothing else (sparse_mul). */
    [[nodiscard]] constexpr ColVec<NR, T> operator*(const ColVec<NC, T>& x) const { return sparse_mul<Mask>(values, x); }

    /** @brief The leading @p R × @p C block times @p x, over its held entries (sparse_mul_leading). */
    template<size_t R, size_t C>
    [[nodiscard]] constexpr ColVec<R, T> leading_times(const ColVec<C, T>& x) const {
        return sparse_mul_leading<R, C, Mask>(values, x);
    }
};

/**
 * @brief Row @p R of a gain store times @p x over the columns @p Cols takes: its held entries'
 *        terms there, expanded at compile time as sparse_mul's are, and nothing else
 *
 * A masked store reads its own mask; a dense matrix every entry, the full mask's product (the
 * overload below). @p x is a vector or a reader of one (column_entry), one entry per column. A
 * row split over complementary column sets is the row's terms, each once: a law's outer terms and
 * its others.
 */
template<size_t R, const auto& Cols, const auto& Mask, typename T, typename Values, typename X>
[[nodiscard]] constexpr T store_row_times(const MaskedMatrix<Mask, T, Values>& m, const X& x) {
    return slot_terms<Mask, row_slots<Mask, Cols, R>, T>(m.values, x, damp::make_index_sequence<row_slots<Mask, Cols, R>.count>{});
}

/** @brief store_row_times of a dense matrix: every entry held, the full mask's. */
template<size_t R, const auto& Cols, size_t NR, size_t NC, typename T, typename X>
[[nodiscard]] constexpr T store_row_times(const Matrix<NR, NC, T>& m, const X& x) {
    return slot_terms<full_mask<NR, NC>, row_slots<full_mask<NR, NC>, Cols, R>, T>(m, x, damp::make_index_sequence<row_slots<full_mask<NR, NC>, Cols, R>.count>{});
}

/** @brief Rows @p R of a gain store times @p x, into `out`: store_row_times over every column, one each. */
template<size_t NC, typename S, size_t NOut, typename T, typename X, size_t... R>
constexpr void store_rows_times(ColVec<NOut, T>& out, const S& m, const X& x, damp::index_sequence<R...> /*rows*/) {
    ((out[R] = store_row_times<R, every_column<NC>>(m, x)), ...);
}

/**
 * @brief A gain store times @p x, a vector or a reader of one (column_entry): every row's held
 *        terms, as sparse_mul's, of a vector that need not be built (an observer's anchor, read in
 *        its two pieces)
 */
template<const auto& Mask, typename T, typename Values, typename X>
[[nodiscard]] constexpr ColVec<MaskedMatrix<Mask, T, Values>::NR, T> store_times(const MaskedMatrix<Mask, T, Values>& m, const X& x) {
    ColVec<MaskedMatrix<Mask, T, Values>::NR, T> out{};
    store_rows_times<MaskedMatrix<Mask, T, Values>::NC>(out, m, x, damp::make_index_sequence<MaskedMatrix<Mask, T, Values>::NR>{});
    return out;
}

/** @brief store_times of a dense matrix: every entry held, the full mask's. */
template<size_t NR, size_t NC, typename T, typename X>
[[nodiscard]] constexpr ColVec<NR, T> store_times(const Matrix<NR, NC, T>& m, const X& x) {
    ColVec<NR, T> out{};
    store_rows_times<NC>(out, m, x, damp::make_index_sequence<NR>{});
    return out;
}

/** @brief Entry (@p R, @p C) of a gain store, at indices the compiler knows: the held value, or 0 off a masked store's mask with no load. */
template<size_t R, size_t C, const auto& Mask, typename T, typename Values>
[[nodiscard]] constexpr T store_entry(const MaskedMatrix<Mask, T, Values>& m) {
    if constexpr (Mask(R, C)) {
        return mask_value_at<mask_layout<Mask>.slot[(R * damp::remove_cvref_t<decltype(Mask)>::cols()) + C]>(m.values);
    } else {
        static_cast<void>(m);
        return T{0};
    }
}

/** @brief store_entry of a dense matrix: the entry. */
template<size_t R, size_t C, size_t NR, size_t NC, typename T>
[[nodiscard]] constexpr T store_entry(const Matrix<NR, NC, T>& m) {
    return m(R, C);
}

/** @brief The held entries of @p M, by row, then by column: the values of its constant store. */
template<const auto& M>
inline constexpr auto nonzero_values = [] {
    using Stored = damp::remove_cvref_t<decltype(M)>;
    using Value = Stored::value_type;
    constexpr size_t                    N = mask_count<nonzero_mask<M>>;
    damp::array<Value, (N > 0) ? N : 1> out{};
    size_t                              k = 0;
    for (size_t r = 0; r < Stored::rows(); ++r) {
        for (size_t c = 0; c < Stored::cols(); ++c) {
            if (M(r, c) != Value{0}) {
                out[k] = M(r, c);
                ++k;
            }
        }
    }
    return out;
}();

/** @brief Law<kRes, T>::Tunable's store of the design's matrix `M`: its nonzero entries, as members. */
template<const auto& M>
using MaskedOf = MaskedMatrix<nonzero_mask<M>, typename damp::remove_cvref_t<decltype(M)>::value_type>;

/** @brief Law<kRes, T>'s store of the design's matrix `M`: its nonzero entries, as constants of the type. */
template<const auto& M>
using ConstantMasked = MaskedMatrix<nonzero_mask<M>, typename damp::remove_cvref_t<decltype(M)>::value_type, ConstantMaskValues<nonzero_values<M>>>;

/** @brief Whether @p S is a masked store (MaskedMatrix). */
template<typename S>
inline constexpr bool is_masked_matrix = false;

/** @brief A MaskedMatrix. */
template<const auto& Mask, typename T, typename Values>
inline constexpr bool is_masked_matrix<MaskedMatrix<Mask, T, Values>> = true;

/** @brief Whether the store @p S holds entry (@p R, @p C): a masked store's mask says, a dense one holds every entry. */
template<typename S, size_t R, size_t C>
[[nodiscard]] constexpr bool store_holds() {
    if constexpr (is_masked_matrix<S>) {
        return S::held(R, C);
    } else {
        return true;
    }
}

/** @brief Whether the store @p S holds any entry: a masked store whose mask holds none is a product of no code. */
template<typename S>
[[nodiscard]] constexpr bool store_holds_any() {
    if constexpr (is_masked_matrix<S>) {
        return S::NV > 0;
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
 * @brief @p v − @p p, @p p a column store: a ColVec, every entry, or a masked column (an operating
 *        point that is a constant of the type), whose entries off its mask, exactly 0, are no code
 *        under any floating-point flags. At constant indices up to kConstantIndexEntries (core.hpp)
 *        on a dense column, a loop past it.
 */
template<typename S, size_t N, typename T>
[[nodiscard]] constexpr ColVec<N, T> minus_column(ColVec<N, T> v, const S& p) {
    if constexpr (!is_masked_matrix<S> && N > kConstantIndexEntries) {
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
    if constexpr (!is_masked_matrix<S> && N > kConstantIndexEntries) {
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

/** @brief A store as the dense matrix it is: a masked store's to_matrix(). */
template<const auto& Mask, typename T, typename Values>
[[nodiscard]] constexpr auto dense_of(const MaskedMatrix<Mask, T, Values>& m) {
    return m.to_matrix();
}

/** @brief Whether @p m can be stored in the store `S`: every entry finite, and on a masked store every entry off its mask exactly 0. */
template<typename S, size_t R, size_t C, typename T>
[[nodiscard]] constexpr bool store_admits(const Matrix<R, C, T>& m) {
    if constexpr (is_masked_matrix<S>) {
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

/** @brief The leading @p R × @p C block of a masked @p m times @p x, over its held entries. */
template<size_t R, size_t C, const auto& Mask, typename T, typename Values>
[[nodiscard]] constexpr ColVec<R, T> leading_times(const MaskedMatrix<Mask, T, Values>& m, const ColVec<C, T>& x) {
    return m.template leading_times<R, C>(x);
}

} // namespace detail
} // namespace damp
