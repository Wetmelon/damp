// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file field.hpp
 * @brief What an option's field with one entry per input, state, or output takes: a flat braced
 *        list, or a bare number for one entry
 *
 * A type adopts it with a field that a number initializes (ListField, or a ColVec) and deduction
 * guides that take each field as a list, `const S (&)[N]`, or as a FieldValue, with
 * field_size<V> and field_scalar_t<V> where a list gives N and S (ActuatorLimits, OperatingPoint).
 *
 * A guide reads the fields by position, not by name, and one guide switches off the compiler's own
 * deduction by name. So a type takes guides only where position tells its fields apart: the two ends
 * of a limit have one size, and an OperatingPoint writes `{}` for a field it skips. Fields sized by
 * a list of indices ahead of them take one guide, with FieldBraces for the braces (OutputLimits), and
 * one more per list that may follow the first (StateLimits::outer).
 */

#include "damp/backend.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/core.hpp"
#include "damp/matrix/matrix_traits.hpp"

namespace damp::design::detail {

/** @brief A bare number. */
template<typename V>
concept FieldNumber = damp::is_arithmetic_v<V>;

/** @brief A list of one entry, which `{x}` and a bare `x` both give. */
template<typename T>
struct OneEntry {
    T value{}; ///< The entry

    constexpr OneEntry() = default;
    constexpr OneEntry(T v) : value(v) {} // NOLINT(google-explicit-constructor): the field's bare number

    /** @brief The entry, as an array's [0]. */
    [[nodiscard]] constexpr const T& operator[](size_t /*i*/) const { return value; }
    /** @brief The entry, writable. */
    [[nodiscard]] constexpr T& operator[](size_t /*i*/) { return value; }
};

/** @brief A field written as a flat braced list whose length gives N: a C array, and for one entry a OneEntry, which takes a bare number too. */
template<size_t N, typename T>
using ListField = damp::conditional_t<N == 1, OneEntry<T>, T[N]>;

/** @brief @p T, for each index of a list. */
template<size_t /*I*/, typename T>
using entry_t = T;

/**
 * @brief The end of a limit on several entries, which braces fill whole or not at all: an array would take a list
 *        shorter than it, where the size is spelled, and set the rest to 0, a limit that nobody wrote
 */
template<typename T, typename Indices>
struct EndList;
template<typename T, size_t... I>
struct EndList<T, damp::index_sequence<I...>> {
    T entries[sizeof...(I)]{}; ///< The entries

    constexpr EndList(entry_t<I, T>... v) : entries{v...} {} // NOLINT(google-explicit-constructor): the field's braces

    /** @brief Refuses a list with too few entries, and a bare number. */
    template<FieldNumber... V>
        requires(sizeof...(V) > 0 && sizeof...(V) < sizeof...(I))
    constexpr EndList(V... /*v*/) { // NOLINT(google-explicit-constructor): the braces' conversion
        static_assert(sizeof...(V) == sizeof...(I), "A limit's end has one entry for each input, state, or parameter that it bounds: .lower = {...} with as many as the option's size.");
    }

    /** @brief The entry @p i, as an array's. */
    [[nodiscard]] constexpr const T& operator[](size_t i) const { return entries[i]; }
    /** @brief The entry @p i, writable. */
    [[nodiscard]] constexpr T& operator[](size_t i) { return entries[i]; }
};

/** @brief A limit's end, .lower or .upper: a ListField whose list is whole. */
template<size_t N, typename T>
using EndField = damp::conditional_t<N == 1, OneEntry<T>, EndList<T, damp::make_index_sequence<N>>>;

/**
 * @brief The first member of a type whose two ends are given by name alone: it refuses a value without a name, which
 *        would set the lower end and leave the upper one at its default (#823)
 *
 * Braces give such a value to the first member, and a named end skips it. A constructor of the type's own could not
 * refuse it: the type would then be no aggregate, and take no `{.lower = …}`.
 */
struct NamedEnds {
    constexpr NamedEnds() = default;

    /** @brief Refuses a number, a column, or a list of them. */
    template<typename... V>
        requires(sizeof...(V) > 0 && ((FieldNumber<V> || MatrixLike<V>) && ...))
    constexpr NamedEnds(const V&... /*values*/) { // NOLINT(google-explicit-constructor): the braces' conversion
        static_assert(sizeof...(V) == 0, "Name each end, {.lower = {...}, .upper = {...}}: a value without a name does not say which end it is for.");
    }
};

/** @brief An end left out, @p mark on every entry (end_left_out). */
template<size_t N, typename T>
[[nodiscard]] constexpr EndField<N, T> no_end(T mark) {
    return [mark]<size_t... I>(damp::index_sequence<I...>) { return EndField<N, T>{(static_cast<void>(I), mark)...}; }(damp::make_index_sequence<N>{});
}

/**
 * @brief A field left out ahead of one given, written `{}`: `OperatingPoint{.x = {}, .u = {…}}`; and
 *        the fields after the last one given
 */
struct NotGiven {
    /** @brief The empty column of the field left out. */
    template<typename T>
    constexpr operator ColVec<0, T>() const { // NOLINT(google-explicit-constructor): the field's `{}`
        return ColVec<0, T>{};
    }
};

/** @brief What a guide takes for a field that is no braced list: a number, a column in hand, or NotGiven. */
template<typename V>
concept FieldValue = FieldNumber<V> || damp::is_same_v<V, NotGiven> || (MatrixLike<V> && V::cols() == 1);

/** @brief The size and the scalar of the field's value @p V: 0 entries and void for braces, which say neither. */
template<typename V>
struct FieldTraits {
    static constexpr size_t size = 0; ///< Entries
    using scalar = void;              ///< Scalar: another field's
};

/** @brief A column in hand. */
template<MatrixLike V>
struct FieldTraits<V> {
    static constexpr size_t size = V::rows(); ///< Entries
    using scalar = V::value_type;             ///< Scalar
};

/** @brief A number: one entry, double for an integer. */
template<FieldNumber V>
struct FieldTraits<V> {
    static constexpr size_t size = 1;   ///< Entries
    using scalar = literal_scalar_t<V>; ///< Scalar
};

/** @brief The entries of the FieldValue @p V. */
template<typename V>
inline constexpr size_t field_size = FieldTraits<V>::size;

/** @brief The scalar of the FieldValue @p V. */
template<typename V>
using field_scalar_t = FieldTraits<V>::scalar;

/** @brief What a limit's guide takes for an end beside one of @p N entries that is no braced list: a number beside one entry, or `{}`. */
template<typename V, size_t N>
concept LimitEnd = damp::is_same_v<V, NotGiven> || (N == 1 && FieldNumber<V>);

/** @brief The scalar of a limit with an end in @p S and the LimitEnd @p V: the one both convert to. */
template<typename S, typename V>
using end_scalar_t = damp::common_type_t<S, damp::conditional_t<damp::is_same_v<V, NotGiven>, S, field_scalar_t<V>>>;

/** @brief The first of the scalars @p S that is not void, a field left out: void with none. */
template<typename... S>
struct FirstScalar {
    using type = void; ///< The scalar
};

/** @brief The first scalar, or the first of the rest. */
template<typename S, typename... Rest>
struct FirstScalar<S, Rest...> {
    using type = damp::conditional_t<damp::is_same_v<S, void>, typename FirstScalar<Rest...>::type, S>; ///< The scalar
};

/** @brief The scalar of the first field given. */
template<typename... S>
using first_scalar_t = FirstScalar<S...>::type;

/**
 * @brief A field of Unspelled and of FieldBraces: takes any value, a list, or a matrix literal in braces, so that
 *        braces naming any spec's fields, nested to any depth a value is written in, reach the
 *        refusal
 */
struct AnyField {
    constexpr AnyField() = default;

    /** @brief From any value (`.R = 0.5`, `.K = K`), or a list of them in braces (`.R = {0.5}`, `.Q = {1.0, 2.0}`). */
    template<typename... V>
        requires(sizeof...(V) > 0)
    constexpr AnyField(const V&... values) { // NOLINT(google-explicit-constructor): the braces' conversion
        (static_cast<void>(values), ...);
    }

    /** @brief From a matrix literal's rows in braces: `.Q = {{1.0, 0.0}, {0.0, 1.0}}`, `.R = {{0.1}}`. */
    template<typename V, size_t... N>
    constexpr AnyField(const V (&... rows)[N]) { // NOLINT(google-explicit-constructor): the braces' conversion
        (static_cast<void>(rows), ...);
    }

    /** @brief From matrix literals in one more pair of braces: `.Q = {{{1.0, 0.0}, {0.0, 1.0}}}`. */
    template<typename V, size_t... R, size_t... C>
    constexpr AnyField(const V (&... blocks)[R][C]) { // NOLINT(google-explicit-constructor): the braces' conversion
        (static_cast<void>(blocks), ...);
    }
};

/**
 * @brief What a guide takes for braces after a list of N indices, which gives the size: a list of
 *        up to N + 2 entries, a Softness by its fields, or `{}`
 */
template<size_t N>
struct FieldBraces {
    AnyField lower{};   ///< Softness::lower, or the list's first entry
    AnyField upper{};   ///< Softness::upper, or its second
    AnyField rest[N]{}; ///< The other entries
};

} // namespace damp::design::detail

namespace damp::detail {

/** @brief No member, counted by hand: the count by braces takes its copy for one, and a design's digest and CRC walk past it. */
template<>
inline constexpr size_t member_count<design::detail::NamedEnds> = 0;

} // namespace damp::detail
