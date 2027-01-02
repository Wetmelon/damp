// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file named_constant.hpp
 * @brief A constant under a name that holds its type and its numbers (named), so that what a template
 *        forms from one file's kRes is never taken for what it forms from another file's, and the walk
 *        over every number of a constant that it and law_crc share (feed_constants)
 */

#include "damp/backend.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/complex.hpp"
#include "damp/matrix/matrix_traits.hpp"

namespace damp {
namespace detail {

template<typename Sink, typename V>
constexpr void feed_constants(Sink& sink, const V& v);
template<typename Sink, typename... M>
constexpr void feed_constants(Sink& sink, const damp::tuple<M...>& v);

/** @brief feed_constants of each member of an aggregate, in order: what with_members calls. */
template<typename Sink>
struct FeedMembers {
    Sink* sink{nullptr}; ///< The sink fed

    /** @brief Feeds each member. */
    template<typename... M>
    constexpr void operator()(const M&... m) const {
        (feed_constants(*sink, m), ...);
    }
};

/**
 * @brief Feeds @p sink every number of @p v, as law_crc defines them: a floating-point number its bit
 *        pattern, a matrix its size and then its entries row by row, an array and a complex number each
 *        part in order, a struct each member in declaration order, none for one without members, and any other scalar its value
 *
 * A type it cannot walk does not compile, so no number is left out.
 *
 * @tparam Sink Has `little_endian(v, n)`, which takes the value v, whose n low bytes law_crc counts: Crc32, or ConstantDigest
 */
template<typename Sink, typename V>
constexpr void feed_constants(Sink& sink, const V& v) {
    if constexpr (damp::is_floating_point_v<V>) {
        static_assert(sizeof(V) == 4 || sizeof(V) == 8, "A design's numbers are float or double, of 4 or 8 bytes.");
        if constexpr (sizeof(V) == 4) {
            sink.little_endian(damp::bit_cast<uint32_t>(v), 4);
        } else {
            sink.little_endian(damp::bit_cast<uint64_t>(v), 8);
        }
    } else if constexpr (damp::is_integral_v<V> || __is_enum(V)) {
        sink.little_endian(static_cast<uint64_t>(v), 4);
    } else if constexpr (damp::is_complex_v<V>) {
        feed_constants(sink, v.real());
        feed_constants(sink, v.imag());
    } else if constexpr (MatrixLike<V>) {
        sink.little_endian(V::rows(), 4);
        sink.little_endian(V::cols(), 4);
        for (size_t i = 0; i < V::rows(); ++i) {
            for (size_t j = 0; j < V::cols(); ++j) {
                feed_constants(sink, v(i, j));
            }
        }
    } else if constexpr (ArrayParts<V>::value) {
        for (size_t i = 0; i < ArrayParts<V>::size; ++i) {
            feed_constants(sink, v[i]);
        }
    } else if constexpr (damp::is_empty_v<V>) {
        static_cast<void>(v); // a model written as a struct without members, or a lambda that captures nothing: its type says it all
    } else if constexpr (requires { v.law_values(); }) {
        feed_constants(sink, v.law_values()); // a class whose members are private names them
    } else {
        detail::with_members(v, FeedMembers<Sink>{&sink});
    }
}

/** @brief Feeds @p sink the elements of a tuple in order: a composite's terms. */
template<typename Sink, typename... M>
constexpr void feed_constants(Sink& sink, const damp::tuple<M...>& v) {
    [&]<size_t... I>(damp::index_sequence<I...> /*elements*/) {
        (feed_constants(sink, damp::get<I>(v)), ...);
    }(damp::make_index_sequence<sizeof...(M)>{});
}

/** @brief A 64-bit digest of the numbers it is fed, FNV-1a's step on a whole number at a time: a few operations each, where a CRC takes a table read per byte. */
struct ConstantDigest {
    uint64_t state{0xCBF29CE484222325U}; ///< The digest so far

    /** @brief Mixes @p v in, whole; the shift carries its high bits down, which the product alone moves only up. */
    constexpr void little_endian(uint64_t v, size_t /*n*/) {
        state = (state ^ v) * 0x100000001B3U;
        state ^= state >> 32U;
    }
};

/** @brief Feeds @p digest the name of the type @p R, as the compiler spells it: two results may hold the same numbers in two types. */
template<typename R>
constexpr void feed_type_name(ConstantDigest& digest) {
    for (const char c : __PRETTY_FUNCTION__) {
        digest.little_endian(static_cast<uint64_t>(static_cast<unsigned char>(c)), 1);
    }
}

/** @brief The digest of the type and of every number of the constant @p V. */
template<const auto& V>
inline constexpr uint64_t constant_digest = [] {
    ConstantDigest digest{};
    feed_type_name<damp::remove_cvref_t<decltype(V)>>(digest);
    feed_constants(digest, V);
    return digest.state;
}();

/** @brief The constant @p V, under a name that holds its @p Digest (named). */
template<const auto& V, uint64_t Digest>
inline constexpr auto named_constant = V;

/**
 * @brief The constant @p V by the name that holds its type and its numbers: what a template takes in
 *        place of a user's own `static constexpr` object
 *
 * Two files may each have a `static constexpr auto kRes`, of other numbers. A template on a reference
 * to one is a specialization of its own in each file, but g++ 14 gives it external linkage under one
 * name in both: the linker then keeps one file's functions and tables for both, and the second law
 * runs the first one's design (#774). Clang and the other g++ keep them apart. With the digest in the
 * name, two constants have two names, and two copies of one share what they may.
 *
 * Nothing reads the copy at run time but what would have read @p V, so it takes no flash of its own.
 */
template<const auto& V>
[[nodiscard]] consteval const auto& named() {
    return named_constant<V, constant_digest<V>>;
}

} // namespace detail
} // namespace damp
