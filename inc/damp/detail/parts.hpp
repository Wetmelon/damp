// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file parts.hpp
 * @brief The set of parts a type holds beyond its base, in place of bool template parameters: an enum
 *        class whose values are bits, combined with | and read with has()
 *
 * A template parameter is never a bool (AGENTS.md, Code style): `HeldObserver<…, true, false>` says
 * nothing where it is read. What a store or a result holds is one parameter of a parts enum, each part
 * a bit named for what it holds, and `none` the empty set:
 * @code
 * enum class ObserverParts : uint8_t { none = 0, box = 1U << 0, whitener = 1U << 1 };
 * template<>
 * inline constexpr bool is_parts<ObserverParts> = true;
 *
 * HeldObserver<NX, NU, NY, T, OP, ObserverParts::box | part_if(kKalman, ObserverParts::whitener)>
 * static constexpr bool boxed = has(Parts, ObserverParts::box);
 * @endcode
 * A choice between two behaviors is a two-valued enum class named for the choice instead.
 */

#include "damp/backend.hpp"

namespace damp {

namespace detail {

/** @brief Marks an enum class whose values are bits of a set of parts, which enables |, &, has(), and part_if() on it. */
template<typename E>
inline constexpr bool is_parts = false;

/** @brief An enum class marked as a set of parts (is_parts). */
template<typename E>
concept PartsEnum = is_parts<E>;

/** @brief The set of the parts in @p a and those in @p b. */
template<PartsEnum E>
[[nodiscard]] constexpr E operator|(E a, E b) {
    return static_cast<E>(static_cast<unsigned>(a) | static_cast<unsigned>(b));
}

/** @brief The set of the parts in both @p a and @p b. */
template<PartsEnum E>
[[nodiscard]] constexpr E operator&(E a, E b) {
    return static_cast<E>(static_cast<unsigned>(a) & static_cast<unsigned>(b));
}

/** @brief Whether the set @p parts holds every part of @p part. */
template<PartsEnum E>
[[nodiscard]] constexpr bool has(E parts, E part) {
    return (static_cast<unsigned>(parts) & static_cast<unsigned>(part)) == static_cast<unsigned>(part);
}

/** @brief @p part where @p held, else the empty set: the one place a condition becomes a part. */
template<PartsEnum E>
[[nodiscard]] constexpr E part_if(bool held, E part) {
    return held ? part : E{};
}

} // namespace detail

namespace design::detail {

using ::damp::detail::has;     // a design reads the parts its result holds, PIDResult<T, Holds::point>
using ::damp::detail::part_if; // and forms them from its options

} // namespace design::detail

} // namespace damp
