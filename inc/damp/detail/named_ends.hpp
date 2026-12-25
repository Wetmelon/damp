// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file named_ends.hpp
 * @brief The member that makes a limit option, a softness, and a Bounds take their ends by name alone (NamedEnds)
 */

#include "damp/backend.hpp"
#include "damp/detail/convert.hpp"
#include "damp/matrix/matrix_traits.hpp"

namespace damp::detail {

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wpedantic" // an array of no entries, which g++ and clang have
/** @brief A type of size 0: an empty class has size 1. */
template<typename T>
struct NoSize {
    T none[0]; ///< No entries
};
#pragma GCC diagnostic pop

/**
 * @brief The first member of a type whose two ends are given by name alone: it refuses a value without a name, which
 *        would set the lower end and leave the upper one at its default (#823)
 *
 * Braces give such a value to the first member, and a named end skips it. A constructor of the type's own could not
 * refuse it: the type would then be no aggregate, and take no `{.lower = …}`.
 *
 * It holds a NoSize of the ends' scalar, so a box of up to four floats is still four floats to the ABI. With an empty class
 * as the first member, `[[no_unique_address]]` or not, g++ for Arm prints a note at the calls that pass or return a box, that
 * its ABI changed in GCC 10.1 (-Wpsabi). In an array, so that g++'s -Wpedantic does not look for one of no entries in it.
 *
 * @tparam T The ends' scalar
 * @tparam N The entries of an end: with none, an empty class, so a box of no channels is one too and a law without that limit
 *           holds nothing for it
 */
template<typename T, size_t N = 1>
struct NamedEnds {
    NoSize<T> none[1]; ///< Nothing to set

    constexpr NamedEnds() {} // NOLINT(modernize-use-equals-default): nothing to initialize, and `= default` asks for it

    /** @brief Refuses a number, a column, or a list of them. */
    template<typename... V>
        requires(sizeof...(V) > 0 && ((damp::is_arithmetic_v<V> || MatrixLike<V>) && ...))
    constexpr NamedEnds(const V&... /*values*/) { // NOLINT(google-explicit-constructor): the braces' conversion
        static_assert(sizeof...(V) == 0, "Name each end, {.lower = {...}, .upper = {...}}: a value without a name does not say which end it is for.");
    }

    /** @brief The same in scalar U. */
    template<typename U>
    [[nodiscard]] constexpr NamedEnds<U, N> as() const {
        return {};
    }
};

/** @brief Ends of no entries: nothing to name. */
template<typename T>
struct NamedEnds<T, 0> {
    /** @brief The same in scalar U. */
    template<typename U>
    [[nodiscard]] constexpr NamedEnds<U, 0> as() const {
        return {};
    }
};

/** @brief No member, counted by hand: the count by braces takes its copy for one, and a design's digest and CRC walk past it. */
template<typename T, size_t N>
inline constexpr size_t member_count<NamedEnds<T, N>> = 0;

} // namespace damp::detail

namespace damp::design::detail {
using ::damp::detail::NamedEnds;
} // namespace damp::design::detail
