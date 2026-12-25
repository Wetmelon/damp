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
        requires(sizeof...(V) > 0 && ((damp::is_arithmetic_v<V> || MatrixLike<V>) && ...))
    constexpr NamedEnds(const V&... /*values*/) { // NOLINT(google-explicit-constructor): the braces' conversion
        static_assert(sizeof...(V) == 0, "Name each end, {.lower = {...}, .upper = {...}}: a value without a name does not say which end it is for.");
    }
};

/** @brief No member, counted by hand: the count by braces takes its copy for one, and a design's digest and CRC walk past it. */
template<>
inline constexpr size_t member_count<NamedEnds> = 0;

} // namespace damp::detail

namespace damp::design::detail {
using ::damp::detail::NamedEnds;
} // namespace damp::design::detail
