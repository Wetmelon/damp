// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file nonfinite.hpp
 * @brief A NaN and an Inf that reach a guard at run time, for the tests of guards, and tests of
 *        a value's class by its bits.
 *
 * The test runner builds with -ffast-math. -ffinite-math-only lets the compiler assume no NaN or
 * Inf, so a comparison on one it can see (std::numeric_limits<T>::quiet_NaN(), NAN, std::nan(""))
 * may be folded either way once the guard is inlined: g++ -O3 folded a design's NaN refusal into
 * success. These values come from their bits through a volatile, as a sensor's or a config file's
 * would, so nothing about them is known at compile time. −Inf is -runtime_inf<T>().
 *
 * For the same reason std::isfinite, std::isinf and std::isnan fold to a constant there and check
 * nothing: a test asks damp::isfinite, or is_inf and is_nan here, which read the bits.
 */

#include "damp/backend.hpp"

namespace damp::test {

/** @brief A quiet NaN from its bits, read through a volatile so the compiler cannot fold it. */
template<typename T = double>
[[nodiscard]] T runtime_nan() {
    static_assert(damp::is_same_v<T, float> || damp::is_same_v<T, double>, "float or double");
    if constexpr (damp::is_same_v<T, float>) {
        volatile uint32_t bits = 0x7fc00000u;
        return damp::bit_cast<float>(static_cast<uint32_t>(bits));
    } else {
        volatile uint64_t bits = 0x7ff8000000000000ull;
        return damp::bit_cast<double>(static_cast<uint64_t>(bits));
    }
}

/** @brief +Inf from its bits, read through a volatile so the compiler cannot fold it. */
template<typename T = double>
[[nodiscard]] T runtime_inf() {
    static_assert(damp::is_same_v<T, float> || damp::is_same_v<T, double>, "float or double");
    if constexpr (damp::is_same_v<T, float>) {
        volatile uint32_t bits = 0x7f800000u;
        return damp::bit_cast<float>(static_cast<uint32_t>(bits));
    } else {
        volatile uint64_t bits = 0x7ff0000000000000ull;
        return damp::bit_cast<double>(static_cast<uint64_t>(bits));
    }
}

/** @brief Whether @p x is an Inf, read from its bits: std::isinf may fold to false under -ffinite-math-only. */
template<typename T>
[[nodiscard]] constexpr bool is_inf(T x) {
    static_assert(damp::is_same_v<T, float> || damp::is_same_v<T, double>, "float or double");
    if constexpr (damp::is_same_v<T, float>) {
        return (damp::bit_cast<uint32_t>(x) & 0x7fffffffu) == 0x7f800000u;
    } else {
        return (damp::bit_cast<uint64_t>(x) & 0x7fffffffffffffffull) == 0x7ff0000000000000ull;
    }
}

/** @brief Whether @p x is a NaN, read from its bits: std::isnan may fold to false under -ffinite-math-only. */
template<typename T>
[[nodiscard]] constexpr bool is_nan(T x) {
    static_assert(damp::is_same_v<T, float> || damp::is_same_v<T, double>, "float or double");
    if constexpr (damp::is_same_v<T, float>) {
        return (damp::bit_cast<uint32_t>(x) & 0x7fffffffu) > 0x7f800000u;
    } else {
        return (damp::bit_cast<uint64_t>(x) & 0x7fffffffffffffffull) > 0x7ff0000000000000ull;
    }
}

} // namespace damp::test
