// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file nonfinite.hpp
 * @brief A NaN and an Inf that reach a guard at run time, for the tests of guards.
 *
 * The test runner builds with -ffast-math. -ffinite-math-only lets the compiler assume no NaN or
 * Inf, so a comparison on one it can see (std::numeric_limits<T>::quiet_NaN(), NAN, std::nan(""))
 * may be folded either way once the guard is inlined: g++ -O3 folded a design's NaN refusal into
 * success. These values come from their bits through a volatile, as a sensor's or a config file's
 * would, so nothing about them is known at compile time. −Inf is -runtime_inf<T>().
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

} // namespace damp::test
