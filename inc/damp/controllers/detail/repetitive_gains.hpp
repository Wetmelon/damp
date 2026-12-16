// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/controllers/repetitive.hpp"

/**
 * @file repetitive_gains.hpp
 * @brief Where a RepetitiveController's tuning lives: the period, gain, robustness-filter taps and
 *        lead as members, or as the constants of a `constexpr` design's Law<kRes, T>
 */

namespace damp::detail {

/**
 * @brief A RepetitiveController's tuning as a member: the configuration it was built from
 *
 * @tparam Config design::RepetitiveConfig in the runtime's scalar
 */
template<typename Config, bool Checked = false>
struct RepetitiveGainSet {
    static constexpr bool checked = Checked; ///< A `constexpr` design's, checked where its Law is declared: valid() is true

    Config config{}; ///< The period N, the gain k_rc, the taps of Q and the lead m
};

} // namespace damp::detail
