// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/controllers/repetitive.hpp"

/**
 * @file repetitive_gains.hpp
 * @brief Where a RepetitiveController's tuning lives: the period, gain, robustness-filter taps and
 *        lead as members, or as the constants of a `constexpr` design's Law<kRes, T>; and the
 *        period at a fundamental, which the design and set_frequency compute
 */

#include "damp/backend.hpp"
#include "damp/detail/law.hpp"
#include "damp/math/math.hpp"

namespace damp::detail {

/**
 * @brief N = round(2π/(ω₀·Ts)), the samples per period of a fundamental @p w0 [rad/s] at @p Ts [s],
 *        or 0 (an invalid period) when either is not finite and positive or the ratio overflows
 */
template<typename T>
[[nodiscard]] constexpr size_t repetitive_period(T w0, T Ts) {
    // finite_positive refuses NaN under -ffast-math too; the cap keeps the size_t cast defined.
    if (!damp::finite_positive(w0) || !damp::finite_positive(Ts)) {
        return 0;
    }
    const T ratio = (T{2} * damp::numbers::pi_v<T>) / (w0 * Ts);
    if (!damp::isfinite(ratio) || !(ratio < static_cast<T>(damp::numeric_limits<size_t>::max() / 2))) {
        return 0;
    }
    return static_cast<size_t>(ratio + static_cast<T>(0.5)); // round to nearest
}

/**
 * @brief A RepetitiveController's tuning as a member: the gains it was built from, and the sample
 *        period they are at
 *
 * @tparam Gains design::RepetitiveGains in the runtime's scalar
 */
template<typename Gains, Checked C = Checked::at_run_time>
struct RepetitiveGainSet {
    static constexpr Checked checked = C; ///< Where its design is checked: where_declared for a `constexpr` design's Law, whose valid() is true

    Gains                  gains{}; ///< The period N, the gain k_rc, the taps of Q and the lead m
    typename Gains::scalar Ts{};    ///< [s] The tick's period, which set_frequency reads the period at
};

} // namespace damp::detail

namespace damp::design::detail {
using ::damp::detail::repetitive_period;
} // namespace damp::design::detail
