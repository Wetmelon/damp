// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file sampled_options.hpp
 * @brief Sets what a sampled simulation records, and makes its ticks fire late.
 *
 * `simulate_sampled`, `simulate_lti_siso`, `simulate_multirate`, and the two-rate simulations take
 * these options after the time span, in any order, at most one of each kind, beside
 * `design::InputDelay`, the time from a tick's reading to its command reaching the plant, and
 * `design::OperatingPoint`, whose `.u` the plant holds until the first command arrives.
 */

#include <cstddef>
#include <cstdint>

#include "damp/design/options.hpp"
#include "damp/systems/operating_point.hpp" // design::OperatingPoint

namespace damp::design {

/**
 * @struct LogStride
 * @brief Records every n-th integration step of a sampled simulation, and the last of each control period.
 *
 * `LogStride{10}` on a solver that takes 20 steps a period records two samples a period. The steps
 * count from the period's tick, across the arrival of a command an InputDelay holds back. Left out,
 * every step is recorded, as with `LogStride{1}`. A stride of 0 is refused: the run records nothing
 * and its `success` is false. What the law read, returned, and recorded is kept at every tick
 * whatever the stride.
 */
struct LogStride {
    using option_kind = kind::LogStride; ///< Its kind of option
    std::size_t steps{1};                ///< Integration steps per recorded sample, at least 1 (default 1); 0 is refused
};

/**
 * @struct TickJitter
 * @brief Fires each tick of a sampled simulation late, by a seeded random time up to a peak.
 *
 * Tick k reads the plant at k·Ts + δₖ, δₖ uniform on [0, peak): the interrupts ahead of it. Its
 * command takes effect from there, an InputDelay later if there is one, and the law itself is told
 * nothing, as on target. The time the tick is handed is the one it fired at. The same seed gives the
 * same ticks. The plant holds 0 until the first tick fires, or an OperatingPoint's `.u`. A peak
 * that is negative, not finite, or not below Ts makes the run fail (`success` false).
 */
struct TickJitter {
    using option_kind = kind::TickJitter; ///< Its kind of option
    double        peak{0.0};              ///< The latest a tick fires after its instant [s], 0 ≤ peak < Ts (default 0)
    std::uint64_t seed{1};                ///< The random stream's seed (default 1)
};

namespace detail {

// What simulate_sampled, simulate_lti_siso, simulate_multirate, simulate_two_rate, and
// simulate_two_rate_lti take: the one list they check their options against.

using simulate_sampled_options = option_set<kind::InputDelay, kind::TickJitter, kind::LogStride, kind::OperatingPoint>;

} // namespace detail

} // namespace damp::design
