// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file anti_windup.hpp
 * @brief AntiWindup: how a SISO law's memory meets a clamp, among design::pid's and design::pr's
 *        options
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp::design {

/**
 * @struct AntiWindup
 * @brief How a law's memory meets a clamp: the tracking time, and the memory's own limits, among
 *        design::pid's and design::pr's options
 *
 * The memory is the PID's integral term I, or the PR's resonant terms, each entering the command
 * with unit gain, so in u's units. Without it, as with a tracking time of 0, the memory holds where
 * it would push a clamped command further (conditional integration): it keeps what it carries,
 * which is why that is the default, as on the LQ laws (IntegralAction). A tracking time T_t > 0
 * unwinds it by back-calculation instead, min(T_s/T_t, 1) of the clamp's excess each tick.
 * `.limits` clamps the memory itself, in u's units: the I term (PIDLimits::integral), or the
 * resonant terms' sum (PRLimits::resonant). Neither changes the linear law, so they are an option
 * and not a gain: the law's gains (Parallel, Standard, PRSpec) are the same with or without it, and
 * the runtime holds the tracking time beside them (PIDGains::tracking_time,
 * PRGains::tracking_time), which set_gains retunes.
 *
 * Not IntegralAction, which an LQ design takes: there the integrators themselves are the option, so
 * their tracking time is a field of it, and its `.limits` bound ξ ≈ ∫e dt, which a gain row turns
 * into u. A PID or a PR holds its memory as a term of the command, already in u's units, so a
 * clamp on it is in u's units too: design::pid and design::pr refuse an IntegralAction at compile
 * time, with a message that names AntiWindup in its place. A tracking time below 0 or not finite,
 * or limits that are not a box, are refused with DesignStatus::invalid_parameter, and on a PR
 * limits that do not hold 0 too (a resonant term has no constant part).
 *
 * The same T_t governs the law's own clamp and a clamp after it, reported with back_calculate(u_sat,
 * u_ff), and holding suits both: a clamp is a clamp wherever it sits. An input from another source
 * (an operator, another law) is not a clamp; that is what track(u, r, y) is for.
 *
 * @note Compare with MATLAB®'s PID Controller block, whose back-calculation coefficient Kb (its own
 *       saturation) and tracking coefficient Kt (the TR input, which back_calculate takes here) are
 *       both ≈ 1/T_t. Damp has one T_t for the two, and its 0 is the block's clamping method.
 *
 * @see "Advanced PID Control" (Åström & Hägglund, 2006), §3.5: back-calculation and conditional
 *      integration
 * @tparam T The scalar (converted to the design's)
 */
template<typename T = double>
struct AntiWindup {
    using option_kind = kind::AntiWindup;                ///< Its kind of design option
    T                                   tracking_time{}; ///< [s] Back-calculation tracking time T_t (0: conditional integration)
    damp::type_identity_t<Bounds<1, T>> limits{};        ///< The memory's limits, in u's units: a PID's I term, a PR's resonant sum (default unbounded)
};

namespace detail {

/** @brief The AntiWindup among @p opts in the design's scalar @p T; left out, the default (T_t = 0, unbounded). */
template<typename T, typename... Opts>
[[nodiscard]] constexpr AntiWindup<T> anti_windup_of(const Opts&... opts) {
    if constexpr (option_count<kind::AntiWindup, Opts...> > 0) {
        const auto aw = the<kind::AntiWindup>(opts...);
        return AntiWindup<T>{.tracking_time = static_cast<T>(aw.tracking_time), .limits = aw.limits.template as<T>()};
    } else {
        (static_cast<void>(opts), ...);
        return AntiWindup<T>{};
    }
}

} // namespace detail

} // namespace damp::design
