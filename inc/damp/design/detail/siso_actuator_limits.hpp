// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file siso_actuator_limits.hpp
 * @brief The limit options a one-input law's design reads, an ActuatorLimits on its one command and
 *        an ActuatorRateLimits on its move: the check that refuses anything else at compile time,
 *        and each box in the design's scalar
 *
 * Every SISO law's design (design::pid, pr, the lead-lag designs, smc, stsmc, adrc and esc) takes
 * `ActuatorLimits{.lower = lo, .upper = hi}` among its trailing options, and all but esc
 * `ActuatorRateLimits{.lower = lo, .upper = hi}`, with the options of its own its option_set
 * lists (pid_options, pr_options, …), and check_siso_options checks a call against that list:
 * the same message for a limit on more than one input in each.
 */

#include "damp/design/actuator_limits.hpp"
#include "damp/design/options.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp::design::detail {

/**
 * @brief The compile-time check of a one-input law's options against the ones its design takes,
 *        `Options`: of its kinds, one of each, and an ActuatorLimits or an ActuatorRateLimits with one
 *        entry at each end
 *
 * An option of another kind, a second one of a kind, or a limit on two inputs does not compile,
 * each with its message. On a law that takes an AntiWindup (pid, pr) an IntegralAction, the LQ
 * designs' integrators, is refused with a message that names the AntiWindup in its place, and on one
 * that takes an OptimumLimits (esc) an OperatingPoint, with one that says the law finds its own.
 */
template<typename Options, typename... Opts>
consteval void check_siso_options() {
    constexpr bool kIntegral = Options::template takes<kind::AntiWindup> && (option_count<kind::IntegralAction, Opts...> > 0);
    static_assert(
        !kIntegral,
        "This law's integral is a term of its own (a PID's I term, a PR's resonators), so it takes no IntegralAction, which adds integrators to an LQ law. "
        "IntegralLimits{.lower = lo, .upper = hi} bounds the term, and AntiWindup{.tracking_time = ...} sets how it meets a clamp, on both."
    );
    constexpr bool kPoint = Options::template takes<kind::OptimumLimits> && (option_count<kind::OperatingPoint, Opts...> > 0);
    static_assert(
        !kPoint,
        "An extremum-seeking law finds its operating point itself, so it takes none to work about: "
        "ESCSpec's u_init is where it starts, and OptimumLimits{.lower = lo, .upper = hi} its range."
    );
    if constexpr (!kIntegral && !kPoint) { // the rest, once that is refused with its own message
        Options::template check<Opts...>();
    }
    if constexpr (option_count<kind::ActuatorLimits, Opts...> > 0) {
        static_assert(
            option_t<kind::ActuatorLimits, void, Opts...>::inputs == 1, "This law has one input: ActuatorLimits{.lower = lo, .upper = hi}, one entry at each end."
        );
    }
    if constexpr (Options::template takes<kind::ActuatorRateLimits> && option_count<kind::ActuatorRateLimits, Opts...> > 0) {
        static_assert(
            option_t<kind::ActuatorRateLimits, void, Opts...>::inputs == 1, "This law has one input: ActuatorRateLimits{.lower = lo, .upper = hi}, one entry at each end."
        );
    }
    if constexpr (Options::template takes<kind::IntegralLimits> && option_count<kind::IntegralLimits, Opts...> > 0) {
        static_assert(option_t<kind::IntegralLimits, void, Opts...>::inputs == 1, "This law has one input: IntegralLimits{.lower = lo, .upper = hi}, one entry at each end.");
    }
}

/** @brief The box of the option of the kind @p Kind among @p opts on the law's one command, in its scalar @p T (none, or one on more inputs, which check_siso_options refuses: unbounded, with no second message). */
template<typename Kind, typename T, typename... Opts>
[[nodiscard]] constexpr Bounds<1, T> siso_box_of(const Opts&... opts) {
    if constexpr (option_count<Kind, Opts...> > 0) {
        if constexpr (option_t<Kind, void, Opts...>::inputs == 1) { // more is refused by check_siso_options
            const auto o = the<Kind>(opts...);
            return limit_box<1, T>(o.lower, o.upper);
        }
    }
    (static_cast<void>(opts), ...);
    return Bounds<1, T>{};
}

/** @brief The ActuatorLimits among @p opts on the law's one command, in its scalar @p T (none: unbounded). */
template<typename T, typename... Opts>
[[nodiscard]] constexpr Bounds<1, T> siso_actuator_limits_of(const Opts&... opts) {
    return siso_box_of<kind::ActuatorLimits, T>(opts...);
}

/** @brief The ActuatorRateLimits among @p opts on the law's one command's move per period, in its scalar @p T (none: unbounded). */
template<typename T, typename... Opts>
[[nodiscard]] constexpr Bounds<1, T> siso_actuator_rate_limits_of(const Opts&... opts) {
    return siso_box_of<kind::ActuatorRateLimits, T>(opts...);
}

/** @brief The IntegralLimits among @p opts on the law's integral term, in its scalar @p T (none: unbounded). */
template<typename T, typename... Opts>
[[nodiscard]] constexpr Bounds<1, T> siso_integral_limits_of(const Opts&... opts) {
    return siso_box_of<kind::IntegralLimits, T>(opts...);
}

} // namespace damp::design::detail
