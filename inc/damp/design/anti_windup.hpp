// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file anti_windup.hpp
 * @brief Sets how a law's integral term meets a clamp: AntiWindup, among the options of
 *        design::pid, design::pr, and design::state_feedback.
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"

namespace damp::design {

/**
 * @struct AntiWindup
 * @brief Sets how fast a law's integral term unwinds after a clamp.
 *
 * It acts on what the law integrates: a PID's I term, a PR's resonant terms, or the integrators
 * @f$\xi@f$ that an `IntegralAction` adds to an LQ law. `design::pid`, `pr`, and `state_feedback`
 * take it, and `design::smith_predictor` for its primary PID.
 *
 * Without an `AntiWindup`, or with `.tracking_time = 0`, the law uses conditional integration: the
 * integral takes only the part of its step that leaves a clamped command at its limit, and holds what it
 * had. A `.tracking_time` @f$T_t > 0@f$ uses back-calculation instead: the integral takes its whole
 * step, and gives back @f$\min(T_s / T_t, 1)@f$ of the clamp's excess each tick. A tracking time up to
 * the period takes back the whole excess.
 *
 * Which to use depends on what the integral carries. Back-calculation recovers from a long clamp
 * without the overshoot of conditional integration: on a cart-pole with its force limited, a step
 * that overshot by 55% with conditional integration settles without overshoot at a tracking time of
 * `Ts` to 0.2 s. But back-calculation also unwinds what the integral carries against a constant
 * load, and the law integrates it back once the clamp lets go, which takes seconds with a slow
 * integral. It takes back each excursion of noise that reaches the clamp too, from that side
 * only: an LQI at 96% of its limit, with noise on its reading, settles with an offset about 13
 * times that of conditional integration. Conditional integration keeps what the integral carries,
 * so it is the default.
 *
 * The linear law is the same at any tracking time, so this is an option and not one of the gains. On a
 * PID and a PR the runtime keeps the tracking time beside the gains, and `set_gains(g)` retunes it. An LQ
 * law reads it with `tracking_time()` and takes another from a redesign, `set_gains(res)`. A tracking
 * time that is negative or not finite is refused with `DesignStatus::invalid_parameter`, and
 * `set_gains()` returns false. On `design::state_feedback` without an `IntegralAction` the option has
 * nothing to act on, and does not compile.
 *
 * The same tracking time applies to the law's own limits (`ActuatorLimits` and
 * `ActuatorRateLimits`) and to a clamp after the law, reported with `back_calculate(u_sat, u_ff)`.
 * An input from another source, such as an operator or another law, is not a clamp: call
 * `track(u, …)` while that source drives the plant. `IntegralLimits` bounds the integral term itself.
 *
 * @code
 * // A heater at its limit for minutes: the integral gives the excess back over 5 s
 * constexpr double kTs = 1.0; // [s]
 * constexpr auto kHeat = design::pid(design::FOPDT{.K = 2.5, .L = 4.0, .tau = 30.0}, kTs, design::SIMC{.tau_c = 4.0},
 *                                    design::ActuatorLimits{.lower = 0.0, .upper = 1.0}, design::AntiWindup{.tracking_time = 5.0});
 * @endcode
 *
 * @note Compare with MATLAB®'s PID Controller block, where back-calculation gain Kb (internal
 *       saturation) and tracking gain Kt (external TR input, corresponding to `back_calculate`)
 *       are both ≈ 1/T_t. Damp uses one T_t for both, with T_t = 0 corresponding to the block's
 *       clamping method.
 *
 * @see "Advanced PID Control" (Åström & Hägglund, 2006), §3.5: back-calculation and conditional
 *      integration
 * @tparam T Scalar type (converted to the design's scalar type)
 */
template<typename T = double>
struct AntiWindup {
    using option_kind = kind::AntiWindup; ///< Design option kind
    T tracking_time{};                    ///< Back-calculation tracking time T_t [s], ≥ 0; 0 (default) uses conditional integration (clamping)
};

namespace detail {

/** @brief The tracking time of the AntiWindup among @p opts in the design's scalar @p T [s]; left out, 0. */
template<typename T, typename... Opts>
[[nodiscard]] constexpr T tracking_time_of(const Opts&... opts) {
    if constexpr (option_count<kind::AntiWindup, Opts...> > 0) {
        return static_cast<T>(the<kind::AntiWindup>(opts...).tracking_time);
    } else {
        (static_cast<void>(opts), ...);
        return T{0};
    }
}

} // namespace detail

} // namespace damp::design
