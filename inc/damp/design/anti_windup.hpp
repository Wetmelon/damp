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
 * @brief Sets how fast a PID's integral term or a PR's resonant terms unwind after a clamp, and
 *        bounds them.
 *
 * It acts on the law's memory: a PID's integral term I, or a PR's resonant terms. That memory
 * enters the command with unit gain, so it is in u's units.
 *
 * Without an `AntiWindup`, or with `.tracking_time = 0`, the law uses conditional integration: the
 * memory holds its value where the next step would push a clamped command further past its limit.
 * This is the default, as on the LQ laws (`IntegralAction`). A `.tracking_time` @f$T_t > 0@f$ uses
 * back-calculation instead, which takes @f$\min(T_s / T_t, 1)@f$ of the clamp's excess out of the
 * memory each tick. `.limits` clamps the memory itself, in u's units. Neither field changes the
 * linear law, so this is an option and not one of the gains. The runtime keeps the tracking time
 * beside the gains, and `set_gains()` retunes it.
 *
 * An LQ design takes an `IntegralAction` instead. There the integrators themselves are the option,
 * so their tracking time is a field of it, and its `.limits` bound @f$\xi \approx \int e\,dt@f$,
 * which a gain row turns into u. The designs that take an `AntiWindup` refuse an `IntegralAction`
 * at compile time, with a message that names `AntiWindup`. A tracking time that is negative or not
 * finite, or `.limits` that are not a box, are refused with `DesignStatus::invalid_parameter`.
 *
 * The same tracking time applies to the law's own limits (`ActuatorLimits` and
 * `ActuatorRateLimits`) and to a clamp after the law, reported with `back_calculate(u_sat, u_ff)`.
 * An input from another source, such as an operator or another law, is not a clamp: call
 * `track(u, r, y)` while that source drives the plant.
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
    using option_kind = kind::AntiWindup;                ///< Design option kind
    T                                   tracking_time{}; ///< Back-calculation tracking time T_t [s], ≥ 0; 0 (default) uses conditional integration (clamping)
    damp::type_identity_t<Bounds<1, T>> limits{};        ///< Bounds on the memory itself [units of u]: a PID's I term, or the sum of a PR's resonant terms; unbounded if omitted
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
