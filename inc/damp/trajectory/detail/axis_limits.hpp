// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file axis_limits.hpp
 * @brief The limits of one axis as the planners and the JerkLimitedAxis hold them, set from a call's options (move_limits.hpp)
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/trajectory/move_limits.hpp"

namespace damp::detail {

/**
 * @brief Magnitude limits on one axis, or along a line or a path: each the same in both directions
 *
 * max_acceleration holds where the axis speeds up and max_deceleration where it slows down.
 */
template<typename T = double>
struct AxisLimits {
    T    max_velocity{T{0}};     ///< |v| ≤ max_velocity [LU/s], > 0
    T    max_acceleration{T{0}}; ///< |a| where the speed grows [LU/s²], > 0
    T    max_deceleration{T{0}}; ///< |a| where the speed falls [LU/s²], > 0
    T    max_jerk{T{0}};         ///< |j| ≤ max_jerk [LU/s³], > 0
    bool brakes_apart{false};    ///< A DecelerationLimit was given: else max_deceleration goes with the AccelerationLimit

    /** @brief Whether the velocity, acceleration, and deceleration limits are positive and finite (the jerk is not read). */
    [[nodiscard]] constexpr bool valid() const {
        return damp::finite_positive(max_velocity) && damp::finite_positive(max_acceleration) && damp::finite_positive(max_deceleration);
    }

    /** @brief Whether all four limits are positive and finite. */
    [[nodiscard]] constexpr bool valid_jerk_limited() const { return valid() && damp::finite_positive(max_jerk); }

    /** @brief The same limits in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr AxisLimits<damp::remove_const_t<U>> as() const {
        return detail::convert<T, U>(*this);
    }
};

/** @brief The option @p O is one of AxisLimits' four: a VelocityLimit, an AccelerationLimit, a DecelerationLimit, or a JerkLimit. */
template<typename O>
concept AxisLimit = OptionOf<O, kind::VelocityLimit> || OptionOf<O, kind::AccelerationLimit> || OptionOf<O, kind::DecelerationLimit> || OptionOf<O, kind::JerkLimit>;

/** @brief Puts the limit of the kind @p Kind on @p limits: an AccelerationLimit is the deceleration's too, unless one of its own is there. */
template<typename Kind, typename T>
constexpr void lay_limit(AxisLimits<T>& limits, T max) {
    if constexpr (damp::is_same_v<Kind, kind::VelocityLimit>) {
        limits.max_velocity = max;
    } else if constexpr (damp::is_same_v<Kind, kind::AccelerationLimit>) {
        limits.max_acceleration = max;
        if (!limits.brakes_apart) {
            limits.max_deceleration = max;
        }
    } else if constexpr (damp::is_same_v<Kind, kind::DecelerationLimit>) {
        limits.max_deceleration = max;
        limits.brakes_apart = true;
    } else {
        static_assert(damp::is_same_v<Kind, kind::JerkLimit>, "lay_limit: a kind with no member in AxisLimits: add its line.");
        limits.max_jerk = max;
    }
}

/** @brief Whether @p Opts hold the limits of a jerk-limited move: a VelocityLimit, an AccelerationLimit, and a JerkLimit. */
template<typename... Opts>
inline constexpr bool jerk_limited = option_count<kind::VelocityLimit, Opts...> > 0 && option_count<kind::AccelerationLimit, Opts...> > 0 && option_count<kind::JerkLimit, Opts...> > 0;

/** @brief Whether each limit among @p Opts is a number, and not a ColVec: along a path, and on one axis, there is no other. */
template<typename... Opts>
inline constexpr bool number_limits = ([] {
    if constexpr (AxisLimit<Opts>) {
        return damp::is_arithmetic_v<damp::remove_cvref_t<decltype(damp::declval<const Opts&>().max)>>;
    } else {
        return true;
    }
}() && ...);

/** @brief @p limits with the ones among @p opts in place, each a number, and the others as they are. */
template<typename T, typename... Opts>
[[nodiscard]] constexpr AxisLimits<T> limits_with(AxisLimits<T> limits, const Opts&... opts) {
    const auto lay = [&limits](const auto& opt) {
        if constexpr (AxisLimit<decltype(opt)>) {
            lay_limit<typename damp::remove_cvref_t<decltype(opt)>::option_kind>(limits, static_cast<T>(opt.max));
        }
    };
    (lay(opts), ...);
    return limits;
}

} // namespace damp::detail

namespace damp::trajectory::detail {

using ::damp::detail::AxisLimits;
using ::damp::detail::jerk_limited;
using ::damp::detail::limits_with;
using ::damp::detail::number_limits;

} // namespace damp::trajectory::detail

namespace damp::design::detail {

using ::damp::detail::AxisLimit;
using ::damp::detail::AxisLimits;
using ::damp::detail::jerk_limited;
using ::damp::detail::lay_limit;
using ::damp::detail::limits_with;
using ::damp::detail::number_limits;

} // namespace damp::design::detail
