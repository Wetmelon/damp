// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file trajectory_types.hpp
 * @brief Defines the types the trajectory headers share: a commanded state, and a position with its derivatives.
 *
 * Every header of the pack includes it. Positions are in your own length unit LU (m, mm, rad, or counts),
 * the same one throughout, and times are in seconds: a velocity is in LU/s and a jerk in LU/s³.
 */


#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"

namespace damp::trajectory {

namespace detail {
using ::damp::detail::convert;     ///< The core's as<U>() conversion, named once in the trajectory pack
using ::damp::detail::design_runs; ///< The core's check of a design a runtime is built from, named once in the trajectory pack
} // namespace detail

} // namespace damp::trajectory

namespace damp {

/**
 * @brief Holds the commanded position, velocity, acceleration, and jerk of a motion profile at one time.
 *
 * Time-domain servo command (feedforward slot), in damp:: as the drives of toolbox/actuator.hpp take it. Caps at jerk — enough for
 * trapezoid / S-curve / cascade FF. Higher-order polys (nonic, …) use trajectory::Jet
 * so the type does not grow a snap/crackle field list.
 *
 * Units match the limits of move_limits.hpp: position [LU], velocity [LU/s], acceleration
 * [LU/s²], jerk [LU/s³]. Time arguments that produce a TrajectoryState are
 * in seconds.
 *
 * @tparam T Scalar type
 * @see trajectory::Jet for order-N derivative chains (design / high-order eval)
 */
template<typename T = double>
struct TrajectoryState {

    T position{T{0}};     ///< Commanded position [LU]
    T velocity{T{0}};     ///< Commanded velocity [LU/s]
    T acceleration{T{0}}; ///< Commanded acceleration [LU/s²]
    T jerk{T{0}};         ///< Commanded jerk [LU/s³] (meaningful for poly / S-curve)
};

} // namespace damp

namespace damp::trajectory {

/**
 * @brief Holds a position and its first N − 1 time derivatives: d[k] is the k-th.
 *
 * @f$ d[0] @f$ is position, @f$ d[1] @f$ velocity, @f$ d[2] @f$ acceleration, …
 * Scales with @p N so septic/nonic (and cam parameter maps) can carry snap and
 * beyond without extending TrajectoryState.
 *
 * @tparam N Number of stored derivatives (including position as order 0)
 * @tparam T Scalar type
 */
template<size_t N, typename T = double>
struct Jet {
    static_assert(N >= 1, "Jet needs at least position (N >= 1)");

    static constexpr size_t size = N;

    damp::array<T, N> d{}; ///< d[k] = k-th derivative of the scalar sample

    [[nodiscard]] constexpr T&       operator[](size_t i) { return d[i]; }
    [[nodiscard]] constexpr const T& operator[](size_t i) const { return d[i]; }

    [[nodiscard]] constexpr T position() const { return d[0]; }
    [[nodiscard]] constexpr T velocity() const {
        if constexpr (N > 1) {
            return d[1];
        }
        return T{0};
    }

    [[nodiscard]] constexpr T acceleration() const {
        if constexpr (N > 2) {
            return d[2];
        }
        return T{0};
    }

    [[nodiscard]] constexpr T jerk() const {
        if constexpr (N > 3) {
            return d[3];
        }
        return T{0};
    }

    [[nodiscard]] constexpr T snap() const {
        if constexpr (N > 4) {
            return d[4];
        }
        return T{0};
    }

    /** @brief Converts to the command type, which stops at the jerk: higher derivatives are dropped, and missing ones are 0. */
    [[nodiscard]] constexpr TrajectoryState<T> as_trajectory_state() const {
        if constexpr (N > 3) {
            return TrajectoryState<T>{
                .position = d[0],
                .velocity = d[1],
                .acceleration = d[2],
                .jerk = d[3],
            };
        } else if constexpr (N > 2) {
            return TrajectoryState<T>{
                .position = d[0],
                .velocity = d[1],
                .acceleration = d[2],
            };
        } else if constexpr (N > 1) {
            return TrajectoryState<T>{.position = d[0], .velocity = d[1]};
        } else {
            return TrajectoryState<T>{.position = d[0]};
        }
    }

    /** @brief Converts the jet to another scalar type. */
    template<typename U>
    [[nodiscard]] constexpr Jet<N, damp::remove_const_t<U>> as() const {
        return detail::convert<T, U>(*this);
    }
};

// The free form of a member template, for a template, where the member call needs `.template`, as damp::as is. Call it qualified.

/** @brief Returns a planned move's position and its first N − 1 derivatives at time t, as `profile.eval_jet<N>(t)` does, for a template. */
template<size_t N, typename Profile, typename T>
[[nodiscard]] constexpr auto eval_jet(const Profile& profile, T t)
    requires requires { profile.template eval_jet<N>(t); }
{
    return profile.template eval_jet<N>(t);
}

} // namespace damp::trajectory
