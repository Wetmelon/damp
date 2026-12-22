// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file trajectory_types.hpp
 * @brief Defines the types the trajectory headers share: an axis's limits, a commanded state, and the ends of a move.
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

/**
 * @brief Sets the velocity, acceleration, deceleration, and jerk limits of one axis or joint, or of a tool along its path.
 *
 * max_acceleration holds where the axis speeds up and max_deceleration where it slows down,
 * whichever way it moves. A limit that a generator uses has no default: one left out is 0 and
 * refused. The generators use them as follows.
 * - design::trapezoidal and design::scurve: max_acceleration on the ramp to the cruise speed,
 *   max_deceleration on the ramp to the target. A move that starts away from its target brakes and
 *   turns back on the first ramp, so under max_acceleration.
 * - JerkLimitedAxis: each as the axis speeds up or slows down.
 * - design::cartesian_move and design::topp, for a joint: the lower of the two both ways, as a
 *   joint may speed up or slow down anywhere on the path.
 *
 * Units are consistent with the caller's length unit LU: velocity LU/s,
 * acceleration LU/s², jerk LU/s³. Profile times (`Ta`, `duration`, and
 * runtime `step(dt)`) are in seconds. Use the same LU for position endpoints.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct TrajectoryLimits {

    T max_velocity{T{0}};     ///< |v| ≤ max_velocity [LU/s], > 0
    T max_acceleration{T{0}}; ///< |a| where the speed grows [LU/s²], > 0
    T max_deceleration{T{0}}; ///< |a| where the speed falls [LU/s²], > 0
    T max_jerk{T{0}};         ///< |j| ≤ max_jerk [LU/s³], > 0; not used by design::trapezoidal, nor by the path planners for a joint

    /** @brief Returns true when the velocity, acceleration, and deceleration limits are positive and finite (the jerk is not read). */
    [[nodiscard]] constexpr bool valid() const {
        return damp::finite_positive(max_velocity) && damp::finite_positive(max_acceleration) && damp::finite_positive(max_deceleration);
    }

    /** @brief Returns true when all four limits are positive and finite. */
    [[nodiscard]] constexpr bool valid_jerk_limited() const { return valid() && damp::finite_positive(max_jerk); }

    /** @brief Converts the limits to another scalar type. */
    template<typename U>
    [[nodiscard]] constexpr TrajectoryLimits<damp::remove_const_t<U>> as() const {
        return detail::convert<T, U>(*this);
    }
};

} // namespace damp::trajectory

namespace damp {

/**
 * @brief Holds the commanded position, velocity, acceleration, and jerk of a motion profile at one time.
 *
 * Time-domain servo command (feedforward slot), in damp:: as the drives of toolbox/actuator.hpp take it. Caps at jerk — enough for
 * trapezoid / S-curve / cascade FF. Higher-order polys (nonic, …) use trajectory::Jet
 * so the type does not grow a snap/crackle field list.
 *
 * Units match trajectory::TrajectoryLimits: position [LU], velocity [LU/s], acceleration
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

/**
 * @brief Sets the position, velocity, acceleration, and jerk at one end of a move, each 0 where left out.
 *
 * Convenience for cubic…septic (design::poly_trajectory with Order ≤ 7).
 * For nonic and above, pass a Jet of length @f$ (Order+1)/2 @f$ instead.
 *
 * @tparam T Scalar type
 * @see Jet
 */
template<typename T = double>
struct TrajectoryBoundary {
    T position{T{0}};     ///< Position [LU]
    T velocity{T{0}};     ///< Velocity [LU/s]
    T acceleration{T{0}}; ///< Acceleration [LU/s²]
    T jerk{T{0}};         ///< Jerk [LU/s³]

    /** @brief Converts to a jet of length N: derivatives past the jerk are 0. */
    template<size_t N>
    [[nodiscard]] constexpr Jet<N, T> as_jet() const {
        Jet<N, T> j{};
        j.d[0] = position;
        if constexpr (N > 1) {
            j.d[1] = velocity;
        }
        if constexpr (N > 2) {
            j.d[2] = acceleration;
        }
        if constexpr (N > 3) {
            j.d[3] = jerk;
        }
        return j;
    }
};

/*
 * Free forms of the member templates, for a template, where the member call needs `.template`, as
 * mat::block and damp::as are. Call them qualified.
 */

/** @brief Returns one end of a move as a jet of length N, as `end.as_jet<N>()` does, for a template. */
template<size_t N, typename T>
[[nodiscard]] constexpr Jet<N, T> as_jet(const TrajectoryBoundary<T>& end) {
    return end.template as_jet<N>();
}

/** @brief Returns a planned move's position and its first N − 1 derivatives at time t, as `profile.eval_jet<N>(t)` does, for a template. */
template<size_t N, typename Profile, typename T>
[[nodiscard]] constexpr auto eval_jet(const Profile& profile, T t)
    requires requires { profile.template eval_jet<N>(t); }
{
    return profile.template eval_jet<N>(t);
}

} // namespace damp::trajectory
