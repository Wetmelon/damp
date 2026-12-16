// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file trajectory_types.hpp
 * @brief Shared value types and low-level helpers for the trajectory generators.
 *
 * Defines the data structures that appear across multiple profile families:
 * - TrajectoryLimits — one axis's or joint's velocity, acceleration, deceleration and jerk limits
 * - TrajectoryState — time-domain command (position…jerk) for servo / PTP / S-curve, in damp::
 * - Jet — order-N derivative chain (scales past jerk for high-order polys / cams)
 * - TrajectoryBoundary — fixed-size endpoint BCs (p…jerk) for common poly orders
 *
 * Include this header only when you need the shared types without pulling in a full
 * profile family. Normally just include the profile header you need (e.g.
 * `damp/trajectory/scurve.hpp`) — each one already pulls this in.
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
 * @brief The limits of one axis or joint, or of a tool along its path, for every generator in damp/trajectory/.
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

    /** @brief Whether the velocity, acceleration and deceleration limits are positive and finite (the jerk is not read). */
    [[nodiscard]] constexpr bool valid() const {
        return damp::finite_positive(max_velocity) && damp::finite_positive(max_acceleration) && damp::finite_positive(max_deceleration);
    }

    /** @brief Whether all four limits are positive and finite. */
    [[nodiscard]] constexpr bool valid_jerk_limited() const { return valid() && damp::finite_positive(max_jerk); }

    /** @brief Rebind the limits to another scalar type. */
    template<typename U>
    [[nodiscard]] constexpr TrajectoryLimits<damp::remove_const_t<U>> as() const {
        return detail::convert<T, U>(*this);
    }
};

} // namespace damp::trajectory

namespace damp {

/**
 * @brief A point on a motion profile: commanded position, velocity, acceleration.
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
 * @brief Truncated jet of a scalar motion sample: d[k] = s⁽ᵏ⁾.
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

    /** @brief Truncate or zero-pad into the time-domain command type (drops order ≥ 4). */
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

    /** @brief Rebind the jet to another scalar type. */
    template<typename U>
    [[nodiscard]] constexpr Jet<N, damp::remove_const_t<U>> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Boundary conditions at one endpoint of a polynomial trajectory: a
 *        position and its time derivatives through jerk.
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

    /** @brief Pack into a jet of length @p N (extra slots stay zero; N > 4 ignores snap+). */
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

} // namespace damp::trajectory
