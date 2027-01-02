// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file move_limits.hpp
 * @brief Holds the limits that a move keeps, each an option: on its velocity, acceleration, jerk, and snap, and on the joints that move a tool.
 */

#include "damp/backend.hpp"
#include "damp/design/detail/field.hpp"
#include "damp/design/options.hpp"

namespace damp::design {

/**
 * @brief Limits the velocity of a move, |v| ≤ max.
 *
 * On several axes a number limits the speed along the line, so it needs axes of one unit, as X, Y, and Z are. A ColVec
 * limits each axis, and is what axes of different units need, or an axis slower than the others.
 *
 * On a tool's path, design::cartesian_move, it is a number, the tool's speed along the path, and the joints' limits are
 * JointLimits. On a trajectory::JerkLimitedAxis it is that axis's, a number too.
 *
 * @tparam L A number or a ColVec, deduced
 */
template<typename L = double>
struct VelocityLimit {
    using option_kind = kind::VelocityLimit; ///< Design option kind

    L max{}; ///< Greatest |v| [LU/s], > 0
};

/**
 * @brief Limits the acceleration of a move, |a| ≤ max, where it speeds up, and where it slows down unless a DecelerationLimit is there.
 *
 * With a VelocityLimit it gives design::trajectory a trapezoidal move, whose acceleration steps. A JerkLimit takes the step out.
 *
 * @tparam L A number or a ColVec, as the VelocityLimit's
 */
template<typename L = double>
struct AccelerationLimit {
    using option_kind = kind::AccelerationLimit; ///< Design option kind

    L max{}; ///< Greatest |a| [LU/s²], > 0
};

/**
 * @brief Limits the acceleration where a move slows down, for an axis that brakes harder or softer than it speeds up.
 *
 * It goes by whether the speed falls, and not by the sign of the acceleration, so it is the same limit in both directions.
 *
 * @tparam L A number or a ColVec, as the VelocityLimit's
 */
template<typename L = double>
struct DecelerationLimit {
    using option_kind = kind::DecelerationLimit; ///< Design option kind

    L max{}; ///< Greatest |a| while the speed falls [LU/s²], > 0
};

/**
 * @brief Limits the jerk of a move, |j| ≤ max, which makes it an S-curve.
 *
 * The acceleration then ramps, and the machine is excited less than by a trapezoidal move's steps.
 *
 * @tparam L A number or a ColVec, as the VelocityLimit's
 */
template<typename L = double>
struct JerkLimit {
    using option_kind = kind::JerkLimit; ///< Design option kind

    L max{}; ///< Greatest |j| [LU/s³], > 0
};

/**
 * @brief Smooths an S-curve further, by limiting its snap, the rate of its jerk, which otherwise steps.
 *
 * Most machines do not need it. Start with a JerkLimit, and if the machine still rings try design::input_shaper first, which
 * takes out the frequency that it rings at.
 *
 * It is not like the other limits:
 * - It smooths the move, and does not find the fastest one. The move is the average of an S-curve over a short window, within
 *   about 5 % of the usual snap-limited profile's time.
 * - It is slow to plan, 17 to 34 times the work of an S-curve. Make the move `constexpr`, or plan it at start-up, and
 *   not on a tick.
 * - It takes a new target only at rest or at a steady speed, and refuses a start that speeds up or slows down.
 * - A move that passes through a stop, as one that starts away from its target does, keeps the lower of the acceleration and the
 *   deceleration limit throughout. Where the two are far apart, plan to a stop first and then to the target: with an acceleration
 *   limit of a quarter of the deceleration's, that takes 21 % longer than a plain S-curve, and the one move twice as long.
 *
 * @tparam L A number or a ColVec, as the VelocityLimit's
 */
template<typename L = double>
struct SnapLimit {
    using option_kind = kind::SnapLimit; ///< Design option kind

    L max{}; ///< Greatest |snap| [LU/s⁴], > 0
};

/**
 * @brief Limits the velocity and the acceleration of each joint that moves a tool along a path.
 *
 * Each field has an entry per joint, in the order that your inverse kinematics returns them: a list, or a number for one
 * joint. Their count is the number of joints of the move. Both are magnitudes, the same in both directions.
 *
 * @code
 * constexpr design::JointLimits kJoints{.velocity = {4.0, 4.0}, .acceleration = {40.0, 40.0}}; // two motors
 * @endcode
 *
 * The acceleration limit holds where a joint speeds up and where it slows down, as it may do either anywhere on the path.
 * For a joint that brakes harder than it speeds up, or softer, give the lower of the two.
 *
 * @tparam N Number of joints, deduced
 * @tparam T Scalar type, which the design converts to the move's
 */
template<size_t N = 1, typename T = double>
struct JointLimits {
    static constexpr size_t joints = N;    ///< Number of joints
    using option_kind = kind::JointLimits; ///< Design option kind

    detail::EndField<N, T> velocity = detail::no_end<N, T>(T{0});     ///< Greatest |q̇| of each joint [rad/s] or [LU/s], > 0
    detail::EndField<N, T> acceleration = detail::no_end<N, T>(T{0}); ///< Greatest |q̈| of each joint [rad/s²] or [LU/s²], > 0

    /** @brief Returns true when every limit is positive and finite. */
    [[nodiscard]] constexpr bool valid() const {
        bool ok = true;
        for (size_t j = 0; j < N; ++j) {
            ok = ok && damp::finite_positive(velocity[j]) && damp::finite_positive(acceleration[j]);
        }
        return ok;
    }
};

// From the two fields, each a braced list or a number for one joint (detail/field.hpp): the count, and the scalar both convert to.
template<size_t N, typename V = double, detail::LimitEnd<N> A = detail::NotGiven>
JointLimits(const V (&)[N], A = {}) -> JointLimits<N, detail::end_scalar_t<V, A>>;
template<size_t N, detail::LimitEnd<N> V = detail::NotGiven, typename A = double>
JointLimits(V, const A (&)[N]) -> JointLimits<N, detail::end_scalar_t<A, V>>;
template<size_t N, typename V = double, typename A = V>
JointLimits(const V (&)[N], const A (&)[N]) -> JointLimits<N, damp::common_type_t<V, A>>;
template<detail::FieldNumber V, detail::LimitEnd<1> A = detail::NotGiven>
JointLimits(V, A = {}) -> JointLimits<1, detail::end_scalar_t<detail::field_scalar_t<V>, A>>;

} // namespace damp::design
