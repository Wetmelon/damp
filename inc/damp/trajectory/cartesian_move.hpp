// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file cartesian_move.hpp
 * @brief Path-preserving task-space ("Cartesian" / "LIN") move: every joint runs from one shared
 *        path clock, so the tool follows the commanded path, and the whole move is slowed until
 *        no joint exceeds its limits.
 *
 * The contrast with TrajectoryBank (joint-space PTP / "MoveJ"): the bank plans each axis
 * independently and only syncs their *durations*, so the tool traces whatever curve interpolating
 * the joints produces. design::cartesian_move keeps the path: one scalar profile `s(t)` along the
 * path's length runs the joints `qᵢ(s)` of the inverse kinematics, and re-timing `s(t)` only
 * changes the speed along the path.
 *
 * @code
 * const trajectory::LinearPath path{{0.5, -0.2, 0.25}, {0.3, 0.35, 0.3}};
 * const auto ik = [&](const Vec3<double>& p) { return arm.inverse(Pose<double>{.orientation = tool, .translation = Translation3<double>(p)}, seed); };
 *
 * trajectory::Trajectory move{design::cartesian_move<128>(path, ik, path.length(), feed, joint_limits)};
 * const auto joints = move.step(dt); // a TrajectoryState for each joint
 * @endcode
 *
 * @see scurve.hpp (the scalar `s(t)`), profile_trajectory.hpp (Trajectory, which plays the move)
 * @see topp.hpp for the time-optimal re-timing, every point of the path at a limit
 */

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/trajectory/joint_path.hpp"         // IWYU pragma: export
#include "damp/trajectory/profile_trajectory.hpp" // IWYU pragma: export
#include "damp/trajectory/scurve.hpp"
#include "damp/trajectory/trajectory_types.hpp" // IWYU pragma: export

namespace damp::design {

/**
 * @brief Holds a task-space move slowed as a whole, for Trajectory to play.
 *
 * Holds the joints along the path (JointPath) and one S-curve along it: 2·NJoints·NGrid scalars
 * and about 60 more. In float, six joints on 64 points are 3.3 kB.
 *
 * @tparam NJoints Number of joints or actuators
 * @tparam NGrid   Points on the path the joints are stored at (≥ 2)
 * @tparam T       Scalar type
 */
template<size_t NJoints, size_t NGrid, typename T = double>
struct [[nodiscard]] CartesianMoveResult {
    JointPath<NJoints, NGrid, T> joints{};                            ///< The joints along the path
    ScurveResult<T>              nominal{};                           ///< The path coordinate in time under the path's limits, before it is slowed
    T                            scale{T{1}};                         ///< How much slower than nominal the joints make the move, K ≥ 1
    T                            rate{T{1}};                          ///< 1/K
    T                            duration{T{0}};                      ///< Length of the move [s]
    bool                         success{false};                      ///< status == DesignStatus::ok
    DesignStatus                 status{DesignStatus::not_converged}; ///< ok, or why the design failed

    /** @brief Returns true when the design succeeded. */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Returns the path coordinate, the tool's speed along the path, and its acceleration at time t, held at the ends outside [0, duration]. */
    [[nodiscard]] constexpr TrajectoryState<T> path(T t) const {
        // At the end, the nominal profile's own end: t/K may round to just short of it, where it still decelerates.
        TrajectoryState<T> s = nominal.eval((t >= duration) ? nominal.duration : (t * rate));
        s.velocity *= rate;
        s.acceleration *= rate * rate;
        s.jerk *= rate * rate * rate;
        return s;
    }

    /** @brief Returns each joint's position, velocity, and acceleration at time t; a failed move holds the path's start. */
    [[nodiscard]] constexpr damp::array<TrajectoryState<T>, NJoints> eval(T t) const { return success ? joints.eval(path(t)) : joints.held_at_start(); }

    /** @brief Converts the move to another scalar type. */
    template<typename U>
    [[nodiscard]] constexpr CartesianMoveResult<NJoints, NGrid, damp::remove_const_t<U>> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {

/** @brief The greatest share of its limits any joint takes over a piece of a move. */
template<typename T>
struct LimitUse {
    T velocity{T{0}};     ///< The greatest |q̇ᵢ| over its limit
    T acceleration{T{0}}; ///< The greatest |q̈ᵢ| over its limit
};

/**
 * @brief A bound on @p use over the stretch of the path from @p from to @p to, of constant jerk
 *
 * On it ṡ and s̈ are between their values at the ends, and on each cell q' and q'' between their
 * extremes, so the bound holds at every time between and not only at samples. It is above the
 * greatest use by the change of q', q'' and ṡ over a cell or a stretch.
 */
template<size_t NJoints, size_t NGrid, typename T>
constexpr void add_limit_use(
    LimitUse<T>& use, const JointPath<NJoints, NGrid, T>& joints, const damp::array<trajectory::TrajectoryLimits<T>, NJoints>& limits, const TrajectoryState<T>& from,
    const TrajectoryState<T>& to
) {
    const T v0 = damp::max(damp::min(from.velocity, to.velocity), T{0});
    const T v1 = damp::max(damp::max(from.velocity, to.velocity), T{0});
    const T a0 = damp::min(from.acceleration, to.acceleration);
    const T a1 = damp::max(from.acceleration, to.acceleration);
    for (size_t k = joints.cell_at(damp::max(from.position, T{0})); k <= joints.cell_at(damp::max(to.position, T{0})); ++k) {
        for (size_t j = 0; j < NJoints; ++j) {
            const CellSlope<T> slope = cell_slope(joints, k, j);
            const T            c0 = damp::min(joints.curvature[k][j], joints.curvature[k + 1][j]);
            const T            c1 = damp::max(joints.curvature[k][j], joints.curvature[k + 1][j]);
            const T            d0 = slope.least();
            const T            d1 = slope.greatest();
            const T            least = damp::min(c0 * v0 * v0, c0 * v1 * v1) + damp::min(damp::min(d0 * a0, d0 * a1), damp::min(d1 * a0, d1 * a1));
            const T            greatest = damp::max(c1 * v0 * v0, c1 * v1 * v1) + damp::max(damp::max(d0 * a0, d0 * a1), damp::max(d1 * a0, d1 * a1));
            use.velocity = damp::max(use.velocity, slope.magnitude() * v1 / limits[j].max_velocity);
            use.acceleration = damp::max(use.acceleration, damp::max(-least, greatest) / either_way(limits[j]));
        }
    }
}

} // namespace detail

/**
 * @ingroup trajectory
 * @brief Plans a tool move along a path under joint limits, slowed as a whole until every joint keeps its own.
 *
 * Plans a tool's move along a path through your inverse kinematics, slowed until every joint is within its limits.
 *
 * The tool's speed along the path is an S-curve under @p path_limits, at rest at both ends. The
 * inverse kinematics is solved here, at NGrid points of the path, and the joints are stored there:
 * the move that Trajectory plays calls none, and its tick costs the same at every point. Where a
 * joint would exceed a limit the whole timeline is slowed by one factor K, so the slowest point
 * sets the pace: a line close to a singularity crawls all the way, which design::topp does not.
 *
 * @code
 * constexpr auto kMove = design::cartesian_move<64>(path, ik, path.length(), feed, joint_limits);
 * static_assert(kMove.success);
 * Trajectory move{kMove.as<float>()};
 * @endcode
 *
 * @par Algorithm
 * Slowing time by K divides the joints' velocities by K and their accelerations by K², so
 * @f$ K = \max(1, \max_i |\dot q_i|/v_i, \sqrt{\max_i |\ddot q_i|/a_i}) @f$. Both maxima are bounds over
 * every stretch between samples (detail::add_limit_use), so the joints stay within their limits
 * at every time and not only at the grid points, to the rounding of T. The bounds are above the
 * maxima by a share that falls as 1/NGrid: about 1 % at 128 points on a path with one gentle curve.
 *
 * @par Choosing NGrid
 * Between the grid points the joints are interpolated, so the tool leaves the path by a little:
 * `joints.position_error` is how much, in each joint's unit, and it falls as 1/NGrid⁴. 64 points do
 * for a path the joints turn over gently, and a path near a singularity needs more. A design in
 * float is better at 64 points than at 256: the rounding of the positions is in the curvature, as
 * @f$ 12\,\varepsilon |q| (N_{grid}/L)^2 @f$, and slows the move. Design in double and convert with `.as<float>()`.
 *
 * @par Errors
 * - `invalid_parameter`: a limit left out, not positive or not finite, a @p length that is not, or a
 *   point of the path the inverse kinematics does not reach (`joints.reachable` is false). The
 *   move holds the path's start.
 *
 * @tparam NGrid   Points on the path the joints are stored at (≥ 2)
 * @tparam NJoints Number of joints (deduced from @p joint_limits)
 * @param path         Path geometry, a callable from the arc length s ∈ [0, length] to a task point: a LinearPath or your own
 * @param ik           Inverse kinematics, a callable from a task point to a kinematics::JointSolution, on one branch along the path
 * @param length       Path length [LU]
 * @param path_limits  The tool's speed, acceleration, and jerk along the path, before it is slowed
 * @param joint_limits Each joint's limits: max_velocity, and the lower of max_acceleration and max_deceleration both ways. max_jerk is not used
 * @return The move (CartesianMoveResult), with `success` and `status`
 *
 * @see "Introduction to Robotics" (Craig, 2005), §7.4–7.5, Cartesian-space paths and their joint rates
 */
template<size_t NGrid, size_t NJoints, typename PathFn, typename IkFn, typename T>
[[nodiscard]] constexpr CartesianMoveResult<NJoints, NGrid, T> cartesian_move(
    const PathFn& path, const IkFn& ik, T length, const trajectory::TrajectoryLimits<T>& path_limits,
    const damp::array<trajectory::TrajectoryLimits<T>, NJoints>& joint_limits
) {
    CartesianMoveResult<NJoints, NGrid, T> move{};
    move.joints = detail::joint_path<NJoints, NGrid>(path, ik, length);
    move.nominal = scurve(T{0}, length, path_limits);
    if (!move.nominal.success) {
        detail::set_status(move, move.nominal.status);
        return move;
    }
    if (!move.joints.reachable || !detail::valid_limits(joint_limits)) {
        detail::set_status(move, DesignStatus::invalid_parameter);
        return move;
    }

    detail::LimitUse<T> use{};
    TrajectoryState<T>  from = move.nominal.eval(T{0});
    for (size_t i = 0; i < move.nominal.count; ++i) {
        const auto&  phase = move.nominal.segments[i];
        const size_t pieces = 1 + static_cast<size_t>(static_cast<T>(NGrid) * damp::min(phase.duration / move.nominal.duration, T{1}));
        for (size_t n = 1; n <= pieces; ++n) {
            const bool               last = (i + 1 == move.nominal.count) && n == pieces;
            const T                  t = phase.t0 + (phase.duration * static_cast<T>(n) / static_cast<T>(pieces));
            const TrajectoryState<T> to = move.nominal.eval(last ? move.nominal.duration : t);
            detail::add_limit_use(use, move.joints, joint_limits, from, to);
            from = to;
        }
    }
    const T K = damp::max(T{1}, damp::max(use.velocity, damp::sqrt(use.acceleration)));
    if (!damp::isfinite(K * K) || !damp::finite_positive(K * move.nominal.duration)) {
        detail::set_status(move, DesignStatus::invalid_parameter);
        return move;
    }
    move.scale = K;
    move.rate = T{1} / K;
    move.duration = K * move.nominal.duration;
    detail::set_status(move, DesignStatus::ok);
    return move;
}

} // namespace damp::design
