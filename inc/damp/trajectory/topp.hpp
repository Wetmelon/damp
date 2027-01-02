// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file topp.hpp
 * @brief Plans a tool's move along a path under joint limits, in the least time: `design::topp`.
 *
 * Time-optimal path parameterization (TOPP): at every point of the path some joint is at a limit. cartesian_move.hpp
 * is slower, and limits the jerk along the path.
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/segment.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix_traits.hpp"         // eps
#include "damp/trajectory/joint_path.hpp"        // IWYU pragma: export
#include "damp/trajectory/move_limits.hpp"       // IWYU pragma: export
#include "damp/trajectory/trajectory_player.hpp" // IWYU pragma: export
#include "damp/trajectory/trajectory_types.hpp"  // IWYU pragma: export

namespace damp::design {

/**
 * @brief Holds the least-time move along a path, for Trajectory to play.
 *
 * Holds the joints along the path (JointPath), and the tool's speed and arrival time at each grid
 * point: (2·NJoints + 2)·NGrid scalars and NJoints + 4 more. In float, six joints on 64 points are 3.6 kB.
 *
 * @tparam NJoints Number of joints or actuators
 * @tparam NGrid   Points on the path the move is timed at (≥ 2)
 * @tparam T       Scalar type
 */
template<size_t NJoints, size_t NGrid, typename T = double>
struct [[nodiscard]] TOPPResult {
    JointPath<NJoints, NGrid, T> joints{};                            ///< The joints along the path
    damp::array<T, NGrid>        speed{};                             ///< The tool's speed along the path at each grid point, ṡ [LU/s]
    damp::array<T, NGrid>        time{};                              ///< Arrival time at each grid point [s]
    T                            duration{T{0}};                      ///< Length of the move [s]
    bool                         success{false};                      ///< status == DesignStatus::ok
    DesignStatus                 status{DesignStatus::not_converged}; ///< ok, or why the design failed

    /** @brief Returns true when the design succeeded. */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /**
     * @brief Returns the path coordinate, the tool's speed along the path, and its acceleration at time t, held at the ends outside [0, duration].
     *
     * The cell is found by binary search over the arrival times, at most ⌈log₂(NGrid − 1)⌉
     * halvings; on it the acceleration is constant.
     */
    [[nodiscard]] constexpr TrajectoryState<T> path(T t) const {
        if (success && t >= duration) {
            return {.position = joints.length, .velocity = speed[NGrid - 1]};
        }
        if (!success || t <= T{0}) {
            return {.velocity = speed[0]};
        }
        // The cell [k, k+1] holding t; k ≤ NGrid − 2.
        const size_t k = detail::segment_at<NGrid - 1>(NGrid - 1, t, [this](size_t j) { return time[j]; });
        const T      dt = time[k + 1] - time[k];
        const T      tau = t - time[k];
        const T      acceleration = (dt > T{0}) ? (speed[k + 1] - speed[k]) / dt : T{0};
        return {
            .position = (static_cast<T>(k) * joints.cell) + (speed[k] * tau) + (static_cast<T>(0.5) * acceleration * tau * tau),
            .velocity = speed[k] + (acceleration * tau),
            .acceleration = acceleration,
        };
    }

    /** @brief Returns each joint's position, velocity, and acceleration at time t; a failed move holds the path's start. */
    [[nodiscard]] constexpr damp::array<TrajectoryState<T>, NJoints> eval(T t) const { return success ? joints.eval(path(t)) : detail::held_at_start(joints); }

    /** @brief Converts the move to another scalar type. */
    template<typename U>
    constexpr TOPPResult<NJoints, NGrid, damp::remove_const_t<U>> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Sets the tool's speed along the path at each end of a design::topp move, at rest where left out.
 * @tparam T Scalar type
 */
template<typename T = double>
struct PathSpeeds {
    using option_kind = kind::PathSpeeds; ///< Design option kind

    T start{T{0}}; ///< Speed at the path's start [LU/s], ≥ 0
    T end{T{0}};   ///< Speed at the path's end [LU/s], ≥ 0

    /** @brief Converts the speeds to another scalar type. */
    template<typename U>
    [[nodiscard]] constexpr PathSpeeds<damp::remove_const_t<U>> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {

/** @brief The cells of a TOPP grid: the joints' acceleration limits on x = ṡ² at a cell's two ends, and the sets they leave. */
template<size_t NJoints, typename T>
struct ToppCells {
    /** @brief An interval of x = ṡ²; empty where lo > hi. */
    struct Interval {
        T lo{T{0}};
        T hi{T{0}};
    };

    /** @brief A limit on one cell: lo ≤ speed·xᵢ + gain·Δ ≤ hi, with Δ = xᵢ₊₁ − xᵢ. */
    struct Band {
        T speed{T{0}};
        T gain{T{0}};
        T lo{T{0}};
        T hi{T{0}};
    };

    static constexpr size_t kBands = 3 * NJoints;
    using Bands = damp::array<Band, kBands>;

    static constexpr T kBigSpeed = static_cast<T>(1e9); // no bound on ṡ: past any path's speed, its square far from float's max
    static constexpr T kBig = kBigSpeed * kBigSpeed;    // no bound on ṡ², s̈ or a time

    /**
     * @brief The acceleration limits of the cell @p k of @p joints, at every point of it
     *
     * Joint j accelerates at q'·s̈ + q''·x with s̈ = Δ/(2·cell), q' a parabola across the cell, q'' and x
     * linear: a parabola, which stays between the least and the greatest of its three Bernstein
     * coefficients. Each is linear in (xᵢ, Δ), one band, here times 2·cell. Written in Δ and not in
     * xᵢ₊₁, the curvature is not a small difference of two slopes.
     */
    template<size_t NGrid>
    static constexpr Bands cell_bands(const JointPath<NJoints, NGrid, T>& joints, size_t k, const JointLimits<NJoints, T>& limits) {
        const T ds = joints.cell;
        Bands   bands{};
        for (size_t j = 0; j < NJoints; ++j) {
            const CellSlope<T> slope = cell_slope(joints, k, j);
            const T            m0 = joints.curvature[k][j];
            const T            m1 = joints.curvature[k + 1][j];
            const T            a = T{2} * ds * limits.acceleration[j];
            bands[3 * j] = {.speed = T{2} * ds * m0, .gain = slope.start, .lo = -a, .hi = a};
            bands[(3 * j) + 1] = {.speed = ds * (m0 + m1), .gain = slope.middle + (ds * m0), .lo = -a, .hi = a};
            bands[(3 * j) + 2] = {.speed = T{2} * ds * m1, .gain = slope.end + (T{2} * ds * m1), .lo = -a, .hi = a};
        }
        return bands;
    }

    /** @brief Whether the cell from @p x0 to @p x1 keeps its bands, up to the rounding of its terms. */
    static constexpr bool holds(const Bands& bands, T x0, T x1) {
        for (const Band& b : bands) {
            const T use = (b.speed * x0) + (b.gain * (x1 - x0));
            const T mag = (damp::abs(b.speed) * x0) + (damp::abs(b.gain) * (x0 + x1));
            if (damp::abs(use) > b.hi + (T{16} * eps<T>() * (mag + b.hi))) {
                return false;
            }
        }
        return true;
    }

    /** @brief Narrow @p x to what satisfies lo ≤ k·x ≤ hi. */
    static constexpr void narrow(Interval& x, T k, T lo, T hi) {
        if (k < T{0}) {
            k = -k;
            const T flipped = -lo;
            lo = -hi;
            hi = flipped;
        }
        // A quotient past ±kBig is taken as ±kBig: over a k of 0 that bounds nothing, or leaves nothing where 0 is outside.
        const T big = k * kBig;
        x.lo = damp::max(x.lo, (lo > big) ? kBig : ((lo < -big || !(k > T{0})) ? -kBig : lo / k));
        x.hi = damp::min(x.hi, (hi < -big) ? -kBig : ((hi > big || !(k > T{0})) ? kBig : hi / k));
    }

    /**
     * @brief The xᵢ in [0, @p ceiling] from which some xᵢ₊₁ in @p next keeps the cell within its bands.
     *
     * The projection of the polygon in (xᵢ, Δ) by Fourier–Motzkin elimination of Δ, exact: each
     * pair of bands, @p next among them, bounds xᵢ once.
     */
    static constexpr Interval controllable(const Bands& bands, const Interval& next, T ceiling) {
        Interval x{.lo = T{0}, .hi = ceiling};
        for (size_t i = 0; i < kBands; ++i) {
            const Band& p = bands[i];
            for (size_t j = i + 1; j <= kBands; ++j) {
                const Band q = (j < kBands) ? bands[j] : Band{.speed = T{1}, .gain = T{1}, .lo = next.lo, .hi = next.hi};
                // q.gain·p − p.gain·q has no Δ left.
                const T p0 = q.gain * p.lo;
                const T p1 = q.gain * p.hi;
                const T q0 = p.gain * q.lo;
                const T q1 = p.gain * q.hi;
                narrow(x, (q.gain * p.speed) - (p.gain * q.speed), damp::min(p0, p1) - damp::max(q0, q1), damp::max(p0, p1) - damp::min(q0, q1));
            }
        }
        return x;
    }

    /**
     * @brief The greatest xᵢ₊₁ in @p next that keeps the cell within its bands from @p x.
     *
     * At the end of a controllable set two bands meet in one Δ, and their rounding may cross. Δ then goes between
     * them by their gains, so each is passed by its own rounding, not by the rounding of a band of small gain.
     */
    static constexpr T fastest_next(const Bands& bands, const Interval& next, T x) {
        Interval delta{.lo = next.lo - x, .hi = next.hi - x};
        Interval gain{.lo = T{1}, .hi = T{1}}; // of the band at each end of delta
        for (const Band& b : bands) {
            Interval one{.lo = -kBig, .hi = kBig};
            narrow(one, b.gain, b.lo - (b.speed * x), b.hi - (b.speed * x));
            if (one.lo > delta.lo) {
                delta.lo = one.lo;
                gain.lo = damp::abs(b.gain);
            }
            if (one.hi < delta.hi) {
                delta.hi = one.hi;
                gain.hi = damp::abs(b.gain);
            }
        }
        const T sum = gain.lo + gain.hi;
        const T between = (sum > T{0}) ? ((gain.lo * delta.lo) + (gain.hi * delta.hi)) / sum : T{0};
        return damp::clamp(x + ((delta.lo > delta.hi) ? between : delta.hi), next.lo, next.hi);
    }
};

/** @brief The least-time move from @p speeds.start to @p speeds.end: design::topp on its options' values. */
template<size_t NGrid, size_t NJoints, typename PathFn, typename IkFn, typename T>
constexpr TOPPResult<NJoints, NGrid, T> least_time_on_path(
    const PathFn& path, const IkFn& ik, T length, const JointLimits<NJoints, T>& joint_limits, const PathSpeeds<T>& speeds
) {
    using Cells = detail::ToppCells<NJoints, T>;
    using Interval = typename Cells::Interval;

    TOPPResult<NJoints, NGrid, T> move{};
    move.joints = detail::joint_path<NJoints, NGrid>(path, ik, length);
    if (!move.joints.reachable || !joint_limits.valid() || !detail::joints_go_on(move.joints, joint_limits)
        || !damp::finite_non_negative(speeds.start) || !damp::finite_non_negative(speeds.end)) {
        detail::set_status(move, DesignStatus::invalid_parameter);
        return move;
    }

    // The ceiling on x = ṡ² the velocity limits set at each point, under the greatest slope on the cells beside it.
    damp::array<T, NGrid> ceiling{};
    for (T& c : ceiling) {
        c = Cells::kBig;
    }
    for (size_t i = 0; i + 1 < NGrid; ++i) {
        for (size_t j = 0; j < NJoints; ++j) {
            const T slope = detail::cell_slope(move.joints, i, j).magnitude();
            if (slope * Cells::kBigSpeed > joint_limits.velocity[j]) {
                const T v = joint_limits.velocity[j] / slope;
                ceiling[i] = damp::min(ceiling[i], v * v);
                ceiling[i + 1] = damp::min(ceiling[i + 1], v * v);
            }
        }
    }

    // An end speed above the ceiling, to the rounding of the slopes, or from which the other end is out of reach is refused.
    const T    x_start = speeds.start * speeds.start;
    const T    x_end = speeds.end * speeds.end;
    const auto holds = [](const Interval& set, T x) {
        const T tol = T{8} * static_cast<T>(NGrid) * eps<T>() * x;
        return set.lo <= set.hi && set.lo <= x + tol && set.hi >= x - tol;
    };
    bool reached = holds({.lo = T{0}, .hi = ceiling[NGrid - 1]}, x_end);

    // Backward: the controllable set of each point.
    damp::array<Interval, NGrid> sets{};
    sets[NGrid - 1] = {.lo = damp::min(x_end, ceiling[NGrid - 1]), .hi = damp::min(x_end, ceiling[NGrid - 1])};
    for (size_t i = NGrid - 1; i > 0 && reached; --i) {
        sets[i - 1] = Cells::controllable(Cells::cell_bands(move.joints, i - 1, joint_limits), sets[i], ceiling[i - 1]);
        reached = sets[i - 1].lo <= sets[i - 1].hi;
    }
    if (!reached || !holds(sets[0], x_start)) {
        detail::set_status(move, DesignStatus::invalid_parameter);
        return move;
    }

    // Forward: as fast as the next set allows. Each cell's time is exact under its constant s̈.
    T    x = damp::clamp(x_start, sets[0].lo, sets[0].hi);
    bool certified = true;
    move.speed[0] = speeds.start; // as given, which x is to its rounding
    for (size_t i = 0; i + 1 < NGrid; ++i) {
        const auto bands = Cells::cell_bands(move.joints, i, joint_limits);
        const T    next = Cells::fastest_next(bands, sets[i + 1], x);
        certified = certified && Cells::holds(bands, x, next);
        x = next;
        move.speed[i + 1] = (i + 2 == NGrid) ? speeds.end : damp::sqrt(x);
        const T sum = move.speed[i] + move.speed[i + 1];
        move.time[i + 1] = move.time[i] + ((sum * Cells::kBig > T{2} * move.joints.cell) ? (T{2} * move.joints.cell / sum) : Cells::kBig);
    }
    move.duration = move.time[NGrid - 1];
    certified = certified && move.duration < Cells::kBig && move.duration > T{0};
    detail::set_status(move, certified ? DesignStatus::ok : DesignStatus::not_converged);
    return move;
}

/** @brief The options design::topp takes: the joints' limits, and the tool's speed at each end. */
using topp_options = option_set<kind::JointLimits, kind::PathSpeeds>;

} // namespace detail

/**
 * @ingroup trajectory
 * @brief Designs the move, with every point of it at some joint's velocity or acceleration limit.
 *
 * Plans the least-time move of a tool along a path through your inverse kinematics, under each joint's
 * velocity and acceleration limits (TOPP).
 *
 * The inverse kinematics is solved here, at NGrid points of the path, and the joints are stored
 * there: the move that Trajectory plays calls none, and its tick costs the same at every point.
 * Nothing limits the jerk: the acceleration steps at the grid points. Where that excites the
 * machine, design::cartesian_move has a jerk limit along the path.
 *
 * @code
 * // A seam, as u goes from 0 to 1, with the tool straight above it
 * const auto                 seam = [](double u) { return Vec3<double>{0.5 - (0.2 * u), -0.2 + (0.5 * u), 0.25}; };
 * const trajectory::ToolPath path{seam, Vec3<double>{0.0, 0.0, 1.0}};
 *
 * constexpr design::JointLimits kJoints{.velocity = {2.0, 2.0, 2.5, 3.0, 3.0, 3.0}, .acceleration = {10.0, 10.0, 15.0, 20.0, 20.0, 20.0}};
 *
 * trajectory::Trajectory move{design::topp<64>(path, arm.follow(q_now), path.length(), kJoints)};
 * const auto joints = move.step(dt); // each tick: a TrajectoryState for each joint
 * @endcode
 *
 * @par Algorithm
 * Reachability on the path grid, after TOPP-RA. With @f$ x = \dot s^2 @f$ and @f$ \ddot s @f$ constant on each cell,
 * @f$ \ddot s = (x_{i+1} - x_i)/(2h) @f$ and each joint's limits are linear in x at both ends of the cell. A backward pass
 * finds at each point the interval of x from which the end can be reached within every limit, by
 * exact projection of the cell's bands; a forward pass then takes the greatest @f$ x_{i+1} @f$ inside the
 * next one. A cell takes @f$ 2h/(\dot s_i + \dot s_{i+1}) @f$.
 *
 * Each acceleration is a parabola across a cell, limited through its three Bernstein coefficients,
 * and each velocity through the greatest slope on the cells beside the point. So the joints stay
 * within their limits at every time and not only at the grid points, to the rounding of T, and a
 * check of every cell comes before `ok`. What that costs over the true least time falls as 1/NGrid.
 *
 * @par Choosing NGrid
 * As for design::cartesian_move: `joints.position_error` is how far each joint is off the inverse
 * kinematics between the grid points, 64 points do for a gentle path, and a design in float is
 * better at 64 points than at 256.
 *
 * @par At compile time
 * The inverse kinematics is most of the work: it is solved 2·NGrid − 1 times. With one in closed form, as
 * `FiveBar::inverse` is, a `constexpr` move of two joints is within g++'s and clang's default limits at 256 points.
 * `SerialArm::inverse` iterates: a four-joint arm is past g++'s limit at 32 points, and past clang's at 4. Plan that move
 * at start-up, or raise the limit with `-fconstexpr-ops-limit=` on g++ or `-fconstexpr-steps=` on clang.
 *
 * @par Errors
 * - `invalid_parameter`: a limit left out, not positive or not finite, a @p length that is not, a
 *   point of the path the inverse kinematics does not reach (`joints.reachable` is false), an
 *   end speed that is negative, above what the limits allow there, or out of reach of the other end, or a
 *   path on which a joint jumps: an angle that wraps at ±π, an inverse that changes branch, or a joint too fast for NGrid points
 *   (`joints.position_error` is then large). An arm's `follow` goes on through ±π. In your own, keep an angle near the one before it, by whole turns.
 *   The move holds the path's start.
 * - `not_converged`: the schedule does not keep the limits to the rounding of T.
 *
 * @par Options
 * - `JointLimits`: one entry per joint of the inverse kinematics. The call needs one.
 *
 * @tparam NGrid Points on the path the move is timed at (≥ 2)
 * @param path   Path geometry, a callable from the arc length s ∈ [0, length] to a task point: a trajectory::LinearPath, a trajectory::ToolPath, or your own
 * @param ik     Inverse kinematics, a callable from a task point to a kinematics::JointSolution, on one branch along the path: `arm.follow(q_now)` of a kinematics::SerialArm, or your own
 * @param length Path length [LU], whose scalar the move is planned in
 * @param opts   The JointLimits, and PathSpeeds where an end is not at rest, in any order, at most one of each kind
 * @return The move (TOPPResult), with `success` and `status`
 *
 * @see "A New Approach to Time-Optimal Path Parameterization Based on Reachability Analysis" (Pham & Pham, 2018), §III
 * @see "Time-Optimal Control of Robotic Manipulators Along Specified Paths" (Bobrow, Dubowsky & Gibson, 1985)
 */
template<size_t NGrid, typename PathFn, typename IkFn, damp::floating_point T, typename... Opts>
constexpr auto topp(const PathFn& path, const IkFn& ik, T length, const Opts&... opts) {
    using Known = detail::topp_options;
    Known::check<Opts...>();
    if constexpr (Known::numberless<Opts...> && Known::known<Opts...> && Known::unique<Opts...>) { // one error per misuse
        constexpr bool kJoints = detail::joints_limited<Opts...>;
        detail::refuse_unlimited_joints<Opts...>();
        if constexpr (kJoints) {
            return detail::least_time_on_path<NGrid>(path, ik, length, detail::joint_limits<T>(opts...), damp::as<T>(detail::option<kind::PathSpeeds>(PathSpeeds<T>{}, opts...)));
        }
    }
}

} // namespace damp::design
