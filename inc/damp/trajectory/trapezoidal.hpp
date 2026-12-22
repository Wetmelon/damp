// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file trapezoidal.hpp
 * @brief Designs a trapezoidal move, `design::trapezoidal`: the least time under velocity and acceleration limits.
 *
 * The acceleration steps at the ends of each phase. Where that excites the machine, scurve.hpp limits the jerk.
 */

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/segment.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix_traits.hpp" // eps
#include "damp/trajectory/detail/profile_rules.hpp"
#include "damp/trajectory/move_group.hpp"        // IWYU pragma: export
#include "damp/trajectory/trajectory_player.hpp" // IWYU pragma: export
#include "damp/trajectory/trajectory_types.hpp"  // IWYU pragma: export

namespace damp::design {

/** @brief Holds one phase of a trapezoidal move, of constant acceleration, with the state at its start. */
template<typename T = double>
struct TrapezoidalSegment {
    T start_time{T{0}};   ///< When the phase starts [s]
    T duration{T{0}};     ///< Its length [s]
    T position{T{0}};     ///< At the start [LU]
    T velocity{T{0}};     ///< At the start [LU/s]
    T acceleration{T{0}}; ///< Throughout [LU/s²]

    /** @brief Converts the segment to another scalar type. */
    template<typename U>
    [[nodiscard]] constexpr TrapezoidalSegment<damp::remove_const_t<U>> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Holds a planned trapezoidal move, its phases of constant acceleration, for a Trajectory to play.
 *
 * @note Compare with WPILib's ProfiledPIDController, which holds a trapezoidal profile and a PID controller in
 *       one class. Here they are two objects: a Trajectory's position is the setpoint of any law.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct [[nodiscard]] TrapezoidalResult {
    static constexpr size_t kMaxSegments = 5; ///< Phases a move has at most: a cruise between two ramps, each split where it passes through a stop

    damp::array<TrapezoidalSegment<T>, kMaxSegments> segments{}; ///< The phases that did not vanish, in order

    size_t       count{0};                            ///< Segments in use
    T            peak_velocity{T{0}};                 ///< Between the ramp from the start and the ramp to the target, held through the cruise [LU/s], signed
    T            accel_time{T{0}};                    ///< Length of the ramp from the start velocity to the peak [s]
    T            cruise_time{T{0}};                   ///< Length of the cruise [s], 0 for a move too short to have one
    T            decel_time{T{0}};                    ///< Length of the ramp from the peak to the target velocity [s]
    T            duration{T{0}};                      ///< Length of the move [s]
    T            start_position{T{0}};                ///< Start position [LU]
    T            start_velocity{T{0}};                ///< Start velocity [LU/s]
    T            end_position{T{0}};                  ///< Target position [LU]
    T            end_velocity{T{0}};                  ///< Target velocity [LU/s]
    bool         success{false};                      ///< status == DesignStatus::ok
    DesignStatus status{DesignStatus::not_converged}; ///< ok, or why the design failed

    /** @brief Returns true when the design succeeded. */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /**
     * @brief Returns the state at time t, held at the first or the last state outside [0, duration].
     *
     * The acceleration is the running phase's, at t = 0 the first one's, and 0 outside the move.
     * A failed design holds its start state. The phase is found by binary search over the phases' starts, at most 3 halvings.
     */
    [[nodiscard]] constexpr TrajectoryState<T> eval(T t) const {
        TrajectoryState<T> s{};
        if (success && t >= duration) { // first, so that a move of no length in time ends too
            s.position = end_position;
            s.velocity = end_velocity;
            return s;
        }
        if (t <= T{0} || count == 0 || !success) {
            s.position = start_position;
            s.velocity = start_velocity;
            s.acceleration = (t < T{0} || count == 0 || !success) ? T{0} : segments[0].acceleration;
            return s;
        }
        const size_t                 i = detail::segment_at<kMaxSegments>(count, t, [this](size_t j) { return segments[j].start_time; });
        const TrapezoidalSegment<T>& seg = segments[i];
        const T                      tau = t - seg.start_time;
        s.position = seg.position + (seg.velocity * tau) + (static_cast<T>(0.5) * seg.acceleration * tau * tau);
        s.velocity = seg.velocity + (seg.acceleration * tau);
        s.acceleration = seg.acceleration;
        return s;
    }

    /** @brief Converts the profile to another scalar type, to plan in double and run in float. */
    template<typename U>
    [[nodiscard]] constexpr TrapezoidalResult<damp::remove_const_t<U>> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {

/** @brief A change of speed: down to a stop under max_deceleration, then up from it under max_acceleration, or the one of the two it needs. */
template<typename T>
struct TrapezoidalRamp {
    T sign{1};           ///< Of the acceleration
    T brake_time{0};     ///< While the speed falls [s]
    T brake_distance{0}; ///< Covered then, signed
    T grow_time{0};      ///< While the speed grows [s]
    T time{0};           ///< The whole ramp [s]
    T distance{0};       ///< Covered by the whole ramp, signed
};

/** @brief The ramps of a move between two speeds under acceleration limits. */
template<typename T>
struct TrapezoidalAxis {
    T Vi{0};   ///< Start speed
    T Vf{0};   ///< End speed
    T Amax{0}; ///< |a| while the speed grows
    T Dmax{0}; ///< |a| while the speed falls

    /** @brief The ramp from the start to the peak. */
    [[nodiscard]] constexpr TrapezoidalRamp<T> first(const PeakPlan<T>& plan) const { return ramp(Vi, plan.peak, plan.to_peak); }

    /** @brief The ramp from the peak to the end. */
    [[nodiscard]] constexpr TrapezoidalRamp<T> last(const PeakPlan<T>& plan) const { return ramp(plan.peak, Vf, plan.from_peak); }

    /** @brief What the two ramps of @p plan cover. */
    [[nodiscard]] constexpr Covered<T> covered(const PeakPlan<T>& plan) const {
        const TrapezoidalRamp<T> to = first(plan);
        const TrapezoidalRamp<T> from = last(plan);
        return {.time = to.time + from.time, .distance = to.distance + from.distance};
    }

    /** @brief The least-time ramp from the speed @p from to the speed @p to, @p change apart. */
    [[nodiscard]] constexpr TrapezoidalRamp<T> ramp(T from, T to, T change) const {
        const T    half = static_cast<T>(0.5);
        const bool crosses = (from < T{0} && to > T{0}) || (from > T{0} && to < T{0});
        const bool falls = (from + to > T{0}) == (change < T{0});
        const T    turn = crosses ? T{0} : (falls ? to : from); // the speed between the two parts
        const T    brake = crosses ? damp::abs(from) : (falls ? damp::abs(change) : T{0});
        const T    grow = crosses ? damp::abs(to) : (falls ? T{0} : damp::abs(change));

        TrapezoidalRamp<T> r{};
        r.sign = (change < T{0}) ? T{-1} : T{1};
        r.brake_time = brake / Dmax;
        r.brake_distance = half * (from + turn) * r.brake_time;
        r.grow_time = grow / Amax;
        r.time = r.brake_time + r.grow_time;
        r.distance = r.brake_distance + (half * (turn + to) * r.grow_time);
        return r;
    }

    /**
     * @brief The peak V of a move without a cruise, in closed form
     *
     * On the side @p dir of the end speeds the two ramps cover a constant plus dir·V²·(1/(2A) + 1/(2D)), whether
     * or not they pass through a stop. So V² is the nearer end speed's square, plus what the direct ramp leaves along
     * dir over that factor. Where that is less than nothing, V² is less than the end speed's, and V the root past the stop.
     */
    [[nodiscard]] constexpr PeakPlan<T> short_peak(const LeastTimeMove<TrapezoidalAxis, T>& move, T dir, T left) const {
        const T base = (dir > T{0}) ? damp::max(move.Vi, move.Vf) : damp::min(move.Vi, move.Vf);
        const T room = move.Vmax - (dir * base); // negative from a start past max_velocity, whose ramp passes it on the way
        const T squares = T{2} * dir * left * Amax * (Dmax / (Amax + Dmax));
        const T sum = damp::sqrt(damp::max((base * base) + squares, T{0})) + damp::abs(base);
        const T past = (dir * base < T{0}) ? sum : ((sum > T{0}) ? (squares / sum) : T{0}); // the peak less base, along dir
        return move.peak_at(base, dir * damp::min(past, room));
    }
};

/** @brief A trapezoidal move by its plan, with the time it takes. */
template<typename T>
struct TimedTrapezoid {
    PeakPlan<T> plan{};
    T           time{0};
};

/** @brief A move of one axis as design::trapezoidal is asked for it. */
template<typename T>
struct TrapezoidalProblem {
    LeastTimeMove<TrapezoidalAxis<T>, T> move{};
    DesignStatus                         status{DesignStatus::invalid_parameter};
    bool                                 there{false}; ///< Already at the target

    /** @brief The move of the least time. */
    [[nodiscard]] constexpr TimedTrapezoid<T> fastest() const { return there ? TimedTrapezoid<T>{} : timed(move.fastest()); }

    /**
     * @brief The first move that takes @p time or longer, where the least time is no longer than that
     *
     * What the time leaves over the direct ramp's is a cruise. As its speed w leaves the end speeds, the ramps
     * take 1/A + 1/D of time from it per unit of speed, and the distance grows by the cruise's length per unit of w: a line
     * between the end speeds, and a parabola past them. So each distance has one w, in closed form.
     *
     * The greatest distance falls with the time while its w is below 0, and so a time past the least one can be
     * too long for it. The next time is then the one at which w is past 0 and the ramps alone cover the distance.
     */
    [[nodiscard]] constexpr TimedTrapezoid<T> from(T time) const {
        const TrapezoidalAxis<T>& axis = move.axis;
        const Covered<T>          direct = axis.covered(move.peak_at(move.Vf, T{0}));
        const T                   spare = damp::max(time - direct.time, T{0});
        const T                   left = move.h - direct.distance;
        const T                   low = damp::max(damp::min(move.Vi, move.Vf), -move.Vmax); // a start past max_velocity ramps to it
        const T                   high = damp::min(damp::max(move.Vi, move.Vf), move.Vmax);

        const T dir = (left > high * spare) ? T{1} : T{-1};
        const T base = (dir > T{0}) ? high : low;
        const T past = dir * (left - (base * spare)); // what a cruise at the nearer end speed leaves
        if (!(past > T{0})) {
            const T w = (spare > T{0}) ? damp::max(damp::min(left / spare, high), low) : low;
            return at(move.peak_at(low, detail::formed(w - low)), spare, time);
        }

        const T per_speed = (T{1} / axis.Amax) + (T{1} / axis.Dmax);
        const T room = damp::max(move.Vmax - (dir * base), T{0});
        const T most = damp::min(spare / per_speed, room); // as far as the cruise lasts, or the limit lets it
        const T square = (spare * spare) - (T{2} * per_speed * past);
        const T m = T{2} * past / (spare + damp::sqrt(damp::max(square, T{0})));
        if (!(square < T{0}) && m <= most) {
            return at(move.peak_at(base, dir * m), spare - (per_speed * m), time);
        }
        const TimedTrapezoid<T> next = timed(move.beyond(dir, left));
        return (next.time > time) ? next : at(move.peak_at(base, dir * most), spare - (per_speed * most), time); // to rounding
    }

private:
    [[nodiscard]] constexpr TimedTrapezoid<T> timed(const PeakPlan<T>& plan) const { return {.plan = plan, .time = move.axis.covered(plan).time + plan.cruise}; }

    [[nodiscard]] static constexpr TimedTrapezoid<T> at(PeakPlan<T> plan, T cruise, T time) {
        plan.cruise = damp::max(cruise, T{0});
        return {.plan = plan, .time = time};
    }
};

/** @brief The move between two states, or why there is none to plan. */
template<typename T>
[[nodiscard]] constexpr TrapezoidalProblem<T>
trapezoidal_problem(const trajectory::TrajectoryBoundary<T>& start, const trajectory::TrajectoryBoundary<T>& end, const trajectory::TrajectoryLimits<T>& limits) {
    TrapezoidalProblem<T> problem{};
    const T               h = end.position - start.position;
    const T               Vi = start.velocity;
    const T               Vf = end.velocity;
    if (!limits.valid() || !holds_boundary<2>(start) || !holds_boundary<2>(end) || !(damp::abs(Vf) <= limits.max_velocity) || !damp::isfinite(h)) {
        return problem;
    }
    problem.move = {.axis = {.Vi = Vi, .Vf = Vf, .Amax = limits.max_acceleration, .Dmax = limits.max_deceleration}, .h = h, .Vi = Vi, .Vf = Vf, .Vmax = limits.max_velocity};
    problem.there = !(damp::abs(h) > T{0}) && !(damp::abs(Vi - Vf) > T{0});
    problem.status = DesignStatus::ok;
    return problem;
}

/** @brief A move between two states that is not planned yet. */
template<typename T>
[[nodiscard]] constexpr TrapezoidalResult<T> unplanned_trapezoid(const trajectory::TrajectoryBoundary<T>& start, const trajectory::TrajectoryBoundary<T>& end) {
    TrapezoidalResult<T> p{};
    p.start_position = start.position;
    p.start_velocity = start.velocity;
    p.end_position = end.position;
    p.end_velocity = end.velocity;
    return p;
}

/** @brief Lays the ramps and the cruise of @p plan out in @p p, and certifies that they join. */
template<typename T>
constexpr void plan_phases(TrapezoidalResult<T>& p, const TrapezoidalAxis<T>& axis, const PeakPlan<T>& plan) {
    const T    Xi = p.start_position;
    const T    Vi = p.start_velocity;
    const T    Xf = p.end_position;
    const T    Vf = p.end_velocity;
    const auto first = axis.first(plan);
    const auto last = axis.last(plan);

    // Certify: the end of the cruise, measured from the start, meets the start of the last ramp, measured
    // back from the end. The second term is the rounding of a speed, over the ramp that makes it.
    const T duration = first.time + plan.cruise + last.time;
    const T x_peak = Xi + first.distance;
    const T x_last = Xf - last.distance;
    const T gap = damp::abs(x_peak + (plan.peak * plan.cruise) - x_last);
    const T speed = damp::abs(Vi) + damp::abs(plan.peak) + damp::abs(Vf);
    const T gap_tol = (damp::sqrt(damp::eps<T>()) * (damp::abs(Xi) + damp::abs(Xf) + (speed * duration)))
                    + (T{64} * damp::eps<T>() * speed * speed / damp::min(axis.Amax, axis.Dmax));
    if (!damp::isfinite(duration) || !damp::isfinite(gap) || !(gap <= gap_tol)) {
        set_status(p, DesignStatus::not_converged);
        return;
    }

    // Each ramp turns at 0 where it has both parts.
    const T ab = first.sign * axis.Dmax;
    const T ag = first.sign * axis.Amax;
    const T bb = last.sign * axis.Dmax;
    const T bg = last.sign * axis.Amax;

    const TrapezoidalSegment<T> phases[TrapezoidalResult<T>::kMaxSegments] = {
        {.duration = first.brake_time, .position = Xi, .velocity = Vi, .acceleration = ab},
        {.duration = first.grow_time, .position = Xi + first.brake_distance, .velocity = (first.brake_time > T{0}) ? T{0} : Vi, .acceleration = ag},
        {.duration = plan.cruise, .position = x_peak, .velocity = plan.peak},
        {.duration = last.brake_time, .position = x_last, .velocity = plan.peak, .acceleration = bb},
        {.duration = last.grow_time, .position = x_last + last.brake_distance, .velocity = (last.brake_time > T{0}) ? T{0} : plan.peak, .acceleration = bg},
    };
    T start_time{0};
    for (const TrapezoidalSegment<T>& phase : phases) {
        if (phase.duration > T{0}) { // the others vanished
            p.segments[p.count] = phase;
            p.segments[p.count].start_time = start_time;
            ++p.count;
            start_time += phase.duration;
        }
    }
    p.peak_velocity = plan.peak;
    p.accel_time = first.time;
    p.cruise_time = plan.cruise;
    p.decel_time = last.time;
    p.duration = start_time;
    set_status(p, DesignStatus::ok);
}
} // namespace detail

/**
 * @brief Designs the move between two states, each a position and a velocity.
 *
 * Plans a trapezoidal move, which speeds up, cruises, and slows down at the limits, to arrive in the least time.
 * Its acceleration steps, so where that excites the machine use design::scurve.
 *
 * @code
 * constexpr trajectory::TrajectoryLimits kLimits{.max_velocity = 0.5, .max_acceleration = 2.0, .max_deceleration = 2.0};
 * constexpr auto kMove = design::trapezoidal(0.0, 0.2, kLimits); // rest to rest
 *
 * static constinit trajectory::Trajectory move{kMove.as<float>()};
 * const auto ref = move.step(dt); // each tick
 * @endcode
 *
 * An end that moves gives its velocity: `design::trapezoidal({.position = 0.2, .velocity = 1.0}, {.position = 0.5}, kLimits)`.
 * The start may be faster than `max_velocity`, and the move then brakes to it first, or it may move away from the target,
 * and the move then stops and turns back. Several axes that are to finish together are planned in one call, from an array of
 * starts, one of targets, and one of limits.
 *
 * @tparam T      Scalar type
 * @param start   Start position and velocity, at rest where the velocity is left out
 * @param end     Target position and velocity, |velocity| ≤ max_velocity
 * @param limits  The axis's limits: max_velocity, max_acceleration, and max_deceleration
 * @return The planned move, a @ref TrapezoidalResult for a Trajectory to play.
 *
 * @par Errors
 * - `invalid_parameter`: limits that are not valid(), an input that is not finite, a target velocity past
 *   max_velocity, or an acceleration or a jerk at an end, which this move has no condition for.
 * - `not_converged`: no plan passes the check that its phases join.
 *
 * @par Algorithm
 * The move ramps to a peak velocity, cruises there where the peak is ±max_velocity, and ramps to the target velocity.
 * A ramp brakes at max_deceleration while the speed falls and speeds up at max_acceleration while it grows, so one that
 * reverses the axis changes from one to the other as it stops.
 *
 * The direct ramp from the start velocity to the target velocity covers one distance. For a longer one the peak is above
 * both velocities, and for a shorter one below both. That is the least time: of all the moves of a given length in time
 * it has the greatest velocity at every instant, or the least, so none covers the distance sooner. The peak comes in
 * closed form from the distance that the direct ramp leaves.
 *
 * @see "Trajectory Planning for Automatic Machines and Robots" (Biagiotti & Melchiorri, 2008), §3
 */
template<typename T = double>
[[nodiscard]] constexpr TrapezoidalResult<T> trapezoidal(
    const trajectory::TrajectoryBoundary<T>& start,
    const trajectory::TrajectoryBoundary<T>& end,
    const trajectory::TrajectoryLimits<T>&   limits
) {
    TrapezoidalResult<T> p = detail::unplanned_trapezoid(start, end);
    const auto           problem = detail::trapezoidal_problem(start, end, limits);
    if (problem.status != DesignStatus::ok || problem.there) {
        detail::set_status(p, problem.status); // at the target already: an empty (zero-duration) profile
        return p;
    }
    detail::plan_phases(p, problem.move.axis, problem.move.fastest());
    return p;
}

/**
 * @brief Designs the moves of several axes between two states each, all of one duration.
 *
 * It takes the first time that every axis can take, and plans each move for that time: every axis starts and ends in
 * exactly the position and velocity given, inside its own limits. A target at rest can take any longer time, so
 * the axes then arrive in the slowest one's least time.
 *
 * @code
 * trajectory::Trajectory move{design::trapezoidal(damp::array{now_x, now_y}, damp::array{to_x, to_y}, damp::array{kX, kY})};
 * const auto ref = move.step(dt); // each tick: ref[0] and ref[1]
 * @endcode
 *
 * One Trajectory plays the group, and `set_profile` hands it another on any tick, planned from the states commanded then.
 * The moves are also in `axes`, one TrapezoidalResult each.
 *
 * @tparam NAxes  Number of axes
 * @tparam T      Scalar type
 * @param starts  Each axis's start position and velocity
 * @param targets Each axis's target position and velocity, |velocity| ≤ its max_velocity
 * @param limits  Each axis's limits: max_velocity, max_acceleration, and max_deceleration
 * @return The planned moves, a @ref MoveGroupResult for a Trajectory to play.
 *
 * @par Algorithm
 * For several axes, each is planned in its least time first, and the longest is the first candidate. An axis takes a longer time
 * with a slower cruise, whose speed comes in closed form. One that is to pass its target at a speed may have times past its least
 * one that no move takes, as it has to stop, go back, and come again. Where the candidate is one of those, the first time after
 * them is the next candidate, and the axes are asked again, a bounded number of times.
 */
template<size_t NAxes, typename T>
    requires(NAxes > 0)
[[nodiscard]] constexpr MoveGroupResult<NAxes, TrapezoidalResult<T>> trapezoidal(
    const damp::array<trajectory::TrajectoryBoundary<T>, NAxes>& starts,
    const damp::array<trajectory::TrajectoryBoundary<T>, NAxes>& targets,
    const damp::array<trajectory::TrajectoryLimits<T>, NAxes>&   limits
) {
    damp::array<TrapezoidalResult<T>, NAxes>          axes{};
    damp::array<detail::TrapezoidalProblem<T>, NAxes> problems{};
    for (size_t i = 0; i < NAxes; ++i) {
        axes[i] = detail::unplanned_trapezoid(starts[i], targets[i]);
        problems[i] = detail::trapezoidal_problem(starts[i], targets[i], limits[i]);
    }
    return detail::plan_group(problems, axes, [&](size_t i, TrapezoidalResult<T>& axis, const detail::TimedTrapezoid<T>& move) {
        detail::plan_phases(axis, problems[i].move.axis, move.plan);
        return axis.success;
    });
}

/**
 * @brief Designs the move from rest at one position to rest at another.
 * @param from    Start position
 * @param to      Target position
 * @param limits  The axis's limits: max_velocity, max_acceleration, and max_deceleration
 */
template<typename T = double>
[[nodiscard]] constexpr TrapezoidalResult<T> trapezoidal(T from, T to, const trajectory::TrajectoryLimits<T>& limits) {
    return trapezoidal<T>({.position = from}, {.position = to}, limits);
}

} // namespace damp::design
