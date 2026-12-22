// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file scurve.hpp
 * @brief Designs an S-curve move, `design::scurve`: the least time under velocity, acceleration, and jerk limits.
 *
 * The acceleration ramps where a trapezoidal move's steps, so the drive's torque does not step either.
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/segment.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix_traits.hpp" // eps
#include "damp/trajectory/detail/profile_rules.hpp"
#include "damp/trajectory/detail/scurve_average.hpp"
#include "damp/trajectory/detail/scurve_move.hpp"
#include "damp/trajectory/detail/scurve_sync.hpp"
#include "damp/trajectory/move_group.hpp"        // IWYU pragma: export
#include "damp/trajectory/trajectory_player.hpp" // IWYU pragma: export
#include "damp/trajectory/trajectory_types.hpp"  // IWYU pragma: export

namespace damp::design {

/** @brief Holds one phase of an S-curve, of constant jerk, with the state at its start. */
template<typename T = double>
struct ScurveSegment {
    T start_time{T{0}};   ///< When the phase starts [s]
    T duration{T{0}};     ///< Its length [s]
    T position{T{0}};     ///< At the start [LU]
    T velocity{T{0}};     ///< At the start [LU/s]
    T acceleration{T{0}}; ///< At the start [LU/s²]
    T jerk{T{0}};         ///< Throughout [LU/s³]

    /** @brief Returns the state @p tau after the phase starts. */
    [[nodiscard]] constexpr TrajectoryState<T> state(T tau) const {
        return {
            .position = position + (velocity * tau) + (static_cast<T>(0.5) * acceleration * tau * tau) + (jerk * tau * tau * tau / T{6}),
            .velocity = velocity + (acceleration * tau) + (static_cast<T>(0.5) * jerk * tau * tau),
            .acceleration = acceleration + (jerk * tau),
            .jerk = jerk,
        };
    }

    /** @brief Converts the segment to another scalar type. */
    template<typename U>
    [[nodiscard]] constexpr ScurveSegment<damp::remove_const_t<U>> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Holds a planned S-curve move, its phases of constant jerk, for a Trajectory to play.
 * @tparam T Scalar type
 */
template<typename T = double>
struct [[nodiscard]] ScurveResult {
    static constexpr size_t kMaxSegments = 11; ///< Phases a move has at most: a cruise between two ramps, each of three phases, or five where it passes through a stop

    damp::array<ScurveSegment<T>, kMaxSegments> segments{}; ///< The phases that did not vanish, in order

    size_t       count{0};                            ///< Segments in use
    T            duration{T{0}};                      ///< Length of the move [s]
    T            start_position{T{0}};                ///< Start position [LU]
    T            start_velocity{T{0}};                ///< Start velocity [LU/s]
    T            start_acceleration{T{0}};            ///< Start acceleration [LU/s²]
    T            end_position{T{0}};                  ///< Target position [LU]
    T            end_velocity{T{0}};                  ///< Target velocity [LU/s]
    T            end_acceleration{T{0}};              ///< Target acceleration [LU/s²]
    bool         success{false};                      ///< status == DesignStatus::ok
    DesignStatus status{DesignStatus::not_converged}; ///< ok, or why the design failed

    /** @brief Returns true when the design succeeded. */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /**
     * @brief Returns the state at time t. Outside [0, duration] the position and velocity of that end hold, at acceleration 0.
     *
     * A failed design holds its start state. The segment is found by binary search over the segment starts, at most 4 halvings.
     */
    [[nodiscard]] constexpr TrajectoryState<T> eval(T t) const {
        TrajectoryState<T> s{};
        if (success && t >= duration) { // first, so that a move of no length in time ends too
            s.position = end_position;
            s.velocity = end_velocity;
            s.acceleration = (t > duration) ? T{0} : end_acceleration;
            return s;
        }
        if (t <= T{0} || count == 0 || !success) {
            s.position = start_position;
            s.velocity = start_velocity;
            s.acceleration = (success && !(t < T{0})) ? start_acceleration : T{0};
            return s;
        }
        const size_t i = detail::segment_at<kMaxSegments>(count, t, [this](size_t j) { return segments[j].start_time; });
        return segments[i].state(t - segments[i].start_time);
    }

    /** @brief Converts the profile to another scalar type, to plan in double and run in float. */
    template<typename U>
    [[nodiscard]] constexpr ScurveResult<damp::remove_const_t<U>> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {

/** @brief Lays the phases out in @p prof from its start, their jerks in units of @p J, and returns the state they end at, or nothing where one is not finite. */
template<typename T, size_t N>
[[nodiscard]] constexpr damp::optional<TrajectoryState<T>> lay_out(ScurveResult<T>& prof, const damp::array<ScurvePhase<T>, N>& phases, T J) {
    ScurveSegment<T> seg{.position = prof.start_position, .velocity = prof.start_velocity, .acceleration = prof.start_acceleration};
    size_t           n = 0;
    for (const ScurvePhase<T>& phase : phases) {
        if (!damp::isfinite(phase.duration)) {
            return damp::nullopt;
        }
        if (!(phase.duration > T{0})) {
            continue; // the phase vanished
        }
        const T jerk = phase.jerk * J;
        if (n > 0 && !(damp::abs(jerk - prof.segments[n - 1].jerk) > T{0})) {
            seg = prof.segments[--n]; // the last phase goes on
        }
        if (n == ScurveResult<T>::kMaxSegments) {
            return damp::nullopt;
        }
        seg.acceleration = phase.cruise ? T{0} : seg.acceleration; // what rounding leaves of it would add up over a long cruise
        seg.duration += phase.duration;
        seg.jerk = jerk;
        prof.segments[n] = seg;
        ++n;
        const TrajectoryState<T> then = seg.state(seg.duration);
        seg = {.start_time = seg.start_time + seg.duration, .position = then.position, .velocity = then.velocity, .acceleration = then.acceleration};
    }
    prof.count = n;
    prof.duration = seg.start_time;
    return seg.state(T{0});
}

/** @brief A move of one axis as its design is asked for it, in the solver's units, where max_jerk is 1. The time stays in seconds. */
template<typename T>
struct ScurveProblem {
    ScurveShed<T>  shed{};
    ScurveTimes<T> times{};
    DesignStatus   status{DesignStatus::invalid_parameter};
    bool           there{false}; ///< Already at the target

    /** @brief The move of the least time, what the start sheds included. */
    [[nodiscard]] constexpr TimedMove<T> fastest() const {
        if (there) {
            return {.end_a = times.move.axis.end.a};
        }
        TimedMove<T> move = times.fastest();
        move.time += shed.time;
        return move;
    }

    /** @brief The first move that takes @p time or longer, where the least time is no longer than that. */
    [[nodiscard]] constexpr TimedMove<T> from(T time) const {
        const T      left = time - shed.time;
        TimedMove<T> move = times.from(left);
        move.time = (move.time > left) ? (move.time + shed.time) : time;
        return move;
    }
};

/** @brief The move between two states, or why there is none to plan. */
template<typename T>
[[nodiscard]] constexpr ScurveProblem<T>
scurve_problem(const trajectory::TrajectoryBoundary<T>& start, const trajectory::TrajectoryBoundary<T>& end, const trajectory::TrajectoryLimits<T>& limits) {
    ScurveProblem<T> problem{};
    const T          h = end.position - start.position;
    if (!limits.valid_jerk_limited() || !holds_boundary<3>(start) || !holds_boundary<3>(end) || !damp::isfinite(h)) {
        return problem;
    }
    const T    J = limits.max_jerk;
    const T    Vmax = limits.max_velocity / J;
    const T    slow = limits.max_deceleration / J;
    const T    grow = limits.max_acceleration / J;
    const auto target = ScurveState<T>::at(end.velocity / J, -end.acceleration / J); // backward in time
    if (!holds_state(target, grow, slow, Vmax)) {
        return problem;
    }
    problem.shed = detail::shed(at_limit(ScurveState<T>::at(start.velocity / J, start.acceleration / J), Vmax), slow, grow);
    const auto axis = ScurveAxis<T>::between(problem.shed.state, at_limit(target, Vmax), grow, slow, Vmax);
    const T    rounding = T{4} * damp::eps<T>() * (damp::abs(start.position) + damp::abs(end.position)) / J;
    problem.times = ScurveTimes<T>::of(axis, (h / J) - problem.shed.distance, Vmax, rounding);
    problem.there = !(damp::abs(h) > T{0}) && !(damp::abs(start.velocity - end.velocity) > T{0}) && !(damp::abs(start.acceleration - end.acceleration) > T{0});
    problem.status = DesignStatus::ok;
    return problem;
}

/** @brief A move between two states that is not planned yet. */
template<typename T>
[[nodiscard]] constexpr ScurveResult<T> unplanned_scurve(const trajectory::TrajectoryBoundary<T>& start, const trajectory::TrajectoryBoundary<T>& end) {
    ScurveResult<T> prof{};
    prof.start_position = start.position;
    prof.start_velocity = start.velocity;
    prof.start_acceleration = start.acceleration;
    prof.end_position = end.position;
    prof.end_velocity = end.velocity;
    prof.end_acceleration = end.acceleration;
    return prof;
}

/** @brief Lays the phases out in @p prof and certifies them: the integrated state lands on the target, to the rounding that formed it. */
template<typename T, size_t N>
constexpr void plan_phases(ScurveResult<T>& prof, const damp::array<ScurvePhase<T>, N>& phases, const trajectory::TrajectoryLimits<T>& limits) {
    const T    J = limits.max_jerk;
    const auto at_end = lay_out(prof, phases, J);

    const T    root_eps = damp::sqrt(damp::eps<T>());
    const T    position_rounding = damp::eps<T>() * (damp::abs(prof.start_position) + damp::abs(prof.end_position));
    const T    h = prof.end_position - prof.start_position;
    const T    speed = damp::abs(prof.start_velocity) + limits.max_velocity + (static_cast<T>(0.5) * prof.start_acceleration * (prof.start_acceleration / J));
    const T    ramps = (limits.max_deceleration / J) + (limits.max_acceleration / J);
    const T    reach = (root_eps * (damp::abs(h) + (speed * prof.duration))) + (T{32} * damp::eps<T>() * speed * ramps) + (T{16} * position_rounding);
    const T    accel = damp::abs(prof.start_acceleration) + damp::max(limits.max_acceleration, limits.max_deceleration);
    const auto lands = [](T got, T want, T gate) { return damp::isfinite(got) && damp::abs(got - want) <= gate; };
    const bool landed = at_end && damp::isfinite(prof.duration) && lands(at_end->position, prof.end_position, reach)
                     && lands(at_end->velocity, prof.end_velocity, root_eps * speed) && lands(at_end->acceleration, prof.end_acceleration, root_eps * accel);
    set_status(prof, landed ? DesignStatus::ok : DesignStatus::not_converged);
}

/** @brief Whether every phase of @p prof starts within its limits, or within what its start leaves no choice of. */
template<typename T>
[[nodiscard]] constexpr bool keeps(const ScurveResult<T>& prof, const trajectory::TrajectoryLimits<T>& limits) {
    const T slack = T{1} + damp::sqrt(damp::eps<T>());
    const T a = damp::abs(prof.start_acceleration);
    const T speed = damp::max(limits.max_velocity, damp::abs(prof.start_velocity) + (static_cast<T>(0.5) * a * (a / limits.max_jerk)));
    const T accel = damp::max(damp::max(limits.max_acceleration, limits.max_deceleration), a);
    bool    ok = true;
    for (size_t i = 0; i < prof.count; ++i) {
        ok = ok && damp::abs(prof.segments[i].velocity) <= speed * slack && damp::abs(prof.segments[i].acceleration) <= accel * slack;
    }
    return ok;
}

} // namespace detail

/**
 * @brief Designs the move between two states, each a position, a velocity, and an acceleration.
 *
 * Plans an S-curve move, whose acceleration ramps at a jerk limit, to arrive in the least time without
 * exciting the machine as a trapezoidal move does.
 *
 * @code
 * constexpr trajectory::TrajectoryLimits kLimits{.max_velocity = 0.5, .max_acceleration = 2.0, .max_deceleration = 2.0, .max_jerk = 40.0};
 * constexpr auto kMove = design::scurve(0.0, 0.2, kLimits); // rest to rest
 *
 * static constinit trajectory::Trajectory move{kMove.as<float>()};
 * const auto ref = move.step(dt); // each tick
 * @endcode
 *
 * An end that moves gives its velocity: `design::scurve({.position = 0.2, .velocity = 1.0}, {.position = 0.5}, kLimits)`.
 * One that speeds up or slows down gives its acceleration too. As the jerk limit grows, the move becomes design::trapezoidal's.
 *
 * @par A new target while the axis moves
 * Plan from the state the axis is commanded to now, on the tick the target comes, and hand the move to the player:
 *
 * @code
 * const trajectory::TrajectoryBoundary<float> now{.position = ref.position, .velocity = ref.velocity, .acceleration = ref.acceleration};
 * if (!move.set_profile(design::scurve(now, target, kLimits.as<float>()))) {
 *     // refused: the old move plays on
 * }
 * @endcode
 *
 * The position, the velocity, and the acceleration go on without a step, whatever the target is. Plan when the target
 * changes, not on every tick: at a moving target, a move planned again on its way there may miss the distance by its
 * rounding, and have to back up and come again. A move that ends with a velocity or an acceleration needs its next target
 * by its last tick, as the player holds that last state. A start past max_velocity by rounding alone, as in a cruise, is at it. A `SnapLimit` ramps the jerk, which otherwise steps, for a machine that its steps excite. Several axes that are to finish together are planned in one call,
 * from an array of starts, one of targets, and one of limits.
 *
 * In float on a Cortex-M4F a plan takes about 6,000 cycles, and 9,200 at most in tests, 35 and 55 µs at 168 MHz: an
 * estimate, from the instructions that it runs. The tick that plans pays for it, once for each axis. Where that is too
 * long for the tick, plan in a slower task from the state that the axis will be commanded to some ticks from now, and
 * hand the move over once those ticks have run:
 *
 * @code
 * const auto then = move.eval(move.time() + (kAhead * dt)); // in the slower task, for `start`
 * @endcode
 *
 * @tparam T      Scalar type
 * @param start   Start position, velocity, and acceleration, each 0 where left out; one past a limit comes back under it first, as fast as the others let it
 * @param end     Target position, velocity, and acceleration, inside the limits
 * @param limits  The axis's limits, all four
 * @return The planned move, a @ref ScurveResult for a Trajectory to play.
 *
 * @par Errors
 * - `invalid_parameter`: limits that are not valid_jerk_limited(), an input that is not finite, a jerk at an end, or a
 *   target that the axis cannot both reach and leave inside its limits. Those have a velocity v past max_velocity, or an
 *   acceleration a that is past the limit there, that takes |v| + a²/(2·max_jerk) past max_velocity, or whose square is
 *   more than 2·max_jerk·|v| over the square of the lower of max_acceleration and max_deceleration, which holds at a stop.
 * - `not_converged`: the phases, integrated, end too far from the target.
 *
 * @par Algorithm
 * The move ramps to a peak velocity, cruises there where the peak is ±max_velocity, and ramps to the target velocity.
 * Each phase has a constant jerk, and is integrated exactly. A ramp has three: the acceleration rises, holds its limit,
 * and falls. That limit is max_deceleration while the speed falls and max_acceleration while it grows. A ramp that
 * reverses the axis has up to five: it brakes, the jerk carries the acceleration from one limit to the other, and it
 * speeds up. The change is before the stop where max_acceleration is the lower limit and after it where
 * max_deceleration is, so the axis passes through the stop at the lower of the two at most.
 *
 * The direct ramp from the start to the target covers one distance. For a longer one the velocity is raised, and for a
 * shorter one lowered: first by moves that leave the ramp at one jerk line and join it at another, whose acceleration does
 * not come to 0 between, and then by those with a peak. The first that covers the distance is the
 * least time: of all the moves of a given length in time it has the greatest velocity at every instant, or the least, so
 * none covers the distance sooner. With an acceleration of one sign at both ends there can be times that no move takes,
 * between a direct ramp and one that comes to acceleration 0, and a distance missed before them takes a time after them.
 *
 * A start past max_velocity brakes to it as hard as the limits let it, and one with its acceleration past its limit
 * brings that under it at max_jerk. Where its jerk cannot stop it in time, it passes max_velocity first.
 *
 * What a ramp covers is a closed form of the velocity that it ends at, by whether it holds its acceleration limit, so one
 * equation gives the peak, or where the two jerk lines meet. Newton's method solves it from a bound above the answer, in
 * 3 to 5 steps and held in a bracket. The steps are capped, at 12 in float and 26 in double, so a plan runs in bounded
 * time, without allocation.
 *
 * @see "Jerk-limited Real-time Trajectory Generation with Arbitrary Target States" (Berscheid & Kröger, 2021), the problem, and the times that the tests compare with
 * @see "On-Line Planning of Time-Optimal, Jerk-Limited Trajectories" (Haschke, Weitnauer & Ritter, 2008), §III, one equation for the peak by which ramps hold their limit
 * @see "On-Line Trajectory Generation in Robotic Systems" (Kröger, 2010)
 * @see "Trajectory Planning for Automatic Machines and Robots" (Biagiotti & Melchiorri, 2008), §3.4
 */
template<typename T = double>
[[nodiscard]] constexpr ScurveResult<T> scurve(
    const trajectory::TrajectoryBoundary<T>& start,
    const trajectory::TrajectoryBoundary<T>& end,
    const trajectory::TrajectoryLimits<T>&   limits
) {
    ScurveResult<T> prof = detail::unplanned_scurve(start, end);
    const auto      problem = detail::scurve_problem(start, end, limits);
    if (problem.status != DesignStatus::ok || problem.there) {
        detail::set_status(prof, problem.status); // at the target already: an empty (zero-duration) profile
        return prof;
    }
    const auto& move = problem.times.move;
    detail::plan_phases(prof, detail::scurve_phases(problem.shed, move.axis, move.axis.fastest(move.h, move.Vmax, move.rounding)), limits);
    return prof;
}

/**
 * @brief Designs the move from rest at one position to rest at another.
 * @param from    Start position
 * @param to      Target position
 * @param limits  The axis's limits, all four
 */
template<typename T = double>
[[nodiscard]] constexpr ScurveResult<T> scurve(T from, T to, const trajectory::TrajectoryLimits<T>& limits) {
    return scurve<T>({.position = from}, {.position = to}, limits);
}

/**
 * @brief Designs the moves of several axes between two states each, all of one duration.
 *
 * It takes the first time that every axis can take, and plans each move for that time: every axis starts and ends in
 * exactly the position, velocity, and acceleration given, inside its own limits. A target at rest can take any longer
 * time, so the axes then arrive in the slowest one's least time.
 *
 * @code
 * trajectory::Trajectory move{design::scurve(damp::array{now_x, now_y}, damp::array{to_x, to_y}, damp::array{kX, kY})};
 * const auto ref = move.step(dt); // each tick: ref[0] and ref[1]
 * @endcode
 *
 * One Trajectory plays the group, and `set_profile` hands it another on any tick, planned from the states commanded then.
 * The moves are also in `axes`, one ScurveResult each. An axis that has to wait for a slower one is planned a second time,
 * for the time they share, which costs two to three times its first plan.
 *
 * @tparam NAxes  Number of axes
 * @tparam T      Scalar type
 * @param starts  Each axis's start position, velocity, and acceleration
 * @param targets Each axis's target position, velocity, and acceleration, inside its limits
 * @param limits  Each axis's limits, all four
 * @return The planned moves, a @ref MoveGroupResult for a Trajectory to play.
 *
 * @par Algorithm
 * For several axes, each is planned in its least time first, and the longest is the first candidate. An axis whose
 * velocity or acceleration at its target is not 0 may have times past its least one that no move takes. Where the
 * candidate is one of those, the first time after them is the next candidate, and the axes are asked again, a bounded
 * number of times. An axis takes a longer time with a lower peak and a longer cruise, or by sharing the time that
 * its direct ramp leaves between a wait at the start's speed and one at the target's.
 *
 * @see "Jerk-limited Real-time Trajectory Generation with Arbitrary Target States" (Berscheid & Kröger, 2021), §IV.C to E, the blocked intervals and the first time that no axis blocks
 * @see "On-Line Planning of Time-Optimal, Jerk-Limited Trajectories" (Haschke, Weitnauer & Ritter, 2008), §III.B, a longer move by a lower peak
 */
template<size_t NAxes, typename T>
    requires(NAxes > 0)
[[nodiscard]] constexpr MoveGroupResult<NAxes, ScurveResult<T>> scurve(
    const damp::array<trajectory::TrajectoryBoundary<T>, NAxes>& starts,
    const damp::array<trajectory::TrajectoryBoundary<T>, NAxes>& targets,
    const damp::array<trajectory::TrajectoryLimits<T>, NAxes>&   limits
) {
    damp::array<ScurveResult<T>, NAxes>          axes{};
    damp::array<detail::ScurveProblem<T>, NAxes> problems{};
    for (size_t i = 0; i < NAxes; ++i) {
        axes[i] = detail::unplanned_scurve(starts[i], targets[i]);
        problems[i] = detail::scurve_problem(starts[i], targets[i], limits[i]);
    }
    return detail::plan_group(problems, axes, [&](size_t i, ScurveResult<T>& axis, const detail::TimedMove<T>& move) {
        detail::plan_phases(axis, detail::scurve_phases(problems[i].shed, problems[i].times.move.axis, move), limits[i]);
        return axis.success && detail::keeps(axis, limits[i]);
    });
}

/**
 * @brief Limits the snap of an S-curve, the rate of its jerk, which otherwise steps.
 *
 * An option of design::scurve, for a stage or a gantry whose structure the steps of the jerk excite. The move takes longer
 * for it, by about the time that the jerk takes to come up, `max_jerk / max_snap`.
 *
 * @tparam T Scalar type, which the design converts to the move's
 */
template<typename T = double>
struct SnapLimit {
    using option_kind = kind::SnapLimit; ///< Design option kind

    T max_snap{0}; ///< Greatest |snap| [LU/s⁴], finite and > 0
};

/** @brief Holds one phase of a snap-limited S-curve, of constant snap, with the state at its start. */
template<typename T = double>
struct SnapSegment {
    T start_time{T{0}};   ///< When the phase starts [s]
    T duration{T{0}};     ///< Its length [s]
    T position{T{0}};     ///< At the start [LU]
    T velocity{T{0}};     ///< At the start [LU/s]
    T acceleration{T{0}}; ///< At the start [LU/s²]
    T jerk{T{0}};         ///< At the start [LU/s³]
    T snap{T{0}};         ///< Throughout [LU/s⁴]

    /** @brief Returns the state @p tau after the phase starts. */
    [[nodiscard]] constexpr TrajectoryState<T> state(T tau) const {
        const T half = static_cast<T>(0.5);
        const T sixth = static_cast<T>(1.0 / 6.0);
        return {
            .position = position + (tau * (velocity + (tau * ((half * acceleration) + (tau * ((sixth * jerk) + (static_cast<T>(1.0 / 24.0) * snap * tau))))))),
            .velocity = velocity + (tau * (acceleration + (tau * ((half * jerk) + (sixth * snap * tau))))),
            .acceleration = acceleration + (tau * (jerk + (half * snap * tau))),
            .jerk = jerk + (snap * tau),
        };
    }

    /** @brief Returns the phase that follows this one, with its start alone. */
    [[nodiscard]] constexpr SnapSegment next() const {
        const TrajectoryState<T> then = state(duration);
        return {.start_time = start_time + duration, .position = then.position, .velocity = then.velocity, .acceleration = then.acceleration, .jerk = then.jerk};
    }

    /** @brief Converts the segment to another scalar type. */
    template<typename U>
    [[nodiscard]] constexpr SnapSegment<damp::remove_const_t<U>> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Holds a planned snap-limited S-curve, its phases of constant snap, for a Trajectory to play.
 * @tparam T Scalar type
 */
template<typename T = double>
struct [[nodiscard]] SnapLimitedResult {
    static constexpr size_t kMaxSegments = 15; ///< Phases a move has at most: each end of the window passes the S-curve's seven

    damp::array<SnapSegment<T>, kMaxSegments> segments{}; ///< The phases that did not vanish, in order

    size_t       count{0};                            ///< Segments in use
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
     * @brief Returns the state at time t. Outside [0, duration] the position and velocity of that end hold, at acceleration 0.
     *
     * A failed design holds its start state. The segment is found by binary search over the segment starts, at most 4 halvings.
     */
    [[nodiscard]] constexpr TrajectoryState<T> eval(T t) const {
        if (success && t >= duration) {
            return {.position = end_position, .velocity = end_velocity};
        }
        if (t <= T{0} || count == 0 || !success) {
            return {.position = start_position, .velocity = start_velocity};
        }
        const size_t i = detail::segment_at<kMaxSegments>(count, t, [this](size_t j) { return segments[j].start_time; });
        return segments[i].state(t - segments[i].start_time);
    }

    /** @brief Converts the profile to another scalar type, to plan in double and run in float. */
    template<typename U>
    [[nodiscard]] constexpr SnapLimitedResult<damp::remove_const_t<U>> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {

/** @brief The options design::scurve takes. */
using scurve_options = option_set<kind::SnapLimit>;

/** @brief Whether the phases of @p prof end at its target at rest, and keep the limits at each phase's start, to rounding. */
template<typename T>
[[nodiscard]] constexpr bool holds_average(const SnapLimitedResult<T>& prof, const damp::optional<TrajectoryState<T>>& at_end, const trajectory::TrajectoryLimits<T>& limits, T max_snap) {
    if (!at_end || !damp::isfinite(prof.duration)) {
        return false;
    }
    const T    root_eps = damp::sqrt(damp::eps<T>());
    const T    speed = damp::max(limits.max_velocity, damp::abs(prof.start_velocity));
    const T    accel = damp::max(limits.max_acceleration, limits.max_deceleration);
    const T    reach = (root_eps * (damp::abs(prof.end_position - prof.start_position) + (speed * prof.duration)))
                     + (T{16} * damp::eps<T>() * (damp::abs(prof.start_position) + damp::abs(prof.end_position)));
    const T    times = T{32} * damp::eps<T>() * prof.duration; // the rounding of the phases' times
    const T    off_accel = (root_eps * accel) + (times * limits.max_jerk);
    const T    off_jerk = (root_eps * limits.max_jerk) + (times * max_snap);
    const auto within = [](T value, T limit) { return damp::isfinite(value) && damp::abs(value) <= limit; };
    bool       ok = within(at_end->position - prof.end_position, reach) && within(at_end->velocity - prof.end_velocity, root_eps * speed)
                 && within(at_end->acceleration, off_accel) && within(at_end->jerk, off_jerk);
    for (size_t i = 0; i < prof.count; ++i) {
        const SnapSegment<T>& phase = prof.segments[i];
        ok = ok && within(phase.velocity, speed + (root_eps * speed)) && within(phase.acceleration, accel + off_accel) && within(phase.jerk, limits.max_jerk + off_jerk)
          && within(phase.snap, max_snap + (root_eps * max_snap));
    }
    return ok;
}

} // namespace detail

/**
 * @brief Designs a snap-limited move between two states, each a position and a velocity.
 *
 * With a `SnapLimit` the jerk ramps instead of stepping. The move is an S-curve averaged over a short window, planned so that
 * the average starts and ends in exactly the states given.
 *
 * @code
 * constexpr auto kMove = design::scurve(0.0, 0.2, kLimits, design::SnapLimit{.max_snap = 5000.0});
 * static constinit trajectory::Trajectory move{kMove.as<float>()};
 * @endcode
 *
 * Its ends have no acceleration, so it takes a new target only from a steady speed or from rest. Its result is
 * larger than an S-curve's, up to 15 phases of 7 numbers each, and `Law<kMove, float>` keeps them in flash.
 *
 * @tparam T      Scalar type
 * @param start   Start position and velocity
 * @param end     Target position and velocity, |velocity| ≤ max_velocity
 * @param limits  The axis's limits, all four
 * @param option  The first option
 * @param more    The others, in any order, at most one of each kind
 * @return The planned move, a @ref SnapLimitedResult for a Trajectory to play.
 *
 * @par Options
 * - `SnapLimit`: the move takes no longer than about 5 % over the usual 15-phase snap-limited profile from rest to rest, and as long on a move that comes to `max_velocity` and to the acceleration limit.
 *
 * @par Errors
 * - `invalid_parameter`: with a `SnapLimit`, an acceleration at an end, or a `max_snap` that is not finite and positive.
 *
 * @par Algorithm
 * With a `SnapLimit`, the average of an S-curve over a window T has the S-curve's limits, and a snap of at most J/T, or 2J/T where the S-curve has
 * jerks of both signs J within T. A constant speed passes the average with a delay of T/2, so the S-curve starts
 * v·T/2 past the start and ends as much before the target. Its jerk J may be below `max_jerk`: a lower one makes the S-curve
 * longer and the window shorter. The best is found from closed forms for moves from rest to rest and a search of a fixed
 * number of steps, 17 to 34 S-curves in all, and twice that where the next rule holds. Where the axis passes through a stop and its acceleration limits differ, the average would mix them, and
 * the move keeps the lower one throughout.
 *
 * @see "FIR filters for online trajectory planning with time- and frequency-domain specifications" (Biagiotti & Melchiorri, 2012), the average of an S-curve as a snap-limited move
 */
template<typename T = double, typename Option, typename... More>
[[nodiscard]] constexpr auto scurve(
    const trajectory::TrajectoryBoundary<T>& start,
    const trajectory::TrajectoryBoundary<T>& end,
    const trajectory::TrajectoryLimits<T>&   limits,
    const Option&                            option,
    const More&... more
) {
    detail::scurve_options::check<Option, More...>();
    const T              max_snap = static_cast<T>(detail::option<kind::SnapLimit>(SnapLimit<T>{}, option, more...).max_snap);
    SnapLimitedResult<T> prof{};
    prof.start_position = start.position;
    prof.start_velocity = start.velocity;
    prof.end_position = end.position;
    prof.end_velocity = end.velocity;
    const T h = end.position - start.position;
    if (!limits.valid_jerk_limited() || !damp::finite_positive(max_snap) || !detail::holds_boundary<2>(start) || !detail::holds_boundary<2>(end)
        || !(damp::abs(end.velocity) <= limits.max_velocity) || !damp::isfinite(h)) {
        detail::set_status(prof, DesignStatus::invalid_parameter);
        return prof;
    }
    if (!(damp::abs(h) > T{0}) && !(damp::abs(start.velocity - end.velocity) > T{0})) {
        detail::set_status(prof, DesignStatus::ok); // at the target already: an empty (zero-duration) profile
        return prof;
    }

    const T    half = static_cast<T>(0.5);
    const auto shortest = [&](const trajectory::TrajectoryLimits<T>& kept) {
        const auto plan = [&](T jerk, T window) {
            trajectory::TrajectoryLimits<T> with = kept;
            with.max_jerk = jerk;
            const T late = half * window * start.velocity;
            const T early = half * window * end.velocity;
            return scurve<T>({.position = late, .velocity = start.velocity}, {.position = h - early, .velocity = end.velocity}, with);
        };
        const auto plain = plan(kept.max_jerk, T{0});
        if (plain.success && !detail::scurve_jerks(plain).any) { // it goes on at one speed: nothing to average
            return detail::AveragedMove<ScurveResult<T>, T>{.move = plain, .time = plain.duration};
        }
        return detail::shortest_average(plan, h, kept, max_snap);
    };
    auto averaged = shortest(limits);
    if (averaged.reverses && damp::abs(limits.max_acceleration - limits.max_deceleration) > T{0}) {
        trajectory::TrajectoryLimits<T> lower = limits;
        lower.max_acceleration = damp::min(limits.max_acceleration, limits.max_deceleration);
        lower.max_deceleration = lower.max_acceleration;
        averaged = shortest(lower);
    }
    const auto at_end = averaged.move.success ? detail::lay_out_average(prof, averaged) : damp::optional<TrajectoryState<T>>{};
    detail::set_status(prof, detail::holds_average(prof, at_end, limits, max_snap) ? DesignStatus::ok : DesignStatus::not_converged);
    return prof;
}

/**
 * @brief Designs a snap-limited move from rest at one position to rest at another.
 * @param from    Start position
 * @param to      Target position
 * @param limits  The axis's limits, all four
 * @param option  The first option
 * @param more    The others, in any order, at most one of each kind
 */
template<typename T = double, typename Option, typename... More>
[[nodiscard]] constexpr auto scurve(T from, T to, const trajectory::TrajectoryLimits<T>& limits, const Option& option, const More&... more) {
    return scurve<T>(trajectory::TrajectoryBoundary<T>{.position = from}, trajectory::TrajectoryBoundary<T>{.position = to}, limits, option, more...);
}

} // namespace damp::design
