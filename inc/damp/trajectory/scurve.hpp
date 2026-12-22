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
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/segment.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix_traits.hpp" // eps
#include "damp/trajectory/detail/profile_rules.hpp"
#include "damp/trajectory/detail/scurve_move.hpp"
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
        if (t <= T{0} || count == 0 || !success) {
            s.position = start_position;
            s.velocity = start_velocity;
            s.acceleration = (success && !(t < T{0}) && !(t > duration)) ? start_acceleration : T{0};
            return s;
        }
        if (t >= duration) {
            s.position = end_position;
            s.velocity = end_velocity;
            s.acceleration = (t > duration) ? T{0} : end_acceleration;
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
 * by its last tick, as the player holds that last state.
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
    ScurveResult<T> prof{};
    prof.start_position = start.position;
    prof.start_velocity = start.velocity;
    prof.start_acceleration = start.acceleration;
    prof.end_position = end.position;
    prof.end_velocity = end.velocity;
    prof.end_acceleration = end.acceleration;

    const T h = end.position - start.position;
    if (!limits.valid_jerk_limited() || !detail::holds_boundary<3>(start) || !detail::holds_boundary<3>(end) || !damp::isfinite(h)) {
        detail::set_status(prof, DesignStatus::invalid_parameter);
        return prof;
    }

    // The solver's units, where max_jerk is 1. The time stays in seconds.
    const T    J = limits.max_jerk;
    const T    Vmax = limits.max_velocity / J;
    const T    slow = limits.max_deceleration / J;
    const T    grow = limits.max_acceleration / J;
    const auto target = detail::ScurveState<T>::at(end.velocity / J, -end.acceleration / J); // backward in time
    if (!detail::holds_state(target, grow, slow, Vmax)) {
        detail::set_status(prof, DesignStatus::invalid_parameter);
        return prof;
    }
    if (!(damp::abs(h) > T{0}) && !(damp::abs(start.velocity - end.velocity) > T{0}) && !(damp::abs(start.acceleration - end.acceleration) > T{0})) {
        detail::set_status(prof, DesignStatus::ok); // already at the target state; empty (zero-duration) profile
        return prof;
    }

    const auto shed = detail::shed(detail::ScurveState<T>::at(start.velocity / J, start.acceleration / J), slow, grow);
    const auto axis = detail::ScurveAxis<T>::between(shed.state, target, grow, slow, Vmax);
    const T    position_rounding = damp::eps<T>() * (damp::abs(start.position) + damp::abs(end.position));
    const auto plan = axis.fastest((h / J) - shed.distance, Vmax, T{4} * position_rounding / J);
    const auto at_end = detail::lay_out(prof, detail::scurve_phases(shed, axis, plan), J);

    // Certify: the integrated state lands on the target, to the rounding that formed it.
    const T    root_eps = damp::sqrt(damp::eps<T>());
    const T    speed = damp::abs(start.velocity) + limits.max_velocity + (static_cast<T>(0.5) * start.acceleration * (start.acceleration / J));
    const T    reach = (root_eps * (damp::abs(h) + (speed * prof.duration))) + (T{32} * damp::eps<T>() * speed * (slow + grow)) + (T{16} * position_rounding);
    const T    accel = damp::abs(start.acceleration) + damp::max(limits.max_acceleration, limits.max_deceleration);
    const auto lands = [](T got, T want, T gate) { return damp::isfinite(got) && damp::abs(got - want) <= gate; };
    const bool landed = at_end && damp::isfinite(prof.duration) && lands(at_end->position, end.position, reach)
                     && lands(at_end->velocity, end.velocity, root_eps * speed) && lands(at_end->acceleration, end.acceleration, root_eps * accel);
    detail::set_status(prof, landed ? DesignStatus::ok : DesignStatus::not_converged);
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

} // namespace damp::design
