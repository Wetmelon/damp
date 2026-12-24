// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file trajectory_design.hpp
 * @brief Designs a planned move, `design::trajectory`: from one state to another under limits, in the least time, or in a time that you give.
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/trajectory/detail/move_design.hpp"
#include "damp/trajectory/move_group.hpp"        // IWYU pragma: export
#include "damp/trajectory/polynomial.hpp"        // IWYU pragma: export
#include "damp/trajectory/scurve.hpp"            // IWYU pragma: export
#include "damp/trajectory/spline.hpp"            // IWYU pragma: export
#include "damp/trajectory/trajectory_player.hpp" // IWYU pragma: export
#include "damp/trajectory/trajectory_types.hpp"  // IWYU pragma: export
#include "damp/trajectory/trapezoidal.hpp"       // IWYU pragma: export

namespace damp::design {

/** @brief Stands for 0 on every axis, however many a move has: the type of kZero. */
struct Zero {};

/** @brief Gives a velocity or an acceleration of 0 on every axis: `StartBoundary{p, kZero}` starts at rest. */
inline constexpr Zero kZero{};

/**
 * @brief Sets the state that a move starts from: its position, then as many of its derivatives as you give, in order.
 *
 * `StartBoundary{p}` gives a position, `StartBoundary{p, v}` a velocity too, and `StartBoundary{p, v, a}` an
 * acceleration. Each is a number for one axis, a ColVec for several, or kZero, which is 0 on every axis.
 *
 * `StartBoundary{ref}` starts from the state that the player commanded last, `ref = move.step(dt)`: a new target then
 * takes over with no step in position, velocity, or acceleration. It takes as much of the state as the move can
 * hold, and never the jerk.
 *
 * Under limits, a derivative that you leave out is 0. In a time that you give, both ends give the same derivatives, and
 * how many sets the order of the curve. The start's position also sets the scalar type that the move is planned in.
 *
 * @tparam D The entries' types, deduced
 */
template<typename... D>
struct StartBoundary : detail::Boundary<D...> {
    using option_kind = kind::StartBoundary; ///< The start of design::trajectory, its first argument, never an option

    /** @brief Constructs the start from its position and derivatives, in order, or from one state. */
    constexpr explicit StartBoundary(const D&... d) : detail::Boundary<D...>{typename detail::Boundary<D...>::Entries(d...)} {}
};
template<typename... D>
StartBoundary(const D&...) -> StartBoundary<D...>;

/**
 * @brief Sets the state that a move ends in: its position, then as many of its derivatives as you give, in order.
 *
 * `EndBoundary{p}` under limits comes to rest at p. `EndBoundary{p, v}` passes it at the velocity v, and the player holds
 * that velocity until the next move takes over. The entries are a StartBoundary's.
 *
 * @tparam D The entries' types, deduced
 */
template<typename... D>
struct EndBoundary : detail::Boundary<D...> {
    using option_kind = kind::EndBoundary; ///< The end of design::trajectory, its second argument, never an option

    /** @brief Constructs the end from its position and derivatives, in order, or from one state. */
    constexpr explicit EndBoundary(const D&... d) : detail::Boundary<D...>{typename detail::Boundary<D...>::Entries(d...)} {}
};
template<typename... D>
EndBoundary(const D&...) -> EndBoundary<D...>;

/**
 * @brief Lists the points that a move passes between its two ends, at the times that Times gives.
 *
 * Each point is a number for one axis, or a ColVec for several: `Waypoints{p1, p2}`, or `Waypoints{points}` from a
 * damp::array of them. The move passes each one without stopping.
 *
 * @tparam N Number of points, deduced
 * @tparam P A point's type, deduced
 */
template<size_t N, typename P>
struct Waypoints {
    using option_kind = kind::Waypoints; ///< Design option kind

    damp::array<P, N> points{}; ///< The points, in order, without the two ends
};
template<typename P, typename... Rest>
Waypoints(P, Rest...) -> Waypoints<1 + sizeof...(Rest), P>;
template<typename P, size_t N>
Waypoints(damp::array<P, N>) -> Waypoints<N, P>;

/**
 * @brief Limits the velocity of a move, |v| ≤ max.
 *
 * On several axes a number limits the speed along the line, so it needs axes of one unit, as X, Y, and Z are. A ColVec
 * limits each axis, and is what axes of different units need, or an axis slower than the others.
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
 * With a VelocityLimit it gives a trapezoidal move, whose acceleration steps. A JerkLimit takes the step out.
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
 *
 * @tparam L A number or a ColVec, as the VelocityLimit's
 */
template<typename L = double>
struct SnapLimit {
    using option_kind = kind::SnapLimit; ///< Design option kind

    L max{}; ///< Greatest |snap| [LU/s⁴], > 0
};

/**
 * @brief Sets when a move passes each of its Waypoints and arrives at its end, in place of limits.
 *
 * Count the times from the start of the move. `Times{0.8}` is a move of 0.8 s, and `Times{0.4, 0.7, 1.2}` passes two
 * Waypoints and arrives at 1.2 s. A damp::array of them does too, `Times{times}`.
 *
 * The move is then the smoothest curve through its points: a polynomial between two ends, and a spline through Waypoints.
 * Nothing limits its velocity or acceleration: shorter times make them larger.
 *
 * @tparam N Number of times, deduced: one per waypoint, then the end's
 * @tparam T Scalar type, which the design converts to the move's
 */
template<size_t N, typename T = double>
struct Times {
    using option_kind = kind::Times; ///< Design option kind

    damp::array<T, N> seconds{}; ///< One time per point after the start [s], from the start on: > 0, and increasing
};
template<typename T, typename... Rest>
    requires damp::is_arithmetic_v<T>
Times(T, Rest...) -> Times<1 + sizeof...(Rest), damp::conditional_t<damp::is_floating_point_v<T>, T, double>>;
template<typename T, size_t N>
Times(damp::array<T, N>) -> Times<N, T>;

/**
 * @brief Designs a move from one state to another, under limits in the least time, or in a time that you give.
 *
 * Plans a move of one axis or of several, the simplest one that satisfies what you pass: limits give the least time, and a
 * time of your own the smoothest curve. A Trajectory plays it, or its Law.
 *
 * @code
 * constexpr auto kMove = design::trajectory(
 *     design::StartBoundary{0.0}, design::EndBoundary{0.2}, design::VelocityLimit{0.5}, design::AccelerationLimit{2.0}, design::JerkLimit{40.0}
 * );
 *
 * static constinit trajectory::Trajectory move{kMove.as<float>()};
 * const auto ref = move.step(dt); // each tick: the position, velocity, acceleration, and jerk to command
 * @endcode
 *
 * The highest limit picks the profile:
 *
 * | Limits | Move |
 * | --- | --- |
 * | VelocityLimit, AccelerationLimit | trapezoidal, whose acceleration steps |
 * | and a JerkLimit | an S-curve, whose acceleration ramps |
 * | and a SnapLimit | an S-curve smoothed further, which few machines need |
 *
 * With Times, what each end gives picks the curve: a position alone is a line, a velocity too a cubic, an
 * acceleration too a quintic, which leaves and arrives smoothly, and a jerk too a septic. With Waypoints the same
 * ends give a cubic or a quintic spline.
 *
 * @par Several axes
 * Give each position as a ColVec. From rest to rest the move is a straight line, on which every axis starts and ends together. A
 * limit that is a number is along that line, and one that is a ColVec holds each axis. For joints, that is a robot's MoveJ. A
 * straight line of the tool through your inverse kinematics, a MoveL, is design::cartesian_move or design::topp.
 *
 * @par A new target while the axis moves
 * Plan from the state that the player commanded last, and hand the move to it:
 *
 * @code
 * if (!move.set_profile(design::trajectory(design::StartBoundary{ref}, design::EndBoundary{target}, kSpeed, kAccel, kJerk))) {
 *     // refused: the old move plays on
 * }
 * @endcode
 *
 * Under a JerkLimit the position, the velocity, and the acceleration go on without a step. Several axes that move toward another
 * point than the new target need a ColVec limit, one for each, and then all arrive together, on a path that is not straight.
 * Under limits along the line that call is refused, as no straight line leaves in another direction than the axes move in. To stop,
 * give the position they are at as the target: they brake along the line they move on, and come back to it. Plan when the target changes, not on every tick: at a
 * moving target, a move planned again on its way may miss it by rounding, and have to back up and come again.
 *
 * In float on a Cortex-M4F an S-curve takes about 6,000 cycles to plan for one axis, and 9,200 at most in tests, 35 and 55 µs at
 * 168 MHz: an estimate, from the instructions that it runs. The tick that plans pays for it. Where that is too long, plan in a slower
 * task from the state that the axis will be commanded to some ticks from now, `move.eval(move.time() + (kAhead * dt))`,
 * and hand the move over once those ticks have run.
 *
 * @param start Where the move starts, and how fast: a position, under limits the velocity too, and with a JerkLimit the acceleration, that
 *              the axis has. One past a limit comes back under it first
 * @param end   The target, inside the limits. Its velocity and acceleration are 0 where left out
 * @param opts  When: limits, or Times, and the Waypoints that go with Times, in any order, at most one of each kind
 * @return The planned move, for a Trajectory to play. For one axis it is a @ref TrapezoidalResult, a @ref ScurveResult, a
 *         @ref SnapLimitedResult, a @ref PolyTrajectoryResult, or a @ref SplineResult, and for several a @ref MoveGroupResult of them.
 *
 * @par Options
 * - `Waypoints`: with Times, each passed at its own.
 * - `DecelerationLimit`: the AccelerationLimit's where left out.
 *
 * @par Errors
 * - `invalid_parameter`: a limit or a time that is not positive and finite, times that do not increase, an input that is not
 *   finite, a target that the axis cannot reach or leave inside its limits, a start that speeds up or slows down under a SnapLimit, or,
 *   under limits along the line, a velocity or an acceleration that points off it.
 * - `not_converged`: the phases end too far from the target, or a time is so short or so long that the scalar cannot hold the curve.
 * - `singular`: the spline's system has no solution in the scalar.
 *
 * @par Algorithm
 * A trapezoidal move's peak velocity comes in closed form, and an S-curve's from one equation, solved in a capped number of
 * steps. For several axes at rest the line is one move of its length, under the least of the axes' limits over their
 * shares of the line, and each axis is its share of it. For axes that move, each is planned on its own, and then again for the
 * first time that all of them can take.
 *
 * @see "Trajectory Planning for Automatic Machines and Robots" (Biagiotti & Melchiorri, 2008), §3 and §4
 * @see "Jerk-limited Real-time Trajectory Generation with Arbitrary Target States" (Berscheid & Kröger, 2021), the S-curve's problem, and the times that the tests compare with
 * @see "On-Line Planning of Time-Optimal, Jerk-Limited Trajectories" (Haschke, Weitnauer & Ritter, 2008), §III, one equation for the peak by which ramps hold their limit
 */
template<typename... S, typename... E, typename... Opts>
[[nodiscard]] constexpr auto trajectory(const StartBoundary<S...>& start, const EndBoundary<E...>& end, const Opts&... opts) {
    using Known = detail::trajectory_options;
    Known::check<Opts...>();
    if constexpr (Known::numberless<Opts...> && Known::known<Opts...> && Known::unique<Opts...> && Known::apart<Opts...> && Known::met<Opts...>) { // one error per misuse
        using Call = detail::MoveCall<StartBoundary<S...>, EndBoundary<E...>, Opts...>;
        detail::refuse_move<Call::fault>();
        if constexpr (Call::fault == detail::MoveFault::none) {
            if constexpr (Call::kLimited) {
                return detail::limited_move<Call>(start, end, opts...);
            } else {
                return detail::timed_move<Call>(start, end, opts...);
            }
        }
    }
}

/** @brief Refuses a call that does not start with the move's two ends. */
template<typename... Args>
    requires(!detail::ends_first<Args...>)
constexpr auto trajectory(const Args&... /*args*/) {
    static_assert(
        detail::ends_first<Args...>,
        "design::trajectory goes from a StartBoundary to an EndBoundary, its first two arguments: "
        "design::trajectory(StartBoundary{position, velocity, ...}, EndBoundary{position, ...}, opts...)."
    );
}

} // namespace damp::design
