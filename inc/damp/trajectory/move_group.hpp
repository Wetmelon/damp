// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file move_group.hpp
 * @brief Holds the moves of several axes that start and finish together, which design::trajectory plans.
 */

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix_traits.hpp"        // eps
#include "damp/trajectory/trajectory_types.hpp" // IWYU pragma: export

namespace damp::design {

/**
 * @brief Holds the moves of several axes that start and finish together, for one Trajectory to play.
 *
 * Every axis has the same duration, that of the group. A group that failed holds each axis at its start.
 *
 * @tparam NAxes   Number of axes
 * @tparam Profile One axis's move: a TrapezoidalResult, a ScurveResult, a SnapLimitedResult, a PolyTrajectoryResult, or a SplineResult
 */
template<size_t NAxes, typename Profile>
struct [[nodiscard]] MoveGroupResult {
    using value_type = decltype(Profile{}.duration); ///< Scalar type

    damp::array<Profile, NAxes> axes{}; ///< Each axis's move; in a group that failed none has success, and one with an `invalid_parameter` of its own says so

    value_type   duration{0};                         ///< Length of every axis's move [s]
    bool         success{false};                      ///< status == DesignStatus::ok
    DesignStatus status{DesignStatus::not_converged}; ///< ok, or why the design failed

    /** @brief Returns true when the design succeeded. */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Returns the time of the first knot, where a spline of several axes starts. */
    [[nodiscard]] constexpr value_type start_time() const
        requires requires(const Profile& p) { p.start_time(); }
    {
        return axes[0].start_time();
    }

    /** @brief Returns every axis's state at time t, as its own move's eval does. */
    [[nodiscard]] constexpr damp::array<TrajectoryState<value_type>, NAxes> eval(value_type t) const {
        damp::array<TrajectoryState<value_type>, NAxes> states{};
        for (size_t i = 0; i < NAxes; ++i) {
            states[i] = axes[i].eval(t);
        }
        return states;
    }

    /** @brief Converts the moves to another scalar type, to plan in double and run in float. */
    template<typename U>
    [[nodiscard]] constexpr auto as() const {
        MoveGroupResult<NAxes, damp::remove_cvref_t<decltype(damp::as<U>(axes[0]))>> out{};
        for (size_t i = 0; i < NAxes; ++i) {
            out.axes[i] = damp::as<U>(axes[i]);
        }
        out.duration = static_cast<damp::remove_const_t<U>>(duration);
        out.success = success;
        out.status = status;
        return out;
    }
};

namespace detail {

/**
 * @brief The first time that every axis can take, with the move that each then makes in @p moves, or none where they do not agree
 *
 * The longest of the least times is the first candidate. An axis that cannot take the candidate gives its next possible time, which is then
 * the candidate, and the axes are asked again. @p Problem gives `fastest()`, its least-time move, and `from(time)`, its first move that takes that time or
 * longer; a move has its `time`.
 */
template<typename Problem, typename Move, size_t NAxes>
[[nodiscard]] constexpr auto shared_time(const damp::array<Problem, NAxes>& problems, damp::array<Move, NAxes>& moves) {
    using T = decltype(Move{}.time);
    T time{0};
    for (size_t i = 0; i < NAxes; ++i) {
        moves[i] = problems[i].fastest();
        time = damp::max(time, moves[i].time);
    }
    size_t agreed = 0;
    for (size_t tries = 0, i = 0; agreed < NAxes; ++tries, i = (i + 1) % NAxes) {
        if (tries > NAxes * ((2 * NAxes) + 1)) { // an axis blocks two intervals at most, so it raises the time twice
            return damp::optional<T>{};
        }
        if (moves[i].time < time) {
            moves[i] = problems[i].from(time);
            moves[i].time = damp::max(moves[i].time, time);
        }
        agreed = (moves[i].time > time) ? 1 : (agreed + 1);
        time = damp::max(time, moves[i].time);
    }
    return damp::optional<T>{time};
}

/**
 * @brief Gives @p prof the duration @p time where that is its own to rounding, or returns false
 *
 * The longest phase takes the difference. A short one, such as the end of a braking, may be shorter than the rounding of
 * the whole, and would run on past its end.
 */
template<typename Profile, typename T>
[[nodiscard]] constexpr bool lasts(Profile& prof, T time) {
    const T rest = time - prof.duration;
    size_t  longest = 0;
    for (size_t i = 1; i < prof.count; ++i) {
        longest = (prof.segments[i].duration > prof.segments[longest].duration) ? i : longest;
    }
    if (prof.count > 0) {
        prof.segments[longest].duration += rest;
    }
    for (size_t i = longest + 1; i < prof.count; ++i) {
        prof.segments[i].start_time += rest;
    }
    prof.duration = time;
    return damp::abs(rest) <= T{64} * damp::eps<T>() * time;
}

/**
 * @brief The group of the moves that @p problems ask for, @p axes holding each one's ends
 *
 * @p lay_out writes the phases of one axis's move into its profile, `lay_out(i, profile, move)`, and returns whether they hold.
 */
template<typename Problem, typename Profile, size_t NAxes>
[[nodiscard]] constexpr MoveGroupResult<NAxes, Profile> plan_group(const damp::array<Problem, NAxes>& problems, const damp::array<Profile, NAxes>& axes, const auto& lay_out) {
    MoveGroupResult<NAxes, Profile> group{.axes = axes};
    group.status = DesignStatus::ok;
    for (size_t i = 0; i < NAxes; ++i) {
        if (problems[i].status != DesignStatus::ok) {
            detail::set_status(group.axes[i], problems[i].status);
            group.status = problems[i].status;
        }
    }
    if (group.status != DesignStatus::ok) {
        return group;
    }

    damp::array<damp::remove_cvref_t<decltype(problems[0].fastest())>, NAxes> moves{};
    const auto                                                                time = shared_time(problems, moves);
    bool                                                                      planned = time && damp::isfinite(*time);
    for (size_t i = 0; i < NAxes && planned; ++i) {
        planned = lay_out(i, group.axes[i], moves[i]) && lasts(group.axes[i], *time);
    }
    if (planned) {
        group.duration = *time;
    } else {
        for (Profile& axis : group.axes) {
            detail::set_status(axis, DesignStatus::not_converged);
        }
    }
    detail::set_status(group, planned ? DesignStatus::ok : DesignStatus::not_converged);
    return group;
}

} // namespace detail

} // namespace damp::design
