// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file waypoint_move.hpp
 * @brief Plans a tool's move through a list of points under limits, in straight lines whose corners are rounded:
 *        what `design::trajectory` gives for Waypoints with limits.
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix_traits.hpp" // eps
#include "damp/trajectory/detail/axis_limits.hpp"
#include "damp/trajectory/detail/profile_rules.hpp"
#include "damp/trajectory/scurve.hpp"
#include "damp/trajectory/trajectory_types.hpp" // IWYU pragma: export
#include "damp/trajectory/trapezoidal.hpp"

namespace damp::design {

/**
 * @brief Rounds the corners of a move through Waypoints, so that it passes them without a stop.
 *
 * The move leaves the straight line at most this far before a waypoint, and is on the next line at most as far after
 * it, as the blend zone of an industrial robot's linear move does. In between it turns at constant acceleration, or
 * under a JerkLimit with an acceleration that ramps, and it passes the waypoint at no more than half the radius. A
 * corner never takes more than half of either line.
 *
 * A larger radius is faster: the speed through a corner grows about with the square root of it. Left out, or 0, the move
 * goes to each waypoint exactly and stops there, but for one that is on a straight line between its neighbors. So it
 * does too at a corner whose radius is so small that slowing down for it and turning would take longer than a stop,
 * which happens under a JerkLimit alone.
 *
 * @tparam T Scalar type, which the design converts to the move's
 */
template<typename T = double>
struct CornerRadius {
    using option_kind = kind::CornerRadius; ///< Design option kind

    T radius{}; ///< How far before and after a waypoint the move may leave the lines [LU], ≥ 0
};

/**
 * @brief Holds one phase of a move through waypoints, of constant jerk on every axis, with the state at its start.
 *
 * @tparam NAxes Number of axes
 * @tparam T     Scalar type
 */
template<size_t NAxes, typename T = double>
struct WaypointPhase {
    T                     start_time{T{0}}; ///< When the phase starts [s]
    damp::array<T, NAxes> position{};       ///< At the start [LU]
    damp::array<T, NAxes> velocity{};       ///< At the start [LU/s]
    damp::array<T, NAxes> acceleration{};   ///< At the start [LU/s²]
    damp::array<T, NAxes> jerk{};           ///< Through the phase [LU/s³]

    /** @brief Converts the phase to another scalar type. */
    template<typename U>
    [[nodiscard]] constexpr WaypointPhase<NAxes, damp::remove_const_t<U>> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Holds a move through waypoints under limits, for a Trajectory to play.
 *
 * It is larger than another move: about 10 phases for each point under a jerk limit, which for three axes in float are 520
 * bytes, and about 4 without one. The Law of a `constexpr` move holds them in flash. To plan takes about what
 * an S-curve does for each line.
 *
 * @tparam NAxes   Number of axes
 * @tparam NPhases Phases at most
 * @tparam T       Scalar type
 */
template<size_t NAxes, size_t NPhases, typename T = double>
struct [[nodiscard]] WaypointMoveResult {
    damp::array<WaypointPhase<NAxes, T>, NPhases> phases{}; ///< The phases that did not vanish, in order

    size_t                count{0};                            ///< Phases in use
    damp::array<T, NAxes> start_position{};                    ///< Where the move starts [LU]
    damp::array<T, NAxes> end_position{};                      ///< Where it ends [LU]
    T                     duration{T{0}};                      ///< Length of the move [s]
    bool                  success{false};                      ///< status == DesignStatus::ok
    DesignStatus          status{DesignStatus::not_converged}; ///< ok, or why the design failed

    /** @brief Returns true when the design succeeded. */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Returns every axis's state at time t. Before the move and after it, the position of that end, at rest. A failed design holds its start. */
    [[nodiscard]] constexpr damp::array<TrajectoryState<T>, NAxes> eval(T t) const {
        damp::array<TrajectoryState<T>, NAxes> states{};
        const bool                             ended = success && t >= duration;
        if (ended || t <= T{0} || count == 0 || !success) {
            for (size_t i = 0; i < NAxes; ++i) {
                states[i].position = ended ? end_position[i] : start_position[i];
            }
            return states;
        }
        const size_t k = detail::segment_at<NPhases>(count, t, [this](size_t j) { return phases[j].start_time; });
        const auto&  phase = phases[k];
        const T      s = t - phase.start_time;
        for (size_t i = 0; i < NAxes; ++i) {
            const T half_jerk = phase.jerk[i] / T{2};
            states[i] = {
                .position = phase.position[i] + (s * (phase.velocity[i] + (s * ((phase.acceleration[i] / T{2}) + (s * half_jerk / T{3}))))),
                .velocity = phase.velocity[i] + (s * (phase.acceleration[i] + (s * half_jerk))),
                .acceleration = phase.acceleration[i] + (s * phase.jerk[i]),
                .jerk = phase.jerk[i],
            };
        }
        return states;
    }

    /** @brief Converts the move to another scalar type, to plan in double and run in float. */
    template<typename U>
    constexpr WaypointMoveResult<NAxes, NPhases, damp::remove_const_t<U>> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {

/** @brief How a move turns a corner, and how it changes its speed along a line, within an acceleration and a jerk. */
template<typename T>
struct CornerRule {
    T accel{0}; ///< Greatest acceleration in a corner
    T ramp{0};  ///< Time from 0 to it at the jerk limit, 0 without one

    /** @brief The time of a turn that changes the velocity by @p change, its acceleration 0 at both ends under a jerk limit. */
    [[nodiscard]] constexpr T time(T change) const {
        const T whole = change / accel;
        return (whole >= ramp) ? (whole + ramp) : (T{2} * damp::sqrt(whole * ramp));
    }

    /**
     * @brief How far before the corner a turn at the speed @p v starts, and how far after it it ends, where the
     *        directions of the two lines differ by @p bend
     *
     * The turn is symmetric, so its mean velocity is that of the two lines' mean, and it covers v·time/2 of each.
     */
    [[nodiscard]] constexpr T reach(T v, T bend) const { return v * time(v * bend) / T{2}; }

    /** @brief The greatest speed, up to @p v_max, at which a turn starts at most @p room before the corner. */
    [[nodiscard]] constexpr T speed(T v_max, T bend, T room) const {
        if (reach(v_max, bend) <= room) {
            return v_max;
        }
        if (!(room > T{0})) {
            return T{0};
        }
        // whole + ramp: bend/accel·v² + ramp·v = 2·room, where the acceleration reaches its limit
        const T held = T{4} * room / (ramp + damp::sqrt((ramp * ramp) + (T{8} * room * bend / accel)));
        if (held * bend >= accel * ramp) {
            return held;
        }
        return damp::cbrt(room * room * accel / (ramp * bend)); // v·√(bend·v·ramp/accel) = room
    }
};

/** @brief The greatest speed that a line of length @p d leads to from the speed @p v, within @p accel and, where @p jerk is not 0, the jerk. */
template<typename T>
[[nodiscard]] constexpr T speed_after(T v, T d, T accel, T jerk) {
    if (!(d > T{0})) {
        return v;
    }
    if (!(jerk > T{0})) {
        return damp::sqrt((v * v) + (T{2} * accel * d));
    }
    const T ramp = accel / jerk;
    const T q = d / jerk;
    const T p = T{2} * v / jerk;
    if (q >= ((ramp * ramp) + p) * ramp) {
        // the acceleration reaches its limit: (2v + m)(m/accel + ramp) = 2d for the change m
        const T b = (T{2} * v) + (accel * ramp);
        const T c = T{2} * accel * (d - (v * ramp));
        return v + (T{2} * c / (b + damp::sqrt((b * b) + (T{4} * c))));
    }
    // y³ + p·y = q for y² = m/jerk, by Newton's steps down from the root without p, onto a convex function
    T y = damp::cbrt(q);
    for (int step = 0; step < 6; ++step) {
        y = ((T{2} * y * y * y) + q) / ((T{3} * y * y) + p);
    }
    return v + (jerk * y * y);
}

/** @brief What a change from the speed @p v to the speed @p peak, or back, loses in time against going at @p peak: 0 where it is no slower. */
template<typename T>
[[nodiscard]] constexpr T time_lost(T v, T peak, T accel, T jerk) {
    const T             change = damp::max(peak - v, T{0});
    const CornerRule<T> rule{.accel = accel, .ramp = accel / jerk};
    return rule.time(change) * change / (T{2} * peak);
}

/** @brief Whether a move through waypoints has a jerk limit. */
enum class WaypointProfile : uint8_t { trapezoidal,
                                       scurve };

/** @brief The phases of a move of @p NPoints points at most: of each line, and of each corner between two. */
template<WaypointProfile kProfile, size_t NPoints>
inline constexpr size_t waypoint_phases = (kProfile == WaypointProfile::scurve) ? ((7 * (NPoints - 1)) + (3 * (NPoints - 2))) : ((3 * (NPoints - 1)) + (NPoints - 2));

/**
 * @brief The move from the first of @p points through the others to the last, from rest to rest
 *
 * The speeds at the corners come first: each corner's own limit, or 0 where a stop takes less time, and then one pass back from the end and one on from the
 * start, which lower a speed that the line beside it is too short for. Each line is then the least-time move between its
 * two speeds.
 */
template<WaypointProfile kProfile, size_t NAxes, size_t NPoints, typename T>
[[nodiscard]] constexpr auto waypoint_move(const damp::array<damp::array<T, NAxes>, NPoints>& points, const AxisLimits<T>& limits, T radius) {
    constexpr bool   kJerk = kProfile == WaypointProfile::scurve;
    constexpr size_t kLines = NPoints - 1;
    using Result = WaypointMoveResult<NAxes, waypoint_phases<kProfile, NPoints>, T>;
    using Axes = damp::array<T, NAxes>;

    Result move{.start_position = points[0], .end_position = points[0]};
    bool   usable = (kJerk ? limits.valid_jerk_limited() : limits.valid()) && damp::finite_non_negative(radius);

    // the lines: their lengths and directions
    damp::array<T, kLines>    length{};
    damp::array<Axes, kLines> along{};
    for (size_t k = 0; k < kLines; ++k) {
        T largest{0};
        for (size_t i = 0; i < NAxes; ++i) {
            along[k][i] = detail::formed(points[k + 1][i] - points[k][i]);
            usable = usable && damp::isfinite(along[k][i]);
            largest = damp::max(largest, damp::abs(along[k][i]));
        }
        T squares{0};
        for (size_t i = 0; i < NAxes && largest > T{0}; ++i) {
            along[k][i] /= largest;
            squares += along[k][i] * along[k][i];
        }
        const T norm = damp::sqrt(squares);
        length[k] = largest * norm;
        usable = usable && damp::finite_positive(length[k]); // two points at one place have no line between them
        for (size_t i = 0; i < NAxes && norm > T{0}; ++i) {
            along[k][i] /= norm;
        }
    }
    if (!usable) {
        detail::set_status(move, DesignStatus::invalid_parameter);
        return move;
    }

    // the corners: the change of direction at each point, its speed, and what it takes of the lines beside it
    const T                 jerk = kJerk ? limits.max_jerk : T{0};
    const CornerRule<T>     rule{.accel = damp::min(limits.max_acceleration, limits.max_deceleration), .ramp = kJerk ? damp::min(limits.max_acceleration, limits.max_deceleration) / limits.max_jerk : T{0}};
    damp::array<T, NPoints> bend{};
    damp::array<T, NPoints> speed{}; // 0 at both ends
    damp::array<T, NPoints> taken{};
    for (size_t k = 1; k < kLines; ++k) {
        T squares{0};
        for (size_t i = 0; i < NAxes; ++i) {
            const T turn = along[k][i] - along[k - 1][i];
            squares += turn * turn;
        }
        bend[k] = damp::sqrt(squares);
        bend[k] = (bend[k] > T{16} * damp::eps<T>()) ? bend[k] : T{0}; // straight on, to the rounding of a direction
        speed[k] = (bend[k] > T{0}) ? rule.speed(limits.max_velocity, bend[k], damp::min(radius, damp::min(length[k - 1], length[k]) / T{2})) : limits.max_velocity;
        taken[k] = (bend[k] > T{0}) ? rule.reach(speed[k], bend[k]) : T{0};
        if constexpr (kJerk) {
            // Under a jerk limit the acceleration comes to 0 before the turn and after it, which at a small radius takes longer than a stop
            if (bend[k] > T{0} && speed[k] > T{0}) {
                const T    before = damp::min(limits.max_velocity, detail::speed_after(T{0}, length[k - 1] / T{2}, limits.max_deceleration, jerk));
                const T    after = damp::min(limits.max_velocity, detail::speed_after(T{0}, length[k] / T{2}, limits.max_acceleration, jerk));
                const auto lost = [&](T v) { return detail::time_lost(v, before, limits.max_deceleration, jerk) + detail::time_lost(v, after, limits.max_acceleration, jerk); };
                const T    turning = rule.time(speed[k] * bend[k]) - (taken[k] / damp::max(before, speed[k])) - (taken[k] / damp::max(after, speed[k]));
                if (lost(T{0}) < lost(speed[k]) + turning) {
                    speed[k] = T{0};
                    taken[k] = T{0};
                }
            }
        }
    }
    // what the corners leave of a line: nothing, where they meet halfway to its rounding
    const auto left_of = [&](size_t k) {
        const T line = length[k] - taken[k] - taken[k + 1];
        return (line > T{32} * damp::eps<T>() * length[k]) ? line : T{0};
    };
    // a line leads to a little less than it could, so that the move on it reaches that speed and need not back up
    const auto reached = [&](T v, size_t k, T accel) {
        return detail::speed_after(v, left_of(k) * (T{1} - (T{256} * damp::eps<T>())), accel, jerk);
    };
    for (size_t k = kLines - 1; k > 0; --k) {
        speed[k] = damp::min(speed[k], reached(speed[k + 1], k, limits.max_deceleration));
    }
    for (size_t k = 1; k < kLines; ++k) {
        speed[k] = damp::min(speed[k], reached(speed[k - 1], k - 1, limits.max_acceleration));
    }
    for (size_t k = 1; k < kLines; ++k) {
        taken[k] = (bend[k] > T{0}) ? rule.reach(speed[k], bend[k]) : T{0};
    }

    // the phases, line by line, each with the corner that ends it
    T          time{0};
    bool       planned = true;
    const auto add = [&move, &time](T lasts) -> WaypointPhase<NAxes, T>& {
        auto& phase = move.phases[move.count++];
        phase.start_time = time;
        time += lasts;
        return phase;
    };
    for (size_t k = 0; k < kLines && planned; ++k) {
        const T line = left_of(k);
        if (line > T{0}) {
            const MoveEnd<T> from{.position = T{0}, .velocity = speed[k]};
            const MoveEnd<T> to{.position = line, .velocity = speed[k + 1]};
            const auto       part = [&] {
                if constexpr (kJerk) {
                    return detail::scurve(from, to, limits);
                } else {
                    return detail::trapezoidal(from, to, limits);
                }
            }();
            planned = part.success && move.count + part.count <= move.phases.size();
            for (size_t s = 0; s < part.count && planned; ++s) {
                const auto& segment = part.segments[s];
                planned = segment.velocity >= T{-64} * damp::eps<T>() * limits.max_velocity; // never back along the line
                auto& phase = add(segment.duration);
                for (size_t i = 0; i < NAxes; ++i) {
                    phase.position[i] = points[k][i] + (along[k][i] * (taken[k] + segment.position));
                    phase.velocity[i] = along[k][i] * segment.velocity;
                    phase.acceleration[i] = along[k][i] * segment.acceleration;
                    if constexpr (kJerk) {
                        phase.jerk[i] = along[k][i] * segment.jerk;
                    }
                }
            }
        }
        if (k + 1 == kLines || !(bend[k + 1] > T{0}) || !(speed[k + 1] > T{0}) || !planned) {
            continue;
        }
        // the corner at the next point: the velocity turns from one line's to the next along their difference
        const T change = speed[k + 1] * bend[k + 1];
        const T whole = change / rule.accel;
        const T up = (whole >= rule.ramp) ? rule.ramp : damp::sqrt(whole * rule.ramp); // to the greatest acceleration
        const T hold = (whole >= rule.ramp) ? (whole - rule.ramp) : T{0};
        const T top = (rule.ramp > T{0}) ? (jerk * up) : rule.accel;
        T       x{0}; // the move along the difference, past the line's own
        T       v{0};
        T       since{0};
        for (size_t part = 0; part < 3; ++part) {
            const T lasts = (part == 1) ? ((rule.ramp > T{0}) ? hold : whole) : up;
            const T a = (part == 0) ? T{0} : top;
            const T j = (part == 1) ? T{0} : ((part == 0) ? jerk : -jerk);
            if (!(lasts > T{0})) {
                continue;
            }
            auto& phase = add(lasts);
            for (size_t i = 0; i < NAxes; ++i) {
                const T turn = (along[k + 1][i] - along[k][i]) / bend[k + 1];
                phase.position[i] = points[k + 1][i] + (along[k][i] * ((speed[k + 1] * since) - taken[k + 1])) + (turn * x);
                phase.velocity[i] = (along[k][i] * speed[k + 1]) + (turn * v);
                phase.acceleration[i] = turn * a;
                phase.jerk[i] = turn * j;
            }
            x += lasts * (v + (lasts * ((a / T{2}) + (lasts * j / T{6}))));
            v += lasts * (a + (lasts * j / T{2}));
            since += lasts;
        }
    }
    planned = planned && damp::finite_positive(time);
    if (planned) {
        move.duration = time;
        move.end_position = points[NPoints - 1];
    }
    detail::set_status(move, planned ? DesignStatus::ok : DesignStatus::not_converged);
    return move;
}

} // namespace detail

} // namespace damp::design
