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
#include "damp/design/status.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/matrix_traits.hpp" // eps
#include "damp/trajectory/detail/profile_rules.hpp"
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

/** @brief A velocity or an acceleration of 0 on every axis: `StartBoundary{p, kZero}` starts at rest. */
inline constexpr Zero kZero{};

namespace detail {

/** @brief What an entry of a boundary, a waypoint, or a limit is. */
enum class EntryKind : uint8_t {
    unknown,
    number,   ///< One axis's
    per_axis, ///< A ColVec, one entry per axis
    zero,     ///< kZero, on any number of axes
    state,    ///< A TrajectoryState, or an array of one per axis: a position and its derivatives at once
};

/** @brief An entry's kind, its axes (0 for a number, which goes with one axis alone), and its scalar. */
template<typename E>
struct MotionEntry {
    static constexpr EntryKind kind = EntryKind::unknown;
    static constexpr size_t    axes = 0;
    using scalar = double;
};
template<typename E>
    requires damp::is_arithmetic_v<E>
struct MotionEntry<E> {
    static constexpr EntryKind kind = EntryKind::number;
    static constexpr size_t    axes = 0;
    using scalar = damp::conditional_t<damp::is_floating_point_v<E>, E, double>;
};
template<size_t N, typename T>
struct MotionEntry<ColVec<N, T>> {
    static constexpr EntryKind kind = EntryKind::per_axis;
    static constexpr size_t    axes = N;
    using scalar = T;
};
template<>
struct MotionEntry<Zero> {
    static constexpr EntryKind kind = EntryKind::zero;
    static constexpr size_t    axes = 0;
    using scalar = double;
};
template<typename T>
struct MotionEntry<TrajectoryState<T>> {
    static constexpr EntryKind kind = EntryKind::state;
    static constexpr size_t    axes = 0;
    using scalar = T;
};
template<size_t N, typename T>
struct MotionEntry<damp::array<TrajectoryState<T>, N>> {
    static constexpr EntryKind kind = EntryKind::state;
    static constexpr size_t    axes = N;
    using scalar = T;
};

/** @brief Whether the entry @p E is one that a move of @p kAxes axes can hold, 0 for a number's one. */
template<typename E, size_t kAxes>
inline constexpr bool fits_axes = MotionEntry<E>::kind == EntryKind::zero || (MotionEntry<E>::kind != EntryKind::unknown && MotionEntry<E>::axes == kAxes);

/** @brief The entry on the axis @p i. */
template<typename T, typename E>
    requires damp::is_arithmetic_v<E>
[[nodiscard]] constexpr T entry_on(const E& entry, size_t /*i*/) {
    return static_cast<T>(entry);
}
template<typename T, size_t N, typename U>
[[nodiscard]] constexpr T entry_on(const ColVec<N, U>& entry, size_t i) {
    return static_cast<T>(entry[i]);
}
template<typename T>
[[nodiscard]] constexpr T entry_on(const Zero& /*entry*/, size_t /*i*/) {
    return T{0};
}

/** @brief One end of a move as it was given: a position and its derivatives in order, or a whole state. */
template<typename... D>
struct Boundary {
    using Entries = damp::tuple<D...>;

    static constexpr size_t given = sizeof...(D);
    static constexpr bool   is_state = given == 1 && ((MotionEntry<D>::kind == EntryKind::state) && ...);

    Entries entries{};

    /** @brief Whether every entry fits a move of @p kAxes axes, and a state is alone. */
    template<size_t kAxes>
    static constexpr bool fits = given > 0 && (is_state || ((MotionEntry<D>::kind != EntryKind::state) && ...)) && (fits_axes<D, kAxes> && ...);
};

/** @brief The first entry of a boundary, its position or its state. */
template<typename Entries>
struct PositionEntry {
    using type = void;
};
template<typename P, typename... D>
struct PositionEntry<damp::tuple<P, D...>> {
    using type = P;
};

template<typename T, size_t K, typename Entries, size_t... k>
constexpr void read_entries(trajectory::Jet<K, T>& jet, const Entries& entries, size_t i, damp::index_sequence<k...> /*order*/) {
    ((jet[k] = detail::entry_on<T>(damp::get<k>(entries), i)), ...);
}

/** @brief The first K of the position and its derivatives at one end of a move on the axis @p i, 0 where they are not given. */
template<typename T, size_t K, typename... D>
[[nodiscard]] constexpr trajectory::Jet<K, T> end_on(const Boundary<D...>& end, size_t i) {
    trajectory::Jet<K, T> jet{};
    if constexpr (Boundary<D...>::is_state) {
        const auto& given = damp::get<0>(end.entries);
        const auto& state = [&]() -> const auto& {
            if constexpr (MotionEntry<typename PositionEntry<damp::tuple<D...>>::type>::axes > 0) {
                return given[i];
            } else {
                return given;
            }
        }();
        const T all[4] = {static_cast<T>(state.position), static_cast<T>(state.velocity), static_cast<T>(state.acceleration), static_cast<T>(state.jerk)};
        for (size_t k = 0; k < damp::min(K, size_t{4}); ++k) {
            jet[k] = all[k];
        }
    } else {
        detail::read_entries(jet, end.entries, i, damp::make_index_sequence<damp::min(K, sizeof...(D))>{});
    }
    return jet;
}

} // namespace detail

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

namespace detail {

/** @brief The options design::trajectory takes, after the move's two ends. */
using trajectory_options = option_set<
    kind::Waypoints, kind::Times, kind::VelocityLimit, kind::AccelerationLimit, kind::DecelerationLimit, kind::JerkLimit, kind::SnapLimit>;

template<typename E>
inline constexpr bool is_start = false;
template<typename... D>
inline constexpr bool is_start<StartBoundary<D...>> = true;
template<typename E>
inline constexpr bool is_end = false;
template<typename... D>
inline constexpr bool is_end<EndBoundary<D...>> = true;

/** @brief Whether a call of design::trajectory with the arguments @p Args has its two ends first, the start and then the end. */
template<typename... Args>
inline constexpr bool ends_first = false;
template<typename Start, typename End, typename... Opts>
inline constexpr bool ends_first<Start, End, Opts...> = is_start<Start> && is_end<End>;

/** @brief Which least-time profile a call's limits give. */
enum class MoveProfile : uint8_t { trapezoidal,
                                   scurve,
                                   snap_limited };

/** @brief What is wrong with a call of design::trajectory whose options are each of a kind that it takes. */
enum class MoveFault : uint8_t {
    none,
    axes,                 ///< An entry of a kind or a size that the start's position does not go with
    limit_shapes,         ///< Numbers and ColVecs among the limits
    no_timing,            ///< Neither limits nor a time
    limits_and_time,      ///< Both
    skipped_limit,        ///< A limit without the ones below it
    end_past_limits,      ///< A derivative at an end that the profile cannot hold
    uneven_ends,          ///< In a given time, ends of different derivatives
    order,                ///< In a given time, more derivatives than a polynomial or a spline is there for
    waypoints_and_limits, ///< No planner is there for them
    times_count           ///< Not one time per point after the start
};

/** @brief No Waypoints. */
struct NoWaypoints {
    static constexpr size_t count = 0;
};
template<typename W>
inline constexpr size_t waypoint_count = 0;
template<size_t N, typename P>
inline constexpr size_t waypoint_count<Waypoints<N, P>> = N;
template<typename W, size_t kAxes>
inline constexpr bool waypoints_fit = true;
template<size_t N, typename P, size_t kAxes>
inline constexpr bool waypoints_fit<Waypoints<N, P>, kAxes> = MotionEntry<P>::kind != EntryKind::state && MotionEntry<P>::kind != EntryKind::zero && fits_axes<P, kAxes>;
template<typename O>
inline constexpr size_t times_count = 0;
template<size_t N, typename T>
inline constexpr size_t times_count<Times<N, T>> = N;

/** @brief A limit's value, by its option: L, or void where it is not one. */
template<typename O>
struct LimitValue {
    static constexpr bool   is_limit = false;
    static constexpr bool   number = false;
    static constexpr size_t axes = 0;
};
template<typename O>
    requires(OptionOf<O, kind::VelocityLimit> || OptionOf<O, kind::AccelerationLimit> || OptionOf<O, kind::DecelerationLimit> || OptionOf<O, kind::JerkLimit> || OptionOf<O, kind::SnapLimit>)
struct LimitValue<O> {
    using Entry = MotionEntry<damp::remove_cvref_t<decltype(O{}.max)>>;
    static constexpr bool   is_limit = true;
    static constexpr bool   number = Entry::kind == EntryKind::number;
    static constexpr bool   per_axis = Entry::kind == EntryKind::per_axis;
    static constexpr size_t axes = Entry::axes;
};

/** @brief What a call of design::trajectory asks for, read from the types of its two ends and its options. */
template<typename Start, typename End, typename... Opts>
struct MoveCall {
    template<typename Kind>
    static constexpr bool gives = option_count<Kind, Opts...> > 0;

    using Via = option_t<kind::Waypoints, NoWaypoints, Opts...>;
    using Position = MotionEntry<typename PositionEntry<typename Start::Entries>::type>;
    using T = typename Position::scalar;

    // the sizes
    static constexpr size_t kAxes = Position::axes; ///< 0 for one axis given by numbers
    static constexpr size_t N = damp::max(kAxes, size_t{1});
    static constexpr size_t kPoints = 2 + waypoint_count<Via>;
    static constexpr size_t kTimes = times_count<option_t<kind::Times, void, Opts...>>;

    // what it goes by
    static constexpr size_t kLimits = (size_t{0} + ... + (LimitValue<Opts>::is_limit ? size_t{1} : size_t{0}));
    static constexpr bool   kLimited = kLimits > 0;
    static constexpr bool   kTimed = gives<kind::Times>;
    static constexpr bool   kVia = kPoints > 2;                                                            ///< The move passes waypoints
    static constexpr bool   kNumbers = ((!LimitValue<Opts>::is_limit || LimitValue<Opts>::number) && ...); ///< The limits are along the line

    static constexpr MoveProfile kProfile = gives<kind::SnapLimit> ? MoveProfile::snap_limited : (gives<kind::JerkLimit> ? MoveProfile::scurve : MoveProfile::trapezoidal);
    static constexpr size_t      kHolds = (kProfile == MoveProfile::scurve) ? 3 : 2; ///< Entries of an end that the profile can hold

    /** @brief Entries at each end that a curve in a given time meets: a state gives as many as the other end does, and two states a quintic's. */
    static constexpr size_t kConditions = !Start::is_state ? Start::given : (End::is_state ? 3 : End::given);

    /** @brief The first thing that is wrong with it. */
    static constexpr MoveFault fault = [] {
        if constexpr (
            Position::kind == EntryKind::unknown || Position::kind == EntryKind::zero || !Start::template fits<kAxes> || !End::template fits<kAxes> || !waypoints_fit<Via, kAxes>
        ) {
            return MoveFault::axes;
        } else if constexpr (!kLimited && !kTimed) {
            return MoveFault::no_timing;
        } else if constexpr (kLimited && kTimed) {
            return MoveFault::limits_and_time;
        } else if constexpr (kLimited) {
            constexpr bool per_axis = kAxes > 0 && ((!LimitValue<Opts>::is_limit || LimitValue<Opts>::axes == kAxes) && ...);
            if constexpr (!kNumbers && !per_axis) {
                return MoveFault::limit_shapes;
            } else if constexpr (!gives<kind::VelocityLimit> || !gives<kind::AccelerationLimit> || (gives<kind::SnapLimit> && !gives<kind::JerkLimit>)) {
                return MoveFault::skipped_limit;
            } else if constexpr ((!Start::is_state && Start::given > kHolds) || (!End::is_state && End::given > kHolds)) {
                return MoveFault::end_past_limits;
            } else if constexpr (kVia) {
                return MoveFault::waypoints_and_limits;
            } else {
                return MoveFault::none;
            }
        } else if constexpr (!Start::is_state && !End::is_state && Start::given != End::given) {
            return MoveFault::uneven_ends;
        } else if constexpr (kTimes + 1 != kPoints) {
            return MoveFault::times_count;
        } else if constexpr (
            (kVia && kConditions != 2 && kConditions != 3) || kConditions > 6 || (Start::is_state && !End::is_state && End::given > 4)
            || (End::is_state && !Start::is_state && Start::given > 4)
        ) {
            return MoveFault::order;
        } else {
            return MoveFault::none;
        }
    }();
};

/** @brief The compile-time refusal of a call with the fault @p kFault. */
template<MoveFault kFault>
consteval void refuse_move() {
    static_assert(
        kFault != MoveFault::axes,
        "design::trajectory: every entry of the boundaries and waypoints is a number for one axis, or a ColVec with an entry per axis for "
        "several, as the start's position is. kZero fits any, after a position."
    );
    static_assert(
        kFault != MoveFault::limit_shapes, "design::trajectory: the limits are all numbers, along the line, or all ColVecs with an entry per axis, as many as the start's position has."
    );
    static_assert(
        kFault != MoveFault::no_timing,
        "design::trajectory needs to know when: limits for the least time, VelocityLimit{...} and AccelerationLimit{...}, or "
        "Times{...} of your own."
    );
    static_assert(kFault != MoveFault::limits_and_time, "design::trajectory takes limits, for the least time, or Times, and not both.");
    static_assert(
        kFault != MoveFault::skipped_limit,
        "design::trajectory: a limit needs those below it, a VelocityLimit and an AccelerationLimit, then a JerkLimit, then a SnapLimit. "
        "One left out would be no limit at all."
    );
    static_assert(
        kFault != MoveFault::end_past_limits,
        "design::trajectory: an end gives more than the limits can hold. A trapezoidal move holds a position and a velocity, and so does a "
        "snap-limited one. An acceleration needs a JerkLimit and no SnapLimit."
    );
    static_assert(
        kFault != MoveFault::uneven_ends, "design::trajectory: in a given time both ends give the same derivatives, which set the curve's order. kZero is 0 on every axis."
    );
    static_assert(
        kFault != MoveFault::order,
        "design::trajectory: in a given time each end takes a position and up to five derivatives, four where one end is a state. With Waypoints it takes a "
        "position and a velocity, for a cubic spline, or an acceleration too, for a quintic one."
    );
    static_assert(
        kFault != MoveFault::waypoints_and_limits, "design::trajectory: Waypoints go with Times. Under limits, plan a move to each point, or give design::topp the path."
    );
    static_assert(kFault != MoveFault::times_count, "design::trajectory: Times has one time for each waypoint, then the end's, all counted from the start.");
}

/** @brief A jet of one end as the least-time solvers take it. */
template<typename T, size_t K>
[[nodiscard]] constexpr MoveEnd<T> move_end(const trajectory::Jet<K, T>& jet) {
    return {.position = jet.position(), .velocity = jet.velocity(), .acceleration = jet.acceleration()};
}

/** @brief The least-time move of one axis, of the profile @p kProfile. */
template<MoveProfile kProfile, typename T>
[[nodiscard]] constexpr auto least_time(const MoveEnd<T>& start, const MoveEnd<T>& end, const trajectory::TrajectoryLimits<T>& limits, T max_snap) {
    if constexpr (kProfile == MoveProfile::trapezoidal) {
        return detail::trapezoidal(start, end, limits);
    } else if constexpr (kProfile == MoveProfile::scurve) {
        return detail::scurve(start, end, limits);
    } else {
        return detail::snap_limited(start, end, limits, max_snap);
    }
}

/** @brief The limits given, on the axis @p i. */
template<typename T, typename... Opts>
[[nodiscard]] constexpr trajectory::TrajectoryLimits<T> limits_on(size_t i, const Opts&... opts) {
    const T                         accel = detail::entry_on<T>(the<kind::AccelerationLimit>(opts...).max, i);
    trajectory::TrajectoryLimits<T> limits{.max_velocity = detail::entry_on<T>(the<kind::VelocityLimit>(opts...).max, i), .max_acceleration = accel, .max_deceleration = accel};
    if constexpr (option_count<kind::DecelerationLimit, Opts...> > 0) {
        limits.max_deceleration = detail::entry_on<T>(the<kind::DecelerationLimit>(opts...).max, i);
    }
    if constexpr (option_count<kind::JerkLimit, Opts...> > 0) {
        limits.max_jerk = detail::entry_on<T>(the<kind::JerkLimit>(opts...).max, i);
    }
    return limits;
}

/** @brief The snap limit given, on the axis @p i, or 0 without one. */
template<typename T, typename... Opts>
[[nodiscard]] constexpr T snap_on(size_t i, const Opts&... opts) {
    if constexpr (option_count<kind::SnapLimit, Opts...> > 0) {
        return detail::entry_on<T>(the<kind::SnapLimit>(opts...).max, i);
    } else {
        return T{0};
    }
}

/** @brief The straight line between the two ends of a move on N axes: each axis's share of a step along it, and its length. */
template<size_t N, typename T>
struct MoveLine {
    damp::array<T, N> share{}; ///< Of unit length, or 0 without a direction: two ends at one point, both at rest
    T                 length{0};
    bool              pointed{false}; ///< Whether it has a direction
    bool              finite{true};   ///< Whether every position is: a maximum may drop a NaN under fast-math

    [[nodiscard]] static constexpr MoveLine between(const damp::array<MoveEnd<T>, N>& starts, const damp::array<MoveEnd<T>, N>& ends) {
        MoveLine          line{};
        damp::array<T, N> rise{};
        for (size_t i = 0; i < N; ++i) {
            rise[i] = formed(ends[i].position - starts[i].position);
            line.finite = line.finite && damp::isfinite(rise[i]);
        }
        line.length = line.point(rise);
        // Two ends at one point have no line between them: the axes brake on the one they move along, and come back on it.
        for (T MoveEnd<T>::* rate : {&MoveEnd<T>::velocity, &MoveEnd<T>::acceleration}) {
            for (const auto* at : {&starts, &ends}) {
                if (line.pointed) {
                    return line;
                }
                line.point(each_of(*at, rate));
            }
        }
        return line;
    }

    /** @brief One field of every axis's end. */
    [[nodiscard]] static constexpr damp::array<T, N> each_of(const damp::array<MoveEnd<T>, N>& all, T MoveEnd<T>::* field) {
        damp::array<T, N> out{};
        for (size_t i = 0; i < N; ++i) {
            out[i] = all[i].*field;
        }
        return out;
    }

    /** @brief What @p value, one entry per axis, is along the line, or nothing where more than @p slack of it is off the line. */
    [[nodiscard]] constexpr damp::optional<T> along(const damp::array<T, N>& value, T slack) const {
        T sum{0};
        for (size_t i = 0; i < N; ++i) {
            sum += share[i] * value[i];
        }
        for (size_t i = 0; i < N; ++i) {
            if (!damp::isfinite(value[i]) || !(damp::abs(value[i] - (share[i] * sum)) <= slack)) {
                return damp::nullopt;
            }
        }
        return sum;
    }

private:
    /** @brief Takes the direction of @p step, one entry per axis. @return Its length, 0 with nothing changed where it is 0 or not finite */
    constexpr T point(damp::array<T, N> step) {
        T largest{0};
        for (const T& entry : step) {
            if (!damp::isfinite(entry)) {
                return T{0};
            }
            largest = damp::max(largest, damp::abs(entry));
        }
        if (!(largest > T{0})) {
            return T{0};
        }
        T squares{0};
        for (T& entry : step) {
            entry /= largest;
            squares += entry * entry;
        }
        const T norm = damp::sqrt(squares);
        for (size_t i = 0; i < N; ++i) {
            share[i] = step[i] / norm;
        }
        pointed = true;
        return largest * norm;
    }
};

/** @brief The move @p line along a line, seen on an axis that takes @p share of it from @p start to @p end. */
template<typename Profile, typename T>
[[nodiscard]] constexpr Profile on_axis(Profile line, T share, const MoveEnd<T>& start, const MoveEnd<T>& end) {
    for (size_t k = 0; k < line.count; ++k) {
        auto& phase = line.segments[k];
        phase.position = start.position + (share * phase.position);
        phase.velocity *= share;
        phase.acceleration *= share;
        if constexpr (requires { phase.jerk; }) {
            phase.jerk *= share;
        }
        if constexpr (requires { phase.snap; }) {
            phase.snap *= share;
        }
    }
    line.start_position = start.position;
    line.start_velocity = start.velocity;
    line.end_position = end.position;
    line.end_velocity = end.velocity;
    if constexpr (requires { line.start_acceleration; }) {
        line.start_acceleration = start.acceleration;
        line.end_acceleration = end.acceleration;
    }
    if constexpr (requires { line.peak_velocity; }) {
        line.peak_velocity *= share;
    }
    return line;
}

/** @brief The limits along @p line that keep each axis within its own: the least, over the axes, of its limit over its share. */
template<size_t N, typename T>
[[nodiscard]] constexpr T limit_along(const MoveLine<N, T>& line, const auto& limit_of) {
    T    least = limit_of(size_t{0});
    bool first = true;
    bool valid = true;
    for (size_t i = 0; i < N; ++i) {
        const T limit = limit_of(i);
        const T share = damp::abs(line.share[i]);
        valid = valid && damp::finite_positive(limit);
        if (share > T{0} && (first || limit < least * share)) {
            least = limit / share;
            first = false;
        }
    }
    return valid ? least : T{0}; // which every profile refuses
}

/**
 * @brief The least-time move of N axes
 *
 * Limits that are numbers are along the line, and so is the move: a velocity or an acceleration at an end that is off it is
 * refused. Limits for each axis give a straight line too from rest to rest, on which every axis is a share of one move, and
 * otherwise each axis's own move, all of one duration.
 */
template<MoveProfile kProfile, EntryKind kLimits, size_t N, typename T>
[[nodiscard]] constexpr auto least_time_axes(
    const damp::array<MoveEnd<T>, N>& starts, const damp::array<MoveEnd<T>, N>& ends, const damp::array<trajectory::TrajectoryLimits<T>, N>& limits,
    const damp::array<T, N>& snaps
) {
    using Profile = decltype(detail::least_time<kProfile>(starts[0], ends[0], limits[0], snaps[0]));
    using Limits = trajectory::TrajectoryLimits<T>;

    const auto line = MoveLine<N, T>::between(starts, ends);

    MoveEnd<T> from{};
    MoveEnd<T> to{.position = line.length};
    Limits     along = limits[0];
    T          snap = snaps[0];
    if constexpr (kLimits == EntryKind::number) {
        const T    slack = damp::sqrt(damp::eps<T>());
        const auto v0 = line.along(line.each_of(starts, &MoveEnd<T>::velocity), slack * along.max_velocity);
        const auto v1 = line.along(line.each_of(ends, &MoveEnd<T>::velocity), slack * along.max_velocity);
        const auto a0 = line.along(line.each_of(starts, &MoveEnd<T>::acceleration), slack * along.max_acceleration);
        const auto a1 = line.along(line.each_of(ends, &MoveEnd<T>::acceleration), slack * along.max_acceleration);
        if (v0 && v1 && a0 && a1) {
            from = {.position = T{0}, .velocity = *v0, .acceleration = *a0};
            to = {.position = line.length, .velocity = *v1, .acceleration = *a1};
        } else {
            along = Limits{}; // refused
        }
    } else {
        bool rests = true;
        for (size_t i = 0; i < N; ++i) {
            for (const T d : {starts[i].velocity, starts[i].acceleration, ends[i].velocity, ends[i].acceleration}) {
                rests = rests && damp::isfinite(d) && !(damp::abs(d) > T{0});
            }
        }
        if constexpr (kProfile != MoveProfile::snap_limited) {
            if (!rests) {
                if constexpr (kProfile == MoveProfile::scurve) {
                    return detail::scurve(starts, ends, limits);
                } else {
                    return detail::trapezoidal(starts, ends, limits);
                }
            }
        }
        const auto least = [&](T Limits::* field) { return detail::limit_along(line, [&](size_t i) { return limits[i].*field; }); };
        along = {.max_velocity = least(&Limits::max_velocity), .max_acceleration = least(&Limits::max_acceleration), .max_deceleration = least(&Limits::max_deceleration)};
        if constexpr (kProfile != MoveProfile::trapezoidal) {
            along.max_jerk = least(&Limits::max_jerk);
        }
        if constexpr (kProfile == MoveProfile::snap_limited) {
            snap = detail::limit_along(line, [&](size_t i) { return snaps[i]; });
            along = rests ? along : Limits{}; // refused: no planner brings averaged moves in together
        }
    }

    const Profile               move = detail::least_time<kProfile>(from, to, line.finite ? along : Limits{}, snap);
    MoveGroupResult<N, Profile> group{};
    for (size_t i = 0; i < N; ++i) {
        group.axes[i] = detail::on_axis(move, line.share[i], starts[i], ends[i]);
    }
    group.duration = move.duration;
    detail::set_status(group, move.status);
    return group;
}

/** @brief The moves of @p axes as one, which holds each axis at its start, `refused(i, status)`, where one of them failed. */
template<size_t N, typename Profile>
[[nodiscard]] constexpr MoveGroupResult<N, Profile> joined(const damp::array<Profile, N>& axes, const auto& refused) {
    MoveGroupResult<N, Profile> group{.axes = axes, .duration = axes[0].duration};
    DesignStatus                status = DesignStatus::ok;
    for (const Profile& axis : axes) {
        status = (status == DesignStatus::ok) ? axis.status : status;
    }
    if (status != DesignStatus::ok) {
        for (size_t i = 0; i < N; ++i) {
            group.axes[i] = refused(i, axes[i].success ? DesignStatus::not_converged : axes[i].status);
        }
        group.duration = {};
    }
    detail::set_status(group, status);
    return group;
}

/** @brief The move of a call in the least time that its limits allow. */
template<typename Call, typename Start, typename End, typename... Opts>
[[nodiscard]] constexpr auto limited_move(const Start& start, const End& end, const Opts&... opts) {
    using T = typename Call::T;
    constexpr size_t N = Call::N;
    constexpr size_t kRead = (Call::kProfile == MoveProfile::trapezoidal) ? 2 : 3; // a snap-limited move refuses an acceleration that a state has

    damp::array<MoveEnd<T>, N>                      starts{};
    damp::array<MoveEnd<T>, N>                      ends{};
    damp::array<trajectory::TrajectoryLimits<T>, N> limits{};
    damp::array<T, N>                               snaps{};
    for (size_t i = 0; i < N; ++i) {
        starts[i] = detail::move_end(detail::end_on<T, kRead>(start, i));
        ends[i] = detail::move_end(detail::end_on<T, kRead>(end, i));
        limits[i] = detail::limits_on<T>(i, opts...);
        snaps[i] = detail::snap_on<T>(i, opts...);
    }
    if constexpr (Call::kAxes == 0) {
        return detail::least_time<Call::kProfile>(starts[0], ends[0], limits[0], snaps[0]);
    } else {
        return detail::least_time_axes<Call::kProfile, Call::kNumbers ? EntryKind::number : EntryKind::per_axis>(starts, ends, limits, snaps);
    }
}

/** @brief The points of a call on the axis @p i, its two ends included. */
template<typename Call, typename Start, typename End, typename... Opts>
[[nodiscard]] constexpr damp::array<typename Call::T, Call::kPoints> points_on(size_t i, const Start& start, const End& end, const Opts&... opts) {
    using T = typename Call::T;
    damp::array<T, Call::kPoints> points{};
    points[0] = detail::end_on<T, 1>(start, i)[0];
    points[Call::kPoints - 1] = detail::end_on<T, 1>(end, i)[0];
    if constexpr (Call::kVia) {
        const auto& via = the<kind::Waypoints>(opts...);
        for (size_t k = 0; k + 2 < Call::kPoints; ++k) {
            points[k + 1] = detail::entry_on<T>(via.points[k], i);
        }
    }
    return points;
}

/** @brief The curve of a call in the time that it gives. */
template<typename Call, typename Start, typename End, typename... Opts>
[[nodiscard]] constexpr auto timed_move(const Start& start, const End& end, const Opts&... opts) {
    using T = typename Call::T;
    constexpr size_t K = Call::kConditions;
    constexpr size_t kOrder = (2 * K) - 1;

    const auto curve = [&](size_t i) {
        const auto  from = detail::end_on<T, K>(start, i);
        const auto  to = detail::end_on<T, K>(end, i);
        const auto& given = the<kind::Times>(opts...);
        if constexpr (Call::kVia) {
            damp::array<T, Call::kPoints> times{};
            for (size_t k = 1; k < Call::kPoints; ++k) {
                times[k] = static_cast<T>(given.seconds[k - 1]);
            }
            const MoveEnd<T> first{.velocity = from.velocity(), .acceleration = from.acceleration()};
            const MoveEnd<T> last{.velocity = to.velocity(), .acceleration = to.acceleration()};
            return detail::spline<kOrder>(times, detail::points_on<Call>(i, start, end, opts...), first, last);
        } else {
            return detail::poly_trajectory<kOrder, T>(from, to, static_cast<T>(given.seconds[0]));
        }
    };
    if constexpr (Call::kAxes == 0) {
        return curve(0);
    } else {
        using Profile = decltype(curve(0));
        damp::array<Profile, Call::N> axes{};
        for (size_t i = 0; i < Call::N; ++i) {
            axes[i] = curve(i);
        }
        return detail::joined(axes, [&](size_t i, DesignStatus status) {
            const T held = detail::end_on<T, 1>(start, i)[0];
            if constexpr (Call::kVia) {
                return detail::failed_spline<Call::kPoints, kOrder, T>(held, status);
            } else {
                return detail::failed_poly<kOrder>(held, status);
            }
        });
    }
}

} // namespace detail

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
    if constexpr (Known::numberless<Opts...> && Known::known<Opts...> && Known::unique<Opts...> && Known::apart<Opts...>) { // one error per misuse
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
