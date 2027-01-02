// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/trajectory/trajectory_design.hpp"

/**
 * @file move_design.hpp
 * @brief The design behind design::trajectory: the entries of its ends, what a call asks for and what is
 *        wrong with it, the least-time move of one axis or several, and the curve in a time given
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/matrix_traits.hpp" // eps
#include "damp/trajectory/detail/axis_limits.hpp"
#include "damp/trajectory/detail/profile_rules.hpp"
#include "damp/trajectory/move_group.hpp"
#include "damp/trajectory/polynomial.hpp"
#include "damp/trajectory/scurve.hpp"
#include "damp/trajectory/spline.hpp"
#include "damp/trajectory/trajectory_types.hpp"
#include "damp/trajectory/trapezoidal.hpp"
#include "damp/trajectory/waypoint_move.hpp"

namespace damp::design {

// the ends of a move, its waypoints, and its times, which trajectory_design.hpp defines
struct Zero;
template<typename... D>
struct StartBoundary;
template<typename... D>
struct EndBoundary;
template<size_t N, typename P>
struct Waypoints;
template<size_t N, typename T>
struct Times;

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

/** @brief The options design::trajectory takes, after the move's two ends. */
using trajectory_options = option_set<
    kind::Waypoints, needs<kind::CornerRadius, kind::Waypoints, kind::VelocityLimit, kind::AccelerationLimit>, one_of<kind::Times, needs<kind::VelocityLimit, kind::AccelerationLimit>>, needs<kind::AccelerationLimit, kind::VelocityLimit>,
    needs<kind::DecelerationLimit, kind::VelocityLimit, kind::AccelerationLimit>, needs<kind::JerkLimit, kind::VelocityLimit, kind::AccelerationLimit>,
    needs<kind::SnapLimit, kind::JerkLimit>>;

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

/** @brief What is wrong with a call of design::trajectory whose options pass its list's check (trajectory_options): limits with a time do not. */
enum class MoveFault : uint8_t {
    none,
    axes,            ///< An entry of a kind or a size that the start's position does not go with
    no_timing,       ///< Neither limits nor a time
    limit_shapes,    ///< Numbers and ColVecs among the limits
    end_past_limits, ///< A derivative at an end that the profile cannot hold
    uneven_ends,     ///< In a given time, ends of different derivatives
    order,           ///< In a given time, more derivatives than a polynomial or a spline is there for
    via_limits,      ///< Waypoints under limits that are not along the path, on one axis, with a SnapLimit, or not from rest to rest
    times_count      ///< Not one time per point after the start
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
        } else if constexpr (kLimited) {
            constexpr bool per_axis = kAxes > 0 && ((!LimitValue<Opts>::is_limit || LimitValue<Opts>::axes == kAxes) && ...);
            if constexpr (!kNumbers && !per_axis) {
                return MoveFault::limit_shapes;
            } else if constexpr (kVia && (kAxes == 0 || !kNumbers || kProfile == MoveProfile::snap_limited || (!Start::is_state && Start::given > 1) || (!End::is_state && End::given > 1))) {
                return MoveFault::via_limits;
            } else if constexpr ((!Start::is_state && Start::given > kHolds) || (!End::is_state && End::given > kHolds)) {
                return MoveFault::end_past_limits;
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
    static_assert(
        kFault != MoveFault::end_past_limits,
        "design::trajectory: an end gives more than the limits can hold. A trapezoidal move holds a position and a velocity, and so does a "
        "snap-limited one. An acceleration needs a JerkLimit and no SnapLimit."
    );
    static_assert(
        kFault != MoveFault::via_limits,
        "design::trajectory: a move through Waypoints under limits goes in straight lines, from rest to rest. Give the two positions alone, each a ColVec, limits that are numbers, "
        "which hold along the path, and no SnapLimit. One axis has no corners: plan a move to each point where it turns back."
    );
    static_assert(
        kFault != MoveFault::uneven_ends, "design::trajectory: in a given time both ends give the same derivatives, which set the curve's order. kZero is 0 on every axis."
    );
    static_assert(
        kFault != MoveFault::order,
        "design::trajectory: in a given time each end takes a position and up to five derivatives, four where one end is a state. With Waypoints it takes a "
        "position and a velocity, for a cubic spline, or an acceleration too, for a quintic one."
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
[[nodiscard]] constexpr auto least_time(const MoveEnd<T>& start, const MoveEnd<T>& end, const AxisLimits<T>& limits, T max_snap) {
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
[[nodiscard]] constexpr AxisLimits<T> limits_on(size_t i, const Opts&... opts) {
    AxisLimits<T> limits{};
    const auto    lay = [&limits, i](const auto& opt) {
        if constexpr (AxisLimit<decltype(opt)>) {
            lay_limit<typename damp::remove_cvref_t<decltype(opt)>::option_kind>(limits, detail::entry_on<T>(opt.max, i));
        }
    };
    (lay(opts), ...);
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
    const damp::array<MoveEnd<T>, N>& starts, const damp::array<MoveEnd<T>, N>& ends, const damp::array<AxisLimits<T>, N>& limits,
    const damp::array<T, N>& snaps
) {
    using Profile = decltype(detail::least_time<kProfile>(starts[0], ends[0], limits[0], snaps[0]));
    using Limits = AxisLimits<T>;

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
constexpr MoveGroupResult<N, Profile> joined(const damp::array<Profile, N>& axes, const auto& refused) {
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

/** @brief The move of a call in the least time that its limits allow. */
template<typename Call, typename Start, typename End, typename... Opts>
[[nodiscard]] constexpr auto limited_move(const Start& start, const End& end, const Opts&... opts) {
    using T = typename Call::T;
    constexpr size_t N = Call::N;
    constexpr size_t kRead = (Call::kProfile == MoveProfile::trapezoidal) ? 2 : 3; // a snap-limited move refuses an acceleration that a state has

    damp::array<MoveEnd<T>, N>    starts{};
    damp::array<MoveEnd<T>, N>    ends{};
    damp::array<AxisLimits<T>, N> limits{};
    damp::array<T, N>             snaps{};
    for (size_t i = 0; i < N; ++i) {
        starts[i] = detail::move_end(detail::end_on<T, kRead>(start, i));
        ends[i] = detail::move_end(detail::end_on<T, kRead>(end, i));
        limits[i] = detail::limits_on<T>(i, opts...);
        snaps[i] = detail::snap_on<T>(i, opts...);
    }
    if constexpr (Call::kVia) {
        bool                                          rests = true;
        damp::array<damp::array<T, N>, Call::kPoints> points{};
        for (size_t i = 0; i < N; ++i) {
            for (const T d : {starts[i].velocity, starts[i].acceleration, ends[i].velocity, ends[i].acceleration}) {
                rests = rests && damp::isfinite(d) && !(damp::abs(d) > T{0});
            }
            const auto on_axis = detail::points_on<Call>(i, start, end, opts...);
            for (size_t k = 0; k < Call::kPoints; ++k) {
                points[k][i] = on_axis[k];
            }
        }
        T radius{0};
        if constexpr (option_count<kind::CornerRadius, Opts...> > 0) {
            radius = static_cast<T>(the<kind::CornerRadius>(opts...).radius);
        }
        constexpr WaypointProfile kWays = (Call::kProfile == MoveProfile::scurve) ? WaypointProfile::scurve : WaypointProfile::trapezoidal;
        return detail::waypoint_move<kWays>(points, rests ? limits[0] : AxisLimits<T>{}, radius); // no limits are refused
    } else if constexpr (Call::kAxes == 0) {
        return detail::least_time<Call::kProfile>(starts[0], ends[0], limits[0], snaps[0]);
    } else {
        return detail::least_time_axes<Call::kProfile, Call::kNumbers ? EntryKind::number : EntryKind::per_axis>(starts, ends, limits, snaps);
    }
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

} // namespace damp::design
