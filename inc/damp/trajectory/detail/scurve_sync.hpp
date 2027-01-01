// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file scurve_sync.hpp
 * @brief The moves of one axis that take a given time, with which design::trajectory brings several axes in together
 *
 * In the units of scurve_move.hpp, where max_jerk is 1.
 */

#include "damp/backend.hpp"
#include "damp/estimation/detail/estimate.hpp" // formed
#include "damp/math/math.hpp"
#include "damp/matrix/matrix_traits.hpp" // eps
#include "damp/trajectory/detail/profile_rules.hpp"
#include "damp/trajectory/detail/scurve_move.hpp"

namespace damp::design::detail {

/** @brief A place and what a function is there. */
template<typename T>
struct Sample {
    T at{0};
    T value{0};
};

/**
 * @brief Where @p miss, above 0 at @p before and not at @p after, crosses 0: to @p resolves, or to the scalar's rounding of the place
 *
 * False position from @p guess on, whose kept end counts for half once it is kept twice (the Illinois rule), and a halving
 * after each step that takes less than half off the bracket. So two steps halve it at least, and their number is capped.
 */
template<typename T>
[[nodiscard]] constexpr T crossing(const auto& miss, Sample<T> before, Sample<T> after, T guess, T resolves) {
    const T half = static_cast<T>(0.5);
    if (!(before.value > resolves) || !(after.value < -resolves)) {
        return (before.value > resolves) ? after.at : before.at;
    }
    T    x = guess;
    T    best = (before.value < -after.value) ? before.at : after.at;
    T    least = damp::min(before.value, -after.value);
    bool kept_after = false; // which end the last step kept
    bool kept_before = false;
    for (int it = 0; it < 2 * damp::numeric_limits<T>::digits; ++it) {
        const T value = miss(x);
        if (damp::abs(value) < least) {
            best = x;
            least = damp::abs(value);
        }
        const T width = damp::abs(after.at - before.at);
        if (value > T{0}) {
            before = {.at = x, .value = value};
            after.value *= kept_after ? half : T{1};
        } else {
            after = {.at = x, .value = value};
            before.value *= kept_before ? half : T{1};
        }
        kept_after = value > T{0};
        kept_before = !kept_after;
        const T left = damp::abs(after.at - before.at);
        if (least <= resolves || left <= T{2} * damp::eps<T>() * damp::min(damp::abs(before.at), damp::abs(after.at))) {
            break;
        }
        x = before.at + ((after.at - before.at) * ((left > half * width) ? half : (before.value / (before.value - after.value))));
    }
    return best;
}

/**
 * @brief A move of one axis by its plan, which may come to the end's own jerk line before the end, and wait there
 *
 * That line is the last of the move, at max_jerk to or from the acceleration at the end. At acceleration 0 on it the
 * axis has the speed that the end settles at, and may cruise there.
 */
template<typename T>
struct TimedMove {
    PeakPlan<T> plan{};
    T           end_a{0};       ///< The acceleration, backward in time as ScurveAxis::end's, at which the last ramp meets the end's jerk line
    T           late_cruise{0}; ///< Time at the speed that the end settles at
    T           time{0};        ///< The whole move
    T           distance{0};    ///< Covered by it
    bool        found{true};
};

/**
 * @brief The moves of an axis over one distance, by the time that they take
 *
 * Every move here is of one family. From the start it goes some of the way down its jerk line to acceleration 0, waits
 * there, ramps to the end's jerk line, waits there, and goes along that one to the end; or it ramps to a peak past both
 * of those speeds and cruises at it. The first is a split of the time that the direct ramp leaves, between a
 * wait at the start's speed and one at the end's. Over a time T they cover every distance from the least that any
 * move covers in it to the greatest, and nothing in between is left out, as the split runs from one end of its range
 * to the other. So the axis takes T where the distance is between the two (Berscheid & Kröger, §IV.C to E, find the
 * same times from the ends of the profiles). More time at the slower end is less speed at every instant, so
 * the distance is monotone in the split, as it is in the peak, and each has one answer.
 *
 * The times that no move takes, the blocked ones, are those at which the greatest distance has gone back below the one
 * asked for, or the least above it. The greatest falls while its peak is below 0, and grows for good after that, so past
 * a blocked time there is one crossing to find. With an acceleration of one sign at both ends and a change of speed
 * against it, more times are blocked, whatever the distance: the direct ramp can only bend until its acceleration is
 * √(the change), and the moves that come to acceleration 0 start a while after that.
 */
template<typename T>
struct ScurveTimes {
    LeastTimeMove<ScurveAxis<T>, T> move{};
    T                               from_speed{0}; ///< The speed at which the start's jerk line has acceleration 0: Vi, or ±max_velocity for a start that settles past it
    T                               over{0};       ///< The side of max_velocity that the start settles past, or 0

    /** @brief The moves of @p axis over the distance @p h. */
    [[nodiscard]] static constexpr ScurveTimes of(const ScurveAxis<T>& axis, T h, T Vmax, T rounding) {
        const T Vi = axis.start.settled;
        const T from_speed = damp::max(damp::min(Vi, Vmax), -Vmax);
        return {
            .move = {.axis = axis, .h = h, .Vi = Vi, .Vf = axis.end.settled, .Vmax = Vmax, .rounding = rounding},
            .from_speed = from_speed,
            .over = (Vi > Vmax) ? T{1} : ((Vi < -Vmax) ? T{-1} : T{0}),
        };
    }

    /** @brief The move of the least time. */
    [[nodiscard]] constexpr TimedMove<T> fastest() const { return measured({.plan = move.axis.fastest(move.h, move.Vmax, move.rounding), .end_a = move.axis.end.a}); }

    /** @brief The first move that takes @p time or longer, where the least time is no longer than that. Its time is @p time itself where a move takes it. */
    [[nodiscard]] constexpr TimedMove<T> from(T time) const {
        const T change = move.Vf - from_speed;
        // Both ends on one side of 0 and the speed the other way: the direct ramp bends for a while, and then no move takes the time.
        const T      against = (change > T{0}) ? T{-1} : T{1};
        const Branch bends = branch(against);
        if (!(damp::abs(over) > T{0}) && damp::abs(change) > T{0} && bends.least <= damp::min(bends.start_a, bends.end_a)) {
            if (time <= bent(bends, true, bends.least).time) {
                const TimedMove<T> m = within(bends, time);
                if (m.found) {
                    return m;
                }
            }
        }
        const bool   by_start = !(damp::abs(change) > T{0}) && move.axis.start.a < T{0};
        const Branch b = branch((by_start || change < T{0} || over > T{0}) ? T{-1} : T{1});
        return within(b, damp::max(time, split(b, b.start_a, T{0}, b.end_a).time));
    }

private:
    /** @brief The moves about one direct ramp, whose acceleration has the sign @p sign. */
    struct Branch {
        T sign{1};
        T change{0};  ///< Of speed from the start's line to the end's, along sign
        T start_a{0}; ///< |a| at which the direct ramp leaves the start's jerk line: 0 where the acceleration there is not along sign
        T end_a{0};   ///< |a| at which it meets the end's
        T least{0};   ///< |a| under which a ramp cannot leave the one and meet the other
    };

    /** @brief The moves that a time leaves farthest on one side. */
    struct Edge {
        TimedMove<T> move{};
        T            a{0};        ///< Where it leaves the jerk line on that side
        bool         bent{false}; ///< Whether it does so before acceleration 0
    };

    [[nodiscard]] constexpr Branch branch(T sign) const {
        const ScurveAxis<T>&  axis = move.axis;
        const ScurveState<T>& start = axis.start;
        const T               change = sign * detail::formed(move.Vf - from_speed);
        const ScurveState<T>  past = start.along(over); // a start past max_velocity brakes to it, and its line is the last of that
        const T               braked = damp::sqrt(damp::max(damp::min(past.top() - move.Vmax, axis.slow * axis.slow), T{0}));
        return {
            .sign = sign,
            .change = change,
            .start_a = (damp::abs(over) > T{0}) ? braked : damp::max(sign * start.a, T{0}),
            .end_a = damp::max(-sign * axis.end.a, T{0}),
            .least = damp::sqrt(damp::max(-change, T{0})),
        };
    }

    /** @brief @p m with its time and its distance. */
    [[nodiscard]] constexpr TimedMove<T> measured(TimedMove<T> m) const {
        ScurveAxis<T> axis = move.axis;
        const T       a = axis.end.a;
        axis.end.a = m.end_a;
        const Covered<T> ramps = axis.covered(m.plan);
        const T          line = damp::abs(a - m.end_a);
        const T          bow = ((a * a * a) - (m.end_a * m.end_a * m.end_a)) / T{6}; // backward in time, so against the distance
        m.time = ramps.time + m.plan.cruise + m.late_cruise + line;
        m.distance = ramps.distance + (m.plan.peak * m.plan.cruise) + (move.Vf * (m.late_cruise + line)) - bow;
        return m;
    }

    /** @brief The move that leaves the start's jerk line at @p a1 and meets the end's at @p a2, with a wait at 0 on the first. */
    [[nodiscard]] constexpr TimedMove<T> split(const Branch& b, T a1, T wait1, T a2) const {
        return measured({
            .plan = {
                .peak = from_speed - (b.sign * static_cast<T>(0.5) * a1 * a1),
                .to_peak = detail::formed(from_speed - move.Vi),
                .from_peak = b.sign * damp::max(b.change + (a1 * a1), T{0}),
                .cruise = wait1,
                .trim = a1,
            },
            .end_a = -b.sign * a2,
        });
    }

    /** @brief The move that leaves one jerk line at @p a, the end's where @p late, and the other as the direct ramp does. */
    [[nodiscard]] constexpr TimedMove<T> bent(const Branch& b, bool late, T a) const { return late ? split(b, b.start_a, T{0}, a) : split(b, a, T{0}, b.end_a); }

    /** @brief The move that peaks @p m past @p base, without a cruise. */
    [[nodiscard]] constexpr TimedMove<T> peaked(T base, T m) const { return measured({.plan = move.peak_at(base, m), .end_a = move.axis.end.a}); }

    /** @brief @p m with a cruise at its peak until @p time. */
    [[nodiscard]] static constexpr TimedMove<T> until(TimedMove<T> m, T time) {
        m.plan.cruise = damp::max(time - m.time, T{0});
        m.distance += m.plan.peak * m.plan.cruise;
        m.time = time;
        return m;
    }

    /** @brief The rounding of a distance covered in @p time at the ends' speeds, or at @p peak. */
    [[nodiscard]] constexpr T reach(T time, T peak) const {
        const ScurveAxis<T>& axis = move.axis;
        const T              speeds = damp::abs(axis.start.v()) + damp::abs(axis.end.v()) + damp::abs(move.Vi) + damp::abs(move.Vf);
        return (speeds + damp::abs(peak)) * time;
    }
    /** @brief What a distance is solved to: a couple of units of the rounding of what it is made of. */
    [[nodiscard]] constexpr T resolves(T time) const { return T{2} * damp::eps<T>() * (damp::abs(move.h) + reach(time, T{0})); }

    /** @brief How far @p m falls short of the distance along @p dir. */
    [[nodiscard]] constexpr T short_of(const TimedMove<T>& m, T dir) const { return dir * (move.h - m.distance); }

    /** @brief The move of @p time that spends all it has over the direct ramp on the line at one end. */
    [[nodiscard]] constexpr Edge edge(const Branch& b, bool late, T time) const {
        const T    most = late ? b.end_a : b.start_a;
        Edge       e{.move = bent(b, late, b.least), .a = b.least};
        const T    wait = time - e.move.time;
        const auto spare = [&](T a) { return time - bent(b, late, a).time; };
        if (wait < T{0}) {
            e.a = crossing<T>(spare, {most, spare(most)}, {b.least, wait}, halfway(most, b.least), damp::eps<T>() * time);
            e.move = bent(b, late, e.a);
            e.bent = true;
        } else if (!(b.least > T{0})) { // the line has come to acceleration 0, and waits there
            (late ? e.move.late_cruise : e.move.plan.cruise) = wait;
            e.move.distance += (late ? move.Vf : from_speed) * wait;
        }
        return e;
    }

    /** @brief The first move about @p b that takes @p time or longer, or none. */
    [[nodiscard]] constexpr TimedMove<T> within(const Branch& b, T time) const {
        const Edge early = edge(b, false, time);
        if (short_of(early.move, -b.sign) > T{0}) {
            return beyond(b, false, early, time);
        }
        const Edge late = edge(b, true, time);
        if (short_of(late.move, b.sign) > T{0}) {
            return beyond(b, true, late, time);
        }
        return between(b, early, late, time);
    }

    /** @brief The move of @p time that shares what it has over the direct ramp between both lines. */
    [[nodiscard]] constexpr TimedMove<T> between(const Branch& b, const Edge& early, const Edge& late, T time) const {
        const auto shared = [&](T spent) { // on the start's line: that far down it, and then the wait
            const T      a1 = damp::max(b.start_a - spent, T{0});
            const T      wait1 = damp::max(spent - b.start_a, T{0});
            TimedMove<T> m = split(b, a1, wait1, b.least);
            const T      wait2 = time - m.time;
            const auto   spare = [&](T a2) { return time - split(b, a1, wait1, a2).time; };
            if (wait2 < T{0}) {
                m = split(b, a1, wait1, crossing<T>(spare, {b.end_a, spare(b.end_a)}, {b.least, wait2}, halfway(b.end_a, b.least), damp::eps<T>() * time));
            } else if (!(b.least > T{0})) {
                m.late_cruise = wait2;
                m.distance += move.Vf * wait2;
            }
            return m;
        };
        const auto      past = [&](T spent) { return -short_of(shared(spent), b.sign); };
        const Sample<T> all_late{T{0}, -short_of(late.move, b.sign)};
        const Sample<T> all_early{(b.start_a - early.a) + early.move.plan.cruise, -short_of(early.move, b.sign)};
        const T         range = all_late.value - all_early.value;
        const T         guess = all_early.at * ((range > T{0}) ? (all_late.value / range) : T{0});
        TimedMove<T>    m = shared(crossing(past, all_late, all_early, guess, resolves(time)));
        m.time = time;
        return m;
    }

    /** @brief The first move of @p time or longer where the distance is past @p edge, on the end's side where @p late. */
    [[nodiscard]] constexpr TimedMove<T> beyond(const Branch& b, bool late, const Edge& edge, T time) const {
        const T      dir = late ? b.sign : -b.sign;
        const T      base = late ? move.Vf : from_speed;
        const T      room = damp::max(move.Vmax - (dir * base), T{0});
        const auto   at = [&](T u) { return dir * room * u * u; }; // in u the ramps are smooth at an end speed
        const bool   peaks = !(b.least > T{0});                    // the line comes to acceleration 0, so the speed may go on
        TimedMove<T> most = edge.move;
        TimedMove<T> cruising = peaks ? peaked(base, at(T{1})) : TimedMove<T>{};
        T            u = T{0};
        if (peaks && !edge.bent) {
            const auto spare = [&](T w) { return time - peaked(base, at(w)).time; };
            const T    wait = late ? edge.move.late_cruise : edge.move.plan.cruise;
            const T    left = time - cruising.time;
            u = (left >= T{0}) ? T{1} : crossing<T>(spare, {T{0}, wait}, {T{1}, left}, static_cast<T>(0.5), damp::eps<T>() * time);
            most = until((u < T{1}) ? peaked(base, at(u)) : cruising, time);
            if (!(short_of(most, dir) > T{0})) {
                const auto      short_by = [&](T m) { return short_of(until(peaked(base, dir * m), time), dir); };
                const Sample<T> none{T{0}, short_of(edge.move, dir)};
                const Sample<T> all{room * u * u, short_of(most, dir)};
                const T         guess = damp::min(none.value / time, all.at); // the least it can be: no speed rises by more than the peak does
                return until(peaked(base, dir * crossing(short_by, none, all, guess, resolves(time))), time);
            }
        }
        if (short_of(most, dir) <= move.tolerance(reach(time, most.plan.peak))) {
            most.time = time;
            return most;
        }

        // Blocked: from here on the farthest distance falls at most until its peak passes 0, and then it grows.
        const auto left_bent = [&](T a) { return short_of(bent(b, late, a), dir); };
        if (edge.bent) {
            const Sample<T> last{b.least, left_bent(b.least)};
            if (last.value <= T{0}) {
                return bent(b, late, crossing<T>(left_bent, {edge.a, short_of(most, dir)}, last, halfway(edge.a, b.least), resolves(time)));
            }
        }
        if (!peaks) {
            return {.found = false};
        }
        const auto left = [&](T w) { return short_of(peaked(base, at(w)), dir); };
        const T    last = short_of(cruising, dir);
        if (last >= T{0}) {
            return until(cruising, cruising.time + (last / move.Vmax));
        }
        return peaked(base, at(crossing<T>(left, {u, left(u)}, {T{1}, last}, halfway(u, T{1}), resolves(time))));
    }

    [[nodiscard]] static constexpr T halfway(T a, T b) { return (a + b) * static_cast<T>(0.5); }
};

/** @brief The phases of @p m after @p shed, in order, those that vanished included. */
template<typename T>
[[nodiscard]] constexpr damp::array<ScurvePhase<T>, 16> scurve_phases(const ScurveShed<T>& shed, ScurveAxis<T> axis, const TimedMove<T>& m) {
    const T a = axis.end.a;
    axis.end.a = m.end_a;
    const damp::array<ScurvePhase<T>, 14> ramps = scurve_phases(shed, axis, m.plan);
    damp::array<ScurvePhase<T>, 16>       phases{};
    for (size_t i = 0; i < ramps.size(); ++i) {
        phases[i] = ramps[i];
    }
    phases[14] = {m.late_cruise, T{0}, true};
    phases[15] = {damp::abs(a - m.end_a), (a > m.end_a) ? T{-1} : T{1}};
    return phases;
}

} // namespace damp::design::detail
