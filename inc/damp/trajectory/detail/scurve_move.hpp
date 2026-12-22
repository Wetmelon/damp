// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file scurve_move.hpp
 * @brief The least-time move of design::scurve, between two states with an acceleration each
 *
 * Everything here is in units where max_jerk is 1: a speed, an acceleration, and a distance are divided by it. An
 * acceleration is then the time that the jerk takes to bring it to 0, and the speed that changes meanwhile is a²/2.
 */

#include "damp/backend.hpp"
#include "damp/estimation/detail/estimate.hpp" // formed
#include "damp/math/math.hpp"
#include "damp/matrix/matrix_traits.hpp" // eps
#include "damp/trajectory/detail/profile_rules.hpp"

namespace damp::design::detail {

/**
 * @brief One end of a move, by its acceleration and the speed that it settles at, where the jerk has brought that to 0
 *
 * The end of the move is seen backward in time: the speed is the same, and the acceleration changes sign.
 */
template<typename T>
struct ScurveState {
    T settled{0};
    T a{0};

    /** @brief The state of speed @p v and acceleration @p a. */
    [[nodiscard]] static constexpr ScurveState at(T v, T a) { return {.settled = detail::formed(v + (static_cast<T>(0.5) * a * damp::abs(a))), .a = a}; }

    /** @brief The speed. */
    [[nodiscard]] constexpr T v() const { return settled - (static_cast<T>(0.5) * a * damp::abs(a)); }
    /** @brief The speed at which the jerk's line down through this state has the acceleration 0. */
    [[nodiscard]] constexpr T top() const { return settled + (a * damp::min(a, T{0})); }
    /** @brief The speed at which its line up has. */
    [[nodiscard]] constexpr T bottom() const { return settled - (a * damp::max(a, T{0})); }
    /** @brief The state of the mirrored axis where @p dir is −1. */
    [[nodiscard]] constexpr ScurveState along(T dir) const { return {.settled = dir * settled, .a = dir * a}; }
};

/**
 * @brief The fastest change of speed from a state to a speed held at acceleration 0, in phases of constant jerk
 *
 * One limit holds it in three phases, `rise`, `hold`, and `fall`. A ramp through a stop may hold
 * max_deceleration before it and max_acceleration after it, with `shift` between the two holds.
 */
template<typename T>
struct ScurveRamp {
    T    sign{1};       ///< Of the acceleration, after `unload`
    T    shift_sign{1}; ///< 1 where the acceleration grows from the first hold to the second, −1 where it falls
    T    unload{0};     ///< Time to bring an acceleration the other way to 0
    T    rise{0};       ///< Time to the first hold
    T    hold{0};       ///< Time at the first hold, 0 where the limit is never reached
    T    shift{0};      ///< Time from the first hold to the second
    T    late_hold{0};  ///< Time at the second hold
    T    fall{0};       ///< Time back to acceleration 0
    T    time{0};       ///< The whole ramp
    T    distance{0};   ///< Covered by the whole ramp, signed
    bool held{false};   ///< Whether that fall starts from a limit
};

/** @brief The greatest |a| of a ramp on one side of a stop, and the time it holds there. */
template<typename T>
struct ScurveTop {
    T    a{0};
    T    hold{0};
    bool held{false};

    /** @brief Without a limit the ramp would reach √@p square. */
    constexpr ScurveTop(T square, T limit) : a(damp::sqrt(square)) {
        if (a > limit) {
            hold = (square / limit) - limit;
            a = limit;
            held = true;
        }
    }
};

/**
 * @brief The moves that leave an end's jerk phase before the acceleration there reaches 0
 *
 * They are seen along the side they are on, `dir`. The line of the jerk up from the speed `floor` at acceleration 0
 * meets the line down to the speed floor + a² at the acceleration a, and `from` and `to` are the first and the last a.
 */
template<typename T>
struct ScurveBend {
    bool           exists{false};
    bool           at_end{false}; ///< Whether the line up leads to the end of the move, or away from its start
    T              dir{1};
    T              floor{0};
    T              far_gap{0};     ///< The floor less the speed that the far end settles at
    T              near_change{0}; ///< What is left to the floor once the near end's acceleration is 0: nothing, or a start's way down to max_velocity
    T              from{0};
    T              to{0};
    ScurveState<T> near{}; ///< The end of the move on the line up
    ScurveState<T> far{};  ///< The other one
};

/** @brief The ramps of a move between two states under acceleration limits, for LeastTimeMove. */
template<typename T>
struct ScurveAxis {
    ScurveState<T> start{};
    ScurveState<T> end{};   ///< Seen backward in time
    T              grow{0}; ///< |a| while the speed grows
    T              slow{0}; ///< |a| while the speed falls

    /**
     * @brief The axis of a move, whose ends settle at one speed where they differ by rounding alone
     *
     * A change of speed takes the square root of it in time, so a rounding there would bend the whole move.
     */
    [[nodiscard]] static constexpr ScurveAxis between(const ScurveState<T>& start, const ScurveState<T>& end, T grow, T slow, T Vmax) {
        const T    rounding = T{32} * damp::eps<T>() * (damp::abs(start.settled) + damp::abs(end.settled) + Vmax);
        const bool same = damp::abs(end.settled - start.settled) <= rounding;
        return {.start = start, .end = {.settled = same ? start.settled : end.settled, .a = end.a}, .grow = grow, .slow = slow};
    }

    /** @brief The ramp from the start to the peak. */
    [[nodiscard]] constexpr ScurveRamp<T> first(const PeakPlan<T>& plan) const { return ramp(start, plan.to_peak, plan.peak, slow, grow); }

    /** @brief The ramp from the peak to the end, seen backward in time, where the speed grows as it falls in the move. */
    [[nodiscard]] constexpr ScurveRamp<T> last(const PeakPlan<T>& plan) const { return ramp(end, -plan.from_peak, plan.peak, grow, slow); }

    /** @brief What the two ramps of @p plan cover. */
    [[nodiscard]] constexpr Covered<T> covered(const PeakPlan<T>& plan) const {
        const ScurveRamp<T> to = first(plan);
        const ScurveRamp<T> from = last(plan);
        const T             ends = (start.settled + plan.to_peak) + (end.settled - plan.from_peak);
        return {.time = to.time + from.time - (T{2} * plan.trim), .distance = to.distance + from.distance - (ends * plan.trim)};
    }

    /** @brief The peak of a move without a cruise, by bisection on the distance its ramps leave. */
    [[nodiscard]] constexpr PeakPlan<T> short_peak(const LeastTimeMove<ScurveAxis, T>& move, T dir, T /*left*/) const {
        const T    base = (dir > T{0}) ? damp::max(move.Vi, move.Vf) : damp::min(move.Vi, move.Vf);
        const T    room = damp::max(move.Vmax - (dir * base), T{0});
        const auto at = [&](T u) { return move.peak_at(base, dir * room * u * u); }; // in u the distance is smooth at an end speed
        const auto before = [&](T u) { return dir * move.left(at(u)) > T{0}; };

        T u{1}; // the power of 2 next above it, down to 2⁻³¹, so that a short move at speed keeps its digits
        for (const T shrink : {T{1} / T{65536}, T{1} / T{256}, T{1} / T{16}, T{0.25}, T{0.5}}) {
            u = before(u * shrink) ? u : (u * shrink);
        }
        return at(first_past(before, before(u * T{0.5}) ? (u * T{0.5}) : T{0}, u));
    }

    /**
     * @brief The plan of the least time over the distance @p h
     *
     * Before the moves that peak at acceleration 0, which LeastTimeMove covers, come those of a bend. The direct ramp
     * is the first of them where there are any.
     */
    [[nodiscard]] constexpr PeakPlan<T> fastest(T h, T Vmax, T rounding) const {
        const LeastTimeMove<ScurveAxis, T> move{.axis = *this, .h = h, .Vi = start.settled, .Vf = end.settled, .Vmax = Vmax, .rounding = rounding};
        const ScurveBend<T>                up = bend(T{1}, Vmax);
        const ScurveBend<T>                down = bend(T{-1}, Vmax);
        if (!up.exists && !down.exists) {
            return move.fastest();
        }
        const ScurveBend<T>& any = up.exists ? up : down;
        const PeakPlan<T>    direct = bent(any, any.from);
        const Covered<T>     ramp_covers = covered(direct);
        const T              short_of = h - ramp_covers.distance;
        const T              speeds = damp::abs(start.v()) + damp::abs(end.v()) + damp::abs(move.Vi) + damp::abs(move.Vf);
        const T              tolerance = move.tolerance(speeds * (ramp_covers.time + damp::abs(start.a) + damp::abs(end.a)));
        if (damp::abs(short_of) <= tolerance) {
            return direct;
        }
        const T              dir = (short_of > T{0}) ? T{1} : T{-1};
        const ScurveBend<T>& side = (dir > T{0}) ? up : down;
        if (side.exists) {
            const T a = first_bend(side, dir * h, tolerance);
            if (a >= T{0}) {
                return bent(side, a);
            }
            if (side.to > T{0}) {
                return move.fastest(); // no move takes the times between, and the next ones start from their own direct ramp
            }
        }
        return move.beyond(dir, short_of);
    }

private:
    /**
     * @brief The fastest ramp from a state to the speed @p change past the one it settles at, at acceleration 0
     *
     * Its acceleration at each speed is the greatest that any ramp between the two can have there. By v, a² rises
     * and falls at 2 at most, from the start's to 0, under slow² before the stop and grow² after it. So at the stop it
     * is at most the smaller of the two. A move that leaves the ramp before its end does so at the speed @p joint: a
     * stop past that is none.
     */
    [[nodiscard]] static constexpr ScurveRamp<T> ramp(const ScurveState<T>& from, T change, T joint, T slow, T grow) {
        const T       half = static_cast<T>(0.5);
        const T       extra = damp::abs(change);
        ScurveRamp<T> r{};
        r.sign = ((extra > T{0}) ? (change < T{0}) : (from.a < T{0})) ? T{-1} : T{1};
        ScurveState<T> s = from.along(r.sign);
        const T        to = s.settled + extra;
        T              v = s.v();
        T              covered = T{0};
        if (s.a < T{0}) {
            r.unload = -s.a;
            covered = (v - (s.a * s.a / T{3})) * r.unload;
            v = s.settled;
            s.a = T{0};
        }
        const T    lower = damp::min(slow, grow);
        const bool past_stop = !(v < T{0}) || (s.a * s.a) + (T{2} * v) > lower * lower * (T{1} + (T{32} * damp::eps<T>())); // at it, to rounding
        const bool goes_on = r.sign * joint > T{32} * damp::eps<T>() * (damp::abs(v) + to);
        if (!past_stop && goes_on && damp::abs(slow - grow) > T{0}) {
            const T            peak_line = damp::sqrt(T{2} * to);
            const T            at_stop = damp::min(lower, damp::min(damp::sqrt((s.a * s.a) - (T{2} * v)), peak_line));
            const ScurveTop<T> before{(half * ((s.a * s.a) + (at_stop * at_stop))) - v, slow};
            const ScurveTop<T> after{(half * at_stop * at_stop) + to, grow};
            const bool         one_line = !(peak_line > at_stop); // the fall to the peak begins before the stop

            r.rise = damp::max(before.a - s.a, T{0});
            r.hold = before.hold;
            r.shift = one_line ? T{0} : damp::abs(after.a - before.a); // one of them is at_stop
            r.shift_sign = (after.a > before.a) ? T{1} : T{-1};
            r.late_hold = after.hold;
            r.fall = one_line ? before.a : after.a;
            r.held = one_line ? before.held : after.held;
            covered += part_distance(v, s.a, T{0}, at_stop, r.rise + r.hold + damp::max(before.a - at_stop, T{0}));
            covered += part_distance(T{0}, at_stop, to, T{0}, damp::max(after.a - at_stop, T{0}) + r.late_hold + r.fall);
        } else {
            const ScurveTop<T> top{(s.a * s.a) + extra, past_stop ? grow : slow};
            r.rise = damp::max(top.a - s.a, T{0});
            r.hold = top.hold;
            r.fall = top.a;
            r.held = top.held;
            covered += part_distance(v, s.a, to, T{0}, r.rise + r.hold + r.fall);
        }
        r.time = r.unload + r.rise + r.hold + r.shift + r.late_hold + r.fall;
        r.distance = r.sign * covered;
        return r;
    }

    /** @brief What a rise, a hold, and a fall that take @p time cover between two states: drawn out to acceleration 0 at both ends, their speed is symmetric about its mean. */
    [[nodiscard]] static constexpr T part_distance(T v0, T a0, T v1, T a1, T time) {
        const T low = v0 - (static_cast<T>(0.5) * a0 * a0);
        const T high = v1 + (static_cast<T>(0.5) * a1 * a1);
        return (static_cast<T>(0.5) * (low + high) * (time + a0 + a1)) - (a0 * (low + (a0 * a0 / T{6}))) - (a1 * (high - (a1 * a1 / T{6})));
    }

    /** @brief The first value from @p a to @p b where @p before no longer holds, or b: bisection to the scalar's rounding. */
    [[nodiscard]] static constexpr T first_past(const auto& before, T a, T b) {
        for (int it = 0; it < damp::numeric_limits<T>::digits + 1; ++it) {
            const T mid = (a + b) * static_cast<T>(0.5);
            (before(mid) ? a : b) = mid;
        }
        return b;
    }

    /** @brief The bend on the side @p dir: at the end of a move that arrives with the acceleration along dir, or at the start of one that leaves against it. */
    [[nodiscard]] constexpr ScurveBend<T> bend(T dir, T Vmax) const {
        const ScurveBend<T> late = bend_at(end.along(dir), start.along(dir), false, Vmax);
        ScurveBend<T>       b = late.exists ? late : bend_at(start.along(dir), end.along(dir), start.along(dir).settled > Vmax, Vmax);
        b.at_end = late.exists;
        b.dir = dir;
        return b;
    }

    /**
     * @brief The bend at @p near, which exists where one jerk line joins the two states' own
     *
     * A start that settles past max_velocity (@p over) brakes as hard as it can and settles at it: that is its line up.
     */
    [[nodiscard]] constexpr ScurveBend<T> bend_at(const ScurveState<T>& near, const ScurveState<T>& far, bool over, T Vmax) const {
        const T       slack = T{32} * damp::eps<T>() * (damp::abs(near.v()) + damp::abs(far.v()) + Vmax);
        const T       ceiling = over ? damp::min(near.top(), Vmax + (slow * slow)) : near.top();
        ScurveBend<T> b{.near = near, .far = far};
        b.floor = over ? Vmax : near.settled;
        b.far_gap = detail::formed(b.floor - far.settled);
        b.near_change = over ? (Vmax - near.settled) : T{0};
        b.exists = (over || near.a < T{0}) && far.settled <= ceiling + slack && far.bottom() <= b.floor + slack;
        b.from = over ? damp::sqrt(damp::max(ceiling - Vmax, T{0})) : damp::abs(near.a);
        b.to = damp::min(damp::sqrt(damp::max(-b.far_gap, T{0})), b.from);
        return b;
    }

    /** @brief The change of speed on the far side of @p b, where the line down leaves the line up at @p a. */
    [[nodiscard]] static constexpr T far_change(const ScurveBend<T>& b, T a) { return damp::max(b.far_gap + (a * a), T{0}); }

    /** @brief The move of @p b whose lines meet at @p a. */
    [[nodiscard]] static constexpr PeakPlan<T> bent(const ScurveBend<T>& b, T a) {
        const T near_change = b.dir * b.near_change;
        const T change = b.dir * far_change(b, a);
        return {
            .peak = b.dir * (b.floor + (static_cast<T>(0.5) * a * a)),
            .to_peak = b.at_end ? change : near_change,
            .from_peak = b.at_end ? -near_change : -change,
            .trim = a,
        };
    }

    /**
     * @brief Where the first move of @p b to cover @p h has its lines meet, or −1 where none does
     *
     * From the direct ramp on, the lines meet at a falling a, and the time grows. By time, the distance grows at the
     * rate floor + a² − a·top/2, where top is the acceleration from which the line down starts. That rate falls first and
     * rises after, so the distance rises, falls, and rises at most, and it is sought in the first rise and then in the rest.
     */
    [[nodiscard]] constexpr T first_bend(const ScurveBend<T>& b, T h, T tolerance) const {
        const T             half = static_cast<T>(0.5);
        const ScurveRamp<T> near = b.at_end ? ramp(b.near, b.near_change, b.floor, grow, slow) : ramp(b.near, b.near_change, b.floor, slow, grow);
        const auto          far = [&](T a) {
            const T joint = b.floor + (half * a * a);
            return b.at_end ? ramp(b.far, far_change(b, a), joint, slow, grow) : ramp(b.far, far_change(b, a), joint, grow, slow);
        };
        const auto left = [&](T a, const ScurveRamp<T>& r) { return h - near.distance - r.distance + (((T{2} * b.floor) + (a * a)) * a); };
        const auto short_of = [&](T a) { return left(a, far(a)) > T{0}; };
        const auto first_rise = [&](T a) {
            const ScurveRamp<T> r = far(a);
            const bool          rises = b.floor + (a * a) - (half * a * r.fall) > T{0};
            const bool          rate_falls = (T{4} * a * r.fall) > (r.fall * r.fall) + (r.held ? T{0} : (a * a));
            return rises && rate_falls && left(a, r) > T{0};
        };
        const T most = damp::max(slow, grow);
        T       from = b.from;
        if (b.floor < most * most / T{16} && first_rise(from)) { // the rate may fall below 0
            from = first_past(first_rise, from, b.to);
            if (left(from, far(from)) <= tolerance) {
                return from;
            }
        }
        return (left(b.to, far(b.to)) > tolerance) ? T{-1} : first_past(short_of, from, b.to);
    }
};

/** @brief The start of a move from an acceleration past its limit: the time for which it falls at max_jerk, and what comes of it. */
template<typename T>
struct ScurveShed {
    T              time{0};
    T              distance{0};
    ScurveState<T> state{};
};

/** @brief @p start brought under its acceleration limits, which leaves the axis no choice until then. The speed that it settles at stays. */
template<typename T>
[[nodiscard]] constexpr ScurveShed<T> shed(const ScurveState<T>& start, T slow, T grow) {
    const T              dir = (start.a < T{0}) ? T{-1} : T{1};
    const ScurveState<T> s = start.along(dir);
    const T              v = s.v();
    const T              lower = damp::min(slow, grow);
    const T              square = (s.a * s.a) + (T{2} * damp::min(v, T{0})); // a² at the stop, on the way down
    const bool           past_stop = !(v < T{0}) || square > lower * lower;  // it is past its limit until there, if not longer
    const T              held = past_stop ? damp::min(damp::sqrt(damp::max(square, T{0})), grow) : slow;
    const T              t = damp::max(s.a - held, T{0});
    if (!(t > T{0})) {
        return {.state = start};
    }
    const T distance = (v + (((static_cast<T>(0.5) * s.a) - (t / T{6})) * t)) * t;
    return {.time = t, .distance = dir * distance, .state = {.settled = start.settled, .a = dir * held}};
}

/** @brief One phase of constant jerk. */
template<typename T>
struct ScurvePhase {
    T    duration{0};
    T    jerk{0};
    bool cruise{false}; ///< At acceleration 0
};

/** @brief The phases of the move that @p plan makes of @p axis after @p shed, in order, those that vanished included. */
template<typename T>
[[nodiscard]] constexpr damp::array<ScurvePhase<T>, 14> scurve_phases(const ScurveShed<T>& shed, const ScurveAxis<T>& axis, const PeakPlan<T>& plan) {
    const ScurveRamp<T> first = axis.first(plan);
    const ScurveRamp<T> last = axis.last(plan); // backward in time
    return {{
        {shed.time, (shed.state.a < T{0}) ? T{1} : T{-1}},
        {first.unload, first.sign},
        {first.rise, first.sign},
        {first.hold, T{0}},
        {first.shift, first.shift_sign * first.sign},
        {first.late_hold, T{0}},
        {first.fall - plan.trim, -first.sign},
        {plan.cruise, T{0}, true},
        {last.fall - plan.trim, -last.sign},
        {last.late_hold, T{0}},
        {last.shift, last.shift_sign * last.sign},
        {last.hold, T{0}},
        {last.rise, last.sign},
        {last.unload, last.sign},
    }};
}

/** @brief Whether the axis can both come to the state @p s and leave it again inside its limits. */
template<typename T>
[[nodiscard]] constexpr bool holds_state(const ScurveState<T>& s, T slow, T grow, T Vmax) {
    const T slack = T{1} + (T{32} * damp::eps<T>());
    const T v = s.v();
    const T a = damp::abs(s.a);
    const T lower = damp::min(slow, grow);
    return damp::abs(v) + (static_cast<T>(0.5) * a * a) <= Vmax * slack
        && a <= ((v * s.a < T{0}) ? slow : grow) * slack && a * a <= ((lower * lower) + (T{2} * damp::abs(v))) * slack;
}

} // namespace damp::design::detail
