// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file scurve_move.hpp
 * @brief The least-time S-curve of design::trajectory, between two states with an acceleration each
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
    T sign{1};       ///< Of the acceleration, after `unload`
    T shift_sign{1}; ///< 1 where the acceleration grows from the first hold to the second, −1 where it falls
    T unload{0};     ///< Time to bring an acceleration the other way to 0
    T rise{0};       ///< Time to the first hold
    T hold{0};       ///< Time at the first hold, 0 where the limit is never reached
    T shift{0};      ///< Time from the first hold to the second
    T late_hold{0};  ///< Time at the second hold
    T fall{0};       ///< Time back to acceleration 0
    T time{0};       ///< The whole ramp
    T distance{0};   ///< Covered by the whole ramp, signed
};

/** @brief The greatest |a| of a ramp on one side of a stop, and the time it holds there. */
template<typename T>
struct ScurveTop {
    T a{0};
    T hold{0};

    /** @brief Without a limit the ramp would reach √@p square. */
    constexpr ScurveTop(T square, T limit) : a(damp::sqrt(square)) {
        if (a > limit) {
            hold = (square / limit) - limit;
            a = limit;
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

/** @brief A distance less the one that is wanted, and how fast it grows by the unknown that sets it. */
template<typename T>
struct ScurveMiss {
    T value{0};
    T slope{0};
    T size{0}; ///< Of the terms that it is the difference of, for its rounding
};

/**
 * @brief What a ramp covers by the speed that it ends at, in closed form, while one limit holds it
 *
 * Drawn out at max_jerk to acceleration 0 before its start, the ramp starts at some speed v₀, and its speed is
 * symmetric about its mean. Its acceleration peaks at top = min(√(v − v₀), limit), so up to the speed v it takes
 * (v − v₀)/top + top and covers that at (v₀ + v)/2. What is drawn out is a constant, which the difference of two
 * distances leaves out.
 */
template<typename T>
struct ScurveReach {
    T gap{0};   ///< The speed that @p m counts from, less v₀
    T limit{0}; ///< The greatest acceleration

    /** @brief The acceleration that the ramp falls from, where it ends @p m past the speed counted from. */
    [[nodiscard]] constexpr T top(T m) const { return damp::min(damp::sqrt(damp::max(gap + m, damp::numeric_limits<T>::min())), limit); }

    /** @brief The distance up to the speed @p v, which is @p m past the one counted from, and its slope by v. */
    [[nodiscard]] constexpr ScurveMiss<T> to(T v, T m) const {
        const T half = static_cast<T>(0.5);
        const T x = damp::max(gap + m, T{0});
        const T a = top(m);
        const T by_top = T{1} / a;
        const T time = (x * by_top) + a;
        return {.value = (v - (half * x)) * time, .slope = (v * by_top) + (half * a), .size = (damp::abs(v) + (half * x)) * time};
    }
};

/** @brief A ramp's reach up to the speed @p turn, and past it, where the ramp passes a stop and changes its limit there. */
template<typename T>
struct ScurveSides {
    ScurveReach<T> low{};
    ScurveReach<T> high{};
    T              turn{0}; ///< Counted as the reaches count, and not above 0 where there is only the high side

    /** @brief The reach at @p m past the speed counted from. */
    [[nodiscard]] constexpr const ScurveReach<T>& at(T m) const { return (m < turn) ? low : high; }
    /** @brief How far the high side's distances are past the low side's, @p v being the speed counted from. */
    [[nodiscard]] constexpr T step(T v) const { return (turn > T{0}) ? (high.to(v + turn, turn).value - low.to(v + turn, turn).value) : T{0}; }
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

    /**
     * @brief The peak of a move without a cruise, where its ramps cover the distance
     *
     * From the peak 0 on, the distance grows with the peak. A ramp through a stop has two closed forms there, so the
     * peaks at which one follows the other are tried first, and the solver then has a smooth distance.
     */
    [[nodiscard]] constexpr PeakPlan<T> short_peak(const LeastTimeMove<ScurveAxis, T>& move, T dir, T /*left*/) const {
        const T base = (dir > T{0}) ? damp::max(move.Vi, move.Vf) : damp::min(move.Vi, move.Vf);
        const T v = dir * base;
        const T short_by = dir * move.left(move.peak_at(base, T{0}));
        if (!(short_by > T{0})) {
            return move.peak_at(base, T{0});
        }

        const ScurveSides<T> first_side = sides(start.along(dir), v, slow, grow);
        const ScurveSides<T> last_side = sides(end.along(dir), v, grow, slow);
        const bool           in_order = first_side.turn < last_side.turn;

        ScurveReach<T> one = first_side.at(T{0});
        ScurveReach<T> two = last_side.at(T{0});
        T              want = short_by + one.to(v, T{0}).value + two.to(v, T{0}).value;
        const auto     miss = [&](T m) {
            const ScurveMiss<T> a = one.to(v + m, m);
            const ScurveMiss<T> b = two.to(v + m, m);
            return ScurveMiss<T>{.value = (a.value + b.value) - want, .slope = a.slope + b.slope, .size = a.size + b.size};
        };

        T from{0}; // the peak is between the two, counted from base
        T upto = damp::max(move.Vmax - v, T{0});
        if (v < T{0}) {
            ((miss(-v).value < T{0}) ? from : upto) = -v;
        }
        for (const bool is_first : {in_order, !in_order}) {
            const ScurveSides<T>& side = is_first ? first_side : last_side;
            if (side.turn > T{0} && side.turn < upto) {
                if (miss(side.turn).value < T{0}) {
                    (is_first ? one : two) = side.high;
                    want += side.step(v);
                    from = side.turn;
                } else {
                    upto = side.turn;
                }
            }
        }

        // In the root of what the peak has past `from` the distance is smooth at an end speed.
        const T    most = damp::sqrt(upto - from);
        const T    past = (v + from < T{0}) ? (upto - from) : peak_past(one, two, v + from, from, -miss(from).value);
        const T    guess = damp::min(most, damp::sqrt(past));
        const auto by_root = [&](T w) {
            const ScurveMiss<T> at = miss(from + (w * w));
            return ScurveMiss<T>{.value = at.value, .slope = T{2} * w * at.slope, .size = at.size};
        };
        const T w = solve(by_root, T{0}, most, guess);
        return move.peak_at(base, dir * (from + (w * w)));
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
        const bool past_stop = stop_is_past(v, s.a, lower);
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
            covered += part_distance(v, s.a, T{0}, at_stop, r.rise + r.hold + damp::max(before.a - at_stop, T{0}));
            covered += part_distance(T{0}, at_stop, to, T{0}, damp::max(after.a - at_stop, T{0}) + r.late_hold + r.fall);
        } else {
            const ScurveTop<T> top{(s.a * s.a) + extra, past_stop ? grow : slow};
            r.rise = damp::max(top.a - s.a, T{0});
            r.hold = top.hold;
            r.fall = top.a;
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

    /** @brief Whether a ramp at the speed @p v and the acceleration @p a ≥ 0 is past its stop, or passes it above @p lower, the lower limit: at it, to rounding. */
    [[nodiscard]] static constexpr bool stop_is_past(T v, T a, T lower) {
        return !(v < T{0}) || (a * a) + (T{2} * v) > lower * lower * (T{1} + (T{32} * damp::eps<T>()));
    }

    /** @brief The closed forms of the ramp() from @p from, by its end speed counted from @p v. */
    [[nodiscard]] static constexpr ScurveSides<T> sides(const ScurveState<T>& from, T v, T slow, T grow) {
        const T    half = static_cast<T>(0.5);
        const T    a = damp::max(from.a, T{0});
        const T    speed = (from.a < T{0}) ? from.settled : from.v();
        const T    lower = damp::min(slow, grow);
        const T    gap = damp::max(detail::formed(v - from.settled) + (a * a), T{0});
        const bool one_limit = stop_is_past(speed, a, lower) || !(damp::abs(slow - grow) > T{0});
        const T    at_stop = one_limit ? T{0} : damp::min(lower, damp::sqrt((a * a) - (T{2} * speed)));
        const T    lift = half * at_stop * at_stop;
        const auto high = one_limit ? ScurveReach<T>{.gap = gap, .limit = grow} : ScurveReach<T>{.gap = v + lift, .limit = grow};
        return {.low = {.gap = gap, .limit = slow}, .high = high, .turn = one_limit ? T{-1} : (lift - v)};
    }

    /**
     * @brief At least the peak, past @p v ≥ 0, at which the ramps @p one and @p two cover @p short_by more than up to v
     *
     * Each is the answer for less than what the ramps cover, whose slope by the peak p is p/top + top/2 each: with top at
     * its limit, with the first term left out, with √(2p) for the two, which they are never under, and with the first alone.
     */
    [[nodiscard]] static constexpr T peak_past(const ScurveReach<T>& one, const ScurveReach<T>& two, T v, T from, T short_by) {
        const T tops = one.top(from) + two.top(from);
        const T held = (T{2} * short_by) / ((T{1} / one.limit) + (T{1} / two.limit));
        const T root = damp::cbrt(static_cast<T>(0.5304) * short_by);
        const T by_limit = held / (v + damp::sqrt((v * v) + held));
        T       past = damp::min(damp::min(by_limit, root * root), (T{2} * short_by) / tops);
        if (short_by < T{2} * v * root) {
            const T by_speed = short_by / (T{2} * v);
            past = damp::min(past, by_speed * ((T{2} * damp::sqrt(damp::max(damp::min(one.gap, two.gap) + from, T{0}))) + by_speed));
        }
        return past;
    }

    /**
     * @brief Where @p miss passes 0 between @p below, on whose side it is negative, and @p above, from the guess @p x
     *
     * Newton's method, held between the two by a halving where a step would leave them. The steps are capped at half the
     * digits of the scalar, which is enough even where the slope is 0 too. It takes 2 to 4 from peak_past().
     */
    [[nodiscard]] static constexpr T solve(const auto& miss, T below, T above, T x) {
        for (int it = 0; it < damp::numeric_limits<T>::digits / 2; ++it) {
            const ScurveMiss<T> at = miss(x);
            ((at.value < T{0}) ? below : above) = x;
            const T    next = x - (at.value / at.slope);
            const bool inside = damp::isfinite(next) && (next - below) * (next - above) < T{0};
            const bool there = damp::abs(at.value) <= T{8} * damp::eps<T>() * at.size;
            x = inside ? next : (there ? x : ((below + above) * static_cast<T>(0.5)));
            if (there) {
                break;
            }
        }
        return x;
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
     * @brief The greatest a at which the rate v + a² − a·top/2 passes 0, v being the speed that @p r counts from, or −1
     *
     * Where the limit holds that is a quadratic in a, and one in a² below it.
     */
    [[nodiscard]] static constexpr T rate_falls_to_0(const ScurveReach<T>& r, T v) {
        const T    quarter = static_cast<T>(0.25) * r.limit;
        const T    held = (quarter * quarter) - v;
        const T    a = (held > T{0}) ? (quarter + damp::sqrt(held)) : T{-1};
        const T    holds_from = (r.limit * r.limit) - r.gap; // a² there
        const bool holds = a > T{0} && a * a >= holds_from;
        const T    part = r.gap - (T{8} * v);
        const T    root = (part * part) - (T{48} * v * v);
        const T    square = (part > T{0} && root >= T{0}) ? ((part + damp::sqrt(root)) / T{6}) : T{-1};
        return holds ? a : ((square > T{0} && square <= holds_from) ? damp::sqrt(square) : T{-1});
    }

    /**
     * @brief Where the first move of @p b to cover @p h has its lines meet, or −1 where none does
     *
     * From the direct ramp on, the lines meet at a falling a, and the time grows. By time, the distance grows at the
     * rate floor + a² − a·top/2, where top is the acceleration from which the line down starts. That rate falls first and
     * rises after, so the distance rises, falls, and rises at most, and it is sought in the first rise and then in the rest.
     */
    [[nodiscard]] constexpr T first_bend(const ScurveBend<T>& b, T h, T tolerance) const {
        const T              half = static_cast<T>(0.5);
        const T              before = b.at_end ? slow : grow; // the far end's limits before and after its stop
        const T              after = b.at_end ? grow : slow;
        const ScurveRamp<T>  near = ramp(b.near, b.near_change, b.floor, after, before);
        const ScurveRamp<T>  last_far = ramp(b.far, far_change(b, b.to), b.floor + (half * b.to * b.to), before, after);
        const ScurveSides<T> far = sides(b.far, b.floor, before, after);
        const T              step = far.step(b.floor);
        const T              turn = damp::sqrt(damp::max(far.turn, T{0})); // the a there

        const auto trimmed = [&](T a) { return ((T{2} * b.floor) + (a * a)) * a; };
        const auto rate = [&](const ScurveReach<T>& r, T a) { return b.floor + (a * a) - (half * a * r.top(a * a)); };
        const auto covers = [&](T a) { // but for a constant
            const T               m = a * a;
            const ScurveReach<T>& r = far.at(m);
            return r.to(b.floor + m, m).value - ((m < far.turn) ? T{0} : step) - trimmed(a);
        };
        const T    left_last = h - near.distance - last_far.distance + trimmed(b.to);
        const T    wanted = left_last + covers(b.to);
        const auto miss = [&](T a) {
            const T               m = a * a;
            const ScurveReach<T>& r = far.at(m);
            return ScurveMiss<T>{
                .value = covers(a) - wanted,
                .slope = T{-2} * (T{1} - (a / r.top(m))) * rate(r, a),
                .size = r.to(b.floor + m, m).size + damp::abs(trimmed(a)),
            };
        };
        const auto between = [&](T below, T miss_below, T above, T miss_above) { // from where the chord passes 0
            return solve(miss, below, above, below + ((above - below) * (miss_below / (miss_below - miss_above))));
        };

        const T most = damp::max(slow, grow);
        T       from = b.from;
        T       miss_from = miss(from).value;
        if (b.floor < most * most / T{16} && rate(far.at(from * from), from) > T{0}) { // the rate may fall below 0
            T top = T{-1};
            if (from > turn) {
                const T a = rate_falls_to_0(far.high, b.floor);
                top = (a < from && a > turn) ? a : T{-1};
                top = (!(top > T{0}) && turn > T{0} && rate(far.low, turn) < T{0}) ? turn : top;
            }
            if (!(top > T{0}) && turn > T{0}) {
                const T a = rate_falls_to_0(far.low, b.floor);
                top = (a < damp::min(from, turn)) ? a : T{-1};
            }
            if (top > b.to) {
                const T miss_top = miss(top).value;
                if (miss_top >= -tolerance) {
                    return (miss_top <= tolerance) ? top : between(from, miss_from, top, miss_top);
                }
                from = top;
                miss_from = miss_top;
            }
        }
        return (left_last > tolerance) ? T{-1} : between(from, miss_from, b.to, -left_last);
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

/** @brief How far past a limit, over that limit, a state still is at it: what rounding makes of one that is. */
template<typename T>
inline constexpr T kAtLimit = T{32} * damp::eps<T>();

/**
 * @brief @p s with the speed that it settles at brought down to @p Vmax, where it is past that by no more than rounding
 *
 * A state in a cruise at max_velocity is such a one. The axis would have to brake for the last digit of its speed, for which a short
 * move has no room.
 */
template<typename T>
[[nodiscard]] constexpr ScurveState<T> at_limit(ScurveState<T> s, T Vmax) {
    const T past = damp::abs(s.settled) - Vmax;
    if (past > T{0} && past <= Vmax * kAtLimit<T>) {
        s.settled = (s.settled < T{0}) ? -Vmax : Vmax;
    }
    return s;
}

/** @brief Whether the axis can both come to the state @p s and leave it again inside its limits. */
template<typename T>
[[nodiscard]] constexpr bool holds_state(const ScurveState<T>& s, T slow, T grow, T Vmax) {
    const T slack = T{1} + kAtLimit<T>;
    const T v = s.v();
    const T a = damp::abs(s.a);
    const T lower = damp::min(slow, grow);
    return damp::abs(v) + (static_cast<T>(0.5) * a * a) <= Vmax * slack
        && a <= ((v * s.a < T{0}) ? slow : grow) * slack && a * a <= ((lower * lower) + (T{2} * damp::abs(v))) * slack;
}

} // namespace damp::design::detail
