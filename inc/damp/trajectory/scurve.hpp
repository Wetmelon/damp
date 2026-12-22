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
    T            end_position{T{0}};                  ///< Target position [LU]
    T            end_velocity{T{0}};                  ///< Target velocity [LU/s]
    bool         success{false};                      ///< status == DesignStatus::ok
    DesignStatus status{DesignStatus::not_converged}; ///< ok, or why the design failed

    /** @brief Returns true when the design succeeded. */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /**
     * @brief Returns the state at time t, held at the ends outside [0, duration].
     *
     * A failed design holds its start state. The segment is found by binary search over the segment starts, at most 4 halvings.
     */
    [[nodiscard]] constexpr TrajectoryState<T> eval(T t) const {
        TrajectoryState<T> s{};
        if (t <= T{0} || count == 0 || !success) {
            s.position = start_position;
            s.velocity = start_velocity;
            return s;
        }
        if (t >= duration) {
            s.position = end_position;
            s.velocity = end_velocity;
            return s;
        }
        const size_t            i = detail::segment_at<kMaxSegments>(count, t, [this](size_t j) { return segments[j].start_time; });
        const ScurveSegment<T>& seg = segments[i];
        const T                 tau = t - seg.start_time;
        s.position = seg.position + (seg.velocity * tau) + (static_cast<T>(0.5) * seg.acceleration * tau * tau) + (seg.jerk * tau * tau * tau / T{6});
        s.velocity = seg.velocity + (seg.acceleration * tau) + (static_cast<T>(0.5) * seg.jerk * tau * tau);
        s.acceleration = seg.acceleration + (seg.jerk * tau);
        s.jerk = seg.jerk;
        return s;
    }

    /** @brief Converts the profile to another scalar type, to plan in double and run in float. */
    template<typename U>
    [[nodiscard]] constexpr ScurveResult<damp::remove_const_t<U>> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {

/**
 * @brief A change of speed in phases of constant jerk, from acceleration 0 to acceleration 0
 *
 * One limit holds it in three phases, `rise`, `hold`, and `fall`. A ramp through a stop may hold
 * max_deceleration before it and max_acceleration after it, with `shift` between the two holds.
 */
template<typename T>
struct ScurveRamp {
    T sign{1};       ///< Of the acceleration
    T shift_sign{1}; ///< 1 where the acceleration grows from the first hold to the second, −1 where it falls
    T rise{0};       ///< Jerk time to the first hold [s]
    T hold{0};       ///< Time at the first hold, 0 where the limit is never reached [s]
    T shift{0};      ///< Jerk time from the first hold to the second [s]
    T late_hold{0};  ///< Time at the second hold [s]
    T fall{0};       ///< Jerk time back to acceleration 0 [s]
    T time{0};       ///< The whole ramp [s]
    T distance{0};   ///< Covered by the whole ramp, signed
};

/** @brief The part of a ramp on one side of a stop, seen from the stop, which it leaves at an acceleration that is not 0. */
template<typename T>
struct ScurveHalf {
    T shift{0};    ///< Jerk time to its hold [s]
    T hold{0};     ///< Time at its hold [s]
    T fall{0};     ///< Jerk time to acceleration 0 [s]
    T distance{0}; ///< Covered, ≥ 0
};

/** @brief The ramps of an axis under velocity, acceleration, and jerk limits. */
template<typename T>
struct ScurveAxis {
    T Amax{0}; ///< |a| while the speed grows
    T Dmax{0}; ///< |a| while the speed falls
    T J{0};    ///< |j|

    /**
     * @brief The least-time ramp from the speed @p from to the speed @p to, @p change apart
     *
     * Its acceleration at each speed is the greatest that any ramp between the two can have there. By v, a² rises
     * and falls at 2J at most, from 0 at one end to 0 at the other, under max_deceleration² before the stop and
     * max_acceleration² after it. So at the stop it is at most the smaller of the two: where it reaches that, the
     * ramp has a hold on each side, and where a jerk phase passes through the stop below it, one hold on the
     * longer side.
     */
    [[nodiscard]] constexpr ScurveRamp<T> ramp(T from, T to, T change) const {
        const bool crosses = (from < T{0} && to > T{0}) || (from > T{0} && to < T{0});
        const T    before = damp::abs(from);
        const T    after = damp::abs(to);
        const T    lower = damp::min(Amax, Dmax);
        const bool one_limit = !(damp::abs(Amax - Dmax) > T{0});
        if (crosses && !one_limit && damp::min(before, after) / lower > static_cast<T>(0.5) * lower / J) {
            return ramp_through_stop(before, after, change);
        }
        const T limit = (after > before) ? Amax : Dmax;
        const T mag = damp::abs(change);
        const T full = limit / J; // the jerk time to the limit

        ScurveRamp<T> r{};
        r.sign = (change < T{0}) ? T{-1} : T{1};
        if (mag / limit > full) {
            r.rise = full;
            r.hold = (mag / limit) - full;
        } else { // the limit is never reached
            r.rise = damp::sqrt(mag / J);
        }
        r.fall = r.rise;
        r.time = (T{2} * r.rise) + r.hold;
        r.distance = static_cast<T>(0.5) * (from + to) * r.time; // the speed is symmetric about its mean
        return r;
    }

    /**
     * @brief The peak of a move without a cruise, by bisection on the distance its ramps leave
     *
     * A start past max_velocity ramps to a peak between max_velocity and the end speed. The distance turns at both
     * end speeds, so the peak is sought in the half where what is left of it changes sign, from that half's end speed.
     */
    [[nodiscard]] constexpr PeakPlan<T> short_peak(const LeastTimeMove<ScurveAxis, T>& move, T dir, T /*left*/) const {
        const T over = (dir * move.Vi) - move.Vmax;
        if (!(over > T{0})) {
            const T base = (dir > T{0}) ? damp::max(move.Vi, move.Vf) : damp::min(move.Vi, move.Vf);
            return bisect(move, base, dir, T{0}, move.Vmax - (dir * base));
        }
        const T gap = damp::abs(move.Vi - move.Vf);
        const T half = gap * static_cast<T>(0.5);
        const T end_side = damp::min(half, gap - over);
        const T left_there = dir * move.left(move.peak_at(move.Vf, dir * end_side));
        return (left_there > T{0}) ? bisect(move, move.Vi, -dir, over, half) : bisect(move, move.Vf, dir, T{0}, end_side);
    }

private:
    /** @brief A ramp that passes through a stop at the lower of the two limits. */
    [[nodiscard]] constexpr ScurveRamp<T> ramp_through_stop(T before, T after, T change) const {
        const ScurveHalf<T> braking = half_from_stop(before, Dmax);
        const ScurveHalf<T> growing = half_from_stop(after, Amax);

        ScurveRamp<T> r{};
        r.sign = (change < T{0}) ? T{-1} : T{1};
        r.shift_sign = (Dmax < Amax) ? T{1} : T{-1};
        r.rise = braking.fall;
        r.hold = braking.hold;
        r.shift = braking.shift + growing.shift; // one of them is 0
        r.late_hold = growing.hold;
        r.fall = growing.fall;
        r.time = r.rise + r.hold + r.shift + r.late_hold + r.fall;
        r.distance = r.sign * (growing.distance - braking.distance);
        return r;
    }

    /** @brief The part between a stop, at the lower of the two limits, and @p speed at acceleration 0, under @p limit. */
    [[nodiscard]] constexpr ScurveHalf<T> half_from_stop(T speed, T limit) const {
        const T half = static_cast<T>(0.5);
        const T lower = damp::min(Amax, Dmax);
        const T reached = lower * damp::sqrt(half + ((speed / lower) * (J / lower))); // without the limit
        const T top = damp::clamp(reached, lower, limit);

        ScurveHalf<T> r{};
        r.shift = (top - lower) / J;
        r.fall = top / J;
        const T shift_speed = half * (lower + top) * r.shift;
        r.hold = damp::max((speed - shift_speed - (half * top * r.fall)) / top, T{0});
        r.distance = (((T{2} * lower) + top) * r.shift * r.shift / T{6})
                   + ((shift_speed + (half * top * r.hold)) * r.hold)
                   + ((speed - (top * r.fall / T{6})) * r.fall);
        return r;
    }

    /**
     * @brief The plan whose peak is base + dir·m, for the m in [@p lo, @p hi] where what is left of the distance changes sign
     *
     * The bisection is on √(m − lo), in which the distance is smooth at an end speed.
     */
    [[nodiscard]] static constexpr PeakPlan<T> bisect(const LeastTimeMove<ScurveAxis, T>& move, T base, T dir, T lo, T hi) {
        const auto at = [&](T u) { return move.peak_at(base, dir * (lo + ((hi - lo) * u * u))); };
        const bool sign = move.left(at(T{1})) > T{0};
        T          a{0};
        T          b{1};
        for (int it = 0; it < damp::numeric_limits<T>::digits + 2; ++it) {
            const T mid = (a + b) * static_cast<T>(0.5);
            if ((move.left(at(mid)) > T{0}) == sign) {
                b = mid;
            } else {
                a = mid;
            }
        }
        return at((a + b) * static_cast<T>(0.5));
    }
};

} // namespace detail

/**
 * @brief Designs the move between two states, each a position and a velocity.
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
 * The acceleration is 0 at both ends. As the jerk limit grows, the move becomes design::trapezoidal's.
 *
 * @tparam T      Scalar type
 * @param start   Start position and velocity, at rest where the velocity is left out; past max_velocity it brakes to it
 * @param end     Target position and velocity, |velocity| ≤ max_velocity
 * @param limits  The axis's limits, all four
 * @return The planned move, a @ref ScurveResult for a Trajectory to play.
 *
 * @par Errors
 * - `invalid_parameter`: limits that are not valid_jerk_limited(), an input that is not finite, a target
 *   velocity past max_velocity, or an acceleration or a jerk at an end.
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
 * The direct ramp from the start velocity to the target velocity covers one distance. For a longer one the peak is above
 * both velocities, and for a shorter one below both, found by bisection on the distance that the ramps leave. That is the
 * least time: of all the moves of a given length in time it has the greatest velocity at every instant, or the least, so
 * none covers the distance sooner.
 *
 * A start past max_velocity is the exception. It ramps to a peak at or under max_velocity, where the acceleration is 0,
 * and the move is the fastest of those that do. One that eases its braking near max_velocity instead can be faster
 * where the target is too near for a cruise.
 *
 * @see "Trajectory Planning for Automatic Machines and Robots" (Biagiotti & Melchiorri, 2008), §3.4
 */
template<typename T = double>
[[nodiscard]] constexpr ScurveResult<T> scurve(
    const trajectory::TrajectoryBoundary<T>& start,
    const trajectory::TrajectoryBoundary<T>& end,
    const trajectory::TrajectoryLimits<T>&   limits
) {
    const T         Xi = start.position;
    const T         Vi = start.velocity;
    const T         Xf = end.position;
    const T         Vf = end.velocity;
    ScurveResult<T> prof{};
    prof.start_position = Xi;
    prof.start_velocity = Vi;
    prof.end_position = Xf;
    prof.end_velocity = Vf;

    const T Vmax = limits.max_velocity;
    if (!limits.valid_jerk_limited() || !detail::holds_boundary<2>(start) || !detail::holds_boundary<2>(end) || !(damp::abs(Vf) <= Vmax)) {
        detail::set_status(prof, DesignStatus::invalid_parameter);
        return prof;
    }

    const T h = Xf - Xi;
    if (!damp::isfinite(h)) {
        detail::set_status(prof, DesignStatus::invalid_parameter);
        return prof;
    }
    if (!(damp::abs(h) > T{0}) && !(damp::abs(Vi - Vf) > T{0})) {
        detail::set_status(prof, DesignStatus::ok); // already at the target state; empty (zero-duration) profile
        return prof;
    }

    const detail::ScurveAxis<T> axis{.Amax = limits.max_acceleration, .Dmax = limits.max_deceleration, .J = limits.max_jerk};
    const auto                  plan = detail::LeastTimeMove<detail::ScurveAxis<T>, T>{.axis = axis, .h = h, .Vi = Vi, .Vf = Vf, .Vmax = Vmax}.fastest();
    const auto                  first = axis.ramp(Vi, plan.peak, plan.to_peak);
    const auto                  last = axis.ramp(plan.peak, Vf, plan.from_peak);

    // The phases' durations and signed jerks, over which the state is integrated.
    const T j1 = first.sign * axis.J;
    const T j2 = last.sign * axis.J;
    const T durs[ScurveResult<T>::kMaxSegments] = {first.rise, first.hold, first.shift, first.late_hold, first.fall, plan.cruise, last.rise, last.hold, last.shift, last.late_hold, last.fall};
    const T jerks[ScurveResult<T>::kMaxSegments] = {j1, T{0}, first.shift_sign * j1, T{0}, -j1, T{0}, j2, T{0}, last.shift_sign * j2, T{0}, -j2};

    T      p = Xi;
    T      v = Vi;
    T      a = T{0};
    T      tnow = T{0};
    size_t n = 0;
    for (size_t i = 0; i < ScurveResult<T>::kMaxSegments; ++i) {
        const T tau = durs[i];
        if (!damp::isfinite(tau)) {
            detail::set_status(prof, DesignStatus::not_converged);
            return prof;
        }
        if (!(tau > T{0})) {
            continue; // the phase vanished
        }
        const T jk = jerks[i];
        prof.segments[n] = ScurveSegment<T>{tnow, tau, p, v, a, jk};
        ++n;
        p = p + (v * tau) + (static_cast<T>(0.5) * a * tau * tau) + (jk * tau * tau * tau / T{6});
        v = v + (a * tau) + (static_cast<T>(0.5) * jk * tau * tau);
        a = a + (jk * tau);
        tnow += tau;
    }
    prof.count = n;
    prof.duration = tnow;
    // Certify: the integrated (p, v) lands on (Xf, Vf), to the rounding that formed it.
    const T    speed = damp::abs(Vi) + Vmax;
    const T    root_eps = damp::sqrt(damp::eps<T>());
    const T    pos_gate = (root_eps * (damp::abs(h) + (speed * tnow))) + (T{16} * damp::eps<T>() * (damp::abs(Xi) + damp::abs(Xf)));
    const T    vel_gate = root_eps * speed;
    const bool landed = damp::isfinite(p) && damp::isfinite(v) && damp::isfinite(tnow)
                     && (damp::abs(p - Xf) <= pos_gate) && (damp::abs(v - Vf) <= vel_gate);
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
