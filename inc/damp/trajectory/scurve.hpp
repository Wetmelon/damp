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
    static constexpr size_t kMaxSegments = 7; ///< Phases an S-curve has at most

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
     * A failed design holds its start state. The segment is found by binary search over the segment starts, at most 3 halvings.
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
 * @brief Sub-phase times of one S-shaped velocity region taking v_start → v_end under a
 *        peak-acceleration magnitude @p L and jerk magnitude @p J.
 */
template<typename T>
struct ScurveRegion {
    T jerk_time{0};  ///< Tj — each of the two jerk ramps
    T const_time{0}; ///< the constant-acceleration plateau (0 if L is never reached)
    T total{0};      ///< Tj + const_time + Tj
};

/** @brief The region that changes the speed by @p dv, either sign; it covers exactly total·(mean of its end speeds). */
template<typename T>
constexpr ScurveRegion<T> plan_scurve_region(T dv, T L, T J) {
    ScurveRegion<T> r{};
    const T         mag = damp::abs(dv);
    if (mag / L <= L / J) { // L never reached: triangular acceleration
        r.jerk_time = damp::sqrt(mag / J);
        r.const_time = T{0};
    } else { // L reached: trapezoidal acceleration
        r.jerk_time = L / J;
        r.const_time = (mag / L) - (L / J);
    }
    r.total = (T{2} * r.jerk_time) + r.const_time;
    return r;
}

/**
 * @brief One candidate double-S: a region to a peak (or valley) speed, a cruise there and a region
 *        from it. The speeds are held as the change over each region, which is exact beside an end
 *        speed, where the distance goes as the square root of the change.
 */
template<typename T>
struct ScurveCandidate {
    T    to_peak{0};   ///< The peak less Vi
    T    from_peak{0}; ///< Vf less the peak
    T    cruise{0};    ///< Cruise time [s]
    T    total{0};     ///< The whole time [s]
    bool ok{false};    ///< Whether it covers the distance

    [[nodiscard]] constexpr T duration() const { return total; }
};

/** @brief The double-S problem: the distance, the end speeds, and the limits. */
template<typename T>
struct ScurveMove {
    T h{0};    ///< Distance, signed
    T Vi{0};   ///< Start speed
    T Vf{0};   ///< End speed
    T Vmax{0}; ///< Speed limit
    T Amax{0}; ///< Acceleration limit to the peak
    T Dmax{0}; ///< Acceleration limit from it
    T J{0};    ///< Jerk limit

    /** @brief Time of the two regions about @p c's peak. */
    [[nodiscard]] constexpr T ramps(const ScurveCandidate<T>& c) const {
        return plan_scurve_region(c.to_peak, Amax, J).total + plan_scurve_region(c.from_peak, Dmax, J).total;
    }

    /** @brief How far the two regions about @p c's peak fall short of the distance. */
    [[nodiscard]] constexpr T left(const ScurveCandidate<T>& c) const {
        const T half = static_cast<T>(0.5);
        return h - ((Vi + (half * c.to_peak)) * plan_scurve_region(c.to_peak, Amax, J).total) - ((Vf - (half * c.from_peak)) * plan_scurve_region(c.from_peak, Dmax, J).total);
    }

    /** @brief The plan that cruises at @p peak, ±Vmax: one when the regions leave it a time that is not negative, to its rounding. */
    [[nodiscard]] constexpr ScurveCandidate<T> cruising(T peak) const {
        ScurveCandidate<T> c{.to_peak = peak - Vi, .from_peak = Vf - peak};
        const T            t = ramps(c);
        const T            rounding = T{16} * damp::eps<T>() * (t + (damp::abs(h) / Vmax));
        const T            cruise = left(c) / peak;
        c.cruise = damp::max(cruise, T{0});
        c.total = t + c.cruise;
        c.ok = damp::isfinite(cruise) && damp::isfinite(t) && cruise >= -rounding;
        return c;
    }

    /**
     * @brief The plan without a cruise whose peak is base + dir·m, for an m in [@p lo, @p hi]: one when
     *        what is left of the distance changes sign over it, or is 0 at @p lo to its rounding
     *
     * The bisection is on √(m − lo), in which the distance is smooth at an end speed.
     */
    [[nodiscard]] constexpr ScurveCandidate<T> peak_from(T base, T dir, T lo, T hi) const {
        if (!(hi >= lo)) {
            return {};
        }
        const auto at = [&](T u) {
            const T m = dir * (lo + ((hi - lo) * u * u));
            return ScurveCandidate<T>{.to_peak = (base - Vi) + m, .from_peak = (Vf - base) - m};
        };
        ScurveCandidate<T> c = at(T{0});
        const T            left_lo = left(c);
        const T            left_hi = left(at(T{1}));
        const T            reach = (damp::abs(Vi) + damp::abs(Vf)) * ramps(c);
        const bool         there = damp::abs(left_lo) <= T{32} * damp::eps<T>() * (reach + damp::abs(h));
        if (!damp::isfinite(left_lo) || !damp::isfinite(left_hi) || (!there && (left_lo > T{0}) == (left_hi > T{0}))) {
            return {};
        }
        if (!there) {
            T a{0};
            T b{1};
            for (int it = 0; it < damp::numeric_limits<T>::digits + 2; ++it) {
                const T mid = (a + b) * static_cast<T>(0.5);
                if ((left(at(mid)) > T{0}) == (left_lo > T{0})) {
                    a = mid;
                } else {
                    b = mid;
                }
            }
            c = at((a + b) * static_cast<T>(0.5));
        }
        c.total = ramps(c);
        c.ok = damp::isfinite(c.total);
        return c;
    }

    /**
     * @brief The fastest double-S
     *
     * The distance the two regions cover is not monotone in the peak speed: it turns at Vi and at Vf.
     * So the peak is sought apart above both end speeds, below both, and between them from each, and
     * the fastest plan wins, the cruises at ±Vmax included. A start speed past Vmax bounds the side it
     * is on: no peak is past Vmax.
     */
    [[nodiscard]] constexpr ScurveCandidate<T> fastest() const {
        const T            upper = damp::max(Vi, Vf);
        const T            lower = damp::min(Vi, Vf);
        const T            gap = upper - lower;
        const T            dir = (Vf >= Vi) ? T{1} : T{-1};
        const T            over = damp::max(damp::abs(Vi) - Vmax, T{0});
        const T            half = gap * static_cast<T>(0.5);
        ScurveCandidate<T> best = faster(cruising(Vmax), cruising(-Vmax));
        best = faster(best, peak_from(upper, T{1}, T{0}, Vmax - upper));
        best = faster(best, peak_from(lower, T{-1}, T{0}, lower + Vmax));
        best = faster(best, peak_from(Vi, dir, over, half));
        return faster(best, peak_from(Vf, -dir, T{0}, damp::min(half, gap - over)));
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
 * The move has up to seven phases of constant jerk: three that change the speed to the peak, a cruise, and three
 * that change it to the end speed. A phase that is not needed vanishes. The peak is found by bisection on the
 * distance the ramps cover, apart on each side of the end speeds, where that distance turns, and the fastest plan
 * is taken, so a move backs up only where no other plan covers the distance. Each phase is integrated exactly.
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
    const T Amax = limits.max_acceleration;
    const T Dmax = limits.max_deceleration;
    const T J = limits.max_jerk;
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

    const auto plan = detail::ScurveMove<T>{.h = h, .Vi = Vi, .Vf = Vf, .Vmax = Vmax, .Amax = Amax, .Dmax = Dmax, .J = J}.fastest();
    if (!plan.ok) {
        detail::set_status(prof, DesignStatus::not_converged);
        return prof;
    }

    // Build the seven phases (durations and signed jerks), integrating the state.
    const detail::ScurveRegion<T> acc = detail::plan_scurve_region(plan.to_peak, Amax, J);
    const detail::ScurveRegion<T> dec = detail::plan_scurve_region(plan.from_peak, Dmax, J);
    const T                       ja = static_cast<T>(damp::sgn(plan.to_peak)) * J;
    const T                       jd = static_cast<T>(damp::sgn(plan.from_peak)) * J;
    const T                       durs[ScurveResult<T>::kMaxSegments] = {acc.jerk_time, acc.const_time, acc.jerk_time, plan.cruise, dec.jerk_time, dec.const_time, dec.jerk_time};
    const T                       jerks[ScurveResult<T>::kMaxSegments] = {ja, T{0}, -ja, T{0}, jd, T{0}, -jd};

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
