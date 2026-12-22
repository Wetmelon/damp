// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file trapezoidal.hpp
 * @brief Designs a trapezoidal move, `design::trapezoidal`: the least time under velocity and acceleration limits.
 *
 * The acceleration steps at the ends of each phase. Where that excites the machine, scurve.hpp limits the jerk.
 */

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix_traits.hpp" // eps
#include "damp/trajectory/detail/profile_rules.hpp"
#include "damp/trajectory/trajectory_player.hpp" // IWYU pragma: export
#include "damp/trajectory/trajectory_types.hpp"  // IWYU pragma: export

namespace damp::design {

/**
 * @brief Holds a planned trapezoidal move, its ends and its three phases, for a Trajectory to play.
 *
 * @note Compare with WPILib's ProfiledPIDController, which holds a trapezoidal profile and a PID controller in
 *       one class. Here they are two objects: a Trajectory's position is the setpoint of any law.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct [[nodiscard]] TrapezoidalResult {

    // the ends
    T start_position{T{0}}; ///< [LU]
    T start_velocity{T{0}}; ///< [LU/s]
    T end_position{T{0}};   ///< [LU]
    T end_velocity{T{0}};   ///< [LU/s]

    // the three phases, their signs along the axis
    T acceleration{T{0}};  ///< Of the first ramp [LU/s²], signed
    T peak_velocity{T{0}}; ///< Reached at the end of the first ramp and held through the cruise [LU/s], signed
    T deceleration{T{0}};  ///< Acceleration of the last ramp [LU/s²], signed
    T accel_time{T{0}};    ///< Length of the first ramp [s]
    T cruise_time{T{0}};   ///< Length of the cruise [s], 0 for a move too short to have one
    T decel_time{T{0}};    ///< Length of the last ramp [s]
    T accel_end{T{0}};     ///< Position at the end of the first ramp [LU]

    T            duration{T{0}};                      ///< Length of the move [s]
    bool         success{false};                      ///< status == DesignStatus::ok
    DesignStatus status{DesignStatus::not_converged}; ///< ok, or why the design failed

    /** @brief Returns true when the design succeeded. */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /**
     * @brief Returns the state at time t, held at the first or the last state outside [0, duration].
     *
     * The acceleration is the running phase's, at t = 0 the first one's, and 0 outside the move.
     * A failed design holds its start state.
     */
    [[nodiscard]] constexpr TrajectoryState<T> eval(T t) const {
        TrajectoryState<T> s{};
        if (t <= T{0} || !success) { // initial condition (and t == 0)
            s.position = start_position;
            s.velocity = start_velocity;
            const T first = (accel_time > T{0}) ? acceleration : ((cruise_time > T{0} || !(decel_time > T{0})) ? T{0} : deceleration); // the phase that starts at 0
            s.acceleration = (t < T{0} || !success) ? T{0} : first;
        } else if (t < accel_time) { // accelerating
            s.position = start_position + (start_velocity * t) + (static_cast<T>(0.5) * acceleration * t * t);
            s.velocity = start_velocity + (acceleration * t);
            s.acceleration = acceleration;
        } else if (t < accel_time + cruise_time) { // cruising
            s.position = accel_end + (peak_velocity * (t - accel_time));
            s.velocity = peak_velocity;
            s.acceleration = T{0};
        } else if (t < duration) {     // decelerating (measured back from the end)
            const T td = t - duration; // ∈ [−decel_time, 0)
            s.position = end_position + (end_velocity * td) + (static_cast<T>(0.5) * deceleration * td * td);
            s.velocity = end_velocity + (deceleration * td);
            s.acceleration = deceleration;
        } else { // final condition
            s.position = end_position;
            s.velocity = end_velocity;
            s.acceleration = T{0};
        }
        return s;
    }

    /** @brief Converts the profile to another scalar type, to plan in double and run in float. */
    template<typename U>
    [[nodiscard]] constexpr TrapezoidalResult<damp::remove_const_t<U>> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {

/** @brief One candidate three-phase plan (accel ramp, cruise, decel ramp). */
template<typename T>
struct TrapCandidate {
    T    Ar{0};
    T    Vr{0};
    T    Dr{0};
    T    Ta{0};
    T    Tv{0};
    T    Td{0};
    bool ok{false};

    [[nodiscard]] constexpr T duration() const { return Ta + Tv + Td; }
};

/**
 * @brief Long move: cruise at Vr = s·Vmax, s ∈ {+1, −1}.
 *
 * Each ramp points toward its end speed, so Ta, Td ≥ 0 by construction; the plan
 * is feasible when the ramps leave a non-negative cruise time, to the rounding of the
 * times that form it.
 */
template<typename T>
constexpr TrapCandidate<T> plan_cruise(int s, T dX, T Vi, T Vf, T Vmax, T Amax, T Dmax) {
    const T Vr = static_cast<T>(s) * Vmax;
    const T Ar = (Vr >= Vi) ? Amax : -Amax;
    const T Ta = (Vr - Vi) / Ar;
    const T Dr = (Vf >= Vr) ? Dmax : -Dmax;
    const T Td = (Vf - Vr) / Dr;

    const T dX_ramps = (static_cast<T>(0.5) * (Vi + Vr) * Ta) + (static_cast<T>(0.5) * (Vr + Vf) * Td);
    const T Tv = (dX - dX_ramps) / Vr;
    const T t_tol = T{16} * damp::eps<T>() * (Ta + Td + (damp::abs(dX) / Vmax));
    if (!damp::isfinite(Tv) || !(Tv >= -t_tol)) {
        return {};
    }
    return {Ar, Vr, Dr, Ta, damp::max(Tv, T{0}), Td, true};
}

/**
 * @brief Short move: no cruise, the fastest ramp pair (Ar, Dr) ∈ {±Amax} × {±Dmax}.
 *
 * For each pair the ramps cover (Vp² − Vi²)/(2Ar) + (Vf² − Vp²)/(2Dr) = dX, which
 * fixes Vp²; a root ±Vp is kept when Ta = (Vp − Vi)/Ar ≥ 0, Td = (Vf − Vp)/Dr ≥ 0 and
 * |Vp| ≤ Vmax, each to the rounding of the Vp² it came from.
 */
template<typename T>
constexpr TrapCandidate<T> plan_peak(T dX, T Vi, T Vf, T Vmax, T Amax, T Dmax) {
    TrapCandidate<T> best{};
    // Rounding floor of Vp², from the terms that form it (all velocity²).
    const T v2_tol = T{16} * damp::eps<T>() * ((Vi * Vi) + (Vf * Vf) + (damp::abs(dX) * (Amax + Dmax)));
    for (int pair = 0; pair < 4; ++pair) {
        const T Ar = ((pair & 1) == 0) ? Amax : -Amax;
        const T Dr = ((pair & 2) == 0) ? Dmax : -Dmax;
        const T k = (T{1} / (T{2} * Ar)) - (T{1} / (T{2} * Dr));
        if (!(damp::abs(k) > T{0})) {
            continue; // equal ramps: the displacement does not depend on Vp
        }
        const T Vp2 = (dX + ((Vi * Vi) / (T{2} * Ar)) - ((Vf * Vf) / (T{2} * Dr))) / k;
        if (!damp::isfinite(Vp2) || !(Vp2 >= -v2_tol)) {
            continue;
        }
        const T mag = damp::sqrt(damp::max(Vp2, T{0}));
        // An error δ in Vp² moves Vp by δ/(2·Vp), and by √δ at most.
        const T v_tol = (mag * mag > v2_tol) ? (v2_tol / mag) : damp::sqrt(v2_tol);
        for (int root = 0; root < 2; ++root) {
            const T Vp = (root == 0) ? mag : -mag;
            const T Ta = (Vp - Vi) / Ar;
            const T Td = (Vf - Vp) / Dr;
            if (!damp::isfinite(Ta) || !damp::isfinite(Td) || Ta * Amax < -v_tol || Td * Dmax < -v_tol || mag > Vmax + v_tol) {
                continue;
            }
            best = faster(best, TrapCandidate<T>{Ar, Vp, Dr, damp::max(Ta, T{0}), T{0}, damp::max(Td, T{0}), true});
        }
    }
    return best;
}

} // namespace detail

/**
 * @brief Designs the move between two states, each a position and a velocity.
 *
 * Plans a trapezoidal move, which speeds up, cruises, and slows down at the limits, to arrive in the least time.
 * Its acceleration steps, so where that excites the machine use design::scurve.
 *
 * @code
 * constexpr trajectory::TrajectoryLimits kLimits{.max_velocity = 0.5, .max_acceleration = 2.0, .max_deceleration = 2.0};
 * constexpr auto kMove = design::trapezoidal(0.0, 0.2, kLimits); // rest to rest
 *
 * static constinit trajectory::Trajectory move{kMove.as<float>()};
 * const auto ref = move.step(dt); // each tick
 * @endcode
 *
 * An end that moves gives its velocity: `design::trapezoidal({.position = 0.2, .velocity = 1.0}, {.position = 0.5}, kLimits)`.
 * The start may be faster than `max_velocity`, and the move then brakes to it first, or it may move away from the target.
 *
 * @tparam T      Scalar type
 * @param start   Start position and velocity, at rest where the velocity is left out
 * @param end     Target position and velocity, |velocity| ≤ max_velocity
 * @param limits  The axis's limits: max_velocity, max_acceleration, and max_deceleration
 * @return The planned move, a @ref TrapezoidalResult for a Trajectory to play.
 *
 * @par Errors
 * - `invalid_parameter`: limits that are not valid(), an input that is not finite, a target velocity past
 *   max_velocity, or an acceleration or a jerk at an end, which this move has no condition for.
 * - `not_converged`: no plan passes the check that its phases join.
 *
 * @par Algorithm
 * The move either cruises at ±max_velocity, or is too short to reach it and peaks below. Each candidate is solved
 * in closed form, and the fastest one that is consistent is taken.
 *
 * @see "Trajectory Planning for Automatic Machines and Robots" (Biagiotti & Melchiorri, 2008), §3
 */
template<typename T = double>
[[nodiscard]] constexpr TrapezoidalResult<T> trapezoidal(
    const trajectory::TrajectoryBoundary<T>& start,
    const trajectory::TrajectoryBoundary<T>& end,
    const trajectory::TrajectoryLimits<T>&   limits
) {
    const T              Xi = start.position;
    const T              Vi = start.velocity;
    const T              Xf = end.position;
    const T              Vf = end.velocity;
    TrapezoidalResult<T> p{};
    p.start_position = Xi;
    p.start_velocity = Vi;
    p.end_position = Xf;
    p.end_velocity = Vf;

    const T Vmax = limits.max_velocity;
    const T Amax = limits.max_acceleration;
    const T Dmax = limits.max_deceleration;
    if (!limits.valid() || !detail::holds_boundary<2>(start) || !detail::holds_boundary<2>(end) || !(damp::abs(Vf) <= Vmax)) {
        detail::set_status(p, DesignStatus::invalid_parameter);
        return p;
    }

    const T dX = Xf - Xi;
    if (!damp::isfinite(dX)) {
        detail::set_status(p, DesignStatus::invalid_parameter);
        return p;
    }

    // Trivial: already at the target state with nothing to do.
    if (!(damp::abs(dX) > T{0}) && !(damp::abs(Vi - Vf) > T{0})) {
        p.accel_end = Xi;
        detail::set_status(p, DesignStatus::ok);
        return p;
    }

    // Cruise at ±Vmax, or a peak short of it; the fastest consistent plan wins.
    const auto best = detail::faster(
        detail::faster(detail::plan_cruise<T>(+1, dX, Vi, Vf, Vmax, Amax, Dmax), detail::plan_cruise<T>(-1, dX, Vi, Vf, Vmax, Amax, Dmax)),
        detail::plan_peak<T>(dX, Vi, Vf, Vmax, Amax, Dmax)
    );
    if (!best.ok) {
        detail::set_status(p, DesignStatus::not_converged);
        return p;
    }

    // Certify: the end of the cruise (measured from the start) meets the start of the
    // decel ramp (measured back from the end, as eval does). The second term is the clamp
    // of a phase time: the rounding of a speed, over the ramp that makes it.
    const T duration = best.duration();
    const T x_cruise_end = Xi + (Vi * best.Ta) + (static_cast<T>(0.5) * best.Ar * best.Ta * best.Ta) + (best.Vr * best.Tv);
    const T x_decel_start = Xf - (Vf * best.Td) + (static_cast<T>(0.5) * best.Dr * best.Td * best.Td);
    const T speed = damp::abs(Vi) + damp::abs(best.Vr) + damp::abs(Vf);
    const T gap_tol = (damp::sqrt(damp::eps<T>()) * (damp::abs(Xi) + damp::abs(Xf) + (speed * duration))) + (T{64} * damp::eps<T>() * speed * speed / damp::min(Amax, Dmax));
    if (!damp::isfinite(duration) || !damp::isfinite(x_cruise_end) || !damp::isfinite(x_decel_start)
        || !(damp::abs(x_cruise_end - x_decel_start) <= gap_tol)) {
        detail::set_status(p, DesignStatus::not_converged);
        return p;
    }

    p.acceleration = best.Ar;
    p.peak_velocity = best.Vr;
    p.deceleration = best.Dr;
    p.accel_time = best.Ta;
    p.cruise_time = best.Tv;
    p.decel_time = best.Td;
    p.duration = duration;
    p.accel_end = Xi + (Vi * best.Ta) + (static_cast<T>(0.5) * best.Ar * best.Ta * best.Ta);
    detail::set_status(p, DesignStatus::ok);
    return p;
}

/**
 * @brief Designs the move from rest at one position to rest at another.
 * @param from    Start position
 * @param to      Target position
 * @param limits  The axis's limits: max_velocity, max_acceleration, and max_deceleration
 */
template<typename T = double>
[[nodiscard]] constexpr TrapezoidalResult<T> trapezoidal(T from, T to, const trajectory::TrajectoryLimits<T>& limits) {
    return trapezoidal<T>({.position = from}, {.position = to}, limits);
}

} // namespace damp::design
