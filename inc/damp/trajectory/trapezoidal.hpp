// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file trapezoidal.hpp
 * @brief Designs a trapezoidal velocity profile: the least-time move under velocity and acceleration limits.
 *
 * Plans the classic three-segment motion — accelerate / cruise / decelerate — from
 * (Xi, Vi) to (Xf, Vf) under asymmetric limits Amax/Dmax/Vmax. Acceleration is
 * piecewise-constant so jerk is unbounded; the commanded reference is C¹ (velocity
 * continuous). For jerk-limited (C²) motion use @ref scurve.hpp instead.
 *
 * Usage pattern (shared by all profile families):
 * @code
 * #include "damp/trajectory/trapezoidal.hpp"
 * using namespace damp;
 * using namespace damp::trajectory;
 *
 * constexpr TrajectoryLimits<double> lim{.max_velocity = 1.0, .max_acceleration = 2.0, .max_deceleration = 2.0};
 * constexpr auto prof = design::trapezoidal(0.0, 1.0, lim);  // rest-to-rest
 * static_assert(prof.success);
 *
 * Trajectory traj{prof};
 * while (!traj.done()) {
 *     auto [pos, vel, acc, jerk] = traj.step(dt);
 * }
 * @endcode
 *
 * @see L. Biagiotti & C. Melchiorri, "Trajectory Planning for Automatic Machines
 *      and Robots," Springer, 2008, §3.
 * @see R. Béarée, "FIR filter-based online jerk-constrained trajectory generation"
 *      (the asymmetric structure used here).
 * @see scurve.hpp for the jerk-limited (C²) generalization.
 */

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix_traits.hpp" // eps
#include "damp/trajectory/detail/profile_rules.hpp"
#include "damp/trajectory/profile_trajectory.hpp" // IWYU pragma: export
#include "damp/trajectory/trajectory_types.hpp"   // IWYU pragma: export

namespace damp::design {

/**
 * @brief Planned trapezoidal profile: the segment durations, reached values, and
 *        boundary state needed to evaluate the trajectory at any time.
 *
 * Time origin t = 0 is the start of the accel phase. Phase boundaries are at
 * `Ta`, `Ta + Tv`, and `duration = Ta + Tv + Td`.
 *
 * @par Example
 * Profiled PID: a Trajectory plays the profile, and each tick the commanded position
 * is the setpoint of a PIDController.
 * @code
 * #include "damp/controllers/pid.hpp"
 * #include "damp/trajectory/trapezoidal.hpp"
 * using namespace damp;
 * using namespace damp::trajectory;
 *
 * constexpr double kTs = 1e-3; // 1 kHz position loop [s]
 * constexpr TrajectoryLimits<double> lim{.max_velocity = 0.5, .max_acceleration = 2.0, .max_deceleration = 2.0};
 * constexpr auto prof = design::trapezoidal(0.0, 0.2, lim); // rest to rest, 0 → 0.2 m
 * constexpr auto gains = design::pid(design::Parallel{.Kp = 400.0, .Ki = 2000.0, .Kd = 40.0}, kTs, design::DerivativeFilter{.Tf = 2e-3});
 *
 * static constinit Trajectory traj{prof.as<float>()}; // a failed design does not compile
 * static constinit PIDController ctrl{gains.as<float>()};
 *
 * float position_tick(float y) { // y: measured position [m]
 *     const TrajectoryState<float> ref = traj.step(static_cast<float>(kTs));
 *     return ctrl.step(ref.position, y);
 * }
 * @endcode
 *
 * PIDController::control takes no feedforward argument. Feedforward terms built from
 * `ref.velocity` or `ref.acceleration` are added to its output; when a downstream stage
 * clamps that sum, pass the feedforward to PIDController::back_calculate(u_sat, u_ff).
 * To re-target mid-move, plan from the commanded state,
 * `design::trapezoidal({.position = ref.position, .velocity = ref.velocity}, {.position = goal}, limits)`, and hand the
 * result to Trajectory::set_profile.
 *
 * @note Compare with WPILib's ProfiledPIDController, which holds a trapezoidal profile
 *       and a PID controller in one class.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct [[nodiscard]] TrapezoidalResult {

    T Xi{T{0}}; ///< Start position
    T Vi{T{0}}; ///< Start velocity

    T Xf{T{0}}; ///< Target position
    T Vf{T{0}}; ///< Target velocity

    T Ar{T{0}}; ///< Reached acceleration (signed) of accel phase
    T Vr{T{0}}; ///< Reached (cruise / peak) velocity (signed)
    T Dr{T{0}}; ///< Reached acceleration (signed) of decel phase

    T Ta{T{0}};       ///< Accel-phase duration [s]
    T Tv{T{0}};       ///< Cruise-phase duration [s]
    T Td{T{0}};       ///< Decel-phase duration [s]
    T duration{T{0}}; ///< Total duration Ta + Tv + Td [s]

    T yAccel{T{0}}; ///< Position at the end of the accel phase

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
            s.position = Xi;
            s.velocity = Vi;
            const T first = (Ta > T{0}) ? Ar : ((Tv > T{0} || !(Td > T{0})) ? T{0} : Dr); // the phase that starts at 0
            s.acceleration = (t < T{0} || !success) ? T{0} : first;
        } else if (t < Ta) { // accelerating
            s.position = Xi + (Vi * t) + (static_cast<T>(0.5) * Ar * t * t);
            s.velocity = Vi + (Ar * t);
            s.acceleration = Ar;
        } else if (t < Ta + Tv) { // cruising
            s.position = yAccel + (Vr * (t - Ta));
            s.velocity = Vr;
            s.acceleration = T{0};
        } else if (t < duration) {     // decelerating (measured back from the end)
            const T td = t - duration; // ∈ [−Td, 0)
            s.position = Xf + (Vf * td) + (static_cast<T>(0.5) * Dr * td * td);
            s.velocity = Vf + (Dr * td);
            s.acceleration = Dr;
        } else { // final condition
            s.position = Xf;
            s.velocity = Vf;
            s.acceleration = T{0};
        }
        return s;
    }

    /** @brief Returns the cruise or peak velocity the move reaches, signed. */
    [[nodiscard]] constexpr T peak_velocity() const { return Vr; }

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
 * @brief Designs the least-time move between two states under velocity and acceleration limits.
 *
 * Plans a trapezoidal move, which speeds up, cruises, and slows down at the limits, to arrive in the least time.
 * Its acceleration steps, so where that excites the machine use design::scurve.
 *
 * `design::trapezoidal({.position = 0.2, .velocity = 1.0}, {.position = 0.5}, limits)`: a
 * position and a velocity at each end, at rest where the velocity is left out. The planner
 * accepts any start velocity, including one past max_velocity (it brakes down to the cruise speed
 * first) and one away from the target.
 *
 * @tparam T      Scalar type
 * @param start   Start position and velocity
 * @param end     Target position and velocity, |velocity| ≤ max_velocity
 * @param limits  The axis's limits: max_velocity, max_acceleration, and max_deceleration
 * @return The planned move, a @ref TrapezoidalResult for a Trajectory to play.
 *
 * @par Errors
 * - `invalid_parameter`: limits that are not valid(), an input that is not finite, a target velocity past
 *   max_velocity, or an acceleration or a jerk at an end, which this profile has no condition for.
 * - `not_converged`: no plan passes the check that its phases join.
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
    p.Xi = Xi;
    p.Vi = Vi;
    p.Xf = Xf;
    p.Vf = Vf;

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
        p.yAccel = Xi;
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

    p.Ar = best.Ar;
    p.Vr = best.Vr;
    p.Dr = best.Dr;
    p.Ta = best.Ta;
    p.Tv = best.Tv;
    p.Td = best.Td;
    p.duration = duration;
    p.yAccel = Xi + (Vi * best.Ta) + (static_cast<T>(0.5) * best.Ar * best.Ta * best.Ta);
    detail::set_status(p, DesignStatus::ok);
    return p;
}

/** @brief Designs the least-time move from rest at one position to rest at another. */
template<typename T = double>
[[nodiscard]] constexpr TrapezoidalResult<T> trapezoidal(T from, T to, const trajectory::TrajectoryLimits<T>& limits) {
    return trapezoidal<T>({.position = from}, {.position = to}, limits);
}

} // namespace damp::design
