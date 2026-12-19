// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file damp/estimation/ins_mechanization.hpp
 * @brief Integrates IMU samples into an orientation, a velocity, and a position (strapdown mechanization), in NED or ENU
 *
 * Mechanization is the open-loop integration that turns a stream of IMU readings into a navigation
 * state, without a filter or an aiding reading. "Strapdown" means the sensors are fixed to the vehicle,
 * and the rotation is done in software. Without aiding it is dead reckoning: the IMU's biases and noise
 * make the position drift without bound. `InsNavigator` (`damp/estimation/ins_eskf.hpp`) runs the same
 * integration and corrects it with GNSS positions, velocities, headings, or poses. Use these functions to
 * dead-reckon between fixes, or to simulate the readings of an IMU in a test or a SIL.
 *
 * @par Example
 * @code
 * InsState<double> x{};                 // at the origin, at rest, and level, in NED
 * const ImuSample<double> imu{
 *     .gyro = Vec3<double>{0.0, 0.0, 0.0},
 *     .accel = specific_force_at_rest(x.q, NavFrame::NED), // (0, 0, −g): the reading points up
 * };
 * x = mechanize_step(x, imu, 0.01, NavFrame::NED); // still at rest, 10 ms later
 * @endcode
 *
 * @par Each step
 * - It integrates the gyroscope's rates into the orientation.
 * - It turns the accelerometer's reading, the specific force, into the navigation frame.
 * - It adds gravity, which gives the acceleration.
 * - It integrates the acceleration once into the velocity, and twice into the position.
 *
 * @par Frames
 * The navigation frame is a local level frame, NED or ENU (`NavFrame`, and the table in
 * `damp/estimation/navigation.hpp`), on a flat Earth: the Earth's rate, the transport rate, and the
 * ellipsoid are not modeled. The orientation `q` is body to navigation frame: `q.rotate(v_body)` is in
 * the navigation frame. The samples are in the body frame, in rad/s and m/s². The accelerometer reads
 * the reaction to gravity, so at rest @f$a_b = -R(q)^\top g_n@f$, which `specific_force_at_rest` gives:
 * (0, 0, −g) level in NED, and (0, 0, +g) level in ENU.
 *
 * @see "Quaternion kinematics for the error-state Kalman filter" (Solà, 2017), §5.4
 * @see "Principles of GNSS, Inertial, and Multisensor Integrated Navigation Systems" (Groves, 2013)
 */

#include "damp/backend.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/navigation.hpp" // IWYU pragma: export
#include "damp/math/geometry.hpp"
#include "damp/matrix/colvec.hpp"

namespace damp {

/**
 * @brief Holds one IMU sample in the body frame.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct ImuSample {
    Vec3<T> gyro{};  ///< Angular rate in the body frame [rad/s]
    Vec3<T> accel{}; ///< Specific force in the body frame [m/s²], the accelerometer's output: it reads the reaction to gravity at rest
};

/**
 * @brief Holds a strapdown navigation state: orientation, velocity, position, and the IMU's biases.
 *
 * `q` is the orientation body to navigation frame: `q.rotate(v_body)` is in the navigation frame. `v` and
 * `p` are in the navigation frame of the mechanization or the navigator that moves them.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct InsState {
    Quaternion<T> q{Quaternion<T>::identity()}; ///< Orientation, body to navigation frame
    Vec3<T>       v{};                          ///< Velocity in the navigation frame [m/s]
    Vec3<T>       p{};                          ///< Position in the navigation frame [m]
    Vec3<T>       b_g{};                        ///< Gyroscope bias in the body frame [rad/s]
    Vec3<T>       b_a{};                        ///< Accelerometer bias in the body frame [m/s²]
};

/**
 * @brief Integrates one IMU sample, its biases already taken off, into a navigation state.
 *
 * It moves `q`, `v`, and `p` open loop, with no aiding reading, and keeps the biases. The step is
 *
 * @f[
 *   \omega = \omega_m - b_g,\quad
 *   a_b = a_m - b_a,\quad
 *   a_n = R(q)\,a_b + g_n,\quad
 *   v^+ = v + a_n\,\Delta t,\quad
 *   p^+ = p + v\,\Delta t + \tfrac12 a_n (\Delta t)^2,\quad
 *   q^+ = q \otimes \Delta q(\omega\,\Delta t)
 * @f]
 * with the first-order, renormalized @f$\Delta q = (1, \tfrac12\omega\Delta t)@f$
 * (`Quaternion::integrate_body_rates`), and @f$a_n@f$ from the orientation at the start of the step.
 *
 * @param x     The state at the start of the step.
 * @param omega Angular rate in the body frame, less the gyroscope's bias [rad/s].
 * @param a_b   Specific force in the body frame, less the accelerometer's bias [m/s²].
 * @param dt    Length of the step [s]. A negative `dt`, or an `omega`, `a_b`, or `dt` that is not finite, returns `x`.
 * @param frame Navigation frame, NED or ENU: the direction of gravity, and the frame of `v` and `p`.
 * @param g     Magnitude of gravity [m/s²] (default: `kStandardGravity`).
 * @return The state at the end of the step.
 */
template<typename T = double>
[[nodiscard]] constexpr InsState<T> mechanize_step_from_corrected(
    const InsState<T>& x,
    const Vec3<T>&     omega,
    const Vec3<T>&     a_b,
    T                  dt,
    NavFrame           frame,
    T                  g = kStandardGravity<T>
) {
    if (!detail::period_usable(dt) || !detail::entries_finite(omega) || !detail::entries_finite(a_b)) {
        return x;
    }
    const Vec3<T> a_n = x.q.rotate(a_b) + gravity_nav(frame, g);
    return InsState<T>{
        .q = x.q.integrate_body_rates(omega, dt),
        .v = x.v + (a_n * dt),
        .p = (x.p + (x.v * dt)) + (a_n * (static_cast<T>(0.5) * (dt * dt))),
        .b_g = x.b_g,
        .b_a = x.b_a,
    };
}

/**
 * @brief Integrates one IMU sample, as read, into a navigation state, less the state's biases.
 *
 * It is `mechanize_step_from_corrected` with @f$\omega = \omega_m - b_g@f$ and @f$a_b = a_m - b_a@f$.
 *
 * @param x     The state at the start of the step, whose biases are taken off the sample.
 * @param imu   The sample in the body frame, as read: the angular rate [rad/s] and the specific force [m/s²].
 * @param dt    Length of the step [s]. A negative `dt`, or a sample or a `dt` that is not finite, returns `x`.
 * @param frame Navigation frame, NED or ENU.
 * @param g     Magnitude of gravity [m/s²] (default: `kStandardGravity`).
 * @return The state at the end of the step.
 */
template<typename T = double>
[[nodiscard]] constexpr InsState<T> mechanize_step(
    const InsState<T>&  x,
    const ImuSample<T>& imu,
    T                   dt,
    NavFrame            frame,
    T                   g = kStandardGravity<T>
) {
    return mechanize_step_from_corrected(x, imu.gyro - x.b_g, imu.accel - x.b_a, dt, frame, g);
}

/**
 * @brief Returns the specific force that an accelerometer at rest reads in an orientation.
 *
 * At rest @f$a_n = 0@f$, so @f$a_b = -R(q)^\top g_n@f$: the reading opposes gravity. Use it to simulate
 * an IMU's readings in a test or a SIL.
 *
 * @param q     Orientation, body to navigation frame.
 * @param frame Navigation frame, NED or ENU.
 * @param g     Magnitude of gravity [m/s²] (default: `kStandardGravity`).
 * @return The specific force in the body frame [m/s²].
 */
template<typename T = double>
constexpr Vec3<T> specific_force_at_rest(
    const Quaternion<T>& q,
    NavFrame             frame,
    T                    g = kStandardGravity<T>
) {
    // a_b such that q.rotate(a_b) + g_n = 0  ⇒  a_b = q.conjugate().rotate(-g_n)
    const Vec3<T> g_n = gravity_nav(frame, g);
    return q.conjugate().rotate(Vec3<T>{-g_n[0], -g_n[1], -g_n[2]});
}

} // namespace damp
