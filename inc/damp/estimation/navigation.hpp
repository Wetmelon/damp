// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file damp/estimation/navigation.hpp
 * @brief Names the navigation frames, NED and ENU, and gives gravity, a heading, an initial orientation, and local coordinates of a GNSS position in them
 *
 * Every attitude filter and the inertial navigator estimate an orientation body to a local level
 * frame, NED by default, as MATLAB®'s sensor fusion filters do:
 *
 * | NavFrame | Axes (x, y, z) | Gravity @f$ g_n @f$ | An accelerometer at rest and level reads |
 * | --- | --- | --- | --- |
 * | NED (default) | North, East, Down | @f$ (0, 0, +g) @f$ | @f$ (0, 0, -g) @f$, body axes forward, right, and down |
 * | ENU | East, North, Up | @f$ (0, 0, -g) @f$ | @f$ (0, 0, +g) @f$, body axes forward, left, and up |
 *
 * The orientation `q` is body to navigation frame: `q.rotate(v_body)` is in the navigation frame.
 * The accelerometer reads specific force, the reaction to gravity, so up at rest.
 *
 * - `heading(q, frame)` is the compass heading of a body axis, from north toward east, in either
 *   frame.
 * - `align_orientation(accel, mag, frame)` is the orientation of one accelerometer and one
 *   magnetometer reading (TRIAD, MATLAB®'s `ecompass`), to start a filter from with its
 *   `set_orientation`.
 * - `ned_from_geodetic(p, origin)` and `enu_from_geodetic(p, origin)` place a GNSS position,
 *   latitude, longitude, and height on the WGS-84 ellipsoid, in the local frame about an origin
 *   (MATLAB®'s `lla2ned` and `lla2enu`), for `InsNavigator::update_position`.
 *
 * @par Example
 * @code
 * // filt: an attitude filter in NED, such as a MahonyFilter; nav: an InsNavigator in NED
 * // at start-up, with the vehicle at rest, from one reading of accel [m/s²] and mag [µT]:
 * const auto q0 = align_orientation(accel, mag);
 * const bool started = q0 && filt.set_orientation(*q0); // nothing for a reading of 0 or at a magnetic pole
 * const float psi = heading(filt.orientation()); // [rad], from magnetic north toward east
 *
 * // each GNSS fix, a Geodetic, about an origin such as the first fix:
 * nav.update_position(ned_from_geodetic(fix, origin).as<float>()); // [m], (north, east, down)
 * @endcode
 *
 * @see "Principles of GNSS, Inertial, and Multisensor Integrated Navigation Systems" (Groves, 2013), §2.3–2.4
 */

#include "damp/backend.hpp"
#include "damp/math/geometry.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/colvec.hpp"

namespace damp {

/**
 * @brief Selects the local level navigation frame: NED, the default, or ENU.
 *
 * It sets the direction of gravity, which axis is north, and so the heading.
 */
enum class NavFrame : uint8_t {
    NED, ///< North, east, down: gravity is (0, 0, +g)
    ENU, ///< East, north, up: gravity is (0, 0, −g)
};

/** @brief Standard gravity magnitude [m/s²] (CGPM conventional value). */
template<typename T = double>
inline constexpr T kStandardGravity = static_cast<T>(9.80665);

/**
 * @brief Returns the gravity vector in the navigation frame [m/s²].
 *
 * @param frame NED or ENU.
 * @param g     Magnitude of gravity [m/s²] (default: kStandardGravity).
 * @return (0, 0, +g) in NED, (0, 0, −g) in ENU.
 */
template<typename T = double>
constexpr Vec3<T> gravity_nav(NavFrame frame, T g = kStandardGravity<T>) {
    if (frame == NavFrame::NED) {
        return Vec3<T>{T{0}, T{0}, g};
    }
    return Vec3<T>{T{0}, T{0}, -g};
}

/**
 * @brief Converts an ENU vector to NED.
 *
 * ENU @f$ (E,N,U) @f$ → NED @f$ (N,E,D) = (N,E,-U) @f$.
 */
template<typename T = double>
constexpr Vec3<T> ned_from_enu(const Vec3<T>& enu) {
    return Vec3<T>{enu[1], enu[0], -enu[2]};
}

/**
 * @brief Converts a NED vector to ENU.
 *
 * NED @f$ (N,E,D) @f$ → ENU @f$ (E,N,U) = (E,N,-D) @f$.
 */
template<typename T = double>
constexpr Vec3<T> enu_from_ned(const Vec3<T>& ned) {
    return Vec3<T>{ned[1], ned[0], -ned[2]};
}

namespace detail {

/** @brief The unit vector up in @p frame: (0, 0, −1) in NED, (0, 0, +1) in ENU. */
template<typename T>
[[nodiscard]] constexpr Vec3<T> nav_up(NavFrame frame) {
    return Vec3<T>{T{0}, T{0}, (frame == NavFrame::NED) ? T{-1} : T{1}};
}

/**
 * @brief A field @p h in the navigation frame with its horizontal part turned north: (|h_h|, 0, h_z) in
 *        NED, (0, |h_h|, h_z) in ENU. A magnetometer's reference, so that the field's declination has no
 *        effect on the heading.
 */
template<typename T>
[[nodiscard]] constexpr Vec3<T> north_reference(const Vec3<T>& h, NavFrame frame) {
    const T    horizontal = damp::hypot(h[0], h[1]);
    const bool ned = (frame == NavFrame::NED);
    return Vec3<T>{ned ? horizontal : T{0}, ned ? T{0} : horizontal, h[2]};
}

/**
 * @brief The heading of a navigation-frame direction @p f, from north toward east: atan2(E, N), with
 *        (N, E) = (f_x, f_y) in NED and (f_y, f_x) in ENU
 */
template<typename T>
[[nodiscard]] constexpr T heading_from_forward_nav(const Vec3<T>& f, NavFrame frame) {
    if (frame == NavFrame::NED) {
        return damp::atan2(f[1], f[0]); // E, N
    }
    return damp::atan2(f[0], f[1]); // E, N with (E,N,U)
}

} // namespace detail

/**
 * @brief Returns the heading of a body axis [rad], from north toward east, in an orientation.
 *
 * The heading is the angle of the axis's horizontal part from north, positive toward east, in
 * [−π, π]: 0 north and π/2 east, in either frame. With the axis +x, it is the yaw of the ZYX Euler
 * angles in NED, and the heading `InsNavigator::heading()` and `update_heading` use.
 *
 * @code
 * const float psi = heading(filt.orientation());                    // NED, the body's +x
 * const float psi_enu = heading(q_enu, NavFrame::ENU);              // ENU, the body's +x
 * const float psi_mast = heading(q, NavFrame::NED, Vec3<float>{0.0F, 1.0F, 0.0F}); // the body's +y
 * @endcode
 *
 * @param q         Orientation, body to navigation frame, as every attitude filter and InsState give it.
 * @param frame     Navigation frame of @p q (default: NED).
 * @param body_axis Direction in the body frame, of any length (default: +x, forward).
 * @return The heading [rad]. An axis within rounding of vertical has none, and gives any angle.
 */
template<typename T>
[[nodiscard]] constexpr T heading(const Quaternion<T>& q, NavFrame frame = NavFrame::NED, const Vec3<T>& body_axis = Vec3<T>{T{1}, T{0}, T{0}}) {
    return detail::heading_from_forward_nav(q.rotate(body_axis), frame);
}

/**
 * @brief Returns the orientation of one accelerometer and one magnetometer reading, to start an
 *        attitude filter from (TRIAD).
 *
 * The accelerometer gives up, exactly, and the magnetometer's horizontal part gives north, so the
 * magnetic field's dip has no effect. The vehicle must be at rest or moving at a constant velocity:
 * an acceleration tilts the result. North is magnetic north: add the local declination to the
 * heading for true north.
 *
 * Use it to start a filter at the right orientation, in place of the identity, where turning there at
 * the filter's own rate would take seconds:
 *
 * @code
 * const auto q0 = align_orientation(accel, mag); // NED
 * const bool started = q0 && filt.set_orientation(*q0); // false for a reading of 0 or at a magnetic pole
 * @endcode
 *
 * Averaging a few readings at rest before the call takes out most of their noise.
 *
 * @param accel Specific force in the body frame, the accelerometer's output, in any unit: only its direction is used.
 * @param mag   Magnetic field in the body frame, in any unit: only its direction is used.
 * @param frame Navigation frame of the result (default: NED).
 * @return The orientation, body to navigation frame. Nothing when a reading is 0 or not finite, or
 *         when the field is vertical within √ε rad (at a magnetic pole), which leaves north undefined.
 *
 * @par Algorithm
 * With @f$u = a/\lVert a\rVert@f$ up and @f$m@f$ the field, in the body frame, east is
 * @f$e = m \times u@f$ and north @f$n = u \times e@f$, each normalized. The rows of the rotation body to
 * navigation frame are the navigation frame's axes in the body frame: @f$(n, e, -u)@f$ in NED and
 * @f$(e, n, u)@f$ in ENU.
 *
 * @note Compare with MATLAB®'s ecompass, which gives the same orientation, as a rotation of points from
 *       the body to the navigation frame, in NED by default.
 *
 * @see "A passive system for determining the attitude of a satellite" (Black, 1964), AIAA Journal 2(7)
 */
template<typename T>
[[nodiscard]] constexpr damp::optional<Quaternion<T>> align_orientation(const Vec3<T>& accel, const Vec3<T>& mag, NavFrame frame = NavFrame::NED) {
    const T a_norm = accel.norm();
    const T m_norm = mag.norm();
    if (!damp::finite_positive(a_norm) || !damp::finite_positive(m_norm)) {
        return damp::nullopt;
    }
    const Vec3<T> up = accel / a_norm;
    const Vec3<T> east_unscaled = (mag / m_norm).cross(up);
    const T       sin_dip_complement = east_unscaled.norm(); // sine of the angle between the field and the vertical
    if (!damp::finite_positive(sin_dip_complement - damp::sqrt(eps<T>()))) {
        return damp::nullopt;
    }
    const Vec3<T> east = east_unscaled / sin_dip_complement;
    const Vec3<T> north = up.cross(east);
    const bool    ned = (frame == NavFrame::NED);
    const Vec3<T> row0 = ned ? north : east;
    const Vec3<T> row1 = ned ? east : north;
    const Vec3<T> row2 = ned ? Vec3<T>(-up) : up;
    DCM<T>        R{};
    for (size_t j = 0; j < 3; ++j) {
        R(0, j) = row0[j];
        R(1, j) = row1[j];
        R(2, j) = row2[j];
    }
    return Quaternion<T>::from_dcm(R);
}

/**
 * @brief Holds a position on the WGS-84 ellipsoid, as a GNSS receiver gives it: latitude, longitude, and height.
 *
 * The angles are in radians, as every angle in Damp: a receiver's degrees are times π/180. The fields
 * are double, since a float holds an Earth-centered coordinate to about half a meter only.
 */
struct Geodetic {
    double latitude{};  ///< Geodetic latitude [rad], positive north, in [−π/2, π/2]
    double longitude{}; ///< Longitude [rad], positive east
    double height{};    ///< Height above the WGS-84 ellipsoid [m], as a receiver gives it (not above mean sea level)
};

/** @brief The WGS-84 ellipsoid's semi-major axis [m]. */
inline constexpr double kWgs84SemiMajorAxis = 6378137.0;

/** @brief The WGS-84 ellipsoid's flattening. */
inline constexpr double kWgs84Flattening = 1.0 / 298.257223563;

/**
 * @brief Returns the Earth-centered, Earth-fixed coordinates [m] of a geodetic position on WGS-84.
 *
 * @param p Latitude and longitude [rad], and height above the ellipsoid [m].
 * @return (x, y, z) [m]: x toward latitude 0 and longitude 0, z toward the north pole.
 *
 * @par Algorithm
 * With @f$e^2 = f(2 - f)@f$ and the prime vertical radius @f$N = a / \sqrt{1 - e^2 \sin^2\varphi}@f$,
 * @f[
 *   x = (N + h)\cos\varphi\cos\lambda, \quad y = (N + h)\cos\varphi\sin\lambda, \quad
 *   z = \bigl(N (1 - e^2) + h\bigr)\sin\varphi .
 * @f]
 */
[[nodiscard]] constexpr Vec3<double> ecef_from_geodetic(const Geodetic& p) {
    const double e2 = kWgs84Flattening * (2.0 - kWgs84Flattening);
    const auto [sin_lat, cos_lat] = damp::sincos(p.latitude);
    const auto [sin_lon, cos_lon] = damp::sincos(p.longitude);
    const double N = kWgs84SemiMajorAxis / damp::sqrt(1.0 - (e2 * sin_lat * sin_lat));
    const double r = (N + p.height) * cos_lat;
    return Vec3<double>{r * cos_lon, r * sin_lon, ((N * (1.0 - e2)) + p.height) * sin_lat};
}

/**
 * @brief Returns the position of a geodetic point in NED about an origin [m], for GNSS aiding.
 *
 * The result is exact on the ellipsoid, not a flat-Earth approximation: north, east, and down along
 * the axes of the local level frame at the origin. Take the origin once, a first fix or a surveyed
 * point, and give each fix's result to `InsNavigator::update_position` on a navigator in NED.
 *
 * @code
 * const Geodetic     origin{.latitude = 0.7854, .longitude = -1.2915, .height = 40.0}; // [rad, rad, m]
 * const Vec3<double> p = ned_from_geodetic(fix, origin); // [m]
 * @endcode
 *
 * @param p      The point: latitude and longitude [rad], and height above the ellipsoid [m].
 * @param origin The origin of the local frame, in the same units.
 * @return (north, east, down) [m] from the origin.
 *
 * @par Algorithm
 * The difference of the two Earth-centered positions, @f$d@f$, turned into the frame at the origin's
 * latitude @f$\varphi_0@f$ and longitude @f$\lambda_0@f$:
 * @f[
 *   \begin{bmatrix} n \\ e \\ d \end{bmatrix} =
 *   \begin{bmatrix}
 *     -\sin\varphi_0\cos\lambda_0 & -\sin\varphi_0\sin\lambda_0 & \cos\varphi_0 \\
 *     -\sin\lambda_0 & \cos\lambda_0 & 0 \\
 *     -\cos\varphi_0\cos\lambda_0 & -\cos\varphi_0\sin\lambda_0 & -\sin\varphi_0
 *   \end{bmatrix} d .
 * @f]
 *
 * @note Compare with MATLAB®'s lla2ned with the method "ellipsoid", which takes degrees.
 */
[[nodiscard]] constexpr Vec3<double> ned_from_geodetic(const Geodetic& p, const Geodetic& origin) {
    const Vec3<double> d = ecef_from_geodetic(p) - ecef_from_geodetic(origin);
    const auto [sin_lat, cos_lat] = damp::sincos(origin.latitude);
    const auto [sin_lon, cos_lon] = damp::sincos(origin.longitude);
    const double horizontal = (cos_lon * d[0]) + (sin_lon * d[1]); // along the origin's meridian, in the equatorial plane
    return Vec3<double>{
        (cos_lat * d[2]) - (sin_lat * horizontal),
        (cos_lon * d[1]) - (sin_lon * d[0]),
        -((cos_lat * horizontal) + (sin_lat * d[2])),
    };
}

/**
 * @brief Returns the position of a geodetic point in ENU about an origin [m], for GNSS aiding.
 *
 * It is `ned_from_geodetic` with its axes as ENU names them: east, north, and up.
 *
 * @param p      The point: latitude and longitude [rad], and height above the ellipsoid [m].
 * @param origin The origin of the local frame, in the same units.
 * @return (east, north, up) [m] from the origin.
 *
 * @note Compare with MATLAB®'s lla2enu with the method "ellipsoid", which takes degrees.
 */
[[nodiscard]] constexpr Vec3<double> enu_from_geodetic(const Geodetic& p, const Geodetic& origin) {
    return enu_from_ned(ned_from_geodetic(p, origin));
}

} // namespace damp
