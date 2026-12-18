// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <cmath>

#include "damp/backend.hpp"
#include "damp/estimation/ins_mechanization.hpp"
#include "damp/estimation/navigation.hpp"
#include "damp/math/geometry.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/colvec.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;

namespace {

constexpr double g0 = kStandardGravity<double>;

[[nodiscard]] double max_abs_diff(const Vec3<double>& a, const Vec3<double>& b) {
    double m = 0.0;
    for (size_t i = 0; i < 3; ++i) {
        m = damp::max(m, damp::abs(a[i] - b[i]));
    }
    return m;
}

} // namespace

TEST_SUITE("INS mechanization (#26 PR1)") {

    TEST_CASE("gravity_nav signs for NED and ENU") {
        const auto g_ned = gravity_nav(NavFrame::NED, g0);
        const auto g_enu = gravity_nav(NavFrame::ENU, g0);
        CHECK(g_ned[0] == doctest::Approx(0.0));
        CHECK(g_ned[1] == doctest::Approx(0.0));
        CHECK(g_ned[2] == doctest::Approx(g0));
        CHECK(g_enu[2] == doctest::Approx(-g0));
        // Same physical down direction under the axis map
        CHECK(max_abs_diff(ned_from_enu(g_enu), g_ned) < 1e-15);
        CHECK(max_abs_diff(enu_from_ned(g_ned), g_enu) < 1e-15);
    }

    TEST_CASE("ned_from_enu is an involution with enu_from_ned") {
        const Vec3<double> enu{1.0, 2.0, 3.0};
        const Vec3<double> ned = ned_from_enu(enu);
        CHECK(ned[0] == doctest::Approx(2.0)); // N ← N
        CHECK(ned[1] == doctest::Approx(1.0)); // E ← E
        CHECK(ned[2] == doctest::Approx(-3.0));
        CHECK(max_abs_diff(enu_from_ned(ned), enu) < 1e-15);
    }

    TEST_CASE("static hover: specific force cancels gravity (ENU and NED)") {
        for (const NavFrame frame : {NavFrame::ENU, NavFrame::NED}) {
            InsState<double> x{};
            x.q = Quaternion<double>::identity();
            const ImuSample<double> imu{
                .gyro = {0.0, 0.0, 0.0},
                .accel = specific_force_at_rest(x.q, frame),
            };
            constexpr double dt = 0.01;
            for (int k = 0; k < 1000; ++k) {
                x = mechanize_step(x, imu, dt, frame);
            }
            CHECK(max_abs_diff(x.v, Vec3<double>{}) < 1e-9);
            CHECK(max_abs_diff(x.p, Vec3<double>{}) < 1e-9);
            CHECK(x.q.w() == doctest::Approx(1.0).epsilon(1e-9));
        }
    }

    TEST_CASE("constant body accel: analytic position (ENU, level)") {
        // Level ENU, accel_meas = (0,0,-g) + (1,0,0) ⇒ a_n = (1,0,0)
        InsState<double> x{};
        x.q = Quaternion<double>::identity();
        const ImuSample<double> imu{
            .gyro = {0.0, 0.0, 0.0},
            .accel = specific_force_at_rest(x.q, NavFrame::ENU) + Vec3<double>{1.0, 0.0, 0.0},
        };
        constexpr double dt = 0.001;
        constexpr double T = 1.0;
        const int        n = static_cast<int>(T / dt);
        for (int k = 0; k < n; ++k) {
            x = mechanize_step(x, imu, dt, NavFrame::ENU);
        }
        // v = a T, p = ½ a T²
        CHECK(x.v[0] == doctest::Approx(1.0).epsilon(1e-6));
        CHECK(x.p[0] == doctest::Approx(0.5).epsilon(1e-6));
        CHECK(damp::abs(x.v[1]) < 1e-9);
        CHECK(damp::abs(x.v[2]) < 1e-9);
    }

    TEST_CASE("constant body accel matches in NED after axis map") {
        // Same physical Eastward 1 m/s²: ENU +X = NED +Y
        InsState<double>        x_enu{};
        InsState<double>        x_ned{};
        const auto              a_rest_enu = specific_force_at_rest(Quaternion<double>::identity(), NavFrame::ENU);
        const auto              a_rest_ned = specific_force_at_rest(Quaternion<double>::identity(), NavFrame::NED);
        const ImuSample<double> imu_enu{.gyro = {}, .accel = a_rest_enu + Vec3<double>{1.0, 0.0, 0.0}};
        const ImuSample<double> imu_ned{.gyro = {}, .accel = a_rest_ned + Vec3<double>{0.0, 1.0, 0.0}};

        constexpr double dt = 0.001;
        for (int k = 0; k < 1000; ++k) {
            x_enu = mechanize_step(x_enu, imu_enu, dt, NavFrame::ENU);
            x_ned = mechanize_step(x_ned, imu_ned, dt, NavFrame::NED);
        }
        CHECK(max_abs_diff(ned_from_enu(x_enu.p), x_ned.p) < 1e-6);
        CHECK(max_abs_diff(ned_from_enu(x_enu.v), x_ned.v) < 1e-6);
    }

    TEST_CASE("yaw rate integrates heading (ENU level)") {
        InsState<double> x{};
        x.q = Quaternion<double>::identity();
        // ω_z body = π/2 rad/s for 1 s → 90° about Up
        const ImuSample<double> imu{
            .gyro = {0.0, 0.0, damp::numbers::pi_v<double> / 2.0},
            .accel = specific_force_at_rest(x.q, NavFrame::ENU),
        };
        constexpr double dt = 1e-3;
        for (int k = 0; k < 1000; ++k) {
            x = mechanize_step(x, imu, dt, NavFrame::ENU);
        }
        // Body +X should map toward +Y (East → North after +90° about Up in ENU:
        // right-hand: +Z up, +90° from +X(E) toward +Y(N))
        const Vec3<double> x_body{1.0, 0.0, 0.0};
        const Vec3<double> x_nav = x.q.rotate(x_body);
        CHECK(x_nav[0] == doctest::Approx(0.0).epsilon(1e-3));
        CHECK(x_nav[1] == doctest::Approx(1.0).epsilon(1e-3));
        CHECK(damp::abs(x_nav[2]) < 1e-3);
        CHECK(max_abs_diff(x.v, Vec3<double>{}) < 1e-6);
    }

    TEST_CASE("accel bias causes free-running drift (documented)") {
        // Sensor reports resting specific force + bias; filter bias state is zero → residual a.
        InsState<double> y{};
        y.q = Quaternion<double>::identity();
        const ImuSample<double> imu_biased{
            .gyro = {},
            .accel = specific_force_at_rest(y.q, NavFrame::ENU) + Vec3<double>{0.01, 0.0, 0.0},
        };
        constexpr double dt = 0.01;
        for (int k = 0; k < 1000; ++k) { // 10 s
            y = mechanize_step(y, imu_biased, dt, NavFrame::ENU);
        }
        // p ≈ ½ * 0.01 * 10² = 0.5 m
        CHECK(y.p[0] == doctest::Approx(0.5).epsilon(1e-3));
        CHECK(y.v[0] == doctest::Approx(0.1).epsilon(1e-3));
    }

    TEST_CASE("non-positive dt is a no-op") {
        InsState<double> x{};
        x.p = Vec3<double>{1.0, 2.0, 3.0};
        const auto y = mechanize_step(x, ImuSample<double>{}, 0.0, NavFrame::NED);
        CHECK(max_abs_diff(y.p, x.p) < 1e-15);
    }

    TEST_CASE("constexpr mechanize_step folds") {
        constexpr InsState<double>  x0{};
        constexpr auto              a0 = specific_force_at_rest(Quaternion<double>::identity(), NavFrame::NED);
        constexpr ImuSample<double> imu{.gyro = {}, .accel = a0};
        constexpr auto              x1 = mechanize_step(x0, imu, 0.01, NavFrame::NED);
        static_assert(x1.v[0] == 0.0);
        static_assert(x1.v[1] == 0.0);
        // residual after one step at rest should be tiny in constant evaluation
        CHECK(damp::abs(x1.v[2]) < 1e-12);
        CHECK(damp::abs(x1.p[2]) < 1e-12);
    }
}

TEST_SUITE("Navigation frames, alignment, and geodetic coordinates (#550)") {

    TEST_CASE_TEMPLATE("heading is the compass angle of a body axis in NED and ENU", T, float, double) {
        const T pi = numbers::pi_v<T>;
        const T tol = static_cast<T>(1e-6);
        CHECK(damp::abs(heading(Quaternion<T>::identity())) < tol);                                                       // NED: body x is north
        CHECK(damp::abs(heading(Quaternion<T>::identity(), NavFrame::ENU) - pi / T{2}) < tol);                            // ENU: body x is east
        CHECK(damp::abs(heading(Quaternion<T>::identity(), NavFrame::NED, Vec3<T>{T{0}, T{2}, T{0}}) - pi / T{2}) < tol); // body y, of any length
        const T             psi = static_cast<T>(0.7);
        const Quaternion<T> yaw = Quaternion<T>::from_axis_angle(Vec3<T>{T{0}, T{0}, T{1}}, psi).value();
        CHECK(damp::abs(heading(yaw) - psi) < tol);                              // NED: +z is down, so a positive yaw turns east
        CHECK(damp::abs(heading(yaw, NavFrame::ENU) - (pi / T{2} - psi)) < tol); // ENU: +z is up, so it turns north
        const Quaternion<T> tilted = Quaternion<T>::from_euler(Euler<T, EulerOrder::ZYX>(psi, static_cast<T>(0.4), static_cast<T>(-0.3)));
        CHECK(damp::abs(heading(tilted) - psi) < tol); // the yaw of ZYX angles in NED
    }

    TEST_CASE_TEMPLATE("align_orientation recovers the orientation of an accelerometer and a magnetometer at rest", T, float, double) {
        const T tol = damp::is_same_v<T, float> ? static_cast<T>(1e-5) : static_cast<T>(1e-11);
        for (const NavFrame frame : {NavFrame::NED, NavFrame::ENU}) {
            const bool    ned = (frame == NavFrame::NED);
            const Vec3<T> m_nav = ned ? Vec3<T>{T{20}, T{0}, T{45}} : Vec3<T>{T{0}, T{20}, T{-45}}; // [µT], dipping 66°
            for (const T yaw : {static_cast<T>(-2.5), T{0}, static_cast<T>(0.7), static_cast<T>(3.0)}) {
                for (const T pitch : {static_cast<T>(-1.2), T{0}, static_cast<T>(0.5)}) {
                    const Quaternion<T> q_true = Quaternion<T>::from_euler(Euler<T, EulerOrder::ZYX>(yaw, pitch, static_cast<T>(2.2)));
                    const Vec3<T>       accel = specific_force_at_rest(q_true, frame, kStandardGravity<T>);
                    const Vec3<T>       mag = q_true.conjugate().rotate(m_nav);
                    const auto          q = align_orientation(accel, mag, frame);
                    REQUIRE(q.has_value());
                    const Quaternion<T> error = q_true.conjugate() * *q;
                    CHECK(error.log().norm() < tol);
                }
            }
        }
        // The default frame is NED.
        const Quaternion<T> q_true = Quaternion<T>::from_euler(Euler<T, EulerOrder::ZYX>(T{1}, T{0}, T{0}));
        const auto          q = align_orientation(specific_force_at_rest(q_true, NavFrame::NED, kStandardGravity<T>), q_true.conjugate().rotate(Vec3<T>{T{1}, T{0}, T{1}}));
        REQUIRE(q.has_value());
        CHECK((q_true.conjugate() * *q).log().norm() < tol);
    }

    TEST_CASE_TEMPLATE("align_orientation refuses a reading that is 0 or not finite, and a field along gravity", T, float, double) {
        const Vec3<T> accel{T{0}, T{0}, -kStandardGravity<T>};
        const Vec3<T> mag{T{20}, T{0}, T{45}};
        CHECK(align_orientation(accel, mag).has_value());
        CHECK_FALSE(align_orientation(Vec3<T>{}, mag).has_value());
        CHECK_FALSE(align_orientation(accel, Vec3<T>{}).has_value());
        CHECK_FALSE(align_orientation(Vec3<T>{test::runtime_nan<T>(), T{0}, T{1}}, mag).has_value());
        CHECK_FALSE(align_orientation(accel, Vec3<T>{T{1}, test::runtime_inf<T>(), T{0}}).has_value());
        CHECK_FALSE(align_orientation(accel, Vec3<T>{T{0}, T{0}, T{45}}).has_value()); // at a magnetic pole north is undefined
    }

    TEST_CASE("ecef_from_geodetic places WGS-84's equator, pole, and a point at 45°") {
        const double a = kWgs84SemiMajorAxis;
        const double f = kWgs84Flattening;
        const double e2 = f * (2.0 - f);
        static_assert(ecef_from_geodetic(Geodetic{})[0] == kWgs84SemiMajorAxis); // constexpr
        CHECK(max_abs_diff(ecef_from_geodetic({.latitude = 0.0, .longitude = 0.0, .height = 0.0}), Vec3<double>{a, 0.0, 0.0}) < 1e-9);
        CHECK(max_abs_diff(ecef_from_geodetic({.latitude = 0.0, .longitude = numbers::pi_v<double> / 2.0, .height = 10.0}), Vec3<double>{0.0, a + 10.0, 0.0}) < 1e-8);
        CHECK(max_abs_diff(ecef_from_geodetic({.latitude = numbers::pi_v<double> / 2.0, .longitude = 0.3, .height = 0.0}), Vec3<double>{0.0, 0.0, 6356752.314245}) < 1e-5); // the semi-minor axis
        const double       lat = 0.7853981633974483;
        const double       lon = -1.2915436464758039;
        const double       h = 120.0;
        const double       N = a / std::sqrt(1.0 - (e2 * std::sin(lat) * std::sin(lat))); // the oracle, in std:: math
        const Vec3<double> expected{(N + h) * std::cos(lat) * std::cos(lon), (N + h) * std::cos(lat) * std::sin(lon), ((N * (1.0 - e2)) + h) * std::sin(lat)};
        CHECK(max_abs_diff(ecef_from_geodetic({.latitude = lat, .longitude = lon, .height = h}), expected) < 1e-8);
    }

    TEST_CASE("ned_from_geodetic and enu_from_geodetic place a point about an origin on the ellipsoid") {
        const double   a = kWgs84SemiMajorAxis;
        const double   e2 = kWgs84Flattening * (2.0 - kWgs84Flattening);
        const Geodetic origin{.latitude = 0.82, .longitude = -1.29, .height = 40.0};
        CHECK(max_abs_diff(ned_from_geodetic(origin, origin), Vec3<double>{}) < 1e-9);

        // Straight up is −down.
        CHECK(max_abs_diff(ned_from_geodetic({.latitude = origin.latitude, .longitude = origin.longitude, .height = origin.height + 10.0}, origin), Vec3<double>{0.0, 0.0, -10.0}) < 1e-8);

        // A small step north is the meridian's radius of curvature times the angle, and east the prime vertical's times cos φ.
        const double s2 = std::sin(origin.latitude) * std::sin(origin.latitude);
        const double M = a * (1.0 - e2) / std::pow(1.0 - (e2 * s2), 1.5);
        const double N = a / std::sqrt(1.0 - (e2 * s2));
        const double d = 1e-6; // [rad], about 6 m
        const auto   north = ned_from_geodetic({.latitude = origin.latitude + d, .longitude = origin.longitude, .height = origin.height}, origin);
        const auto   east = ned_from_geodetic({.latitude = origin.latitude, .longitude = origin.longitude + d, .height = origin.height}, origin);
        CHECK(north[0] == doctest::Approx((M + origin.height) * d).epsilon(1e-5));
        CHECK(damp::abs(north[1]) < 1e-6);
        CHECK(east[1] == doctest::Approx((N + origin.height) * std::cos(origin.latitude) * d).epsilon(1e-5));
        CHECK(damp::abs(east[0]) < 1e-4); // the meridians converge: second order in the step

        // Far away the frame is still a rotation of the Earth-centered difference: its length is kept, and below the horizon is down.
        const Geodetic far{.latitude = origin.latitude + 0.01, .longitude = origin.longitude - 0.02, .height = 300.0};
        const auto     p = ned_from_geodetic(far, origin);
        CHECK(p.norm() == doctest::Approx((ecef_from_geodetic(far) - ecef_from_geodetic(origin)).norm()).epsilon(1e-12));
        CHECK(p[0] > 60000.0);
        CHECK(p[1] < -80000.0);
        CHECK(p[2] > 0.0); // 120 km away the Earth curves below the origin's horizon

        // ENU names the same axes.
        const auto q = enu_from_geodetic(far, origin);
        CHECK(max_abs_diff(q, Vec3<double>{p[1], p[0], -p[2]}) == 0.0);
    }
}
