// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <cmath>
#include <cstdlib>
#include <numbers>

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/eskf.hpp"
#include "damp/estimation/ins_mechanization.hpp"
#include "damp/estimation/navigation.hpp"
#include "damp/estimation/sensor_fusion.hpp"
#include "damp/estimation/update_status.hpp"
#include "damp/law.hpp"
#include "damp/math/geometry.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_inf;
using damp::test::runtime_nan;
using damp::test::within_ulps;

namespace {

// A reset that would install an identity covariance in place of the design's P₀.
template<typename F>
concept BareReset = requires(F& f) { f.reset(); };
template<typename F, typename X>
concept StateOnlyReset = requires(F& f, const X& x) { f.reset(x); };

/// The noise the ESKF tests run on: a gyro of 0.003 rad/s/√Hz, a bias walk of 1e-4 rad/s/√s, an accelerometer of 0.3 m/s² and a magnetometer of 3, 1σ per reading.
constexpr design::AttitudeNoise<double> kTestNoise{.gyro_density = 0.003, .gyro_bias_walk = 1e-4, .accel_std = 0.3, .mag_std = 3.0};
constexpr auto                          kMarg = design::eskf_marg(kTestNoise);
constexpr auto                          kImu = design::eskf_imu(kTestNoise);

/// The frame the classic filters' tests below read their sensors in, as the ESKF's do: ENU (NED, the default, has its own tests).
constexpr design::ReferenceFrame kEnu{NavFrame::ENU};

/// A Mahony design with no integral gain: its Law holds no bias estimate.
inline constexpr auto kProportionalMahony = design::mahony({.Kp = 2.0});

/// A Madgwick design in ENU: its Law holds the frame as a constant.
inline constexpr auto kEnuMadgwick = design::madgwick({.beta = 0.1}, kEnu);

/// Gravity in ENU, and the field these tests' magnetometers read: level, north, and of magnitude 1.
template<typename T>
constexpr Vec3<T> kGravityEnu = gravity_nav(NavFrame::ENU, kStandardGravity<T>);
template<typename T>
constexpr Vec3<T> kNorthEnu{T{0}, T{1}, T{0}};

[[nodiscard]] double rotation_angle_between(const Quaternion<double>& a, const Quaternion<double>& b) {
    // 2·atan2(|v|, |w|) of a*·b: 2·acos(w) loses half its digits near 0, where one ulp of a float w reads as 7e-4 rad
    const Quaternion<double> d = a.conjugate() * b;
    return 2.0 * std::atan2(std::sqrt((d.x() * d.x()) + (d.y() * d.y()) + (d.z() * d.z())), damp::abs(d.w()));
}

} // namespace

TEST_SUITE("Sensor Fusion Filters") {
    TEST_CASE("ComplementaryFilter basic functionality") {
        ComplementaryFilter<float> filter{design::complementary({.tau = 0.49}, kEnu)};

        // Test initial orientation is identity
        auto q_init = filter.orientation();
        CHECK(q_init.w() == doctest::Approx(1.0));
        CHECK(q_init.x() == doctest::Approx(0.0));
        CHECK(q_init.y() == doctest::Approx(0.0));
        CHECK(q_init.z() == doctest::Approx(0.0));

        // Test update with stationary IMU (specific force +g along Z)
        Vec3<float> accel{0.0f, 0.0f, 9.81f}; // level at rest
        Vec3<float> gyro{0.0f, 0.0f, 0.0f};   // no rotation
        float       dt = 0.01f;

        filter.step(accel, gyro, dt);
        auto q = filter.orientation();

        // Should remain close to identity (normalized quaternion)
        CHECK(q.norm() == doctest::Approx(1.0).epsilon(1e-6));

        // Test with rotation around Z axis
        Vec3<float> accel_rotated{-9.81f, 0.0f, 0.0f}; // gravity along +X (90 deg rotation)
        Vec3<float> gyro_z{0.0f, 0.0f, 1.57f};         // 90 deg/s around Z

        filter.step(accel_rotated, gyro_z, dt);
        q = filter.orientation();

        // Should have some rotation component
        CHECK(q.norm() == doctest::Approx(1.0).epsilon(1e-6));
        CHECK(std::abs(q.w()) < 1.0f); // Not identity anymore
    }

    TEST_CASE("MadgwickFilter basic functionality") {
        MadgwickFilter<float> filter{design::madgwick({.beta = 0.1}, kEnu)};

        // Test initial orientation
        auto q_init = filter.orientation();
        CHECK(q_init.w() == doctest::Approx(1.0));
        CHECK(q_init.x() == doctest::Approx(0.0));
        CHECK(q_init.y() == doctest::Approx(0.0));
        CHECK(q_init.z() == doctest::Approx(0.0));

        // Test update with accelerometer and magnetometer
        Vec3<float> accel{0.0f, 0.0f, 9.81f}; // level at rest (specific force)
        Vec3<float> gyro{0.0f, 0.0f, 0.0f};   // no rotation
        Vec3<float> mag{0.0f, 1.0f, 0.0f};    // magnetic north along +Y
        float       dt = 0.01f;

        filter.step(accel, gyro, mag, dt);
        auto q = filter.orientation();

        CHECK(q.norm() == doctest::Approx(1.0).epsilon(1e-6));
    }

    TEST_CASE("MahonyFilter basic functionality") {
        MahonyFilter<float> filter{design::mahony({.Kp = 0.5}, kEnu)};

        // Test initial orientation
        auto q_init = filter.orientation();
        CHECK(q_init.w() == doctest::Approx(1.0));
        CHECK(q_init.x() == doctest::Approx(0.0));
        CHECK(q_init.y() == doctest::Approx(0.0));
        CHECK(q_init.z() == doctest::Approx(0.0));

        // Test update with accelerometer and magnetometer
        Vec3<float> accel{0.0f, 0.0f, 9.81f}; // level at rest (specific force)
        Vec3<float> gyro{0.0f, 0.0f, 0.0f};   // no rotation
        Vec3<float> mag{0.0f, 1.0f, 0.0f};    // magnetic north along +Y
        float       dt = 0.01f;

        filter.step(accel, gyro, mag, dt);
        auto q = filter.orientation();

        CHECK(q.norm() == doctest::Approx(1.0).epsilon(1e-6));
    }

    TEST_CASE("ESKFOrientationFilter basic functionality") {
        ESKFOrientationFilter<float, 6> filter{kMarg};

        auto q_init = filter.orientation();
        CHECK(q_init.w() == doctest::Approx(1.0));
        CHECK(q_init.x() == doctest::Approx(0.0));
        CHECK(q_init.y() == doctest::Approx(0.0));
        CHECK(q_init.z() == doctest::Approx(0.0));

        auto bias_init = filter.gyro_bias();
        CHECK(bias_init[0] == doctest::Approx(0.0));
        CHECK(bias_init[1] == doctest::Approx(0.0));
        CHECK(bias_init[2] == doctest::Approx(0.0));

        // Specific force at rest (identity, ENU): a ≈ +g · ẑ
        Vec3<float> accel{0.0f, 0.0f, 9.81f};
        Vec3<float> gyro{0.0f, 0.0f, 0.0f};
        Vec3<float> mag{0.0f, 1.0f, 0.0f};
        float       dt = 0.01f;

        filter.step(accel, gyro, mag, dt, kGravityEnu<float>, kNorthEnu<float>);
        auto q = filter.orientation();
        auto bias = filter.gyro_bias();

        CHECK(q.norm() == doctest::Approx(1.0).epsilon(1e-6));
        CHECK(std::abs(bias[0]) < 0.1f);
        CHECK(std::abs(bias[1]) < 0.1f);
        CHECK(std::abs(bias[2]) < 0.1f);
    }

    TEST_CASE("the attitude filters tick under constant evaluation: level and turning, they hold the turn") {
        constexpr auto turned = [](auto filter) {
            const Vec3<double> accel = -1.0 * kGravityEnu<double>; // level at rest
            const Vec3<double> gyro{0.0, 0.0, 0.5};
            for (int k = 0; k < 4; ++k) {
                if constexpr (requires { filter.step(accel, gyro, 0.01, kGravityEnu<double>); }) {
                    filter.step(accel, gyro, 0.01, kGravityEnu<double>);
                } else {
                    filter.step(accel, gyro, 0.01);
                }
            }
            const auto q = filter.orientation();
            return filter.last_status() == UpdateStatus::ok && damp::abs((2.0 * q.z()) - 0.02) < 1e-4 && damp::abs(q.norm() - 1.0) < 1e-12;
        };
        static_assert(turned(ComplementaryFilter<double>{design::complementary({.tau = 0.49}, kEnu)}));
        static_assert(turned(MadgwickFilter<double>{kEnuMadgwick}));
        static_assert(turned(MahonyFilter<double>{design::mahony({.Kp = 0.5}, kEnu)}));
        static_assert(turned(ESKFOrientationFilter<double, 3>{kImu}));
    }

    TEST_CASE("ESKFOrientationFilter IMU (NY=3) levels tilt without mag") {
        ESKFOrientationFilter<float, 3> filter{kImu};
        REQUIRE(filter.set_accel_gate(0.2f));

        const float tilt = 0.12f;
        REQUIRE(filter.set_orientation(Quaternion<float>::from_axis_angle(Vec3<float>{0.0f, 1.0f, 0.0f}, tilt).value()));
        const Vec3<float> g_nav{0.0f, 0.0f, -9.81f};
        const Vec3<float> accel{0.0f, 0.0f, 9.81f}; // level specific force
        const Vec3<float> gyro{};

        for (int i = 0; i < 400; ++i) {
            filter.step(accel, gyro, 0.01f, g_nav);
        }
        const auto err = (filter.orientation().conjugate() * Quaternion<float>::identity()).normalized().log().norm();
        CHECK(err < 0.05f);
    }

    TEST_CASE("ComplementaryFilter crossover τ does not depend on the sample rate") {
        //! τ = 0.5 s: after 1 s the tilt error is about e⁻² of its start at both 100 Hz and 1 kHz.
        //! The first reading seeds the tilt, so the filter starts level and then sees the step.
        const Vec3<double> accel = Quaternion<double>::from_axis_angle(Vec3<double>{1.0, 0.0, 0.0}, 0.5)
                                       .value()
                                       .conjugate()
                                       .rotate(Vec3<double>{0.0, 0.0, 9.81});
        double             residual[2] = {0.0, 0.0};
        int                i = 0;
        for (const double dt : {0.01, 0.001}) {
            ComplementaryFilter<double> comp{design::complementary({.tau = 0.5}, kEnu)};
            comp.step(Vec3<double>{0.0, 0.0, 9.81}, Vec3<double>{0.0, 0.0, 0.0}, 0.0); // seeds level
            const int n = static_cast<int>(1.0 / dt + 0.5);
            for (int k = 0; k < n; ++k) {
                comp.step(accel, Vec3<double>{0.0, 0.0, 0.0}, dt);
            }
            residual[i++] = 0.5 - Euler<double, EulerOrder::ZYX>::from_quaternion(comp.orientation()).roll();
        }
        CHECK(residual[0] == doctest::Approx(0.5 * std::exp(-2.0)).epsilon(0.03));
        CHECK(residual[1] == doctest::Approx(0.5 * std::exp(-2.0)).epsilon(0.03));
    }

    TEST_CASE("ComplementaryFilter convergence test") {
        ComplementaryFilter<float> filter{design::complementary({.tau = 0.49}, kEnu)};

        // Start with identity orientation
        Vec3<float> accel{0.0f, 0.0f, 9.81f}; // level at rest (specific force)
        Vec3<float> gyro{0.0f, 0.0f, 0.0f};   // no rotation
        float       dt = 0.01f;

        // Run multiple updates to test convergence
        for (int i = 0; i < 100; ++i) {
            filter.step(accel, gyro, dt);
        }

        auto q = filter.orientation();
        CHECK(q.norm() == doctest::Approx(1.0).epsilon(1e-6));

        // For stationary case, should converge to orientation that aligns up with +Z
        // This means the quaternion should represent minimal rotation
        CHECK(std::abs(q.w()) > 0.9f); // Should be close to identity
    }

    TEST_CASE("Filter orientation consistency") {
        ComplementaryFilter<float>      comp_filter{design::complementary({.tau = 0.19}, kEnu)};
        MadgwickFilter<float>           madgwick_filter{design::madgwick({.beta = 0.1}, kEnu)};
        MahonyFilter<float>             mahony_filter{design::mahony({.Kp = 0.5}, kEnu)};
        ESKFOrientationFilter<float, 6> eskf_filter{kMarg};

        // Every filter takes specific force (+z at rest in ENU).
        Vec3<float> accel_sf{0.0f, 0.0f, 9.81f};
        Vec3<float> gyro{0.1f, 0.05f, -0.08f};
        Vec3<float> mag{0.0f, 1.0f, 0.0f};
        float       dt = 0.01f;

        comp_filter.step(accel_sf, gyro, dt);
        madgwick_filter.step(accel_sf, gyro, mag, dt);
        mahony_filter.step(accel_sf, gyro, mag, dt);
        eskf_filter.step(accel_sf, gyro, mag, dt, kGravityEnu<float>, kNorthEnu<float>);

        CHECK(comp_filter.orientation().norm() == doctest::Approx(1.0).epsilon(1e-6));
        CHECK(madgwick_filter.orientation().norm() == doctest::Approx(1.0).epsilon(1e-6));
        CHECK(mahony_filter.orientation().norm() == doctest::Approx(1.0).epsilon(1e-6));
        CHECK(eskf_filter.orientation().norm() == doctest::Approx(1.0).epsilon(1e-6));
    }

    TEST_CASE("ESKF basic operation") {
        ESKFOrientationFilter<float, 6> filter{kMarg};

        Vec3<float> accel{0.0f, 0.0f, 9.81f};
        Vec3<float> gyro{0.0f, 0.0f, 0.0f};
        Vec3<float> mag{0.0f, 1.0f, 0.0f};
        float       dt = 0.01f;

        for (int i = 0; i < 10; ++i) {
            filter.step(accel, gyro, mag, dt, kGravityEnu<float>, kNorthEnu<float>);
        }

        auto q = filter.orientation();
        auto bias = filter.gyro_bias();

        // Check that orientation remains valid
        CHECK(q.norm() == doctest::Approx(1.0).epsilon(1e-6));
        // For stationary case, should stay close to identity
        CHECK(std::abs(q.w()) > 0.99f);
        // Bias should remain small
        CHECK(std::abs(bias[0]) < 0.01f);
        CHECK(std::abs(bias[1]) < 0.01f);
        CHECK(std::abs(bias[2]) < 0.01f);
    }

    TEST_CASE("Filter robustness to noisy measurements") {
        ComplementaryFilter<float> filter{design::complementary({.tau = 0.09}, kEnu)};

        Vec3<float> true_accel{0.0f, 0.0f, 9.81f};
        Vec3<float> true_gyro{0.0f, 0.0f, 0.0f};
        float       dt = 0.01f;

        // Add noise to measurements
        for (int i = 0; i < 100; ++i) {
            const auto unit = []() {
                return static_cast<float>(rand()) / static_cast<float>(RAND_MAX);
            };
            Vec3<float> noisy_accel = true_accel + Vec3<float>{
                                          0.1f * (unit() - 0.5f),
                                          0.1f * (unit() - 0.5f),
                                          0.1f * (unit() - 0.5f),
                                      };

            Vec3<float> noisy_gyro = true_gyro + Vec3<float>{
                                         0.01f * (unit() - 0.5f),
                                         0.01f * (unit() - 0.5f),
                                         0.01f * (unit() - 0.5f),
                                     };

            filter.step(noisy_accel, noisy_gyro, dt);

            // Check quaternion remains valid
            auto q = filter.orientation();
            CHECK(q.norm() == doctest::Approx(1.0).epsilon(1e-5));
        }
    }

    // --- Convergence / observability tests for the orientation filters -------
    // The cases above only check unit-norm; these check the filters actually
    // recover a known tilt (gravity) and heading (magnetometer).

    TEST_CASE("Complementary filter recovers a static tilt") {
        // Body rotated 25 deg about X relative to the world.
        auto q_true = Quaternion<float>::from_axis_angle(Vec3<float>{1.0f, 0.0f, 0.0f}, 0.4363f).value();
        // Body-frame specific force for a body→world attitude.
        Vec3<float> accel = q_true.conjugate().rotate(Vec3<float>{0.0f, 0.0f, 9.81f});

        ComplementaryFilter<float> filter{design::complementary({.tau = 0.045}, kEnu)};
        for (int i = 0; i < 4000; ++i) {
            filter.step(accel, Vec3<float>{0.0f, 0.0f, 0.0f}, 0.005f);
        }

        // World up seen in the body must match (tilt only; yaw is unobserved).
        Vec3<float> up_est = filter.orientation().conjugate().rotate(Vec3<float>{0.0f, 0.0f, 1.0f});
        Vec3<float> up_true = q_true.conjugate().rotate(Vec3<float>{0.0f, 0.0f, 1.0f});
        CHECK((up_est - up_true).norm() < 3e-2f);
    }

    TEST_CASE("Mahony filter recovers tilt and heading from accel+mag") {
        // 25 deg about X then 40 deg about Z (yaw): heading needs the magnetometer.
        auto              qx = Quaternion<float>::from_axis_angle(Vec3<float>{1.0f, 0.0f, 0.0f}, 0.4363f).value();
        auto              qz = Quaternion<float>::from_axis_angle(Vec3<float>{0.0f, 0.0f, 1.0f}, 0.6981f).value();
        Quaternion<float> q_true = (qz * qx).normalized();

        Vec3<float> accel = q_true.conjugate().rotate(Vec3<float>{0.0f, 0.0f, 9.81f});
        Vec3<float> mag = q_true.conjugate().rotate(Vec3<float>{0.0f, 1.0f, 0.0f}); // north = +Y

        MahonyFilter<float> filter{design::mahony({.Kp = 8.0}, kEnu)}; // strong proportional gain for the test
        for (int i = 0; i < 6000; ++i) {
            filter.step(accel, Vec3<float>{0.0f, 0.0f, 0.0f}, mag, 0.005f);
        }

        Vec3<float> up_est = filter.orientation().rotate(Vec3<float>{0.0f, 0.0f, 1.0f});
        Vec3<float> north_est = filter.orientation().rotate(Vec3<float>{0.0f, 1.0f, 0.0f});
        CHECK((up_est - q_true.rotate(Vec3<float>{0.0f, 0.0f, 1.0f})).norm() < 5e-2f);
        CHECK((north_est - q_true.rotate(Vec3<float>{0.0f, 1.0f, 0.0f})).norm() < 5e-2f);
    }

    TEST_CASE("Madgwick filter recovers tilt and heading from accel+mag") {
        auto              qx = Quaternion<float>::from_axis_angle(Vec3<float>{1.0f, 0.0f, 0.0f}, 0.3491f).value(); // 20 deg
        auto              qz = Quaternion<float>::from_axis_angle(Vec3<float>{0.0f, 0.0f, 1.0f}, 0.5236f).value(); // 30 deg
        Quaternion<float> q_true = (qz * qx).normalized();

        Vec3<float> accel = q_true.conjugate().rotate(Vec3<float>{0.0f, 0.0f, 9.81f});
        Vec3<float> mag = q_true.conjugate().rotate(Vec3<float>{0.0f, 1.0f, 0.0f});

        MadgwickFilter<float> filter{design::madgwick({.beta = 5.0}, kEnu)}; // large beta for fast test convergence
        for (int i = 0; i < 8000; ++i) {
            filter.step(accel, Vec3<float>{0.0f, 0.0f, 0.0f}, mag, 0.005f);
        }

        Vec3<float> up_est = filter.orientation().rotate(Vec3<float>{0.0f, 0.0f, 1.0f});
        Vec3<float> north_est = filter.orientation().rotate(Vec3<float>{0.0f, 1.0f, 0.0f});
        CHECK((up_est - q_true.rotate(Vec3<float>{0.0f, 0.0f, 1.0f})).norm() < 5e-2f);
        CHECK((north_est - q_true.rotate(Vec3<float>{0.0f, 1.0f, 0.0f})).norm() < 5e-2f);
    }

    TEST_CASE("ESKF orientation filter recovers tilt and heading") {
        // Mag + accel must observe yaw. Sensors are body-frame specific force / field.
        auto              qx = Quaternion<float>::from_axis_angle(Vec3<float>{1.0f, 0.0f, 0.0f}, 0.3491f).value();
        auto              qz = Quaternion<float>::from_axis_angle(Vec3<float>{0.0f, 0.0f, 1.0f}, 0.5236f).value();
        Quaternion<float> q_true = (qz * qx).normalized();

        const Vec3<float> g_nav{0.0f, 0.0f, -9.81f};
        const Vec3<float> m_nav{0.0f, 1.0f, 0.0f};
        const Vec3<float> accel = q_true.conjugate().rotate(Vec3<float>{-g_nav[0], -g_nav[1], -g_nav[2]});
        const Vec3<float> mag = q_true.conjugate().rotate(m_nav);

        ESKFOrientationFilter<float, 6> filter{kMarg};
        for (int i = 0; i < 20000; ++i) {
            filter.step(accel, Vec3<float>{0.0f, 0.0f, 0.0f}, mag, 0.01f, g_nav, m_nav);
        }

        Vec3<float> up_est = filter.orientation().rotate(Vec3<float>{0.0f, 0.0f, 1.0f});
        Vec3<float> north_est = filter.orientation().rotate(Vec3<float>{0.0f, 1.0f, 0.0f});
        CHECK((up_est - q_true.rotate(Vec3<float>{0.0f, 0.0f, 1.0f})).norm() < 5e-2f);
        CHECK((north_est - q_true.rotate(Vec3<float>{0.0f, 1.0f, 0.0f})).norm() < 8e-2f);
    }


    TEST_CASE("ESKFOrientationFilter's setters refuse a gate or a noise it cannot run on, nothing changed") {
        ESKFOrientationFilter<float, 3> filter{kImu};
        REQUIRE(filter.valid());
        const float nan = damp::test::runtime_nan<float>();
        REQUIRE(filter.set_accel_gate(0.2f));
        CHECK_FALSE(filter.set_accel_gate(nan));
        CHECK_FALSE(filter.set_accel_gate(damp::test::runtime_inf<float>()));
        CHECK_FALSE(filter.set_accel_gate(-0.1f));

        auto R = Matrix<3, 3, float>::identity();
        CHECK(filter.set_measurement_noise(R));
        R(1, 1) = -1.0f;
        CHECK_FALSE(filter.set_measurement_noise(R));
        R(1, 1) = nan;
        CHECK_FALSE(filter.set_measurement_noise(R));
        CHECK(filter.valid());

        auto Q = filter.process_noise() * 4.0f;
        CHECK(filter.set_process_noise(Q));
        CHECK(filter.process_noise() == Q);
        const auto kept = filter.process_noise();
        Q(2, 2) = nan;
        CHECK_FALSE(filter.set_process_noise(Q));
        CHECK(filter.process_noise() == kept);

        auto P = filter.covariance();
        P(0, 0) = nan;
        CHECK_FALSE(filter.set_covariance(P)); // refused, nothing changed
        CHECK(filter.valid());
    }

    TEST_CASE("ESKFOrientationFilter uses the full accel R block") {
        // Correlated accel noise must reach the update, not just its diagonal.
        auto d = design::eskf_imu({.gyro_density = 0.003, .gyro_bias_walk = 0.0001, .accel_std = 0.3});
        REQUIRE(d.success);
        Matrix<3, 3> R_corr = d.R;
        R_corr(0, 1) = R_corr(1, 0) = 0.6 * d.R(0, 0);
        ESKFOrientationFilter<double, 3> filt(d);
        REQUIRE(filt.set_measurement_noise(R_corr));

        // Level and at rest: zero innovation, so δx = 0 and the reset is G = I.
        const Vec3<double> g_nav = gravity_nav(NavFrame::ENU);
        const Vec3<double> accel{0.0, 0.0, kStandardGravity<double>};
        const double       dt = 0.01;
        filt.step(accel, Vec3<double>{}, dt, g_nav);

        ErrorStateKalmanFilter<6, double> ref{d};
        Matrix<6, 6>                      F = Matrix<6, 6>::identity();
        F(0, 3) = F(1, 4) = F(2, 5) = -dt;
        ref.predict([&](double) { return ErrorStateJacobian<double, 6>{F, Matrix<6, 6>::identity()}; }, dt);
        Matrix<3, 6> H = Matrix<3, 6>::zeros();
        H.block<3, 3>(0, 0) = detail::skew_sym(accel);
        ref.update_innovation(ColVec<3>{}, H, R_corr);
        REQUIRE(ref.last_status() == UpdateStatus::ok);

        for (size_t i = 0; i < 6; ++i) {
            for (size_t j = 0; j < 6; ++j) {
                CHECK(filt.covariance()(i, j) == doctest::Approx(ref.covariance()(i, j)).epsilon(1e-12));
            }
        }
    }

    TEST_CASE("Classic attitude filters track a rotating body (body to world convention)") {
        // Truth is body→world and the sensors read world vectors in the body
        // (q*·v·q), as on hardware. The filters' gyro integration (q ⊗ ω) and
        // their accel/mag models must agree on that convention.
        MahonyFilter<double>        mahony{design::mahony({.Kp = 2.0}, kEnu)};
        MadgwickFilter<double>      madgwick{design::madgwick({.beta = 0.5}, kEnu)};
        ComplementaryFilter<double> comp{design::complementary({.tau = 0.245}, kEnu)};
        const double                dt = 0.005;
        const Vec3<double>          gyro{0.3, -0.2, 0.4};
        Quaternion<double>          q_true = Quaternion<double>::identity();
        for (int k = 0; k < 1200; ++k) {
            q_true = q_true.integrate_body_rates(gyro, dt);
            const Vec3<double> a = q_true.conjugate().rotate(Vec3<double>{0.0, 0.0, 9.81});
            const Vec3<double> m = q_true.conjugate().rotate(Vec3<double>{0.0, 1.0, 0.0});
            mahony.step(a, gyro, m, dt);
            madgwick.step(a, gyro, m, dt);
            comp.step(a, gyro, dt);
        }
        CHECK(rotation_angle_between(mahony.orientation(), q_true) < 1e-2);
        CHECK(rotation_angle_between(madgwick.orientation(), q_true) < 1e-2);
        CHECK(rotation_angle_between(comp.orientation(), q_true) < 1e-2);
    }

    TEST_CASE("Complementary filter keeps gyro-integrated yaw") {
        // Level body yawing: the accelerometer carries no heading, so the blend
        // must not drag yaw back toward zero.
        ComplementaryFilter<double> comp{design::complementary({.tau = 0.09}, kEnu)};
        const double                dt = 0.01;
        const double                rate = 0.5;
        for (int k = 0; k < 200; ++k) {
            comp.step(Vec3<double>{0.0, 0.0, 9.81}, Vec3<double>{0.0, 0.0, rate}, dt);
        }
        const double yaw = Euler<double, EulerOrder::ZYX>::from_quaternion(comp.orientation()).yaw();
        CHECK(yaw == doctest::Approx(rate * 200 * dt).epsilon(1e-4));
    }

    TEST_CASE_TEMPLATE("Complementary filter holds its heading at a vertical pitch, and turns from upside down", T, float, double) {
        //! Yaw and roll are one angle at ±90° of pitch: a blend that went through them took the reading's noise as heading.
        const ComplementaryFilter<T> built{damp::as<T>(design::complementary({.tau = 1.0}, kEnu))};
        for (const double pitch_deg : {0.0, 89.0, 90.0, -90.0}) {
            CAPTURE(pitch_deg);
            const auto q_true = Quaternion<double>::from_euler(Euler<double, EulerOrder::ZYX>(0.5, pitch_deg * std::numbers::pi / 180.0, 0.0));
            const auto f = q_true.conjugate().rotate(Vec3<double>{0.0, 0.0, 9.81});
            auto       filt = built;
            REQUIRE(filt.set_orientation(damp::as<T>(q_true)));
            double worst = 0.0;
            for (int k = 0; k < 4000; ++k) {
                const double       a = 0.1 * std::sin(1.7 * k);
                const double       b = 0.1 * std::cos(2.3 * k);
                const auto         q = filt.step(damp::as<T>(Vec3<double>{f[0] + a, f[1] + b, f[2] - a}), Vec3<T>{}, static_cast<T>(0.01));
                Quaternion<double> qd{static_cast<double>(q.w()), static_cast<double>(q.x()), static_cast<double>(q.y()), static_cast<double>(q.z())};
                worst = std::max(worst, rotation_angle_between(qd, q_true));
            }
            CHECK(worst < 5e-3);
        }
        auto filt = built;
        REQUIRE(filt.set_orientation(Quaternion<T>::identity()));
        for (int k = 0; k < 2000; ++k) {
            filt.step(Vec3<T>{T{0}, T{0}, static_cast<T>(-9.81)}, Vec3<T>{}, static_cast<T>(0.01));
        }
        CHECK(static_cast<double>(filt.orientation().rotate(Vec3<T>{T{0}, T{0}, T{-1}})[2]) == doctest::Approx(1.0).epsilon(1e-5));
    }

    TEST_CASE("Classic attitude filters take specific force, as the ESKF does") {
        // A raw IMU reading tilted 20 deg in roll: every filter must converge to the
        // same attitude from the same accelerometer sample.
        const double             roll = 0.3491;
        const Quaternion<double> q_true = Quaternion<double>::from_axis_angle(Vec3<double>{1.0, 0.0, 0.0}, roll).value();
        const Vec3<double>       f = q_true.conjugate().rotate(Vec3<double>{0.0, 0.0, kStandardGravity<double>});
        const Vec3<double>       m = q_true.conjugate().rotate(Vec3<double>{0.0, 1.0, 0.0});
        const Vec3<double>       w{};

        ComplementaryFilter<double>      comp{design::complementary({.tau = 0.9}, kEnu)};
        MahonyFilter<double>             mahony{design::mahony({.Kp = 4.0}, kEnu)};
        MadgwickFilter<double>           madgwick{design::madgwick({.beta = 0.2}, kEnu)};
        ESKFOrientationFilter<double, 6> eskf{design::eskf_marg({.gyro_density = 0.003, .gyro_bias_walk = 0.0001, .accel_std = 0.3, .mag_std = 0.3})};
        for (int k = 0; k < 3000; ++k) {
            comp.step(f, w, 0.01);
            mahony.step(f, w, m, 0.01);
            madgwick.step(f, w, m, 0.01);
            eskf.step(f, w, m, 0.01, kGravityEnu<double>, kNorthEnu<double>);
        }
        CHECK(rotation_angle_between(comp.orientation(), q_true) < 1e-2);
        CHECK(rotation_angle_between(mahony.orientation(), q_true) < 1e-2);
        CHECK(rotation_angle_between(madgwick.orientation(), q_true) < 1e-2);
        CHECK(rotation_angle_between(eskf.orientation(), q_true) < 1e-2);
    }

    TEST_CASE("Complementary filter skips the blend on a zero or non-finite accel") {
        // A dropped sample reads (0, 0, 0): the tilt must hold, not slerp toward 180 deg roll.
        const Quaternion<double>    q_true = Quaternion<double>::from_axis_angle(Vec3<double>{1.0, 0.0, 0.0}, 0.5).value();
        const Vec3<double>          f = q_true.conjugate().rotate(Vec3<double>{0.0, 0.0, kStandardGravity<double>});
        ComplementaryFilter<double> comp{design::complementary({.tau = 0.98}, kEnu)};
        for (int k = 0; k < 2000; ++k) {
            comp.step(f, Vec3<double>{}, 0.01);
        }
        REQUIRE(rotation_angle_between(comp.orientation(), q_true) < 1e-3);
        for (int k = 0; k < 100; ++k) {
            comp.step(Vec3<double>{}, Vec3<double>{}, 0.01);
        }
        comp.step(Vec3<double>{runtime_nan(), 0.0, 0.0}, Vec3<double>{}, 0.01);
        CHECK(rotation_angle_between(comp.orientation(), q_true) < 1e-3);
    }

    TEST_CASE("Complementary filter: the first usable reading sets the tilt, and reset waits for the next") {
        //! As the scalar ComplementaryFilter<T, T> seeds from its first measurement: no start-up ramp.
        const Quaternion<double>    q_true = Quaternion<double>::from_axis_angle(Vec3<double>{1.0, 0.0, 0.0}, 0.4).value();
        const Vec3<double>          f = q_true.conjugate().rotate(Vec3<double>{0.0, 0.0, kStandardGravity<double>});
        ComplementaryFilter<double> comp{design::complementary({.tau = 5.0}, kEnu)}; // a slow crossover: blending alone would take seconds
        comp.step(Vec3<double>{}, Vec3<double>{}, 0.01);                             // a dropped sample seeds nothing
        CHECK(rotation_angle_between(comp.orientation(), Quaternion<double>::identity()) < 1e-12);
        comp.step(f, Vec3<double>{}, 0.01);
        CHECK(rotation_angle_between(comp.orientation(), q_true) < 1e-9);
        comp.reset();
        CHECK(rotation_angle_between(comp.orientation(), Quaternion<double>::identity()) < 1e-12);
        comp.step(f, Vec3<double>{}, 0.01);
        CHECK(rotation_angle_between(comp.orientation(), q_true) < 1e-9);
    }

    TEST_CASE("Madgwick and Mahony leave out a reading they cannot use, as the complementary filter does") {
        //! A magnetometer that drops out (zero) or a NaN accelerometer: the other field still corrects
        //! and the quaternion stays finite; normalizing the zero vector used to poison it.
        const Quaternion<double> q_true = Quaternion<double>::from_axis_angle(Vec3<double>{1.0, 0.0, 0.0}, 0.3).value();
        const Vec3<double>       f = q_true.conjugate().rotate(Vec3<double>{0.0, 0.0, kStandardGravity<double>});
        MahonyFilter<double>     mahony{design::mahony({.Kp = 4.0}, kEnu)};
        MadgwickFilter<double>   madgwick{design::madgwick({.beta = 0.2}, kEnu)};
        for (int k = 0; k < 3000; ++k) {
            mahony.step(f, Vec3<double>{}, Vec3<double>{}, 0.01); // no magnetometer
            madgwick.step(f, Vec3<double>{}, Vec3<double>{}, 0.01);
        }
        CHECK(mahony.last_status() == UpdateStatus::refused);
        CHECK(madgwick.last_status() == UpdateStatus::refused);
        const auto tilt = [](const Quaternion<double>& q) { return q.conjugate().rotate(Vec3<double>{0.0, 0.0, 1.0}); };
        CHECK((tilt(mahony.orientation()) - tilt(q_true)).norm() < 1e-3); // the tilt from the accelerometer alone
        CHECK((tilt(madgwick.orientation()) - tilt(q_true)).norm() < 1e-2);
        mahony.step(Vec3<double>{runtime_nan(), 0.0, 0.0}, Vec3<double>{}, Vec3<double>{0.0, 1.0, 0.0}, 0.01);
        madgwick.step(Vec3<double>{runtime_nan(), 0.0, 0.0}, Vec3<double>{}, Vec3<double>{0.0, 1.0, 0.0}, 0.01);
        CHECK(damp::isfinite(mahony.orientation().w()));
        CHECK(damp::isfinite(madgwick.orientation().w()));
        mahony.step(f, Vec3<double>{}, q_true.conjugate().rotate(Vec3<double>{0.0, 1.0, 0.0}), 0.01);
        CHECK(mahony.last_status() == UpdateStatus::ok);
        mahony.reset();
        CHECK(rotation_angle_between(mahony.orientation(), Quaternion<double>::identity()) == 0.0);
    }

    TEST_CASE("an orientation filter's design refuses a gain or τ that is not finite and positive, and its runtime then changes nothing") {
        for (const double bad : {runtime_nan(), runtime_inf(), -1.0, 0.0}) {
            const auto comp_design = design::complementary({.tau = bad}, kEnu);
            const auto madgwick_design = design::madgwick({.beta = bad}, kEnu);
            const auto madgwick_spec = design::madgwick({.gyro_error = bad}, kEnu);
            const auto mahony_design = design::mahony({.Kp = bad}, kEnu);
            CHECK(comp_design.status == design::DesignStatus::invalid_parameter);
            CHECK(madgwick_design.status == design::DesignStatus::invalid_parameter);
            CHECK(madgwick_spec.status == design::DesignStatus::invalid_parameter);
            CHECK(mahony_design.status == design::DesignStatus::invalid_parameter);
            ComplementaryFilter<double>         comp{comp_design};
            ComplementaryFilter<double, double> scalar{design::complementary({.tau = bad}, design::ScalarEstimate{})};
            MadgwickFilter<double>              madgwick{madgwick_design};
            MahonyFilter<double>                mahony{mahony_design};
            CHECK_FALSE(comp.valid());
            CHECK_FALSE(scalar.valid());
            CHECK_FALSE(madgwick.valid());
            CHECK_FALSE(mahony.valid());
            const Vec3<double> w{0.3, 0.0, 0.0};
            comp.step(Vec3<double>{0.0, 0.0, 9.81}, w, 0.1);
            scalar.step(1.0, 1.0, 0.1);
            madgwick.step(Vec3<double>{0.0, 0.0, 9.81}, w, Vec3<double>{0.0, 1.0, 0.0}, 0.1);
            mahony.step(Vec3<double>{0.0, 0.0, 9.81}, w, Vec3<double>{0.0, 1.0, 0.0}, 0.1);
            CHECK(comp.orientation().w() == 1.0);
            CHECK(scalar.value() == 0.0);
            CHECK(madgwick.orientation().w() == 1.0);
            CHECK(mahony.orientation().w() == 1.0);
            CHECK(comp.last_status() == UpdateStatus::refused);
            CHECK(scalar.last_status() == UpdateStatus::refused);
            CHECK(madgwick.last_status() == UpdateStatus::refused);
            CHECK(mahony.last_status() == UpdateStatus::refused);
        }
        // Ki may be 0 (no bias estimate), not negative or not finite.
        CHECK(design::mahony({.Kp = 1.0}, kEnu).success);
        for (const double bad : {runtime_nan(), runtime_inf(), -1.0}) {
            CHECK(design::mahony({.Kp = 1.0, .Ki = bad}, kEnu).status == design::DesignStatus::invalid_parameter);
        }
        // A filter with no design is not valid until it is assigned one, the ESKF's as the others.
        CHECK_FALSE(ComplementaryFilter<double>{}.valid());
        CHECK_FALSE((ComplementaryFilter<double, double>{}.valid()));
        CHECK_FALSE(MadgwickFilter<double>{}.valid());
        CHECK_FALSE(MahonyFilter<double>{}.valid());
        CHECK_FALSE((ESKFOrientationFilter<double, 6>{}.valid()));
        CHECK_FALSE((ESKFOrientationFilter<double, 3>{}.valid()));
    }

    TEST_CASE("a default-constructed ESKFOrientationFilter changes nothing until it is assigned a design") {
        ESKFOrientationFilter<double, 6> marg{};
        ESKFOrientationFilter<double, 3> imu{};
        const Vec3<double>               tilted{0.0, 9.81 * std::sin(0.3), 9.81 * std::cos(0.3)};
        for (int k = 0; k < 10; ++k) {
            marg.step(tilted, Vec3<double>{0.1, 0.0, 0.0}, Vec3<double>{0.0, 1.0, 0.0}, 0.01, kGravityEnu<double>, kNorthEnu<double>);
            imu.step(tilted, Vec3<double>{0.1, 0.0, 0.0}, 0.01);
        }
        CHECK(marg.orientation().w() == 1.0);
        CHECK(imu.orientation().w() == 1.0);
        CHECK(marg.gyro_bias().norm() == 0.0);

        marg = kMarg;
        imu = kImu;
        REQUIRE(marg.valid());
        REQUIRE(imu.valid());
        marg.step(tilted, Vec3<double>{}, Vec3<double>{0.0, 1.0, 0.0}, 0.01, kGravityEnu<double>, kNorthEnu<double>);
        imu.step(tilted, Vec3<double>{}, 0.01);
        CHECK(rotation_angle_between(marg.orientation(), Quaternion<double>::identity()) > 0.0);
        CHECK(rotation_angle_between(imu.orientation(), Quaternion<double>::identity()) > 0.0);
    }

    TEST_CASE("the orientation filters' designs: their numbers, in any scalar, and constinit runtimes") {
        // Madgwick's β from the gyroscope's error, β = √(3/4)·ω̃_β (Madgwick 2010, §3.6), or β given.
        constexpr auto from_error = design::madgwick({.gyro_error = 0.1}, kEnu);
        static_assert(from_error.success);
        CHECK(from_error.gains.beta == doctest::Approx(std::sqrt(0.75) * 0.1).epsilon(1e-15));
        constexpr auto from_beta = design::madgwick({.beta = 0.033}, kEnu);
        static_assert(from_beta.success && from_beta.gains.beta == 0.033);
        constexpr auto mahony = design::mahony({.Kp = 2.0, .Ki = 1.0}, kEnu);
        static_assert(mahony.success && mahony.gains.Kp == 2.0 && mahony.gains.Ki == 1.0);
        constexpr auto comp = design::complementary({.tau = 0.49}, kEnu);
        static_assert(comp.success && comp.gains.tau == 0.49);

        // .as<U>() and the runtimes' CTAD keep the scalar; any scalar's design builds its runtime.
        static constinit MadgwickFilter      madgwick_f{from_error.as<float>()};
        static constinit MahonyFilter        mahony_f{mahony.as<float>()};
        static constinit ComplementaryFilter comp_f{comp.as<float>()};
        static_assert(damp::is_same_v<decltype(madgwick_f), MadgwickFilter<float>> && damp::is_same_v<decltype(mahony_f), MahonyFilter<float>>);
        static_assert(damp::is_same_v<decltype(comp_f), ComplementaryFilter<float>>);
        const ComplementaryFilter<float, float> scalar_f{design::complementary({.tau = 0.49}, design::ScalarEstimate{})};
        CHECK(madgwick_f.valid());
        CHECK(madgwick_f.gains().beta == doctest::Approx(std::sqrt(0.75) * 0.1).epsilon(1e-6));
        CHECK(mahony_f.gains().Kp == 2.0F);
        CHECK(mahony_f.gains().Ki == 1.0F);
        CHECK(comp_f.gains().tau == doctest::Approx(0.49).epsilon(1e-6));
        CHECK(scalar_f.gains().tau == doctest::Approx(0.49).epsilon(1e-6));

        // Mahony with Ki = 0 on one axis is the complementary filter with τ = 1/Kp: the same tilt
        // step response from a gyro at rest and a tilted accelerometer.
        MahonyFilter<double>        p_only{design::mahony({.Kp = 2.0}, kEnu)};
        ComplementaryFilter<double> blend{design::complementary({.tau = 0.5}, kEnu)};
        const double                tilt = 0.2;
        const Vec3<double>          f{0.0, 9.81 * std::sin(tilt), 9.81 * std::cos(tilt)};
        blend.step(Vec3<double>{0.0, 0.0, 9.81}, Vec3<double>{}, 0.001); // seed level: the first reading sets the tilt
        for (int k = 0; k < 500; ++k) {
            p_only.step(f, Vec3<double>{}, Vec3<double>{}, 0.001);
            blend.step(f, Vec3<double>{}, 0.001);
        }
        // Both have closed 1 − e^{−0.5/0.5} = 63 % of the 0.2 rad step at t = τ.
        const double expected = tilt * (1.0 - std::exp(-1.0));
        CHECK(rotation_angle_between(p_only.orientation(), Quaternion<double>::identity()) == doctest::Approx(expected).epsilon(0.02));
        CHECK(rotation_angle_between(blend.orientation(), Quaternion<double>::identity()) == doctest::Approx(expected).epsilon(0.02));
    }

    TEST_CASE("ESKFOrientationFilter::reset states the covariance") {
        // No identity default: a bare reset() would discard the design's P₀ (1 (rad/s)² gyro-bias prior).
        static_assert(!BareReset<ESKFOrientationFilter<double, 3>>);
        static_assert(!StateOnlyReset<ESKFOrientationFilter<double, 3>, Quaternion<double>>);
        const auto                       d = design::eskf_imu({.gyro_density = 0.003, .gyro_bias_walk = 1e-4, .accel_std = 0.3});
        ESKFOrientationFilter<double, 3> filt{d};
        REQUIRE(filt.reset(Quaternion<double>::identity(), Vec3<double>{}, d.P0));
        CHECK(filt.covariance()(3, 3) == doctest::Approx(d.P0(3, 3)));
    }

    TEST_CASE_TEMPLATE("the classic filters estimate in NED by default, and in ENU with a ReferenceFrame (#550)", T, float, double) {
        // 20° of roll and 35° of heading; a field of magnitude 1 that dips 37° below magnetic north.
        const Quaternion<T> q_true = Quaternion<T>::from_euler(Euler<T, EulerOrder::ZYX>(static_cast<T>(0.6), T{0}, static_cast<T>(0.35)));
        CHECK(MahonyFilter<T>{design::mahony({.Kp = 1.0})}.frame() == NavFrame::NED);
        CHECK(MadgwickFilter<T>{design::madgwick({.beta = 0.1})}.frame() == NavFrame::NED);
        CHECK(ComplementaryFilter<T>{design::complementary({.tau = 0.5})}.frame() == NavFrame::NED);
        CHECK(MahonyFilter<T>{design::mahony({.Kp = 1.0}, kEnu)}.frame() == NavFrame::ENU);

        for (const NavFrame frame : {NavFrame::NED, NavFrame::ENU}) {
            CAPTURE(static_cast<int>(frame));
            const bool                   ned = (frame == NavFrame::NED);
            const Vec3<T>                m_nav = ned ? Vec3<T>{static_cast<T>(0.8), T{0}, static_cast<T>(0.6)} : Vec3<T>{T{0}, static_cast<T>(0.8), static_cast<T>(-0.6)};
            const Vec3<T>                accel = specific_force_at_rest(q_true, frame, kStandardGravity<T>);
            const Vec3<T>                mag = q_true.conjugate().rotate(m_nav);
            const Vec3<T>                zero{};
            const design::ReferenceFrame option{frame};

            MahonyFilter<T>        mahony{design::mahony({.Kp = 8.0}, option)};
            MadgwickFilter<T>      madgwick{design::madgwick({.beta = 5.0}, option)};
            ComplementaryFilter<T> comp{design::complementary({.tau = 0.1}, option)};
            const T                dt = static_cast<T>(0.005);
            for (int k = 0; k < 8000; ++k) {
                mahony.step(accel, zero, mag, dt);
                madgwick.step(accel, zero, mag, dt);
                comp.step(accel, zero, dt);
            }
            const Vec3<T> up = detail::nav_up<T>(frame);
            const Vec3<T> north = ned ? Vec3<T>{T{1}, T{0}, T{0}} : Vec3<T>{T{0}, T{1}, T{0}};
            for (const Quaternion<T>& q : {mahony.orientation(), madgwick.orientation()}) {
                CHECK((q.conjugate().rotate(up) - q_true.conjugate().rotate(up)).norm() < static_cast<T>(5e-2));
                CHECK((q.conjugate().rotate(north) - q_true.conjugate().rotate(north)).norm() < static_cast<T>(5e-2));
            }
            CHECK(rotation_angle_between(damp::as<double>(mahony.orientation()), damp::as<double>(q_true)) < 1e-3);
            CHECK((comp.orientation().conjugate().rotate(up) - q_true.conjugate().rotate(up)).norm() < static_cast<T>(1e-3)); // the tilt alone
            CHECK(mahony.last_status() == UpdateStatus::ok);
        }
    }

    TEST_CASE_TEMPLATE("Madgwick and Mahony run without a magnetometer: step(accel, gyro, dt) corrects the tilt and reports ok (#550)", T, float, double) {
        const Quaternion<T> q_true = Quaternion<T>::from_axis_angle(Vec3<T>{T{1}, T{0}, T{0}}, static_cast<T>(0.3)).value();
        const Vec3<T>       f = specific_force_at_rest(q_true, NavFrame::NED, kStandardGravity<T>);
        const Vec3<T>       zero{};
        MahonyFilter<T>     mahony{design::mahony({.Kp = 4.0})};
        MadgwickFilter<T>   madgwick{design::madgwick({.beta = 0.2})};
        for (int k = 0; k < 3000; ++k) {
            mahony.step(f, zero, static_cast<T>(0.01));
            madgwick.step(f, zero, static_cast<T>(0.01));
        }
        CHECK(mahony.last_status() == UpdateStatus::ok);
        CHECK(madgwick.last_status() == UpdateStatus::ok);
        const Vec3<T> down{T{0}, T{0}, T{1}};
        CHECK((mahony.orientation().conjugate().rotate(down) - q_true.conjugate().rotate(down)).norm() < static_cast<T>(1e-3));
        CHECK((madgwick.orientation().conjugate().rotate(down) - q_true.conjugate().rotate(down)).norm() < static_cast<T>(1e-2));
        CHECK(damp::abs(heading(mahony.orientation())) < static_cast<T>(1e-4)); // a roll alone moves no heading
        CHECK(damp::abs(heading(madgwick.orientation())) < static_cast<T>(1e-4));

        const Quaternion<T> held = mahony.orientation();
        mahony.step(zero, zero, static_cast<T>(0.01)); // an accelerometer that reads 0 is left out: the gyroscope alone moves it
        CHECK(mahony.last_status() == UpdateStatus::refused);
        CHECK(rotation_angle_between(damp::as<double>(mahony.orientation()), damp::as<double>(held)) < 1e-6);
        madgwick.step(f, Vec3<T>{runtime_nan<T>(), T{0}, T{0}}, static_cast<T>(0.01)); // a gyroscope that is not finite refuses the step
        CHECK(madgwick.last_status() == UpdateStatus::refused);
    }

    TEST_CASE_TEMPLATE("set_orientation and reset(q0) start a classic filter at an orientation, and Mahony's bias is read and set (#550)", T, float, double) {
        const Quaternion<T> q0 = Quaternion<T>::from_axis_angle(Vec3<T>{T{0}, T{0}, T{1}}, T{1}).value();
        const Quaternion<T> doubled{q0.w() * T{2}, q0.x() * T{2}, q0.y() * T{2}, q0.z() * T{2}};
        const Vec3<T>       level = specific_force_at_rest(Quaternion<T>::identity(), NavFrame::NED, kStandardGravity<T>);
        const Vec3<T>       zero{};
        const T             dt = static_cast<T>(0.01);
        const auto          angle = [](const Quaternion<T>& a, const Quaternion<T>& b) { return static_cast<double>((a.conjugate() * b).log().norm()); };

        MadgwickFilter<T> madgwick{design::madgwick({.beta = 0.1})};
        REQUIRE(madgwick.set_orientation(doubled)); // normalized
        CHECK(angle(madgwick.orientation(), q0) < 1e-6);
        CHECK(damp::abs(madgwick.orientation().norm() - T{1}) < static_cast<T>(1e-6));
        madgwick.reset();
        CHECK(angle(madgwick.orientation(), Quaternion<T>::identity()) == 0.0);
        REQUIRE(madgwick.reset(q0));
        CHECK(angle(madgwick.orientation(), q0) < 1e-6);

        ComplementaryFilter<T> comp{design::complementary({.tau = 0.5})};
        REQUIRE(comp.set_orientation(q0));
        comp.step(level, zero, dt); // blends from q0: the accelerometer carries no heading
        CHECK(damp::abs(heading(comp.orientation()) - T{1}) < static_cast<T>(1e-5));

        MahonyFilter<T> mahony{design::mahony({.Kp = 1.0, .Ki = 0.1})};
        CHECK(mahony.gyro_bias().norm() == T{0});
        const Vec3<T> b{static_cast<T>(0.02), static_cast<T>(-0.01), static_cast<T>(0.015)};
        REQUIRE(mahony.set_gyro_bias(b));
        CHECK((mahony.gyro_bias() - b).norm() == T{0});
        for (int k = 0; k < 100; ++k) {
            mahony.step(level, b, dt); // a gyroscope that reads its bias alone, taken off: no rotation
        }
        CHECK(angle(mahony.orientation(), Quaternion<T>::identity()) < 1e-6);
        REQUIRE(mahony.set_orientation(q0));
        CHECK(angle(mahony.orientation(), q0) < 1e-6);
        CHECK((mahony.gyro_bias() - b).norm() == T{0}); // the bias stays
        REQUIRE(mahony.reset(q0));
        CHECK(angle(mahony.orientation(), q0) < 1e-6);
        CHECK(mahony.gyro_bias().norm() == T{0});

        // A constexpr design with Ki = 0 holds no bias: gyro_bias() is 0, and there is none to set.
        Law<kProportionalMahony, T> proportional{};
        CHECK(proportional.gyro_bias().norm() == T{0});
        static_assert(!requires(Law<kProportionalMahony, T>& f, const Vec3<T>& v) { f.set_gyro_bias(v); });
        static_assert(requires(MahonyFilter<T>& f, const Vec3<T>& v) { f.set_gyro_bias(v); });
    }

    TEST_CASE_TEMPLATE("set_orientation, reset(q0), and set_gyro_bias refuse a quaternion of norm 0 or not finite and a bias not finite, with nothing changed", T, float, double) {
        const Quaternion<T> q0 = Quaternion<T>::from_axis_angle(Vec3<T>{T{0}, T{0}, T{1}}, T{1}).value();
        const T             nan = runtime_nan<T>();
        const T             huge = damp::numeric_limits<T>::max();
        const Quaternion<T> bad[] = {Quaternion<T>{T{0}, T{0}, T{0}, T{0}}, Quaternion<T>{nan, T{0}, T{0}, T{0}}, Quaternion<T>{T{1}, huge, T{0}, T{0}}};
        const Vec3<T>       b{static_cast<T>(0.02), static_cast<T>(-0.01), static_cast<T>(0.015)};
        const Vec3<T>       bad_bias{T{0}, nan, T{0}};

        ComplementaryFilter<T>      comp{design::complementary({.tau = 0.5})};
        MadgwickFilter<T>           madgwick{design::madgwick({.beta = 0.1})};
        MahonyFilter<T>             mahony{design::mahony({.Kp = 1.0, .Ki = 0.1})};
        ESKFOrientationFilter<T, 3> eskf{damp::as<T>(kImu)};
        REQUIRE(comp.set_orientation(q0));
        REQUIRE(madgwick.set_orientation(q0));
        REQUIRE(mahony.set_orientation(q0));
        REQUIRE(mahony.set_gyro_bias(b));
        REQUIRE(eskf.set_orientation(q0));
        REQUIRE(eskf.set_gyro_bias(b));
        for (const Quaternion<T>& q : bad) {
            CHECK_FALSE(comp.set_orientation(q));
            CHECK_FALSE(madgwick.set_orientation(q));
            CHECK_FALSE(madgwick.reset(q));
            CHECK_FALSE(mahony.set_orientation(q));
            CHECK_FALSE(mahony.reset(q));
            CHECK_FALSE(eskf.set_orientation(q));
            CHECK_FALSE(eskf.reset(q, b, damp::as<T>(kImu).P0));
        }
        CHECK_FALSE(mahony.set_gyro_bias(bad_bias));
        CHECK_FALSE(eskf.set_gyro_bias(bad_bias));
        CHECK_FALSE(eskf.reset(q0, bad_bias, damp::as<T>(kImu).P0));
        for (const Quaternion<T>& q : {comp.orientation(), madgwick.orientation(), mahony.orientation(), eskf.orientation()}) {
            CHECK(within_ulps(q.w(), q0.w(), T{4})); // set_orientation normalizes, on a CPU's own estimate of 1/√ under fast-math
            CHECK(within_ulps(q.z(), q0.z(), T{4}));
        }
        CHECK(mahony.gyro_bias() == b);
        CHECK(eskf.gyro_bias() == b);
    }

    TEST_CASE_TEMPLATE("Mahony's bias estimate converges to the gyroscope's bias, and a retune keeps it (#550)", T, float, double) {
        const Vec3<T> b_true{static_cast<T>(0.02), static_cast<T>(-0.01), static_cast<T>(0.015)};
        const Vec3<T> accel = specific_force_at_rest(Quaternion<T>::identity(), NavFrame::NED, kStandardGravity<T>);
        const Vec3<T> mag{static_cast<T>(0.8), T{0}, static_cast<T>(0.6)}; // a dip of 37° in NED
        const T       dt = static_cast<T>(0.005);

        MahonyFilter<T> marg{design::mahony({.Kp = 2.0, .Ki = 1.0})}; // Ki = Kp²/4: critically damped in tilt
        MahonyFilter<T> imu{design::mahony({.Kp = 2.0, .Ki = 1.0})};
        const Vec3<T>   b_horizontal{b_true[0], b_true[1], T{0}};
        for (int k = 0; k < 6000; ++k) {
            marg.step(accel, b_true, mag, dt);
            imu.step(accel, b_horizontal, dt);
        }
        CHECK((marg.gyro_bias() - b_true).norm() < static_cast<T>(1e-3));
        CHECK((imu.gyro_bias() - b_horizontal).norm() < static_cast<T>(1e-3)); // without a magnetometer, about the horizontal axes

        const Vec3<T> before = marg.gyro_bias();
        CHECK(marg.set_gains({.Kp = T{2}, .Ki = static_cast<T>(0.25)}));
        CHECK((marg.gyro_bias() - before).norm() == T{0}); // the bias is the estimate, not Ki times an integral
    }

    TEST_CASE("a running classic filter refuses a redesign in another frame, and an idle one takes it (#550)") {
        MadgwickFilter<double> madgwick{design::madgwick({.beta = 0.1})};
        CHECK_FALSE(madgwick.set_gains(design::madgwick({.beta = 0.2}, kEnu)));
        CHECK(madgwick.gains().beta == 0.1);
        CHECK(madgwick.frame() == NavFrame::NED);
        CHECK(madgwick.set_gains(design::madgwick({.beta = 0.2})));
        CHECK(madgwick.gains().beta == 0.2);

        MahonyFilter<double> mahony{design::mahony({.Kp = 1.0}, kEnu)};
        CHECK_FALSE(mahony.set_gains(design::mahony({.Kp = 2.0})));
        CHECK(mahony.set_gains(design::mahony({.Kp = 2.0}, kEnu)));

        ComplementaryFilter<double> comp{design::complementary({.tau = 0.5})};
        CHECK_FALSE(comp.set_gains(design::complementary({.tau = 0.2}, kEnu)));

        MadgwickFilter<double> idle{};
        CHECK(idle.set_gains(design::madgwick({.beta = 0.2}, kEnu)));
        CHECK(idle.frame() == NavFrame::ENU);

        // A constexpr design's Law holds its frame as a constant of the type.
        const Law<kEnuMadgwick, float> law{};
        CHECK(law.frame() == NavFrame::ENU);
        CHECK(Law<kEnuMadgwick, float>::Tunable{}.frame() == NavFrame::ENU);
    }

    TEST_CASE("the IMU noise densities are required: one given as 0 designs, and its covariance is 0 (#550)") {
        const auto d = design::eskf_imu({.gyro_density = 0.0, .accel_std = 0.3});
        CHECK(d.success);
        CHECK(d.Q(0, 0) == 0.0);
        const auto n = design::eskf_imu({.gyro_density = 0.004, .accel_std = 0.3});
        CHECK(n.Q(0, 0) == doctest::Approx(0.004 * 0.004 / 2.0)); // a one-sided density N: intensity N²/2
    }
} // TEST_SUITE
