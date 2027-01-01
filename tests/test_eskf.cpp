// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <cmath>
#include <cstddef>
#include <numbers>

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/eskf.hpp"
#include "damp/estimation/sensor_fusion.hpp" // detail::kAttitudeTransitionPattern
#include "damp/estimation/update_status.hpp"
#include "damp/math/geometry.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/pattern_matrix.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_inf;
using damp::test::runtime_nan;

namespace {
template<size_t N>
[[nodiscard]] bool exactly_symmetric(const Matrix<N, N, double>& P) {
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = 0; j < i; ++j) {
            if (P(i, j) != P(j, i)) {
                return false;
            }
        }
    }
    return true;
}

/** @brief One reading of the first of two states, on its pattern. */
inline constexpr auto kOneReading = SparsityPattern<1, 2>{}.values(0, 0, 1, 1);

/** @brief The identity transition of six error states, on its pattern. */
inline constexpr auto kIdentity6 = SparsityPattern<6, 6>::identity();

} // namespace

constexpr double kPi = std::numbers::pi_v<double>;

// Type aliases for ESKF with 6-state error [δθ (3), δb_gyro (3)]
using Mat6d = Matrix<6, 6, double>;
using Mat3x6d = Matrix<3, 6, double>;

// Convenient aliases for the explicit Jacobian types
using PredictJac6 = ErrorStateJacobian<double, 6>;

TEST_SUITE("Error-State Kalman Filter (ESKF)") {
    // ESKF with 6D error state: [attitude(3), gyro_bias(3)]
    // Measurements: accelerometer (3D) + magnetometer (3D)

    TEST_CASE("predict G=I path matches F (P + Qc dt/2) F^T + Qc dt/2") {
        auto                              P0 = Mat6d::identity() * 0.2;
        auto                              Qc = Mat6d::identity() * 1e-3;
        ErrorStateKalmanFilter<6, double> eskf{{.Q = Qc}, design::InitialCovariance{.P0 = P0}};
        Mat6d                             F = Mat6d::identity();
        F(0, 0) = 0.99;
        F(0, 3) = -0.01;
        F(3, 3) = 1.0;
        const Mat6d  G = Mat6d::identity();
        const double dt = 0.01;
        eskf.predict(
            [F, G](double) -> PredictJac6 {
            return {F, G};
        },
            dt
        );
        const Mat6d half = Qc * (dt / 2.0);
        const Mat6d expect = F * (P0 + half) * F.t() + half;
        for (size_t i = 0; i < 6; ++i) {
            for (size_t j = 0; j < 6; ++j) {
                CHECK(eskf.covariance()(i, j) == doctest::Approx(expect(i, j)).epsilon(1e-12));
            }
        }
    }

    TEST_CASE("predict adds Q_c's symmetric part whatever G is: G = I, G = -I and F on its pattern agree") {
        //! The filter keeps ½(Q_c + Q_cᵀ) where Q_c is set. Before, G = I and F on its pattern added the
        //! symmetric part and any other G added G Q_c Gᵀ of Q_c as given, its lower triangle for G = -I.
        Mat6d Qc = Mat6d::identity() * 1e-3;
        Qc(1, 0) = 4e-4; // an asymmetric pair
        Qc(0, 1) = 0.0;
        const Mat6d                       P0 = Mat6d::identity() * 0.2;
        const Mat6d                       sym = (Qc + Qc.t()) * 0.5;
        ErrorStateKalmanFilter<6, double> by_identity{{.Q = Qc}, design::InitialCovariance{.P0 = P0}};
        ErrorStateKalmanFilter<6, double> by_minus{{.Q = Qc}, design::InitialCovariance{.P0 = P0}};
        ErrorStateKalmanFilter<6, double> by_pattern{{.Q = Qc}, design::InitialCovariance{.P0 = P0}};
        REQUIRE(by_identity.valid());
        CHECK(by_identity.process_noise() == sym);
        const double dt = 0.01;
        by_identity.predict([](double) { return PredictJac6{Mat6d::identity(), Mat6d::identity()}; }, dt);
        by_minus.predict([](double) { return PredictJac6{Mat6d::identity(), Mat6d::identity() * -1.0}; }, dt);
        by_pattern.predict(PatternMatrix<kIdentity6, double>{}, dt);
        const Mat6d expect = P0 + (sym * dt);
        for (size_t i = 0; i < 6; ++i) {
            for (size_t j = 0; j < 6; ++j) {
                CHECK(by_identity.covariance()(i, j) == doctest::Approx(expect(i, j)).epsilon(1e-14));
                CHECK(by_minus.covariance()(i, j) == doctest::Approx(expect(i, j)).epsilon(1e-14));
                CHECK(by_pattern.covariance()(i, j) == doctest::Approx(expect(i, j)).epsilon(1e-14));
            }
        }
        // A symmetric Q_c is kept as it is, to the bit.
        const Matrix<3, 3> Qs{{2.0, 0.3, -0.1}, {0.3, 1.0, 0.2}, {-0.1, 0.2, 3.0}};
        CHECK(ErrorStateKalmanFilter<3, double>{{.Q = Qs}, design::InitialCovariance{.P0 = Matrix<3, 3>::identity()}}.process_noise() == Qs);
    }

    TEST_CASE_TEMPLATE("the dense update and the update on H's pattern give the same gain and covariance", T, float, double) {
        //! Both run the Joseph form row by row from (I − K H) P (detail::joseph_update), H P formed once.
        const Matrix<6, 6, T> P0{
            {T(0.5), T(0.1), T(0), T(0.02), T(0), T(0)},
            {T(0.1), T(0.4), T(0.05), T(0), T(0.01), T(0)},
            {T(0), T(0.05), T(0.6), T(0), T(0), T(0.03)},
            {T(0.02), T(0), T(0), T(0.01), T(0), T(0)},
            {T(0), T(0.01), T(0), T(0), T(0.01), T(0)},
            {T(0), T(0), T(0.03), T(0), T(0), T(0.01)},
        };
        PatternMatrix<detail::kAttitudeVectorPattern, T> Hp{};
        mat::set_block<0, 0>(Hp, detail::skew_sym(Vec3<T>{T(0.1), T(-0.2), T(9.8)}));
        const Matrix<3, 6, T>        H = Hp.dense();
        const Matrix<3, 3, T>        R = Matrix<3, 3, T>::identity() * T(0.09);
        const ColVec<3, T>           nu{T(0.05), T(-0.02), T(0.01)};
        ErrorStateKalmanFilter<6, T> dense{{.Q = Matrix<6, 6, T>::identity()}, design::InitialCovariance{.P0 = P0}};
        ErrorStateKalmanFilter<6, T> sparse{{.Q = Matrix<6, 6, T>::identity()}, design::InitialCovariance{.P0 = P0}};
        dense.update_innovation(nu, H, R);
        REQUIRE(dense.last_status() == UpdateStatus::ok);
        sparse.update_innovation(nu, Hp, R);
        REQUIRE(sparse.last_status() == UpdateStatus::ok);
        const double tol = 64.0 * static_cast<double>(eps<T>());
        for (size_t i = 0; i < 6; ++i) {
            CHECK(static_cast<double>(dense.error_state()[i]) == doctest::Approx(static_cast<double>(sparse.error_state()[i])).epsilon(tol).scale(1e-3));
            for (size_t j = 0; j < 6; ++j) {
                CHECK(dense.covariance()(i, j) == dense.covariance()(j, i));
                CHECK(static_cast<double>(dense.covariance()(i, j)) == doctest::Approx(static_cast<double>(sparse.covariance()(i, j))).epsilon(tol).scale(1e-2));
            }
        }
    }

    TEST_CASE("ESKF initialization") {
        // Initialize with moderate uncertainty
        auto P0 = Mat6d::identity() * 0.1; // Initial covariance
        auto Q = Mat6d::identity() * 1e-6; // Process noise (gyro drift)

        ErrorStateKalmanFilter<6, double> eskf{{.Q = Q}, design::InitialCovariance{.P0 = P0}};

        CHECK(eskf.covariance()(0, 0) == doctest::Approx(0.1));
        CHECK(eskf.process_noise()(0, 0) == doctest::Approx(1e-6));
    }

    TEST_CASE_TEMPLATE("ESKF from its noise: the size and the scalar from Q, the covariance an option, and a Q replaced at run time", T, float, double) {
        const Matrix<2, 2, T>  Q{{static_cast<T>(1e-2), static_cast<T>(2e-3)}, {static_cast<T>(2e-3), static_cast<T>(3e-2)}};
        const Matrix<2, 2, T>  P0 = Matrix<2, 2, T>::identity() * static_cast<T>(0.1);
        ErrorStateKalmanFilter moved{design::KalmanNoise{.Q = Matrix<2, 2, T>::identity()}, design::InitialCovariance{.P0 = P0}};
        static_assert(damp::is_same_v<decltype(moved), ErrorStateKalmanFilter<2, T>>);
        CHECK(moved.covariance() == P0);
        CHECK(ErrorStateKalmanFilter{design::KalmanNoise{.Q = Q}}.covariance() == Matrix<2, 2, T>::identity());

        ErrorStateKalmanFilter built{design::KalmanNoise{.Q = Q}, design::InitialCovariance{.P0 = P0}};
        CHECK(moved.set_process_noise(Q)); // off-diagonal entries where there were none
        CHECK(moved.process_noise() == Q);
        const auto run = [&] {
            for (auto* f : {&moved, &built}) {
                f->predict(Matrix<2, 2, T>{{T{1}, static_cast<T>(0.1)}, {T{0}, T{1}}}, static_cast<T>(0.1));
            }
            CHECK(moved.covariance() == built.covariance());
        };
        run();
        CHECK_FALSE(moved.set_process_noise(Q * T{-1}));
        CHECK_FALSE(moved.set_process_noise(Q * runtime_nan<T>()));
        CHECK(moved.process_noise() == Q);
        CHECK(moved.valid());
        run();
    }

    TEST_CASE("ESKF covariance re-initialization") {
        auto P0 = Mat6d::identity() * 0.1;
        auto Q = Mat6d::identity() * 1e-6;

        ErrorStateKalmanFilter<6, double> eskf{{.Q = Q}, design::InitialCovariance{.P0 = P0}};

        // Reset covariance (e.g., after significant disturbance)
        auto P_reset = Mat6d::identity() * 0.2;
        CHECK(eskf.reset(ColVec<6>{}, P_reset));
        CHECK(eskf.covariance()(0, 0) == doctest::Approx(0.2));
        CHECK(eskf.error_state()[0] == 0.0);
        CHECK(eskf.process_noise()(0, 0) == doctest::Approx(1e-6)); // Q_c stays
    }

    TEST_CASE("ESKF set_error_state bounds the correction before injection") {
        // The ESKF estimates the correction δx; the nominal state lives outside
        // the filter. Before injecting δx into the nominal quaternion/biases, the
        // caller may need to cap a component (e.g. limit an attitude-error step so
        // a faulty measurement can't slew the quaternion). set_error_state is that
        // hook.
        auto                              P0 = Mat6d::identity() * 0.1;
        auto                              Q = Mat6d::identity() * 1e-6;
        ErrorStateKalmanFilter<6, double> eskf{{.Q = Q}, design::InitialCovariance{.P0 = P0}};

        // Hand-set a correction with an over-large attitude-error component.
        ColVec<6> dx{};
        dx[0] = 5.0; // unreasonably large attitude error [rad]
        CHECK(eskf.set_error_state(dx));
        CHECK(static_cast<double>(eskf.error_state()[0]) == doctest::Approx(5.0));

        // Clamp the single component the way a caller would before injection.
        const double cap = 0.1;
        if (eskf.error_state()[0] > cap) {
            dx[0] = cap;
            CHECK(eskf.set_error_state(dx));
        }
        CHECK(static_cast<double>(eskf.error_state()[0]) == doctest::Approx(cap));

        // reset_error_state still zeroes it afterward.
        eskf.reset_error_state();
        CHECK(static_cast<double>(eskf.error_state()[0]) == doctest::Approx(0.0));
    }

    TEST_CASE("ESKF predict step with proper gyro-bias coupling") {
        auto P0 = Mat6d::identity() * 0.1;
        auto Q = Mat6d::identity() * 1e-6;

        ErrorStateKalmanFilter<6, double> eskf{{.Q = Q}, design::InitialCovariance{.P0 = P0}};

        double dt = 0.01; // 10 ms

        // Proper F matrix for ESKF error dynamics:
        // δθ_dot ≈ -δb_g  (gyro bias error causes attitude error to grow)
        // δb_g_dot ≈ 0    (bias is approximately constant)
        //
        // Discrete-time: F = I + dt * A, where A has -I in the (attitude, gyro_bias) block
        auto F = Mat6d::identity();
        // Gyro bias error propagates into attitude error
        F(0, 3) = -dt; // δb_gx → δθ_x
        F(1, 4) = -dt; // δb_gy → δθ_y
        F(2, 5) = -dt; // δb_gz → δθ_z

        auto G = Mat6d::identity() * 0.01;

        // Return explicit ErrorStateJacobian type (concept-checked)
        auto propagate = [F, G](double) -> PredictJac6 {
            return {.F = F, .G = G};
        };

        double P_before = eskf.covariance()(0, 0);
        eskf.predict(propagate, dt);
        double P_after = eskf.covariance()(0, 0);

        // Covariance should grow due to process noise
        CHECK(P_after > P_before * 0.99);

        // Cross-covariance between attitude and gyro bias should be non-zero
        // This shows the coupling is working
        double P_03 = eskf.covariance()(0, 3);
        CHECK(P_03 != doctest::Approx(0.0).epsilon(1e-10));
    }

    TEST_CASE("ESKF measurement update (accel + mag correction)") {
        auto P0 = Mat6d::identity() * 0.1;
        auto Q = Mat6d::identity() * 1e-6;
        auto R = Mat6d::identity() * 0.01;

        ErrorStateKalmanFilter<6, double> eskf{{.Q = Q}, design::InitialCovariance{.P0 = P0}};

        // Measurements: accelerometer and magnetometer
        constexpr double g = 9.81;
        Vec3d            accel_meas{0.0, 0.0, g}; // Gravity pointing down (Z)
        Vec3d            mag_meas{0.0, 1.0, 0.0}; // Magnetic field along Y

        // Measurement Jacobian H (6x6)
        auto H = Mat6d{};
        // Accelerometer part (first 3 rows)
        H(0, 1) = -g; // δθ_y affects accel_x
        H(1, 0) = g;  // δθ_x affects accel_y
        // Magnetometer part (last 3 rows)
        H(3, 1) = -1.0; // δθ_y affects mag_x
        H(4, 0) = 1.0;  // δθ_x affects mag_y

        // Predicted measurements (from nominal state - assuming upright)
        Vec3d     accel_pred{0.0, 0.0, 9.81};
        Vec3d     mag_pred{0.0, 1.0, 0.0};
        ColVec<6> y_pred{accel_pred[0], accel_pred[1], accel_pred[2], mag_pred[0], mag_pred[1], mag_pred[2]};

        // The reading linearized at the nominal state: ν = y − ŷ and H.
        ColVec<6> y{accel_meas[0], accel_meas[1], accel_meas[2], mag_meas[0], mag_meas[1], mag_meas[2]};
        eskf.update_innovation(y - y_pred, H, R);
        REQUIRE(eskf.last_status() == UpdateStatus::ok);

        // Error state should remain small (no significant error detected)
        auto err_state = eskf.error_state();
        CHECK(std::abs(static_cast<double>(err_state[0])) < 0.1); // Attitude errors small
        CHECK(std::abs(static_cast<double>(err_state[3])) < 0.1); // Gyro bias errors small

        // Covariance should shrink (measurement reduces uncertainty)
        CHECK(eskf.covariance()(0, 0) < static_cast<double>(P0(0, 0)));
    }

    TEST_CASE("ESKF with attitude error (detects misalignment)") {
        auto P0 = Mat6d::identity() * 0.1;
        auto Q = Mat6d::identity() * 1e-6;
        auto R = Mat6d::identity() * 0.01;

        ErrorStateKalmanFilter<6, double> eskf{{.Q = Q}, design::InitialCovariance{.P0 = P0}};

        // Simulated scenario: nominal attitude is tilted, sensors say upright
        // This simulates a gyro drift that caused attitude error
        constexpr double g = 9.81;

        // Correct H matrix for accel + mag
        auto H = Mat6d{};
        H(0, 1) = -g;   // δθ_y affects accel_x
        H(1, 0) = g;    // δθ_x affects accel_y
        H(3, 1) = -1.0; // δθ_y affects mag_x
        H(4, 0) = 1.0;  // δθ_x affects mag_y


        // Measurements: upright
        Vec3d accel_meas{0.0, 0.0, 9.81};
        Vec3d mag_meas{0.0, 1.0, 0.0};

        // Predicted: tilted (wrong)
        double tilt_angle = 5.0 * kPi / 180.0; // 5 degrees
        Vec3d  accel_pred{
            9.81 * std::sin(tilt_angle),
            0.0,
            9.81 * std::cos(tilt_angle)
        };
        Vec3d mag_pred{
            -std::sin(tilt_angle),
            1.0,
            0.0
        };
        ColVec<6> y_pred{accel_pred[0], accel_pred[1], accel_pred[2], mag_pred[0], mag_pred[1], mag_pred[2]};

        // The reading linearized at the nominal state: ν = y − ŷ and H.
        ColVec<6> y{accel_meas[0], accel_meas[1], accel_meas[2], mag_meas[0], mag_meas[1], mag_meas[2]};
        eskf.update_innovation(y - y_pred, H, R);
        REQUIRE(eskf.last_status() == UpdateStatus::ok);

        // Error state should detect the tilt error
        auto err_state = eskf.error_state();
        CHECK(std::abs(static_cast<double>(err_state[1])) > 0.001); // Should detect pitch/roll error
    }

    TEST_CASE("ESKF ticks under constant evaluation") {
        static_assert([] {
            ErrorStateKalmanFilter eskf{design::KalmanNoise{.Q = diag(1e-2, 1e-2)}, design::InitialCovariance{.P0 = diag(1.0, 1.0)}};
            for (int k = 0; k < 3; ++k) {
                eskf.predict([](double dt) -> ErrorStateJacobian<double, 2> { return {.F = Matrix{{1.0, dt}, {0.0, 1.0}}, .G = Matrix<2, 2>::identity()}; }, 0.1);
                eskf.update_innovation(ColVec{0.5}, Matrix{{1.0, 0.0}}, Matrix{{1e-4}}); // δx₀ = 0.5 read
            }
            return eskf.last_status() == UpdateStatus::ok && damp::abs(eskf.error_state()[0] - 0.5) < 1e-3 && eskf.covariance()(0, 0) < 1e-3;
        }());
    }

    TEST_CASE("ESKF cycle: predict then update") {
        auto P0 = Mat6d::identity() * 0.1;
        auto Q = Mat6d::identity() * 1e-7;
        auto R = Mat6d::identity() * 0.001;

        ErrorStateKalmanFilter<6, double> eskf{{.Q = Q}, design::InitialCovariance{.P0 = P0}};

        double dt = 0.01;

        // Propagation Jacobians (simple model)
        auto F = Mat6d::identity();
        F(0, 0) = 0.99;
        F(1, 1) = 0.99;
        F(2, 2) = 0.99;
        F(3, 3) = 0.999;
        F(4, 4) = 0.999;
        F(5, 5) = 0.999;

        auto G = Mat6d::identity() * 0.1;

        // Return explicit ErrorStateJacobian type (concept-checked)
        auto propagate = [F, G](double) -> PredictJac6 {
            return {.F = F, .G = G};
        };

        // Measurement - correct H for accel + mag
        constexpr double g = 9.81;
        auto             H = Mat6d{};
        H(0, 1) = -g;   // δθ_y affects accel_x
        H(1, 0) = g;    // δθ_x affects accel_y
        H(3, 1) = -1.0; // δθ_y affects mag_x
        H(4, 0) = 1.0;  // δθ_x affects mag_y

        Vec3d     accel_meas{0.0, 0.0, g};
        Vec3d     mag_meas{0.0, 1.0, 0.0};
        Vec3d     accel_pred{0.0, 0.0, g};
        Vec3d     mag_pred{0.0, 1.0, 0.0};
        ColVec<6> y_pred{accel_pred[0], accel_pred[1], accel_pred[2], mag_pred[0], mag_pred[1], mag_pred[2]};

        // The reading linearized at the nominal state: ν = y − ŷ and H.
        ColVec<6> y{accel_meas[0], accel_meas[1], accel_meas[2], mag_meas[0], mag_meas[1], mag_meas[2]};

        // Run several iterations
        for (int i = 0; i < 5; ++i) {
            eskf.predict(propagate, dt);
            eskf.update_innovation(y - y_pred, H, R);
            REQUIRE(eskf.last_status() == UpdateStatus::ok);

            // Error state should stay bounded
            auto err = eskf.error_state();
            for (size_t j = 0; j < 6; ++j) {
                CHECK(std::abs(static_cast<double>(err[j])) < 0.5);
            }
        }

        // Covariance should converge to stable value
        double final_P_00 = eskf.covariance()(0, 0);
        CHECK(final_P_00 > 0.0);
        CHECK(final_P_00 < static_cast<double>(P0(0, 0))); // Should have reduced uncertainty
    }

    TEST_CASE("ESKF predict carries an uninjected error mean through F") {
        // δx after an update but before injection is the error mean; predict must
        // propagate it with F, or the next update stacks on a stale correction.
        ErrorStateKalmanFilter<2, double> eskf{{.Q = Matrix<2, 2>::identity() * 1e-3}, design::InitialCovariance{.P0 = Matrix<2, 2>::identity()}};

        const Matrix H{{0.0, 1.0}};
        eskf.update_innovation(ColVec{0.5}, H, Matrix<1, 1>{0.1});
        REQUIRE(eskf.last_status() == UpdateStatus::ok);
        const ColVec<2> dx = eskf.error_state();
        REQUIRE(dx[1] != 0.0);

        const Matrix                      F{{1.0, 0.1}, {0.0, 1.0}};
        ErrorStateKalmanFilter<2, double> with_g = eskf;
        eskf.predict([&](double) { return F; }, 0.1); // F alone: G = I
        with_g.predict([&](double) { return ErrorStateJacobian<double, 2>{F, Matrix<2, 2>::identity()}; }, 0.1);
        CHECK((eskf.covariance() - with_g.covariance()).norm() <= 1e-15);
        CHECK(eskf.error_state() == with_g.error_state());
        const ColVec<2> expected = F * dx;
        CHECK(eskf.error_state()[0] == doctest::Approx(expected[0]));
        CHECK(eskf.error_state()[1] == doctest::Approx(expected[1]));
    }

    TEST_CASE_TEMPLATE("predict(F, dt) and predict({.F, .G}, dt) are the callable's form with F given, and refuse what it refuses", T, float, double) {
        const Matrix<3, 3, T>        F{{T{1}, static_cast<T>(0.1), T{0}}, {T{0}, T{1}, static_cast<T>(0.1)}, {T{0}, T{0}, static_cast<T>(0.98)}};
        const Matrix<3, 3, T>        G{{T{1}, T{0}, T{0}}, {static_cast<T>(0.5), T{1}, T{0}}, {T{0}, T{0}, T{2}}};
        const Matrix<3, 3, T>        Qc{{static_cast<T>(0.3), static_cast<T>(0.01), T{0}}, {static_cast<T>(0.01), static_cast<T>(0.2), T{0}}, {T{0}, T{0}, static_cast<T>(0.1)}};
        ErrorStateKalmanFilter<3, T> by_fn{{.Q = Qc}, design::InitialCovariance{.P0 = Matrix<3, 3, T>::identity()}};
        by_fn.update_innovation(ColVec{T{0.5}}, Matrix<1, 3, T>{{T{1}, T{0}, T{0}}}, Matrix<1, 1, T>{static_cast<T>(0.1)});
        REQUIRE(by_fn.last_status() == UpdateStatus::ok);
        ErrorStateKalmanFilter<3, T> by_f = by_fn;
        ErrorStateKalmanFilter<3, T> by_fg = by_fn;
        ErrorStateKalmanFilter<3, T> by_fn_g = by_fn;
        const T                      dt = static_cast<T>(0.01);

        by_fn.predict([&](T) { return F; }, dt);
        by_f.predict(F, dt);
        // two inlined copies of one formula: to a few ulps, as fused multiply-adds and fast-math round them
        CHECK(damp::test::within_ulps(by_f.error_state(), by_fn.error_state()));
        CHECK(damp::test::within_ulps(by_f.covariance(), by_fn.covariance()));
        CHECK(by_f.last_status() == UpdateStatus::ok);

        by_fn_g.predict([&](T) { return ErrorStateJacobian<T, 3>{.F = F, .G = G}; }, dt);
        by_fg.predict({.F = F, .G = G}, dt);
        CHECK(damp::test::within_ulps(by_fg.error_state(), by_fn_g.error_state()));
        CHECK(damp::test::within_ulps(by_fg.covariance(), by_fn_g.covariance()));

        const ColVec<3, T>    held_x = by_f.error_state();
        const Matrix<3, 3, T> held_P = by_f.covariance();
        by_f.predict(F, -dt);
        CHECK(by_f.last_status() == UpdateStatus::refused);
        by_fg.predict({.F = F, .G = G}, runtime_nan<T>());
        CHECK(by_fg.last_status() == UpdateStatus::refused);
        CHECK(by_f.error_state() == held_x);
        CHECK(by_f.covariance() == held_P);
    }

    TEST_CASE("ESKF reset_error_state keeps P exactly symmetric") {
        const Matrix                      P{{2.3, 0.37, -0.19}, {0.37, 1.7, 0.29}, {-0.19, 0.29, 0.93}};
        ErrorStateKalmanFilter<3, double> eskf{{.Q = Matrix<3, 3>::identity()}, design::InitialCovariance{.P0 = P}};
        const Vec3<double>                dth{0.031, -0.017, 0.043};
        Matrix<3, 3>                      G = detail::attitude_reset_jacobian(dth);
        G(0, 2) += 0.013; // generic (non-attitude) reset coupling
        for (int k = 0; k < 20; ++k) {
            eskf.reset_error_state(G);
        }
        CHECK(exactly_symmetric(eskf.covariance()));
    }

    TEST_CASE("ESKF attitude reset Jacobian is I - 1/2 [dtheta]x") {
        const Vec3<double> dth{0.2, -0.1, 0.3};
        const auto         G = detail::attitude_reset_jacobian(dth);
        const Vec3<double> w{0.7, 0.4, -0.5};
        // G w = w − ½ δθ × w
        const Vec3<double> Gw = G * w;
        const Vec3<double> ref = w - (dth.cross(w) * 0.5);
        for (size_t i = 0; i < 3; ++i) {
            CHECK(Gw[i] == doctest::Approx(ref[i]));
        }
    }

    TEST_CASE_TEMPLATE("the noise a predict adds follows its dt: a late or missed sample, not the design's rate", T, float, double) {
        //! Q was a covariance per step of the design's Ts while predict took a dt: a step of 2 Ts
        //! added the noise of one. With F = I the noise added is Q_c·dt exactly, whatever dt is.
        const Matrix<6, 6, T>                                Qc = Matrix<6, 6, T>::diagonal({T{1}, T{2}, T{3}, static_cast<T>(0.1), static_cast<T>(0.2), static_cast<T>(0.3)});
        const Matrix<6, 6, T>                                P0 = Matrix<6, 6, T>::identity();
        PatternMatrix<detail::kAttitudeTransitionPattern, T> F{}; // the identity: no coupling
        for (const T dt : {static_cast<T>(0.005), static_cast<T>(0.01), static_cast<T>(0.02)}) {
            ErrorStateKalmanFilter<6, T> eskf{{.Q = Qc}, design::InitialCovariance{.P0 = P0}};
            eskf.predict(F, dt);
            for (size_t i = 0; i < 6; ++i) {
                CHECK(eskf.covariance()(i, i) == doctest::Approx(static_cast<double>(T{1} + (Qc(i, i) * dt))).epsilon(static_cast<double>(8 * eps<T>())));
            }
        }

        // Ten ticks that jitter by ±20 % add what ten even ticks add over the same time.
        ErrorStateKalmanFilter<6, T> even{{.Q = Qc}, design::InitialCovariance{.P0 = P0}};
        ErrorStateKalmanFilter<6, T> jittered{{.Q = Qc}, design::InitialCovariance{.P0 = P0}};
        for (int k = 0; k < 10; ++k) {
            even.predict(F, static_cast<T>(0.01));
            jittered.predict(F, static_cast<T>((k % 2 == 0) ? 0.008 : 0.012));
        }
        for (size_t i = 0; i < 6; ++i) {
            CHECK(jittered.covariance()(i, i) == doctest::Approx(static_cast<double>(even.covariance()(i, i))).epsilon(static_cast<double>(64 * eps<T>())));
        }

        // A dt that is not finite or is negative changes nothing, and is refused.
        ErrorStateKalmanFilter<6, T> held{{.Q = Qc}, design::InitialCovariance{.P0 = P0}};
        for (const T bad : {T{-1}, runtime_nan<T>(), runtime_inf<T>()}) {
            held.predict(F, bad);
            held.predict([](T) { return ErrorStateJacobian<T, 6>{.F = Matrix<6, 6, T>::identity() * T{2}, .G = Matrix<6, 6, T>::identity()}; }, bad);
            CHECK(held.covariance()(0, 0) == T{1});
            CHECK(held.last_status() == UpdateStatus::refused);
        }
    }

    TEST_CASE("the attitude design's density, integrated over a step: the random walk's covariance, Q_θb exact") {
        //! The attitude error δθ̇ = −δb_g + w_g with δḃ_g = w_bg, integrated over dt from zero:
        //! σ_g²/2 dt + σ_bg² dt³/3 on δθ (the trapezoid gives dt³/2), −σ_bg² dt²/2 between, σ_bg² dt on δb_g.
        //! σ_g is a one-sided amplitude density, so its intensity is σ_g²/2; σ_bg is a walk's coefficient.
        const double sg = 0.01;
        const double sbg = 0.5; // large, so the dt³ term is seen
        const double dt = 0.1;
        const auto   design = design::eskf_imu({.gyro_density = sg, .gyro_bias_walk = sbg, .accel_std = 1.0, .initial_attitude_std = 0.0, .initial_gyro_bias_std = 0.0});
        REQUIRE(design.success);
        ErrorStateKalmanFilter<6, double>                         eskf{design};
        PatternMatrix<detail::kAttitudeTransitionPattern, double> F{};
        mat::at<0, 3>(F) = -dt;
        mat::at<1, 4>(F) = -dt;
        mat::at<2, 5>(F) = -dt;
        eskf.predict(F, dt);
        const auto& P = eskf.covariance();
        CHECK(P(0, 0) == doctest::Approx((sg * sg / 2.0 * dt) + (sbg * sbg * dt * dt * dt / 2.0)).epsilon(1e-12));
        CHECK(P(0, 3) == doctest::Approx(-sbg * sbg * dt * dt / 2.0).epsilon(1e-12));
        CHECK(P(3, 3) == doctest::Approx(sbg * sbg * dt).epsilon(1e-12));
        CHECK(P(0, 1) == 0.0);
    }

    TEST_CASE_TEMPLATE("an innovation that is not finite is refused, δx and P bit for bit", T, float, double) {
        ErrorStateKalmanFilter<2, T>  eskf{{.Q = Matrix<2, 2, T>::identity()}, design::InitialCovariance{.P0 = Matrix<2, 2, T>::identity()}};
        const Matrix<1, 2, T>         H{{T{1}, T{0}}};
        PatternMatrix<kOneReading, T> Hp{};
        mat::at<0, 0>(Hp) = T{1};
        const auto refused = [&](const auto& H_bad, T bad) { // after a good reading, so the refusal must write the status
            eskf.update_innovation(ColVec<1, T>{static_cast<T>(0.5)}, H, Matrix<1, 1, T>{T{1}});
            REQUIRE(eskf.last_status() == UpdateStatus::ok);
            const auto dx = eskf.error_state();
            const auto P = eskf.covariance();
            eskf.update_innovation(ColVec<1, T>{bad}, H_bad, Matrix<1, 1, T>{T{1}});
            CHECK(eskf.last_status() == UpdateStatus::refused);
            CHECK((eskf.error_state() - dx).norm() == T{0});
            CHECK((eskf.covariance() - P).norm() == T{0});
        };
        for (const T bad : {runtime_nan<T>(), runtime_inf<T>(), -runtime_inf<T>()}) {
            refused(H, bad);
            refused(Hp, bad);
        }
    }
}

TEST_CASE("design::eskf_marg matches expected covariances") {
    constexpr double gyro_density = 0.01;
    constexpr double accel_std = 1.0; // the 1σ of one reading
    constexpr double mag_std = 0.1;
    constexpr double gyro_bias_walk = 0.001;
    constexpr double initial_attitude_std = 0.1;
    constexpr double initial_gyro_bias_std = 0.01;

    constexpr auto result = design::eskf_marg({.gyro_density = gyro_density, .gyro_bias_walk = gyro_bias_walk, .accel_std = accel_std, .mag_std = mag_std, .initial_attitude_std = initial_attitude_std, .initial_gyro_bias_std = initial_gyro_bias_std});
    static_assert(result.success);
    static_assert(result.status == design::DesignStatus::ok);

    // The densities on δθ̇ and δḃ_g: the filter integrates them over each step's dt.
    constexpr double sg2 = gyro_density * gyro_density / 2.0; // a one-sided amplitude density: half its square
    constexpr double sbg2 = gyro_bias_walk * gyro_bias_walk;
    for (size_t i = 0; i < 3; ++i) {
        CHECK(result.Q(i, i) == doctest::Approx(sg2).epsilon(1e-12));
        CHECK(result.Q(i + 3, i + 3) == doctest::Approx(sbg2).epsilon(1e-12));
        CHECK(result.Q(i, i + 3) == 0.0);
    }

    // The readings' variances, with no Ts scaling.
    constexpr double expected_accel_var = accel_std * accel_std;
    constexpr double expected_mag_var = mag_std * mag_std;
    CHECK(doctest::Approx(result.R(0, 0)).epsilon(1e-10) == expected_accel_var);
    CHECK(doctest::Approx(result.R(1, 1)).epsilon(1e-10) == expected_accel_var);
    CHECK(doctest::Approx(result.R(2, 2)).epsilon(1e-10) == expected_accel_var);
    CHECK(doctest::Approx(result.R(3, 3)).epsilon(1e-10) == expected_mag_var);
    CHECK(doctest::Approx(result.R(4, 4)).epsilon(1e-10) == expected_mag_var);
    CHECK(doctest::Approx(result.R(5, 5)).epsilon(1e-10) == expected_mag_var);

    constexpr double expected_attitude_var = initial_attitude_std * initial_attitude_std;
    constexpr double expected_bias_init_var = initial_gyro_bias_std * initial_gyro_bias_std;
    CHECK(doctest::Approx(result.P0(0, 0)).epsilon(1e-10) == expected_attitude_var);
    CHECK(doctest::Approx(result.P0(1, 1)).epsilon(1e-10) == expected_attitude_var);
    CHECK(doctest::Approx(result.P0(2, 2)).epsilon(1e-10) == expected_attitude_var);
    CHECK(doctest::Approx(result.P0(3, 3)).epsilon(1e-10) == expected_bias_init_var);
    CHECK(doctest::Approx(result.P0(4, 4)).epsilon(1e-10) == expected_bias_init_var);
    CHECK(doctest::Approx(result.P0(5, 5)).epsilon(1e-10) == expected_bias_init_var);
}

TEST_CASE("design::eskf_imu matches expected covariances (NY=3)") {
    constexpr double gyro_density = 0.01;
    constexpr double accel_std = 1.0;
    constexpr double gyro_bias_walk = 0.001;

    constexpr auto result = design::eskf_imu({.gyro_density = gyro_density, .gyro_bias_walk = gyro_bias_walk, .accel_std = accel_std});
    static_assert(result.success);

    constexpr double expected_accel_var = accel_std * accel_std;
    CHECK(result.Q(0, 0) == doctest::Approx(gyro_density * gyro_density / 2.0).epsilon(1e-12));
    CHECK(result.Q(3, 3) == doctest::Approx(gyro_bias_walk * gyro_bias_walk).epsilon(1e-12));
    CHECK(doctest::Approx(result.R(0, 0)).epsilon(1e-10) == expected_accel_var);
    CHECK(doctest::Approx(result.R(2, 2)).epsilon(1e-10) == expected_accel_var);
    CHECK(result.R.rows() == 3);
    CHECK(result.R.cols() == 3);
    CHECK(result.P0(0, 0) == doctest::Approx(0.01)); // the default initial attitude, 0.1 rad

    // A float design from a float noise struct.
    constexpr auto in_float = design::eskf_imu(design::AttitudeNoise<float>{.gyro_density = 0.01F, .accel_std = 1.0F});
    static_assert(damp::is_same_v<damp::remove_cvref_t<decltype(in_float.Q(0, 0))>, float> && in_float.success);
}

TEST_CASE("design::eskf_imu / eskf_marg refuse a reading with no noise, and a noise that is not finite") {
    // R = 0 with the rank-2 attitude Jacobian [a]× leaves S singular: every update would fail.
    CHECK(design::eskf_imu({.gyro_density = 0.003, .gyro_bias_walk = 1e-4}).status == design::DesignStatus::bad_weights);
    CHECK_FALSE(design::eskf_marg({.gyro_density = 0.003, .gyro_bias_walk = 1e-4, .mag_std = 0.3}).success);
    CHECK_FALSE(design::eskf_marg({.gyro_density = 0.003, .gyro_bias_walk = 1e-4, .accel_std = 0.3}).success);
    CHECK(design::eskf_imu({.gyro_density = 0.0, .accel_std = 0.3}).success);                    // zero process noise, given, is a valid model
    CHECK(design::eskf_imu({.gyro_density = 0.003, .accel_std = 0.3, .mag_std = -1.0}).success); // eskf_imu reads no magnetometer
    for (const double bad : {runtime_nan(), runtime_inf(), -1.0}) {
        CHECK(design::eskf_imu({.gyro_density = bad, .accel_std = 0.3}).status == design::DesignStatus::bad_weights);
        CHECK(design::eskf_imu({.gyro_density = 0.003, .accel_std = 0.3, .initial_attitude_std = bad}).status == design::DesignStatus::bad_weights);
        CHECK(design::eskf_marg({.gyro_density = 0.003, .accel_std = 0.3, .mag_std = bad}).status == design::DesignStatus::bad_weights);
    }
}

TEST_CASE("ESKFResult::as<U>() conversion") {
    constexpr auto eskf_d = design::eskf_marg({.gyro_density = 0.01, .gyro_bias_walk = 0.001, .accel_std = 1.0, .mag_std = 0.1});
    constexpr auto eskf_f = eskf_d.as<float>();
    static_assert(eskf_f.success);
    static_assert(eskf_f.status == design::DesignStatus::ok);
    CHECK(eskf_f.success);
    CHECK(eskf_f.Q(0, 0) > 0.0f);
    CHECK(eskf_f.R(0, 0) > 0.0f);
}

TEST_CASE("ErrorStateKalmanFilter: valid(), last_status(), and an invalid filter changes nothing") {
    using F = ErrorStateKalmanFilter<2, double>;
    const Matrix<2, 2> H2 = Matrix<2, 2>::identity();
    F                  eskf{{.Q = Matrix<2, 2>::identity() * 1e-3}, design::InitialCovariance{.P0 = Matrix<2, 2>::identity()}};
    REQUIRE(eskf.valid());
    eskf.update_innovation(ColVec{0.5, 0.0}, H2, Matrix<2, 2>::identity());
    CHECK(eskf.last_status() == UpdateStatus::ok);
    eskf.update_innovation(ColVec{0.5, 0.0}, H2, Matrix<2, 2>::identity() * -10.0); // S not positive definite
    CHECK(eskf.last_status() == UpdateStatus::refused);
    CHECK(eskf.valid()); // a refused reading leaves the filter running
    const auto dx = eskf.error_state();
    const auto P = eskf.covariance();
    eskf.reset(); // the status forgotten, δx and P kept
    CHECK(eskf.last_status() == UpdateStatus::ok);
    CHECK((eskf.error_state() - dx).norm() == 0.0);
    CHECK((eskf.covariance() - P).norm() == 0.0);

    const F default_built{};
    CHECK_FALSE(default_built.valid());

    for (const double bad : {runtime_nan(), -1.0}) {
        const F bad_noise{{.Q = Matrix<2, 2>::identity() * bad}, design::InitialCovariance{.P0 = Matrix<2, 2>::identity()}};
        CHECK_FALSE(bad_noise.valid());
        F bad_prior{{.Q = Matrix<2, 2>::identity()}, design::InitialCovariance{.P0 = Matrix<2, 2>::identity() * bad}};
        CHECK_FALSE(bad_prior.valid());
        CHECK(bad_prior.reset(ColVec<2>{}, Matrix<2, 2>::identity()));
        CHECK(bad_prior.valid());
    }

    // A failed design at run time: not valid, predict and updates change nothing.
    const auto                        failed = design::eskf_imu({.gyro_density = runtime_nan(), .accel_std = 0.3});
    ErrorStateKalmanFilter<6, double> from_failed{failed};
    CHECK_FALSE(from_failed.valid());
    const double p00 = from_failed.covariance()(0, 0);
    from_failed.predict([](double) { return ErrorStateJacobian<double, 6>{.F = Matrix<6, 6>::identity() * 2.0, .G = Matrix<6, 6>::identity()}; }, 0.01);
    CHECK(from_failed.covariance()(0, 0) == p00);
    Matrix<3, 6> H{};
    H(0, 0) = 1.0;
    from_failed.update_innovation(ColVec{1.0, 0.0, 0.0}, H, Matrix<3, 3>::identity());
    CHECK(from_failed.last_status() == UpdateStatus::refused);
    CHECK(from_failed.error_state()[0] == 0.0);
}
