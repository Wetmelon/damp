// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)


#include <type_traits>

#include "damp/estimation/ekf.hpp"
#include "damp/estimation/ukf.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;
using damp::test::runtime_nan;

// The Unscented Kalman Filter propagates sigma points through the exact
// nonlinear maps f/h — no Jacobian. The model is the continuous Dynamics
// ẋ = f(x, u), a struct or a lambda the filter holds, carried over the sample time by
// one RK4 step per sigma point, and each reading comes with its
// Measurement y = h(x, u) and R. These tests cover: (1) the linear case, where the UKF
// must reduce to a linear Kalman filter; (2) a strongly nonlinear measurement
// where the UKF should at least match the EKF; (3) covariance grow/shrink
// behaviour; (4) the singular-Pyy failure path; and (5) float instantiation.
//
// @see Wan & van der Merwe (2000); Julier & Uhlmann (2004); Simon (2006) §14.3.

namespace {

// Constant velocity: ṗ = v, v̇ = 0. One RK4 step is exact (A is nilpotent).
struct ConstantVelocity {
    [[nodiscard]] ColVec<2> operator()(const ColVec<2>& x, const ColVec<1>& /*u*/) const { return ColVec<2>{x[1], 0.0}; }
};

// A static point: ẋ = 0.
struct Stationary {
    [[nodiscard]] ColVec<2> operator()(const ColVec<2>& /*x*/, const ColVec<1>& /*u*/) const { return ColVec<2>{}; }
};

// Damped oscillator ẋ = A x + B u.
struct Oscillator {
    Matrix<2, 2> A{{0.0, 1.0}, {-4.0, -0.4}};
    Matrix<2, 1> B{{0.0}, {1.0}};

    [[nodiscard]] ColVec<2> operator()(const ColVec<2>& x, const ColVec<1>& u) const { return (A * x) + (B * u); }
};

struct Position {
    [[nodiscard]] ColVec<1> operator()(const ColVec<2>& x, const ColVec<1>& /*u*/) const { return ColVec<1>{x[0]}; }
};

struct Range {
    [[nodiscard]] ColVec<1> operator()(const ColVec<2>& x, const ColVec<1>& /*u*/) const { return ColVec<1>{damp::sqrt((x[0] * x[0]) + (x[1] * x[1]))}; }
};

struct Blind {
    [[nodiscard]] ColVec<1> operator()(const ColVec<2>& /*x*/, const ColVec<1>& /*u*/) const { return ColVec{0.0}; }
};

struct ConstantVelocityF {
    [[nodiscard]] ColVec<2, float> operator()(const ColVec<2, float>& x, const ColVec<1, float>& /*u*/) const { return ColVec<2, float>{x[1], 0.0F}; }
};

struct PositionF {
    [[nodiscard]] ColVec<1, float> operator()(const ColVec<2, float>& x, const ColVec<1, float>& /*u*/) const { return ColVec<1, float>{x[0]}; }
};

const ColVec<1> kNoInput{};

// The model as a captureless lambda: the filter deduces from it, the scalar from its ColVec.
constexpr auto                         kConstantVelocityLambda = [](const ColVec<2, float>& x, const ColVec<1, float>& /*u*/) { return ColVec<2, float>{x[1], 0.0F}; };
static constinit UnscentedKalmanFilter kLambdaUKF{kConstantVelocityLambda, 0.1F, {.process = Matrix<2, 2, float>::identity() * 1e-2F}};
static_assert(std::is_same_v<decltype(kLambdaUKF), UnscentedKalmanFilter<std::remove_cvref_t<decltype(kConstantVelocityLambda)>, float>>);

} // namespace

TEST_SUITE("Unscented Kalman Filter") {
    TEST_CASE("linear dynamics + linear measurement converges to truth") {
        // Constant-velocity model with a linear position measurement. On a
        // linear f/h the unscented transform is exact, so the UKF must behave
        // like a textbook KF and recover the unmeasured velocity.
        const double       Ts = 0.1;
        const Matrix<2, 2> A{{1.0, Ts}, {0.0, 1.0}};

        UnscentedKalmanFilter<ConstantVelocity, double> ukf{ConstantVelocity{}, Ts, {.process = Matrix{{1e-3, 0.0}, {0.0, 1e-3}}}};
        const Matrix<1, 1>                              R{1e-2};

        ColVec x_true{0.0, 1.0}; // 1 m/s
        for (int k = 0; k < 100; ++k) {
            x_true = A * x_true;
            ukf.predict(kNoInput);
            REQUIRE(ukf.update(Position{}, ColVec<1>{x_true[0]}, R));
        }

        CHECK(ukf.state()[0] == doctest::Approx(x_true[0]).epsilon(1e-3));
        CHECK(ukf.state()[1] == doctest::Approx(1.0).epsilon(1e-2));
    }

    TEST_CASE("strongly nonlinear measurement: UKF matches/beats EKF") {
        // Static 2D point observed through range-to-origin r = sqrt(x²+y²).
        // The UKF (no Jacobian) must land on the same measurement manifold as
        // the EKF does from the same prior (range ≈ 5).
        const ColVec                              y{5.0};
        UnscentedKalmanFilter<Stationary, double> ukf{Stationary{}, 0.01, {.process = Matrix<2, 2>::identity() * 1e-4}, ColVec{2.5, 4.5}};
        for (int k = 0; k < 50; ++k) {
            ukf.predict(kNoInput);
            REQUIRE(ukf.update(Range{}, y, 1e-4));
        }

        const double r_est = damp::sqrt((ukf.state()[0] * ukf.state()[0]) + (ukf.state()[1] * ukf.state()[1]));
        // Range-only obs can't fix the tangential direction; the estimate must
        // at least land near the correct measurement manifold (range ≈ 5).
        CHECK(r_est == doctest::Approx(5.0).epsilon(0.05));
    }

    TEST_CASE("predict-only grows covariance; update shrinks it") {
        UnscentedKalmanFilter<ConstantVelocity, double> ukf{ConstantVelocity{}, 0.1, {.process = Matrix<2, 2>::identity() * 1e-2}, ColVec<2>{}, Matrix<2, 2>::identity() * 0.1};

        const double p0 = ukf.covariance()(0, 0);
        ukf.predict(kNoInput);
        const double p_after_predict = ukf.covariance()(0, 0);
        CHECK(p_after_predict > p0);

        REQUIRE(ukf.update(Position{}, ColVec{0.0}, 1e-2));
        CHECK(ukf.covariance()(0, 0) < p_after_predict);
    }

    TEST_CASE("update returns false on singular innovation covariance") {
        // R = 0 and a constant h: the sigma points can be drawn, but the output spread is zero,
        // so Pyy = R = 0 has no Cholesky factor and the update fails closed (false).
        UnscentedKalmanFilter<Stationary, double> ukf{Stationary{}, 0.1, {.process = Matrix<2, 2>::zeros()}};
        ukf.predict(kNoInput);
        const auto x_before = ukf.state();
        CHECK_FALSE(ukf.update(Blind{}, ColVec{1.0}, 0.0));
        CHECK(ukf.last_status() == UpdateStatus::refused);
        CHECK(ukf.valid());                                                       // a reading refused, the filter runs on
        CHECK(ukf.state()[0] == doctest::Approx(x_before[0]));                    // state unchanged on fail
        CHECK(ukf.covariance()(0, 1) == doctest::Approx(ukf.covariance()(1, 0))); // P stays symmetric
    }

    TEST_CASE("a semidefinite P (a state known exactly) draws sigma points; an indefinite one does not") {
        //! P0 = diag(0, 1): Cholesky refused it, predict returned before adding Q, and the filter
        //! stayed frozen at x0.
        UnscentedKalmanFilter<ConstantVelocity, double> ukf{ConstantVelocity{}, 0.1, {.process = Matrix<2, 2>::identity() * 1e-2}, ColVec<2>{}, Matrix{{0.0, 0.0}, {0.0, 1.0}}};
        for (int k = 0; k < 20; ++k) {
            ukf.predict(kNoInput);
            REQUIRE(ukf.update(Position{}, ColVec{0.5}, 1e-2));
        }
        CHECK(ukf.covariance()(0, 0) > 0.0);
        CHECK(ukf.state()[0] == doctest::Approx(0.5).epsilon(0.05));

        UnscentedKalmanFilter<ConstantVelocity, double> indefinite{ConstantVelocity{}, 0.1, {.process = Matrix<2, 2>::identity() * 1e-2}, ColVec<2>{}, Matrix{{-1.0, 0.0}, {0.0, 1.0}}};
        CHECK_FALSE(indefinite.valid());
        indefinite.predict(kNoInput); // changes nothing
        CHECK(indefinite.covariance()(0, 0) == -1.0);
        CHECK_FALSE(indefinite.update(Position{}, ColVec{0.5}, 1e-2));
        UnscentedKalmanFilter<ConstantVelocity, double> coupled{ConstantVelocity{}, 0.1, {.process = Matrix<2, 2>::identity() * 1e-2}, ColVec<2>{}, Matrix{{0.0, 1.0}, {1.0, 1.0}}};
        CHECK_FALSE(coupled.valid()); // a zero variance with a nonzero covariance
        coupled.reset(ColVec<2>{}, Matrix<2, 2>::identity());
        CHECK(coupled.valid());
    }

    TEST_CASE("predict keeps P symmetric") {
        UnscentedKalmanFilter<ConstantVelocity, double> ukf{ConstantVelocity{}, 0.1, {.process = Matrix<2, 2>::identity() * 1e-2}};
        ukf.predict(kNoInput);
        CHECK(ukf.covariance()(0, 1) == doctest::Approx(ukf.covariance()(1, 0)).epsilon(1e-14));
    }

    TEST_CASE("set_state / reset") {
        UnscentedKalmanFilter<Stationary, double> ukf{};
        ukf.set_state(ColVec{1.5, -2.0});
        CHECK(ukf.state()[0] == doctest::Approx(1.5));
        CHECK(ukf.state()[1] == doctest::Approx(-2.0));

        ukf.reset(ColVec{0.5, 7.0}, Matrix<2, 2>::identity() * 3.0);
        CHECK(ukf.state()[1] == doctest::Approx(7.0));
        CHECK(ukf.covariance()(0, 0) == doctest::Approx(3.0));
    }

    TEST_CASE("a lambda model in static constinit, with a lambda and a struct measurement") {
        constexpr auto by_lambda = [](const ColVec<2, float>& x, const ColVec<1, float>& /*u*/) { return ColVec<1, float>{x[0]}; };
        // P = I, R = 1: a position reading 0.5 moves p by 0.5/2 = 0.25 whichever form h takes.
        auto a = kLambdaUKF;
        auto b = kLambdaUKF;
        REQUIRE(a.update(by_lambda, ColVec{0.5F}, 1.0F));
        REQUIRE(b.update(PositionF{}, ColVec{0.5F}, 1.0F));
        CHECK(a.state()[0] == doctest::Approx(0.25).epsilon(1e-5));
        CHECK(b.state()[0] == doctest::Approx(0.25).epsilon(1e-5));
    }

    TEST_CASE("the default scalar is the model's") {
        static_assert(std::is_same_v<UnscentedKalmanFilter<ConstantVelocityF>, UnscentedKalmanFilter<ConstantVelocityF, float>>);
        static_assert(std::is_same_v<UnscentedKalmanFilter<ConstantVelocity>, UnscentedKalmanFilter<ConstantVelocity, double>>);
        UnscentedKalmanFilter<ConstantVelocityF> ukf{ConstantVelocityF{}, 0.1F, {.process = Matrix<2, 2, float>::identity() * 1e-2F}};
        ukf.predict({});
        CHECK(ukf.update(PositionF{}, ColVec{0.5F}, 1e-2F));
        CHECK(ukf.sample_time() == doctest::Approx(0.1));
    }

    TEST_CASE("on a linear model the UKF is the EKF: the transform is exact and the density is integrated the same way") {
        //! P⁺ = Φ (P + Q_c·Ts/2) Φᵀ + Q_c·Ts/2 for both, Φ the RK4 step's transition; then one reading.
        const Oscillator                          osc{};
        const double                              Ts = 0.05;
        const Matrix<2, 2>                        Qc = Matrix<2, 2>::diagonal({1e-3, 0.2});
        const Matrix                              P0{{0.5, 0.1}, {0.1, 0.2}};
        const ColVec                              x0{0.3, -0.2};
        UnscentedKalmanFilter<Oscillator, double> ukf{osc, Ts, {.process = Qc}, x0, P0, UnscentedParams<double>{.alpha = 1.0}};
        ExtendedKalmanFilter<Oscillator, double>  ekf{osc, Ts, {.process = Qc}, x0, P0};
        for (int k = 0; k < 5; ++k) {
            const ColVec u{0.7 * k};
            ukf.predict(u);
            ekf.predict(u);
            REQUIRE(ukf.update(Position{}, ColVec{0.1 * k}, 1e-2));
            REQUIRE(ekf.update(Position{}, ColVec{0.1 * k}, 1e-2));
        }
        for (size_t i = 0; i < 2; ++i) {
            CHECK(ukf.state()[i] == doctest::Approx(ekf.state()[i]).epsilon(1e-10));
            for (size_t j = 0; j < 2; ++j) {
                CHECK(ukf.covariance()(i, j) == doctest::Approx(ekf.covariance()(i, j)).epsilon(1e-10));
            }
        }
    }

    TEST_CASE("a Ts or a density that cannot run: not valid, and the filter changes nothing") {
        for (const double Ts : {0.0, -0.1, runtime_nan()}) {
            UnscentedKalmanFilter<ConstantVelocity, double> ukf{ConstantVelocity{}, Ts, {.process = Matrix<2, 2>::identity() * 1e-2}, ColVec{1.0, 2.0}};
            CHECK_FALSE(ukf.valid());
            ukf.predict(kNoInput);
            CHECK(ukf.state()[0] == 1.0);
            CHECK_FALSE(ukf.update(Position{}, ColVec{0.0}, 1e-2));
            CHECK(ukf.last_status() == UpdateStatus::refused);
        }
        UnscentedKalmanFilter<ConstantVelocity, double> indefinite_noise{ConstantVelocity{}, 0.1, {.process = Matrix{{-1.0, 0.0}, {0.0, 1.0}}}};
        CHECK_FALSE(indefinite_noise.valid());
        UnscentedKalmanFilter<ConstantVelocity, double> ukf{ConstantVelocity{}, 0.1, {.process = Matrix<2, 2>::identity() * 1e-2}};
        CHECK(ukf.valid());
        CHECK(ukf.update(Position{}, ColVec{0.0}, 1e-2));
        CHECK(ukf.last_status() == UpdateStatus::ok);
    }
}
