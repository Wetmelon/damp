// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// A discrete model xₖ₊₁ = f(xₖ, uₖ) in ExtendedKalmanFilter and UnscentedKalmanFilter (#527): a
// model with a member sample_time(), or a lambda in DiscreteModel. predict steps it as it is, with
// P ← F P Fᵀ + Q_d, Q_d a covariance per step, and the filter's Ts the model's.

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <type_traits>
#include <vector>

#include "damp/backend.hpp"
#include "damp/estimation/ekf.hpp"
#include "damp/estimation/ukf.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/simulation/smoother.hpp"
#include "damp/systems/dynamics.hpp"
#include "damp/systems/model_concepts.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_nan;
using damp::test::within_ulps;

namespace {

// A cart's position and speed, stepped by an exact discretization written by hand: x⁺ = F x + G u.
template<typename T>
struct LinearStep {
    T dt{static_cast<T>(0.01)};

    [[nodiscard]] constexpr Matrix<2, 2, T> F() const { return Matrix{{T{1}, dt}, {T{0}, static_cast<T>(0.98)}}; }
    [[nodiscard]] constexpr Matrix<2, 1, T> G() const { return Matrix{{T{0}}, {dt}}; }

    constexpr ColVec<2, T>              operator()(const ColVec<2, T>& x, const ColVec<1, T>& u) const { return (F() * x) + (G() * u); }
    constexpr DynamicsJacobian<2, 1, T> jacobian(const ColVec<2, T>& /*x*/, const ColVec<1, T>& /*u*/) const { return {.A = F(), .B = G()}; }
    [[nodiscard]] constexpr T           sample_time() const { return dt; }
};

// The same step without a Jacobian or a period: DiscreteModel gives it one, and the filter takes central differences.
constexpr auto kLinearLambda = [](const ColVec<2, float>& x, const ColVec<1, float>& u) {
    return ColVec{x[0] + (0.01F * x[1]), (0.98F * x[1]) + (0.01F * u[0])};
};

// A pendulum stepped by semi-implicit Euler, θ from the bottom: a model that is discrete as written.
template<typename T>
struct PendulumStep {
    T dt{static_cast<T>(0.01)};

    constexpr ColVec<2, T> operator()(const ColVec<2, T>& x, const ColVec<1, T>& u) const {
        const T w = x[1] + (dt * ((static_cast<T>(-9.81) * damp::sin(x[0])) + u[0]));
        return {x[0] + (dt * w), w};
    }
    [[nodiscard]] constexpr T sample_time() const { return dt; }
};

static_assert(DiscreteDynamics<LinearStep<float>, 2, 1, float>);
static_assert(AnalyticDynamics<DiscreteModel<LinearStep<float>>, 2, 1, float>);
static_assert(DiscreteDynamics<DiscreteModel<std::remove_cvref_t<decltype(kLinearLambda)>>, 2, 1, float>);
static_assert(!AnalyticDynamics<DiscreteModel<std::remove_cvref_t<decltype(kLinearLambda)>>, 2, 1, float>);
static_assert(!DiscreteDynamics<std::remove_cvref_t<decltype(kLinearLambda)>, 2, 1, float>);
static_assert(ExtendedKalmanFilter<LinearStep<float>>::discrete);
static_assert(!ExtendedKalmanFilter<std::remove_cvref_t<decltype(kLinearLambda)>>::discrete);

// A lambda in DiscreteModel, deduced and constant-initialized.
constexpr float                        kTs = 0.01F;
static constinit ExtendedKalmanFilter  kLambdaEkf{DiscreteModel{kLinearLambda, kTs}, {.Q = Matrix<2, 2, float>::identity() * 1e-6F}, design::InitialEstimate{0.1F, 0.0F}};
static constinit UnscentedKalmanFilter kLambdaUkf{DiscreteModel{kLinearLambda, kTs}, {.Q = Matrix<2, 2, float>::identity() * 1e-6F}, design::InitialEstimate{0.1F, 0.0F}};
static_assert(std::is_same_v<decltype(kLambdaEkf), ExtendedKalmanFilter<DiscreteModel<std::remove_cvref_t<decltype(kLinearLambda)>>, float>>);
static_assert(std::is_same_v<decltype(kLambdaUkf), UnscentedKalmanFilter<DiscreteModel<std::remove_cvref_t<decltype(kLinearLambda)>>, float>>);

// The Kalman time update of the step, by hand: x⁺ = F x + G u, P⁺ = F P Fᵀ + Q_d.
template<typename T>
struct Expected {
    ColVec<2, T>    x;
    Matrix<2, 2, T> P;
};

template<typename T>
[[nodiscard]] constexpr Expected<T> time_update(const LinearStep<T>& m, const ColVec<2, T>& x0, const Matrix<2, 2, T>& P0, const Matrix<2, 2, T>& Qd, const ColVec<1, T>& u) {
    return {.x = m(x0, u), .P = (m.F() * P0 * m.F().transpose()) + Qd};
}

} // namespace

TEST_SUITE("Discrete models in the EKF and UKF") {
    TEST_CASE_TEMPLATE("on a linear step the EKF's predict is the Kalman time update F P Fᵀ + Q_d, with the model's Jacobian", T, float, double) {
        const LinearStep<T>   m{};
        const Matrix<2, 2, T> Qd = Matrix{{static_cast<T>(1e-4), static_cast<T>(2e-5)}, {static_cast<T>(2e-5), static_cast<T>(3e-4)}};
        const Matrix<2, 2, T> P0 = Matrix{{static_cast<T>(0.5), static_cast<T>(0.1)}, {static_cast<T>(0.1), static_cast<T>(0.2)}};
        const ColVec<2, T>    x0{static_cast<T>(0.3), static_cast<T>(-0.2)};
        const ColVec<1, T>    u{static_cast<T>(0.7)};

        ExtendedKalmanFilter ekf{m, {.Q = Qd}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}};
        REQUIRE(ekf.valid());
        CHECK(ekf.sample_time() == m.dt);
        CHECK(ekf.process_noise() == Qd);
        const Expected<T> want = time_update(m, x0, P0, Qd, u);
        ekf.predict(u);
        CHECK(within_ulps(ekf.state(), want.x));
        CHECK(within_ulps(ekf.covariance(), want.P, T{16}));
    }

    TEST_CASE_TEMPLATE("on a linear step the UKF's predict is the same time update, its sigma points carried by one evaluation each", T, float, double) {
        const LinearStep<T>   m{};
        const Matrix<2, 2, T> Qd = Matrix{{static_cast<T>(1e-4), static_cast<T>(2e-5)}, {static_cast<T>(2e-5), static_cast<T>(3e-4)}};
        const Matrix<2, 2, T> P0 = Matrix{{static_cast<T>(0.5), static_cast<T>(0.1)}, {static_cast<T>(0.1), static_cast<T>(0.2)}};
        const ColVec<2, T>    x0{static_cast<T>(0.3), static_cast<T>(-0.2)};
        const ColVec<1, T>    u{static_cast<T>(0.7)};

        // α = 0.5: at the default 10⁻³ in double, the mean's second differences lose ~1/γ² ulps of x̂ to rounding.
        UnscentedKalmanFilter ukf{m, {.Q = Qd}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}, design::SigmaPoints{.alpha = T{0.5}}};
        REQUIRE(ukf.valid());
        CHECK(ukf.sample_time() == m.dt);
        CHECK(ukf.process_noise() == Qd);
        const Expected<T> want = time_update(m, x0, P0, Qd, u);
        ukf.predict(u);
        CHECK(within_ulps(ukf.state(), want.x, T{32}));
        CHECK(within_ulps(ukf.covariance(), want.P, T{32}));
    }

    TEST_CASE("a lambda in DiscreteModel takes central differences: the same time update, to their error, in float") {
        const LinearStep<float>   m{};
        const Matrix<2, 2, float> Qd = Matrix<2, 2, float>::identity() * 1e-6F;
        const Expected<float>     want = time_update(m, ColVec{0.1F, 0.0F}, Matrix<2, 2, float>::identity(), Qd, ColVec{0.5F});
        ExtendedKalmanFilter      ekf = kLambdaEkf;
        REQUIRE(ekf.valid());
        CHECK(ekf.sample_time() == kTs);
        ekf.predict(ColVec{0.5F});
        for (size_t i = 0; i < 2; ++i) {
            CHECK(ekf.state()[i] == doctest::Approx(want.x[i]).epsilon(1e-6));
            for (size_t j = 0; j < 2; ++j) {
                CHECK(ekf.covariance()(i, j) == doctest::Approx(want.P(i, j)).epsilon(1e-4));
            }
        }
        UnscentedKalmanFilter ukf = kLambdaUkf;
        ukf.predict(ColVec{0.5F});
        CHECK(within_ulps(ukf.state(), want.x, 64.0F));
        CHECK(within_ulps(ukf.covariance(), want.P, 64.0F));
    }

    TEST_CASE_TEMPLATE("both filters track a pendulum stepped in discrete time from its angle", T, float, double) {
        const PendulumStep<T> m{};
        const Matrix<2, 2, T> Qd = Matrix<2, 2, T>::identity() * static_cast<T>(1e-8);
        const Matrix<2, 2, T> P0 = Matrix<2, 2, T>::identity() * static_cast<T>(0.25);
        const auto            angle = [](const ColVec<2, T>& x, const ColVec<1, T>&) { return ColVec{x[0]}; };
        const T               R = static_cast<T>(1e-6);

        ExtendedKalmanFilter  ekf{m, {.Q = Qd}, design::InitialCovariance{.P0 = P0}};
        UnscentedKalmanFilter ukf{m, {.Q = Qd}, design::InitialCovariance{.P0 = P0}};
        ColVec<2, T>          truth{static_cast<T>(0.6), static_cast<T>(-0.4)};
        const ColVec<1, T>    u{static_cast<T>(0.3)};
        for (int k = 0; k < 400; ++k) {
            ekf.update(angle, ColVec{truth[0]}, R);
            ukf.update(angle, ColVec{truth[0]}, R);
            ekf.predict(u);
            ukf.predict(u);
            truth = m(truth, u);
        }
        REQUIRE(ekf.valid());
        REQUIRE(ukf.valid());
        for (size_t i = 0; i < 2; ++i) {
            CHECK(damp::abs(ekf.state()[i] - truth[i]) < static_cast<T>(1e-3));
            CHECK(damp::abs(ukf.state()[i] - truth[i]) < static_cast<T>(1e-3));
        }
    }

    TEST_CASE_TEMPLATE("sim::smooth on the discrete pendulum: Φ = ∂f/∂x and Q_d per step, and smoothing lowers the error of every state", T, float, double) {
        // A run of the pendulum with Q_d on its speed and noisy angle readings, in double, from a 64-bit LCG.
        std::uint64_t seed = 0x9E3779B97F4A7C15ULL;
        const auto    gauss = [&] {
            double sum = 0.0;
            for (int i = 0; i < 4; ++i) {
                seed = (seed * 6364136223846793005ULL) + 1442695040888963407ULL;
                sum += static_cast<double>(seed >> 11) * 0x1.0p-53;
            }
            return (sum - 2.0) * std::sqrt(3.0);
        };
        constexpr size_t           kSteps = 300;
        constexpr double           kQ = 1e-5;
        constexpr double           kR = 0.05 * 0.05;
        const PendulumStep<double> truth_model{};
        std::vector<ColVec<2>>     truth;
        std::vector<ColVec<1, T>>  u;
        std::vector<ColVec<1, T>>  y;
        ColVec<2>                  x{1.0, 0.0};
        for (size_t k = 0; k < kSteps; ++k) {
            truth.push_back(x);
            y.push_back(ColVec{static_cast<T>(x[0] + (std::sqrt(kR) * gauss()))});
            u.push_back(ColVec{T{0}});
            x = truth_model(x, ColVec{0.0});
            x[1] += std::sqrt(kQ) * gauss();
        }
        const Matrix<2, 2, T> Qd = Matrix<2, 2, T>::diagonal({static_cast<T>(1e-9), static_cast<T>(kQ)});
        const Matrix<2, 2, T> P0 = Matrix<2, 2, T>::identity() * static_cast<T>(0.1);
        const ColVec<2, T>    x0{static_cast<T>(0.8), T{0}};
        const auto            angle = [](const ColVec<2, T>& xs, const ColVec<1, T>&) { return ColVec{xs[0]}; };
        const auto            read = [&](auto& f, size_t k) { f.update(angle, y[k], static_cast<T>(kR)); };
        const auto            e = sim::smooth(ExtendedKalmanFilter{PendulumStep<T>{}, {.Q = Qd}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}}, u, read);
        const auto            s = sim::smooth(UnscentedKalmanFilter{PendulumStep<T>{}, {.Q = Qd}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}}, u, read);
        REQUIRE(e.success);
        REQUIRE(s.success);
        const auto rms = [&](const std::vector<ColVec<2, T>>& est, size_t i) {
            double sum = 0.0;
            for (size_t k = 0; k < kSteps; ++k) {
                const double d = static_cast<double>(est[k][i]) - truth[k][i];
                sum += d * d;
            }
            return std::sqrt(sum / static_cast<double>(kSteps));
        };
        for (size_t i = 0; i < 2; ++i) {
            CHECK(rms(e.x, i) < 0.8 * rms(e.x_filtered, i));
            CHECK(rms(s.x, i) < 0.8 * rms(s.x_filtered, i));
        }
        // The smoothed covariance lies below the filter's: its diagonal, to a few ulps.
        for (size_t k = 0; k < kSteps; ++k) {
            for (size_t i = 0; i < 2; ++i) {
                CHECK(e.P[k](i, i) <= e.P_filtered[k](i, i) * (T{1} + (T{16} * damp::eps<T>())));
                CHECK(s.P[k](i, i) <= s.P_filtered[k](i, i) * (T{1} + (T{1024} * damp::eps<T>())));
            }
        }
        CHECK(e.t[1] == static_cast<T>(0.01));
    }

    TEST_CASE("a model's sample time that is not finite and positive: not valid, and the filter changes nothing") {
        const ColVec<2> x0{0.3, -0.2};
        for (const double dt : {0.0, -0.01, runtime_nan()}) {
            CAPTURE(dt);
            ExtendedKalmanFilter  ekf{LinearStep<double>{.dt = dt}, {.Q = Matrix<2, 2>::identity()}, design::InitialEstimate{x0}};
            UnscentedKalmanFilter ukf{LinearStep<double>{.dt = dt}, {.Q = Matrix<2, 2>::identity()}, design::InitialEstimate{x0}};
            CHECK_FALSE(ekf.valid());
            CHECK_FALSE(ukf.valid());
            CHECK(ekf.sample_time() == 0.0);
            ekf.predict(ColVec{1.0});
            ukf.predict(ColVec{1.0});
            CHECK(ekf.state() == x0);
            CHECK(ukf.state() == x0);
        }
        ExtendedKalmanFilter bad_noise{LinearStep<double>{}, {.Q = Matrix{{-1.0, 0.0}, {0.0, 1.0}}}, design::InitialEstimate{x0}};
        CHECK_FALSE(bad_noise.valid());
    }
}
