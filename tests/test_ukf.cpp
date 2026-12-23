// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)


#include <array>
#include <cmath>
#include <cstddef>
#include <optional>
#include <type_traits>

#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/ekf.hpp"
#include "damp/estimation/ukf.hpp"
#include "damp/estimation/update_status.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;
using damp::test::runtime_inf;
using damp::test::runtime_nan;

// The Unscented Kalman Filter propagates sigma points through the exact
// nonlinear maps f/h — no Jacobian. The model is the continuous Dynamics
// ẋ = f(x, u), a struct or a lambda the filter holds, carried over the sample time by
// one RK4 step per sigma point, and each reading comes with its
// Measurement y = h(x, u) and R. These tests cover: (1) the linear case, where the UKF
// must reduce to a linear Kalman filter; (2) a strongly nonlinear measurement
// where the UKF should at least match the EKF; (3) covariance grow/shrink
// behaviour; (4) the singular-Pyy failure path; (5) float instantiation; and (6) the factor's
// filter against the covariance form, where that one is sound and where it is not.
//
// @see Wan & van der Merwe (2000); Julier & Uhlmann (2004); Simon (2006) §14.3.

namespace {

// Constant velocity: ṗ = v, v̇ = 0. One RK4 step is exact (A is nilpotent).
struct ConstantVelocity {
    ColVec<2> operator()(const ColVec<2>& x, const ColVec<1>& /*u*/) const { return ColVec<2>{x[1], 0.0}; }
};

// A static point: ẋ = 0.
struct Stationary {
    ColVec<2> operator()(const ColVec<2>& /*x*/, const ColVec<1>& /*u*/) const { return ColVec<2>{}; }
};

// Damped oscillator ẋ = A x + B u.
struct Oscillator {
    Matrix<2, 2> A{{0.0, 1.0}, {-4.0, -0.4}};
    Matrix<2, 1> B{{0.0}, {1.0}};

    ColVec<2> operator()(const ColVec<2>& x, const ColVec<1>& u) const { return (A * x) + (B * u); }
};

struct Position {
    ColVec<1> operator()(const ColVec<2>& x, const ColVec<1>& /*u*/) const { return ColVec<1>{x[0]}; }
};

struct Range {
    ColVec<1> operator()(const ColVec<2>& x, const ColVec<1>& /*u*/) const { return ColVec<1>{damp::sqrt((x[0] * x[0]) + (x[1] * x[1]))}; }
};

struct Blind {
    ColVec<1> operator()(const ColVec<2>& /*x*/, const ColVec<1>& /*u*/) const { return ColVec{0.0}; }
};

struct ConstantVelocityF {
    ColVec<2, float> operator()(const ColVec<2, float>& x, const ColVec<1, float>& /*u*/) const { return ColVec<2, float>{x[1], 0.0F}; }
};

struct PositionF {
    ColVec<1, float> operator()(const ColVec<2, float>& x, const ColVec<1, float>& /*u*/) const { return ColVec<1, float>{x[0]}; }
};

const ColVec<1> kNoInput{};

// The model as a captureless lambda: the filter deduces from it, the scalar from its ColVec.
constexpr auto                         kConstantVelocityLambda = [](const ColVec<2, float>& x, const ColVec<1, float>& /*u*/) { return ColVec<2, float>{x[1], 0.0F}; };
static constinit UnscentedKalmanFilter kLambdaUKF{kConstantVelocityLambda, 0.1F, {.Q = Matrix<2, 2, float>::identity() * 1e-2F}};
static_assert(std::is_same_v<decltype(kLambdaUKF), UnscentedKalmanFilter<std::remove_cvref_t<decltype(kConstantVelocityLambda)>, float>>);

} // namespace

TEST_SUITE("Unscented Kalman Filter") {
    TEST_CASE("linear dynamics + linear measurement converges to truth") {
        // Constant-velocity model with a linear position measurement. On a
        // linear f/h the unscented transform is exact, so the UKF must behave
        // like a textbook KF and recover the unmeasured velocity.
        const double       Ts = 0.1;
        const Matrix<2, 2> A{{1.0, Ts}, {0.0, 1.0}};

        UnscentedKalmanFilter<ConstantVelocity, double> ukf{ConstantVelocity{}, Ts, {.Q = Matrix{{1e-3, 0.0}, {0.0, 1e-3}}}};
        const Matrix<1, 1>                              R{1e-2};

        ColVec x_true{0.0, 1.0}; // 1 m/s
        for (int k = 0; k < 100; ++k) {
            x_true = A * x_true;
            ukf.predict(kNoInput);
            ukf.update(Position{}, ColVec<1>{x_true[0]}, R);
            REQUIRE(ukf.last_status() == UpdateStatus::ok);
        }

        CHECK(ukf.state()[0] == doctest::Approx(x_true[0]).epsilon(1e-3));
        CHECK(ukf.state()[1] == doctest::Approx(1.0).epsilon(1e-2));
    }

    TEST_CASE("strongly nonlinear measurement: UKF matches/beats EKF") {
        // Static 2D point observed through range-to-origin r = sqrt(x²+y²).
        // The UKF (no Jacobian) must land on the same measurement manifold as
        // the EKF does from the same prior (range ≈ 5).
        const ColVec                              y{5.0};
        UnscentedKalmanFilter<Stationary, double> ukf{Stationary{}, 0.01, {.Q = Matrix<2, 2>::identity() * 1e-4}, design::InitialEstimate{2.5, 4.5}};
        for (int k = 0; k < 50; ++k) {
            ukf.predict(kNoInput);
            ukf.update(Range{}, y, 1e-4);
            REQUIRE(ukf.last_status() == UpdateStatus::ok);
        }

        const double r_est = damp::sqrt((ukf.state()[0] * ukf.state()[0]) + (ukf.state()[1] * ukf.state()[1]));
        // Range-only obs can't fix the tangential direction; the estimate must
        // at least land near the correct measurement manifold (range ≈ 5).
        CHECK(r_est == doctest::Approx(5.0).epsilon(0.05));
    }

    TEST_CASE("predict-only grows covariance; update shrinks it") {
        UnscentedKalmanFilter<ConstantVelocity, double> ukf{ConstantVelocity{}, 0.1, {.Q = Matrix<2, 2>::identity() * 1e-2}, design::InitialCovariance{.P0 = Matrix<2, 2>::identity() * 0.1}};

        const double p0 = ukf.covariance()(0, 0);
        ukf.predict(kNoInput);
        const double p_after_predict = ukf.covariance()(0, 0);
        CHECK(p_after_predict > p0);

        ukf.update(Position{}, ColVec{0.0}, 1e-2);
        REQUIRE(ukf.last_status() == UpdateStatus::ok);
        CHECK(ukf.covariance()(0, 0) < p_after_predict);
    }

    TEST_CASE("update returns false on singular innovation covariance") {
        // R = 0 and a constant h: the sigma points can be drawn, but the output spread is zero,
        // so Pyy = R = 0 has no Cholesky factor and the update fails closed (false).
        UnscentedKalmanFilter<Stationary, double> ukf{Stationary{}, 0.1, {.Q = Matrix<2, 2>::zeros()}};
        ukf.predict(kNoInput);
        const auto x_before = ukf.state();
        ukf.update(Blind{}, ColVec{1.0}, 0.0);
        CHECK(ukf.last_status() == UpdateStatus::refused);
        CHECK(ukf.valid());                                                       // a reading refused, the filter runs on
        CHECK(ukf.state()[0] == doctest::Approx(x_before[0]));                    // state unchanged on fail
        CHECK(ukf.covariance()(0, 1) == doctest::Approx(ukf.covariance()(1, 0))); // P stays symmetric
    }

    TEST_CASE("a semidefinite P (a state known exactly) draws sigma points; an indefinite one does not") {
        //! P0 = diag(0, 1): Cholesky refused it, predict returned before adding Q, and the filter
        //! stayed frozen at x0.
        UnscentedKalmanFilter<ConstantVelocity, double> ukf{ConstantVelocity{}, 0.1, {.Q = Matrix<2, 2>::identity() * 1e-2}, design::InitialCovariance{.P0 = Matrix{{0.0, 0.0}, {0.0, 1.0}}}};
        for (int k = 0; k < 20; ++k) {
            ukf.predict(kNoInput);
            ukf.update(Position{}, ColVec{0.5}, 1e-2);
            REQUIRE(ukf.last_status() == UpdateStatus::ok);
        }
        CHECK(ukf.covariance()(0, 0) > 0.0);
        CHECK(ukf.state()[0] == doctest::Approx(0.5).epsilon(0.05));

        UnscentedKalmanFilter<ConstantVelocity, double> indefinite{ConstantVelocity{}, 0.1, {.Q = Matrix<2, 2>::identity() * 1e-2}, design::InitialCovariance{.P0 = Matrix{{-1.0, 0.0}, {0.0, 1.0}}}};
        CHECK_FALSE(indefinite.valid());
        indefinite.predict(kNoInput);                // changes nothing
        CHECK(indefinite.covariance()(0, 0) == 1.0); // the identity it starts from at run time
        indefinite.update(Position{}, ColVec{0.5}, 1e-2);
        CHECK(indefinite.last_status() == UpdateStatus::refused);
        UnscentedKalmanFilter<ConstantVelocity, double> coupled{ConstantVelocity{}, 0.1, {.Q = Matrix<2, 2>::identity() * 1e-2}, design::InitialCovariance{.P0 = Matrix{{0.0, 1.0}, {1.0, 1.0}}}};
        CHECK_FALSE(coupled.valid()); // a zero variance with a nonzero covariance
        CHECK(coupled.reset(ColVec<2>{}, Matrix<2, 2>::identity()));
        CHECK(coupled.valid());
    }

    TEST_CASE("predict keeps P symmetric") {
        UnscentedKalmanFilter<ConstantVelocity, double> ukf{ConstantVelocity{}, 0.1, {.Q = Matrix<2, 2>::identity() * 1e-2}};
        ukf.predict(kNoInput);
        CHECK(ukf.covariance()(0, 1) == doctest::Approx(ukf.covariance()(1, 0)).epsilon(1e-14));
    }

    TEST_CASE("set_state / reset") {
        UnscentedKalmanFilter<Stationary, double> ukf{};
        CHECK(ukf.set_state(ColVec{1.5, -2.0}));
        CHECK(ukf.state()[0] == doctest::Approx(1.5));
        CHECK(ukf.state()[1] == doctest::Approx(-2.0));

        CHECK(ukf.reset(ColVec{0.5, 7.0}, Matrix<2, 2>::identity() * 3.0));
        CHECK(ukf.state()[1] == doctest::Approx(7.0));
        CHECK(ukf.covariance()(0, 0) == doctest::Approx(3.0));
    }

    TEST_CASE_TEMPLATE("reset() returns to the x0 and P0 of construction after updates moved them, and reset(x0, P0) leaves that start", T, float, double) {
        struct Drift { // ṗ = v, v̇ = 0
            ColVec<2, T> operator()(const ColVec<2, T>& x, const ColVec<1, T>& /*u*/) const { return ColVec<2, T>{x[1], T{0}}; }
        };
        struct Seen {
            ColVec<1, T> operator()(const ColVec<2, T>& x, const ColVec<1, T>& /*u*/) const { return ColVec<1, T>{x[0]}; }
        };
        const T                            Ts = static_cast<T>(0.1);
        const design::KalmanNoise<2, 0, T> noise{.Q = Matrix<2, 2, T>::identity() * static_cast<T>(1e-2)};
        const ColVec<2, T>                 x0{T{1}, static_cast<T>(0.5)};
        const Matrix<2, 2, T>              P0{{T{4}, T{1}}, {T{1}, T{2}}};
        UnscentedKalmanFilter<Drift, T>    ukf{Drift{}, Ts, noise, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}};
        const Matrix<2, 2, T>              S0 = ukf.covariance_factor();
        const auto                         run = [&](auto& f) {
            for (int k = 0; k < 10; ++k) {
                f.predict(ColVec<1, T>{});
                f.update(Seen{}, ColVec<1, T>{T{3}}, static_cast<T>(1e-2));
                REQUIRE(f.last_status() == UpdateStatus::ok);
            }
        };
        run(ukf);
        CHECK(ukf.state()[0] != x0[0]); // the updates moved the estimate
        CHECK(ukf.nis() != T{0});
        ukf.reset();
        CHECK(ukf.state() == x0); // the start, held: nothing refactored
        CHECK(ukf.covariance_factor() == S0);
        CHECK(ukf.last_status() == UpdateStatus::ok);
        CHECK(ukf.nis() == T{0});
        CHECK(ukf.reset(ColVec<2, T>{}, Matrix<2, 2, T>::identity())); // elsewhere: the start stays
        run(ukf);
        ukf.reset();
        CHECK(ukf.state() == x0);
        CHECK(ukf.covariance_factor() == S0);

        //! Left out, the start is 0 and the identity.
        UnscentedKalmanFilter<Drift, T> plain{Drift{}, Ts, noise};
        run(plain);
        plain.reset();
        CHECK(plain.state() == ColVec<2, T>{});
        CHECK(plain.covariance() == Matrix<2, 2, T>::identity());

        //! A P₀ that did not factor: valid after a reset with one that does, and not again after reset().
        UnscentedKalmanFilter<Drift, T> unsure{Drift{}, Ts, noise, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = Matrix<2, 2, T>{{T{1}, T{2}}, {T{2}, T{1}}}}};
        CHECK_FALSE(unsure.valid());
        CHECK(unsure.reset(x0, P0));
        CHECK(unsure.valid());
        unsure.reset();
        CHECK_FALSE(unsure.valid());
    }

    TEST_CASE("a lambda model in static constinit, with a lambda and a struct measurement") {
        constexpr auto by_lambda = [](const ColVec<2, float>& x, const ColVec<1, float>& /*u*/) { return ColVec<1, float>{x[0]}; };
        // P = I, R = 1: a position reading 0.5 moves p by 0.5/2 = 0.25 whichever form h takes.
        auto a = kLambdaUKF;
        auto b = kLambdaUKF;
        a.update(by_lambda, ColVec{0.5F}, 1.0F);
        REQUIRE(a.last_status() == UpdateStatus::ok);
        b.update(PositionF{}, ColVec{0.5F}, 1.0F);
        REQUIRE(b.last_status() == UpdateStatus::ok);
        CHECK(a.state()[0] == doctest::Approx(0.25).epsilon(1e-5));
        CHECK(b.state()[0] == doctest::Approx(0.25).epsilon(1e-5));
    }

    TEST_CASE("the default scalar is the model's") {
        static_assert(std::is_same_v<UnscentedKalmanFilter<ConstantVelocityF>, UnscentedKalmanFilter<ConstantVelocityF, float>>);
        static_assert(std::is_same_v<UnscentedKalmanFilter<ConstantVelocity>, UnscentedKalmanFilter<ConstantVelocity, double>>);
        UnscentedKalmanFilter<ConstantVelocityF> ukf{ConstantVelocityF{}, 0.1F, {.Q = Matrix<2, 2, float>::identity() * 1e-2F}};
        ukf.predict({});
        ukf.update(PositionF{}, ColVec{0.5F}, 1e-2F);
        CHECK(ukf.last_status() == UpdateStatus::ok);
        CHECK(ukf.sample_time() == doctest::Approx(0.1));
    }

    TEST_CASE("on a linear model the UKF is the EKF: the transform is exact and the density is integrated the same way") {
        //! P⁺ = Φ (P + Q_c·Ts/2) Φᵀ + Q_c·Ts/2 for both, Φ the RK4 step's transition; then one reading.
        const Oscillator                          osc{};
        const double                              Ts = 0.05;
        const Matrix<2, 2>                        Qc = Matrix<2, 2>::diagonal({1e-3, 0.2});
        const Matrix                              P0{{0.5, 0.1}, {0.1, 0.2}};
        const ColVec                              x0{0.3, -0.2};
        UnscentedKalmanFilter<Oscillator, double> ukf{osc, Ts, {.Q = Qc}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}, design::SigmaPoints{.alpha = 1.0}};
        ExtendedKalmanFilter<Oscillator, double>  ekf{osc, Ts, {.Q = Qc}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}};
        for (int k = 0; k < 5; ++k) {
            const ColVec u{0.7 * k};
            ukf.predict(u);
            ekf.predict(u);
            ukf.update(Position{}, ColVec{0.1 * k}, 1e-2);
            REQUIRE(ukf.last_status() == UpdateStatus::ok);
            ekf.update(Position{}, ColVec{0.1 * k}, 1e-2);
            REQUIRE(ekf.last_status() == UpdateStatus::ok);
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
            UnscentedKalmanFilter<ConstantVelocity, double> ukf{ConstantVelocity{}, Ts, {.Q = Matrix<2, 2>::identity() * 1e-2}, design::InitialEstimate{1.0, 2.0}};
            CHECK_FALSE(ukf.valid());
            ukf.predict(kNoInput);
            CHECK(ukf.state()[0] == 1.0);
            ukf.update(Position{}, ColVec{0.0}, 1e-2);
            CHECK(ukf.last_status() == UpdateStatus::refused);
        }
        UnscentedKalmanFilter<ConstantVelocity, double> indefinite_noise{ConstantVelocity{}, 0.1, {.Q = Matrix{{-1.0, 0.0}, {0.0, 1.0}}}};
        CHECK_FALSE(indefinite_noise.valid());
        UnscentedKalmanFilter<ConstantVelocity, double> ukf{ConstantVelocity{}, 0.1, {.Q = Matrix<2, 2>::identity() * 1e-2}};
        CHECK(ukf.valid());
        ukf.update(Position{}, ColVec{0.0}, 1e-2);
        CHECK(ukf.last_status() == UpdateStatus::ok);
    }
}

// ------------------------------------------------------------------------------------------------
// The square-root form against the covariance form it replaced
// ------------------------------------------------------------------------------------------------

namespace {

/// A pendulum with damping, and a torque: θ̈ = −(g/l) sin θ − c θ̇ + u.
template<typename T>
struct DampedPendulum {
    ColVec<2, T> operator()(const ColVec<2, T>& x, const ColVec<1, T>& u) const {
        return ColVec<2, T>{x[1], (static_cast<T>(-9.81) * damp::sin(x[0])) - (static_cast<T>(0.3) * x[1]) + u[0]};
    }
};

/// sin θ: the reading flattens near ±π/2.
template<typename T>
struct SinAngle {
    ColVec<1, T> operator()(const ColVec<2, T>& x, const ColVec<1, T>& /*u*/) const { return ColVec<1, T>{damp::sin(x[0])}; }
};

/// A range and a bearing to a beacon at (−1, 0) in (θ, ω): two rows, both nonlinear.
template<typename T>
struct RangeBearing {
    ColVec<2, T> operator()(const ColVec<2, T>& x, const ColVec<1, T>& /*u*/) const {
        return ColVec<2, T>{damp::sqrt((x[0] * x[0]) + T{1}), damp::atan2(x[1], T{1} + x[0])};
    }
};

/**
 * The covariance form: the unscented filter on P that the factor's replaced, its equations as it
 * ran them, the oracle. Sigma points from the factor of (n + λ)·P (detail::semidefinite_factor,
 * which takes a pivot within rounding of zero), the weighted sums about the mean, the same
 * trapezoidal noise (Q_c·Ts/2 before the points are drawn and after), and the update
 * P ← P − K Pxyᵀ − Pxy Kᵀ + K Pyy Kᵀ, symmetrized. failed is set once P has no factor: it has
 * lost its positive semidefiniteness.
 */
template<typename Model, typename T>
struct CovarianceFormUkf {
    static constexpr size_t N = 2;
    Model                   f{};
    T                       Ts{};
    Matrix<N, N, T>         half_q{};
    ColVec<N, T>            x{};
    Matrix<N, N, T>         P{};
    ColVec<1, T>            u{};
    T                       lambda{};
    T                       wm0{};
    T                       wc0{};
    T                       w{};
    bool                    failed{false};

    CovarianceFormUkf(const Model& model, T ts, const Matrix<N, N, T>& Qc, const ColVec<N, T>& x0, const Matrix<N, N, T>& P0, const design::SigmaPoints<T>& p)
        : f(model), Ts(ts), half_q(Qc * (ts * T{0.5})), x(x0), P(P0) {
        const T n = static_cast<T>(N);
        lambda = (p.alpha * p.alpha * (n + p.kappa)) - n;
        const T denom = n + lambda;
        wm0 = lambda / denom;
        wc0 = (lambda / denom) + (T{1} - (p.alpha * p.alpha) + p.beta);
        w = T{1} / (T{2} * denom);
    }

    std::optional<std::array<ColVec<N, T>, (2 * N) + 1>> points(const Matrix<N, N, T>& C) const {
        Matrix<N, N, T> L{};
        if (!detail::semidefinite_factor(Matrix<N, N, T>(C * (static_cast<T>(N) + lambda)), L)) {
            return std::nullopt;
        }
        std::array<ColVec<N, T>, (2 * N) + 1> X{};
        X[0] = x;
        for (size_t j = 0; j < N; ++j) {
            const ColVec<N, T> col{L(0, j), L(1, j)};
            X[j + 1] = x + col;
            X[j + 1 + N] = x - col;
        }
        return X;
    }

    // Out of line, so that fast-math works on the x and the P that were stored: inlined into a run, GCC 16 carries them
    // twice and corrects one from the other, which the library's filters fence (detail::correct_estimate).
    [[gnu::noinline]] void predict(const ColVec<1, T>& u_new) {
        const auto X = points(Matrix<N, N, T>(P + half_q));
        if (failed || !X) {
            failed = true;
            return;
        }
        u = u_new;
        std::array<ColVec<N, T>, (2 * N) + 1> Y{};
        ColVec<N, T>                          mean{};
        for (size_t i = 0; i < Y.size(); ++i) {
            Y[i] = detail::rk4_step<N, 1, T>(f, (*X)[i], u, Ts);
            mean = mean + (Y[i] * (i == 0 ? wm0 : w));
        }
        Matrix<N, N, T> Pn = half_q;
        for (size_t i = 0; i < Y.size(); ++i) {
            const ColVec<N, T> d = Y[i] - mean;
            Pn = Pn + ((d * d.t()) * (i == 0 ? wc0 : w));
        }
        x = mean;
        P = (Pn + Pn.t()) * T{0.5};
    }

    template<typename H, size_t NY>
    [[gnu::noinline]] bool update(const H& h, const ColVec<NY, T>& y, const Matrix<NY, NY, T>& R) {
        const auto X = points(P);
        if (failed || !X) {
            failed = true;
            return false;
        }
        std::array<ColVec<NY, T>, (2 * N) + 1> Y{};
        ColVec<NY, T>                          y_hat{};
        for (size_t i = 0; i < Y.size(); ++i) {
            Y[i] = h((*X)[i], u);
            y_hat = y_hat + (Y[i] * (i == 0 ? wm0 : w));
        }
        Matrix<NY, NY, T> Pyy = R;
        Matrix<N, NY, T>  Pxy{};
        for (size_t i = 0; i < Y.size(); ++i) {
            const ColVec<NY, T> dy = Y[i] - y_hat;
            Pyy = Pyy + ((dy * dy.t()) * (i == 0 ? wc0 : w));
            Pxy = Pxy + ((ColVec<N, T>((*X)[i] - x) * dy.t()) * (i == 0 ? wc0 : w));
        }
        Pyy = (Pyy + Pyy.t()) * T{0.5};
        const auto Kt = mat::cholesky_solve(Pyy, Matrix<NY, N, T>(Pxy.t()));
        if (!Kt) {
            return false;
        }
        const Matrix<N, NY, T> K = Kt->t();
        x = x + (K * ColVec<NY, T>(y - y_hat));
        const Matrix<N, N, T> Pp = P - (K * Pxy.t()) - (Pxy * K.t()) + (K * Pyy * K.t());
        P = (Pp + Pp.t()) * T{0.5};
        return true;
    }
};

/// The largest gaps of a filter's estimate and covariance to the oracle's, relative to the oracle's largest entry of each.
struct Gaps {
    double x{0.0};
    double P{0.0};
};

/**
 * Both forms on the damped pendulum for 1500 ticks of 10 ms, sin θ read every tick and the
 * range and bearing every third: the largest gaps over the run. The oracle runs in double on the
 * filter's own rounded inputs.
 */
template<typename T>
Gaps run_against_covariance_form(const design::SigmaPoints<T>& params) {
    const T                                           Ts = static_cast<T>(0.01);
    const Matrix<2, 2, T>                             Qc = Matrix<2, 2, T>::diagonal({static_cast<T>(1e-4), static_cast<T>(1e-2)});
    const ColVec<2, T>                                x0{static_cast<T>(0.4), T{0}};
    const Matrix<2, 2, T>                             P0{{static_cast<T>(0.2), static_cast<T>(0.01)}, {static_cast<T>(0.01), static_cast<T>(0.3)}};
    const Matrix<2, 2, T>                             R2 = Matrix<2, 2, T>::diagonal({static_cast<T>(1e-3), static_cast<T>(1e-3)});
    UnscentedKalmanFilter<DampedPendulum<T>, T>       ukf{DampedPendulum<T>{}, Ts, {.Q = Qc}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}, params};
    CovarianceFormUkf<DampedPendulum<double>, double> oracle{
        DampedPendulum<double>{}, static_cast<double>(Ts), damp::as<double>(Qc), damp::as<double>(x0), damp::as<double>(P0),
        design::SigmaPoints{static_cast<double>(ukf.sigma_points().alpha), static_cast<double>(ukf.sigma_points().beta), static_cast<double>(ukf.sigma_points().kappa)}
    };
    Gaps   gaps{};
    double theta = 0.9;
    double omega = 0.0;
    for (int k = 0; k < 1500; ++k) {
        const double u = 0.5 * std::sin(0.01 * k);
        for (int s = 0; s < 10; ++s) { // the truth, at 1 ms
            omega += ((-9.81 * std::sin(theta)) - (0.3 * omega) + u) * 1e-3;
            theta += omega * 1e-3;
        }
        const ColVec<1, T> uk{static_cast<T>(u)};
        ukf.predict(uk);
        oracle.predict(damp::as<double>(uk));
        const ColVec<1, T> y{static_cast<T>(std::sin(theta) + (0.01 * std::sin(1.7 * k)))};
        ukf.update(SinAngle<T>{}, y, static_cast<T>(1e-4));
        REQUIRE(ukf.last_status() == UpdateStatus::ok);
        REQUIRE(oracle.update(SinAngle<double>{}, damp::as<double>(y), Matrix<1, 1>{1e-4}));
        if (k % 3 == 0) {
            const ColVec<2, T> z{static_cast<T>(std::sqrt((theta * theta) + 1.0)), static_cast<T>(std::atan2(omega, 1.0 + theta))};
            ukf.update(RangeBearing<T>{}, z, R2);
            REQUIRE(ukf.last_status() == UpdateStatus::ok);
            REQUIRE(oracle.update(RangeBearing<double>{}, damp::as<double>(z), damp::as<double>(R2)));
        }
        REQUIRE_FALSE(oracle.failed);
        const auto   P = ukf.covariance();
        const double x_scale = std::fmax(std::fabs(oracle.x[0]), std::fabs(oracle.x[1]));
        const double P_scale = std::fmax(std::fabs(oracle.P(0, 0)), std::fmax(std::fabs(oracle.P(1, 1)), std::fabs(oracle.P(0, 1))));
        for (size_t i = 0; i < 2; ++i) {
            gaps.x = std::fmax(gaps.x, std::fabs(static_cast<double>(ukf.state()[i]) - oracle.x[i]) / x_scale);
            for (size_t j = 0; j < 2; ++j) {
                gaps.P = std::fmax(gaps.P, std::fabs(static_cast<double>(P(i, j)) - oracle.P(i, j)) / P_scale);
            }
        }
    }
    return gaps;
}

/// A run of the filter and the covariance form in T, against the simulated pendulum.
struct Tracking {
    int    refused{0};                    ///< Readings the filter refused
    bool   valid{false};                  ///< The filter runs at the end
    bool   covariance_form_failed{false}; ///< The covariance form in T lost P
    double rms{0.0};                      ///< RMS of θ̂ − θ after the first second
};

template<typename T>
Tracking track_pendulum(const design::SigmaPoints<T>& params, double theta0 = 0.4) {
    const Matrix<2, 2, T>                       Qc = Matrix<2, 2, T>::diagonal({static_cast<T>(1e-4), static_cast<T>(1e-2)});
    const Matrix<2, 2, T>                       P0{{static_cast<T>(0.2), static_cast<T>(0.01)}, {static_cast<T>(0.01), static_cast<T>(0.3)}};
    const ColVec<2, T>                          x0{static_cast<T>(theta0), T{0}};
    UnscentedKalmanFilter<DampedPendulum<T>, T> ukf{DampedPendulum<T>{}, static_cast<T>(0.01), {.Q = Qc}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}, params};
    CovarianceFormUkf<DampedPendulum<T>, T>     covariance_form{DampedPendulum<T>{}, static_cast<T>(0.01), Qc, x0, P0, ukf.sigma_points()};
    Tracking                                    out{};
    double                                      theta = theta0 + 0.5;
    double                                      omega = 0.0;
    double                                      sum = 0.0;
    for (int k = 0; k < 1500; ++k) {
        const double u = 0.5 * std::sin(0.01 * k);
        for (int s = 0; s < 10; ++s) {
            omega += ((-9.81 * std::sin(theta)) - (0.3 * omega) + u) * 1e-3;
            theta += omega * 1e-3;
        }
        const ColVec<1, T> uk{static_cast<T>(u)};
        const ColVec<1, T> y{static_cast<T>(std::sin(theta) + (0.01 * std::sin(1.7 * k)))};
        ukf.predict(uk);
        covariance_form.predict(uk);
        ukf.update(SinAngle<T>{}, y, static_cast<T>(1e-4));
        out.refused += (ukf.last_status() == UpdateStatus::ok) ? 0 : 1;
        covariance_form.update(SinAngle<T>{}, y, Matrix<1, 1, T>{static_cast<T>(1e-4)});
        if (k >= 100) {
            const double e = static_cast<double>(ukf.state()[0]) - theta;
            sum += e * e;
        }
    }
    out.valid = ukf.valid();
    out.covariance_form_failed = covariance_form.failed;
    out.rms = std::sqrt(sum / 1400.0);
    return out;
}

} // namespace

TEST_SUITE("Unscented Kalman Filter on the factor of its covariance") {
    TEST_CASE_TEMPLATE("the factor's filter is the covariance form's, on a nonlinear pendulum read through sin θ, a range and a bearing", T, float, double) {
        //! The oracle runs in double: the gaps are the filter's rounding in T carried through a
        //! nonlinear run, at α = 0.5 (W₀ᶜ = −0.25, the float default) and at α = 1 (W₀ᶜ = 2).
        const auto   at_half = run_against_covariance_form<T>(design::SigmaPoints<T>{.alpha = static_cast<T>(0.5)});
        const auto   at_one = run_against_covariance_form<T>(design::SigmaPoints<T>{.alpha = T{1}});
        const double tol = 1e4 * static_cast<double>(eps<T>()); // measured: under 3·10² eps in float, 4.4·10² in double
        CHECK(at_half.x <= tol);
        CHECK(at_half.P <= tol);
        CHECK(at_one.x <= tol);
        CHECK(at_one.P <= tol);
    }

    TEST_CASE_TEMPLATE("SigmaPoints alone among the options: a field left out keeps the default of the filter's scalar, not the option's", T, float, double) {
        const T                            Ts = static_cast<T>(0.01);
        const design::KalmanNoise<2, 0, T> noise{.Q = Matrix<2, 2, T>::identity()};
        const T                            alpha = damp::is_same_v<T, float> ? T{0.5} : static_cast<T>(1e-3);

        const UnscentedKalmanFilter plain{DampedPendulum<T>{}, Ts, noise};
        CHECK(plain.sigma_points().alpha == alpha);
        CHECK(plain.sigma_points().beta == T{2});
        CHECK(plain.sigma_points().kappa == T{0});

        const UnscentedKalmanFilter weighted{DampedPendulum<T>{}, Ts, noise, design::SigmaPoints{.beta = 0.0}}; // a double's, on a float filter too
        CHECK(weighted.sigma_points().alpha == alpha);
        CHECK(weighted.sigma_points().beta == T{0});
        CHECK(weighted.weights().gamma == plain.weights().gamma);

        const UnscentedKalmanFilter wide{DampedPendulum<T>{}, Ts, noise, design::SigmaPoints{.alpha = 1.0, .kappa = 1.0}, design::InitialEstimate{0.5, 0.0}};
        CHECK(wide.sigma_points().alpha == T{1});
        CHECK(wide.weights().gamma == doctest::Approx(1.7320508)); // √(n + κ), n = 2
        CHECK(wide.state()[0] == T{0.5});
        CHECK(wide.covariance() == Matrix<2, 2, T>::identity());
    }

    TEST_CASE("at the double default α = 10⁻³ the two agree to the covariance form's own cancellation") {
        //! W₀ᶜ ≈ −10⁶ there: the covariance form sums terms 10⁶ times P and cancels them. Against a
        //! long-double covariance form the factor's filter is within 3·10⁻⁹ of P on this run, with
        //! -ffast-math or without; a double covariance form was within 2·10⁻⁹ in one build and 10⁻⁴
        //! in another, so it bounds the gap here and is no tighter oracle.
        const auto at_default = run_against_covariance_form<double>(design::SigmaPoints<double>{});
        CHECK(at_default.x <= 1e-3);
        CHECK(at_default.P <= 1e-3);
    }

    TEST_CASE("κ < 0 and β < α²: both centre weights negative, the centre's term taken out by a downdate, the same filter") {
        const auto gaps = run_against_covariance_form<double>(design::SigmaPoints<double>{.alpha = 1.0, .beta = 0.0, .kappa = -1.0});
        CHECK(gaps.x <= 1e-12);
        CHECK(gaps.P <= 1e-12);
    }

    TEST_CASE("in float at α = 10⁻³ the covariance form loses P; the factor keeps the filter running") {
        //! W₀ᶜ ≈ −10⁶: the covariance form sums terms 10⁶ times P, and float's rounding of them
        //! leaves no factor within a few hundred ticks. Where it fails depends on the rounding the
        //! build does: from these five starts it failed two to five times in the builds tried
        //! (the flag matrix, and -O3 -ffast-math -march=x86-64-v3). The factor's filter takes every
        //! reading from all five. α = 10⁻³ is a double recipe: the second differences are γ² ≈ 2·10⁻⁶
        //! of the state, near float's resolution, so it tracks the pendulum to 5·10⁻³ rad (rms)
        //! against 8·10⁻⁴ at the float default α = 0.5, where the covariance form is sound.
        int failures = 0;
        for (const double theta0 : {0.0, 0.4, 1.0, 2.0, -1.5}) {
            const auto tight = track_pendulum<float>(design::SigmaPoints<float>{.alpha = 1e-3F}, theta0);
            CAPTURE(theta0);
            failures += tight.covariance_form_failed ? 1 : 0;
            CHECK(tight.valid);
            CHECK(tight.refused == 0);
            if (theta0 + 0.5 < 1.0) { // sin θ reads θ and π − θ alike: a swing that starts nearer π/2 may settle on the mirror, at any α
                CHECK(tight.rms <= 1e-2);
            }
        }
        CHECK(failures >= 1);
        const auto at_default = track_pendulum<float>(design::SigmaPoints<float>{});
        CHECK_FALSE(at_default.covariance_form_failed);
        CHECK(at_default.refused == 0);
        CHECK(at_default.rms <= 2e-3);
    }

    TEST_CASE_TEMPLATE("a reading that is not finite, or an h that is not at a sigma point, is refused: the estimate and the factor bit for bit", T, float, double) {
        struct Wall { // h is not finite past θ = 10⁻⁴, inside the sigma points' spread in either scalar
            ColVec<1, T> operator()(const ColVec<2, T>& x, const ColVec<1, T>& /*u*/) const {
                return ColVec<1, T>{(x[0] > static_cast<T>(1e-4)) ? runtime_nan<T>() : x[0]};
            }
        };
        UnscentedKalmanFilter<DampedPendulum<T>, T> ukf{DampedPendulum<T>{}, static_cast<T>(0.01), {.Q = Matrix<2, 2, T>::identity() * static_cast<T>(1e-2)}};
        ukf.predict(ColVec<1, T>{});
        ukf.reset(); // the start, 0 and P = I, and the last status back to ok: the refusal must write its own
        const auto x_before = ukf.state();
        const auto S_before = ukf.covariance_factor();
        const auto unchanged = [&] { return (ukf.state() - x_before).norm() == T{0} && (ukf.covariance_factor() - S_before).norm() == T{0}; };
        for (const T bad : {runtime_nan<T>(), runtime_inf<T>()}) {
            ukf.reset();
            ukf.update(SinAngle<T>{}, ColVec<1, T>{bad}, static_cast<T>(1e-2));
            CHECK(ukf.last_status() == UpdateStatus::refused);
            CHECK(unchanged());
        }
        ukf.reset();
        ukf.update(Wall{}, ColVec<1, T>{T{0}}, static_cast<T>(1e-2)); // P = I puts a sigma point past the wall
        CHECK(ukf.last_status() == UpdateStatus::refused);
        CHECK(unchanged());
        CHECK(ukf.valid()); // a refused reading leaves the filter running
        ukf.update(SinAngle<T>{}, ColVec<1, T>{static_cast<T>(0.1)}, static_cast<T>(1e-2));
        CHECK(ukf.last_status() == UpdateStatus::ok);
    }

    TEST_CASE("a model that is not finite at a sigma point stops the filter, the estimate and the factor where they were") {
        struct Blowup { // not finite past θ = 10⁻⁴: the sigma points of P = I reach it, those of P = 10⁻¹² I do not
            ColVec<2> operator()(const ColVec<2>& x, const ColVec<1>& /*u*/) const { return ColVec<2>{(x[0] > 1e-4) ? runtime_nan() : x[1], 0.0}; }
        };
        UnscentedKalmanFilter<Blowup, double> ukf{Blowup{}, 0.01, {.Q = Matrix<2, 2>::identity() * 1e-6}};
        const auto                            S_before = ukf.covariance_factor();
        ukf.predict(ColVec<1>{});
        CHECK_FALSE(ukf.valid());
        CHECK(ukf.state()[0] == 0.0);
        CHECK((ukf.covariance_factor() - S_before).norm() == 0.0);
        ukf.update(Position{}, ColVec{0.0}, 1e-2);
        CHECK(ukf.last_status() == UpdateStatus::refused);
        CHECK(ukf.reset(ColVec<2>{}, Matrix<2, 2>::identity() * 1e-12)); // a spread the model takes
        CHECK(ukf.valid());
        ukf.predict(ColVec<1>{});
        CHECK(ukf.valid());
    }

    TEST_CASE_TEMPLATE("cholesky_downdate: S Sᵀ − v vᵀ, a zero column v does not reach, and a refusal that leaves S", T, float, double) {
        const Matrix<3, 3, T> P{{T{4}, T{2}, static_cast<T>(0.4)}, {T{2}, T{3}, static_cast<T>(0.5)}, {static_cast<T>(0.4), static_cast<T>(0.5), T{2}}};
        Matrix<3, 3, T>       S{};
        REQUIRE(detail::semidefinite_factor(P, S));
        const ColVec<3, T> v{static_cast<T>(0.9), static_cast<T>(-0.4), static_cast<T>(0.7)};
        Matrix<3, 3, T>    D = S;
        REQUIRE(detail::cholesky_downdate(D, v));
        const Matrix<3, 3, T> expected = P - (v * v.t());
        const auto            got = detail::covariance_of_factor(D);
        for (size_t i = 0; i < 3; ++i) {
            CHECK(D(i, i) > T{0});
            for (size_t j = 0; j < 3; ++j) {
                CHECK(static_cast<double>(got(i, j)) == doctest::Approx(static_cast<double>(expected(i, j))).epsilon(64.0 * static_cast<double>(eps<T>())));
                if (j > i) {
                    CHECK(D(i, j) == T{0});
                }
            }
        }

        // A state known exactly (a zero column) passes when v is zero there.
        const Matrix<2, 2, T> singular{{T{0}, T{0}}, {T{0}, T{2}}};
        Matrix<2, 2, T>       Z{};
        REQUIRE(detail::semidefinite_factor(singular, Z));
        CHECK(detail::cholesky_downdate(Z, ColVec<2, T>{T{0}, T{1}}));
        CHECK(detail::covariance_of_factor(Z)(1, 1) == doctest::Approx(1.0).epsilon(8.0 * static_cast<double>(eps<T>())));

        // Taking out more than is there: refused, S as it was.
        Matrix<3, 3, T> E = S;
        CHECK_FALSE(detail::cholesky_downdate(E, ColVec<3, T>{T{3}, T{0}, T{0}}));
        CHECK((E - S).norm() == T{0});
        CHECK_FALSE(detail::cholesky_downdate(Z, ColVec<2, T>{T{1}, T{0}})); // along a zero column
    }
}
