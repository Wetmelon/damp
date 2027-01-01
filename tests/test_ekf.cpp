// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)


#include <cstddef>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/estimation/ekf.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/estimation/update_status.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/matrix_traits.hpp"
#include "damp/systems/model_concepts.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;
using damp::test::runtime_inf;
using damp::test::runtime_nan;

// The Extended Kalman Filter handles nonlinear dynamics/measurement by
// linearizing about the current estimate. The model is the continuous
// Dynamics ẋ = f(x, u), a struct or a lambda the filter holds, and each reading
// comes with its Measurement y = h(x, u) and R; the filter integrates f
// over its sample time with one RK4 step, and takes the model's own Jacobians
// when it provides them, central differences otherwise. These tests cover:
// (1) the linear case, where the EKF must reduce to the linear Kalman filter of
// the RK4-discretized plant; (2) a genuinely nonlinear measurement
// (range-to-origin) with analytic and numerical Jacobians; (3) two readings of
// different sizes on one filter; and (4) the singular-innovation failure path.
//
// @see "Optimal State Estimation" (Simon, 2006), §13.3.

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

// One state measured, by central differences.
template<size_t I>
struct Component {
    ColVec<1> operator()(const ColVec<2>& x, const ColVec<1>& /*u*/) const { return ColVec<1>{x[I]}; }
};

// Both states measured.
struct BothStates {
    ColVec<2> operator()(const ColVec<2>& x, const ColVec<1>& /*u*/) const { return x; }
};

// A constant h: its central-difference Jacobian is C = 0.
struct Blind {
    ColVec<1> operator()(const ColVec<2>& /*x*/, const ColVec<1>& /*u*/) const { return ColVec{0.0}; }
};

// Range to the origin r = √(x² + y²), with its Jacobian [x/r, y/r].
struct RangeToOrigin {
    ColVec<1> operator()(const ColVec<2>& x, const ColVec<1>& /*u*/) const {
        return ColVec<1>{damp::sqrt((x[0] * x[0]) + (x[1] * x[1]))};
    }
    [[nodiscard]] MeasurementJacobian<2, 1, 1> jacobian(const ColVec<2>& x, const ColVec<1>& u) const {
        const double r = (*this)(x, u)[0];
        const double rs = r > 1e-9 ? r : 1e-9;
        return {.C = Matrix<1, 2>{{x[0] / rs, x[1] / rs}}};
    }
};
static_assert(AnalyticMeasurement<RangeToOrigin, 2, 1, 1, double>);

// The same range without the Jacobian: central differences.
struct RangeNumeric {
    ColVec<1> operator()(const ColVec<2>& x, const ColVec<1>& u) const { return RangeToOrigin{}(x, u); }
};
static_assert(!AnalyticMeasurement<RangeNumeric, 2, 1, 1, double>);

struct ConstantVelocityF {
    ColVec<2, float> operator()(const ColVec<2, float>& x, const ColVec<1, float>& /*u*/) const { return ColVec<2, float>{x[1], 0.0F}; }
};

struct PositionF {
    ColVec<1, float> operator()(const ColVec<2, float>& x, const ColVec<1, float>& /*u*/) const { return ColVec<1, float>{x[0]}; }
};

const ColVec<1> kNoInput{};

// Magnetic levitation, ẍ = g − (k/m)·(i/x)², the gap in metres (per_metre = 1) or millimetres
// (per_metre = 1000). At the equilibrium current ∂ẍ/∂x = 2g/x, near 3924 /s² at a 5 mm gap in
// either unit.
struct MaglevF {
    float i{};
    float per_metre{1.0F};

    ColVec<2, float> operator()(const ColVec<2, float>& x, const ColVec<1, float>& /*u*/) const {
        const float ratio = i * per_metre / x[0]; // i / gap in metres
        return ColVec<2, float>{x[1], per_metre * (9.81F - (5e-4F * ratio * ratio))};
    }
};

// The same plant with its Jacobian, ∂ẍ/∂x = 2(k/m)·(i/x)²/x.
struct MaglevAnalyticF : MaglevF {
    [[nodiscard]] DynamicsJacobian<2, 1, float> jacobian(const ColVec<2, float>& x, const ColVec<1, float>& /*u*/) const {
        const float ratio = i * per_metre / x[0];
        return {.A = Matrix<2, 2, float>{{0.0F, 1.0F}, {per_metre * 2.0F * 5e-4F * ratio * ratio / x[0], 0.0F}}};
    }
};
static_assert(AnalyticDynamics<MaglevAnalyticF, 2, 1, float>);

// The pendulum of ExtendedKalmanFilter's documentation, θ from the upright: θ̈ = 9.81·sin θ − 0.5·θ̇ + u.
struct PendulumF {
    ColVec<2, float> operator()(const ColVec<2, float>& x, const ColVec<1, float>& u) const {
        return ColVec<2, float>{x[1], (9.81F * damp::sin(x[0])) - (0.5F * x[1]) + u[0]};
    }
};

// A heading and a gyro bias: θ̇ = ω − b with ω the gyro reading (the input), ḃ = 0; ∂θ̇/∂b = −1.
// The volatile store rounds ω − b to float as a model compiled apart would; inlined under
// -ffast-math, (ω − b⁺) − (ω − b⁻) would fold to b⁻ − b⁺ and hide the step's roundoff.
struct HeadingBiasF {
    ColVec<2, float> operator()(const ColVec<2, float>& x, const ColVec<1, float>& u) const {
        volatile float rate = u[0] - x[1];
        return ColVec<2, float>{rate, 0.0F};
    }
};

// Φ P₀ Φᵀ, Φ the RK4 stability function of A·Ts: one predict's covariance with Q = 0.
Matrix<2, 2> rk4_covariance(const Matrix<2, 2>& A, double Ts, const Matrix<2, 2>& P0) {
    const Matrix<2, 2> M = A * Ts;
    const Matrix<2, 2> M2 = M * M;
    const Matrix<2, 2> M3 = M2 * M;
    const Matrix<2, 2> Phi = Matrix<2, 2>::identity() + M + (M2 * 0.5) + (M3 * (1.0 / 6.0)) + ((M3 * M) * (1.0 / 24.0));
    return Phi * P0 * Phi.transpose();
}

// The model as a captureless lambda: the filter deduces from it, the scalar from its ColVec.
constexpr auto                        kConstantVelocityLambda = [](const ColVec<2, float>& x, const ColVec<1, float>& /*u*/) { return ColVec<2, float>{x[1], 0.0F}; };
static constinit ExtendedKalmanFilter kLambdaEKF{kConstantVelocityLambda, 0.1F, {.Q = Matrix<2, 2, float>::identity() * 1e-2F}};
static_assert(std::is_same_v<decltype(kLambdaEKF), ExtendedKalmanFilter<std::remove_cvref_t<decltype(kConstantVelocityLambda)>, float>>);

// A struct model deduces too, and its scalar is the default.
static constinit ExtendedKalmanFilter kStructEKF{ConstantVelocity{}, 0.1, {.Q = Matrix<2, 2>::identity() * 1e-2}};
static_assert(std::is_same_v<decltype(kStructEKF), ExtendedKalmanFilter<ConstantVelocity, double>>);

// A struct member names the model type.
struct HoldsFilter {
    ExtendedKalmanFilter<ConstantVelocityF> ekf_{ConstantVelocityF{}, 0.1F, {.Q = Matrix<2, 2, float>::identity()}};
};

} // namespace

TEST_SUITE("Extended Kalman Filter") {
    TEST_CASE("linear dynamics + linear measurement converges to truth") {
        // Constant velocity with a position measurement: a linear f/h is the
        // degenerate EKF — it should behave like a KF.
        const double       Ts = 0.1;
        const Matrix<2, 2> A{{1.0, Ts}, {0.0, 1.0}};
        const Matrix       Q{{1e-4, 0.0}, {0.0, 1e-4}};
        const Matrix<1, 1> R{1e-2};

        ExtendedKalmanFilter<ConstantVelocity, double> ekf{ConstantVelocity{}, Ts, {.Q = Q * (1.0 / Ts)}};

        // Truth propagates with the same A; feed noiseless position measurements.
        ColVec x_true{0.0, 1.0}; // moving at 1 m/s
        for (int k = 0; k < 100; ++k) {
            x_true = A * x_true;
            ekf.predict(kNoInput);
            const ColVec<1> y{x_true[0]};
            ekf.update(Component<0>{}, y, R);
            REQUIRE(ekf.last_status() == UpdateStatus::ok);
        }

        // Estimator must recover both the measured position and the *unmeasured*
        // velocity (observable through the dynamics coupling).
        CHECK(ekf.state()[0] == doctest::Approx(x_true[0]).epsilon(1e-3));
        CHECK(ekf.state()[1] == doctest::Approx(1.0).epsilon(1e-2));
    }

    TEST_CASE("on a linear model predict is the Kalman time update of the RK4 discretization, the density by the trapezoidal rule") {
        // Damped oscillator ẋ = A x + B u. One RK4 step with u held is
        // x⁺ = Φ x + Ts·S·B u, Φ = I + M + M²/2 + M³/6 + M⁴/24 and
        // S = I + M/2 + M²/6 + M³/24 (M = A·Ts): the mean and the covariance must
        // both propagate with that Φ, the density Q_c added half before and half after it.
        const Oscillator   osc{};
        const double       Ts = 0.05;
        const Matrix<2, 2> Qc = Matrix<2, 2>::identity() * 0.02;
        const Matrix       P0{{0.5, 0.1}, {0.1, 0.2}};
        const ColVec       x0{0.3, -0.2};
        const ColVec       u{0.7};

        const Matrix<2, 2> I = Matrix<2, 2>::identity();
        const Matrix<2, 2> M = osc.A * Ts;
        const Matrix<2, 2> M2 = M * M;
        const Matrix<2, 2> M3 = M2 * M;
        const Matrix<2, 2> Phi = I + M + (M2 * 0.5) + (M3 * (1.0 / 6.0)) + ((M3 * M) * (1.0 / 24.0));
        const Matrix<2, 2> S = I + (M * 0.5) + (M2 * (1.0 / 6.0)) + (M3 * (1.0 / 24.0));
        const ColVec<2>    x_expected = (Phi * x0) + ((S * (osc.B * u)) * Ts);
        const Matrix<2, 2> half = Qc * (0.5 * Ts);
        const Matrix<2, 2> P_expected = (Phi * (P0 + half) * Phi.transpose()) + half;

        ExtendedKalmanFilter<Oscillator, double> ekf{osc, Ts, {.Q = Qc}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}};
        REQUIRE(ekf.valid());
        ekf.predict(u);

        for (size_t i = 0; i < 2; ++i) {
            CHECK(ekf.state()[i] == doctest::Approx(x_expected[i]).epsilon(1e-12));
            for (size_t j = 0; j < 2; ++j) {
                CHECK(ekf.covariance()(i, j) == doctest::Approx(P_expected(i, j)).epsilon(1e-12));
            }
        }
    }

    TEST_CASE("on a linear model the noise added per step is Van Loan's to (‖A‖·Ts)²/12, as design::kalman takes the density") {
        //! Q_d = (Ts/2)(Φ Q_c Φᵀ + Q_c) against ∫ e^{Aτ} Q_c e^{Aᵀτ} dτ: the trapezoid's error is
        //! (Ts³/12)·(A²Q_c + 2A Q_c Aᵀ + Q_c A²ᵀ), about (‖A‖·Ts)²/12 of Q_d. ‖A‖·Ts = 0.2 here.
        const Oscillator                         osc{};
        const double                             Ts = 0.05;
        const Matrix<2, 2>                       Qc = Matrix<2, 2>::diagonal({0.0, 0.3}); // noise on the rate only: singular
        ExtendedKalmanFilter<Oscillator, double> ekf{osc, Ts, {.Q = Qc}, design::InitialCovariance{.P0 = Matrix<2, 2>::zeros()}};
        ekf.predict(ColVec{0.0});
        const auto exact = design::detail::noise_per_step(osc.A, Matrix<2, 2>::identity(), Qc, Ts);
        REQUIRE(exact);
        // The trapezoid's leading error; the next term is about (Ts/2)·‖A‖ = 0.1 of it.
        const Matrix<2, 2> A2 = osc.A * osc.A;
        const Matrix<2, 2> leading = ((A2 * Qc) + ((osc.A * Qc * osc.A.transpose()) * 2.0) + (Qc * A2.transpose())) * (Ts * Ts * Ts / 12.0);
        double             largest = 0.0;
        for (size_t i = 0; i < 2; ++i) {
            for (size_t j = 0; j < 2; ++j) {
                largest = damp::max(largest, damp::abs(leading(i, j)));
            }
        }
        for (size_t i = 0; i < 2; ++i) {
            for (size_t j = 0; j < 2; ++j) {
                CHECK(damp::abs((ekf.covariance()(i, j) - (*exact)(i, j)) - leading(i, j)) <= 0.3 * largest);
            }
        }
        CHECK(largest <= 2e-3 * exact->norm()); // (‖A‖·Ts)²/12 of Q_d at most
        CHECK(ekf.covariance()(0, 0) > 0.0);    // the rate's noise reaches the position within the step
    }

    TEST_CASE("a millimetre-scale state in metres takes an analytic jacobian(x, u) or millimetre units, in float") {
        //! Central differences step the gap by ∛eps·max(|x|, 1) ≈ 4.9e-3 m in float, as large as
        //! the 5 mm gap itself (the documented limitation); the model's own Jacobian, or the gap
        //! stated in millimetres, gives the A₂₁ column. P(1, 0) ≈ Ts·A₂₁·P₀₀ + P₀₁ reads it.
        const float        gap = 0.005F;
        const float        current = gap * damp::sqrt(9.81F / 5e-4F);
        const double       Ts = 1e-4;
        const Matrix       P0{{1e-6, 0.0}, {0.0, 1e-4}};
        const Matrix<2, 2> P_expected = rk4_covariance(Matrix<2, 2>{{0.0, 1.0}, {2.0 * 9.81 / static_cast<double>(gap), 0.0}}, Ts, P0);
        const auto         p10 = [&]<typename Model>(const Model& model) {
            const float                        unit = model.per_metre;
            ExtendedKalmanFilter<Model, float> ekf{model, static_cast<float>(Ts), {.Q = Matrix<2, 2, float>{}}, design::InitialEstimate{gap * unit, 0.0F}, design::InitialCovariance{.P0 = P0.as<float>() * (unit * unit)}};
            ekf.predict(ColVec<1, float>{});
            return static_cast<double>(ekf.covariance()(1, 0) / (unit * unit)) / P_expected(1, 0);
        };
        CHECK(p10(MaglevAnalyticF{MaglevF{.i = current}}) == doctest::Approx(1.0).epsilon(1e-2));
        CHECK(p10(MaglevF{.i = current, .per_metre = 1000.0F}) == doctest::Approx(1.0).epsilon(1e-2));
        CHECK(damp::abs(p10(MaglevF{.i = current}) - 1.0) > 0.5); // central differences in metres
    }

    TEST_CASE("central differences keep the Jacobian for a large P₀ and a small P, in float") {
        //! The step is ∛eps·max(|x̂ᵢ|, 1), not tied to √Pᵢᵢ: a step of √P₀ = 1e3 rad would sample
        //! sin θ far from 0, and a step of a few 1e-8 would fall below the roundoff of f.
        SUBCASE("documented pendulum, P₀ = 1e6·I at θ = 0") {
            const Matrix<2, 2>                     P0 = Matrix<2, 2>::identity() * 1e6;
            const Matrix<2, 2>                     P_expected = rk4_covariance(Matrix{{0.0, 1.0}, {9.81, -0.5}}, 0.01, P0);
            ExtendedKalmanFilter<PendulumF, float> ekf{PendulumF{}, 0.01F, {.Q = Matrix<2, 2, float>{}}, design::InitialCovariance{.P0 = P0.as<float>()}};
            ekf.predict(ColVec<1, float>{});
            CHECK(static_cast<double>(ekf.covariance()(1, 0)) / P_expected(1, 0) == doctest::Approx(1.0).epsilon(1e-2));
        }
        SUBCASE("gyro bias with std(b) = 1e-5 rad/s at b = 0, ω = 3 rad/s") {
            const Matrix                              P0{{1e-4, 0.0}, {0.0, 1e-10}};
            const Matrix<2, 2>                        P_expected = rk4_covariance(Matrix{{0.0, -1.0}, {0.0, 0.0}}, 0.01, P0);
            ExtendedKalmanFilter<HeadingBiasF, float> ekf{HeadingBiasF{}, 0.01F, {.Q = Matrix<2, 2, float>{}}, design::InitialCovariance{.P0 = P0.as<float>()}};
            ekf.predict(ColVec{3.0F});
            CHECK(static_cast<double>(ekf.covariance()(0, 1)) / P_expected(0, 1) == doctest::Approx(1.0).epsilon(1e-2)); // −Ts·P₁₁: the ∂θ̇/∂b column
        }
    }

    TEST_CASE("nonlinear range measurement, analytic and central-difference Jacobians") {
        // A static point observed through range-to-origin r = √(x² + y²):
        // a nonlinear h whose Jacobian is [x/r, y/r]. The EKF must localize the
        // point from range alone given a decent prior, with the analytic
        // Jacobian and with central differences alike.
        const Matrix<2, 2> Qc = Matrix<2, 2>::identity() * 1e-4;
        const ColVec       x0{2.5, 4.5};
        const Matrix<1, 1> R{1e-4};

        ExtendedKalmanFilter<Stationary, double> analytic{Stationary{}, 0.01, {.Q = Qc}, design::InitialEstimate{x0}};
        ExtendedKalmanFilter<Stationary, double> numeric{Stationary{}, 0.01, {.Q = Qc}, design::InitialEstimate{x0}};

        const ColVec y{5.0}; // true point (3, 4)
        for (int k = 0; k < 50; ++k) {
            analytic.predict(kNoInput);
            numeric.predict(kNoInput);
            analytic.update(RangeToOrigin{}, y, R);
            REQUIRE(analytic.last_status() == UpdateStatus::ok);
            numeric.update(RangeNumeric{}, y, R);
            REQUIRE(numeric.last_status() == UpdateStatus::ok);
        }

        // Range-only obs can't fix the tangential direction, but the estimate
        // must at least land on the correct measurement manifold (range ≈ 5).
        const double r_est = damp::sqrt(analytic.state()[0] * analytic.state()[0] + analytic.state()[1] * analytic.state()[1]);
        CHECK(r_est == doctest::Approx(5.0).epsilon(1e-2));

        // A central difference carries a relative error of order ∛eps² ≈ 4e-11.
        const double fd_error = damp::cbrt(eps<double>()) * damp::cbrt(eps<double>());
        CHECK(numeric.state()[0] == doctest::Approx(analytic.state()[0]).epsilon(1e3 * fd_error));
        CHECK(numeric.state()[1] == doctest::Approx(analytic.state()[1]).epsilon(1e3 * fd_error));
    }

    TEST_CASE("two readings of different sizes on one filter") {
        // A scalar position reading and a 2-axis full-state reading update the same estimate,
        // each with its own (h, R). P = I, R₁ = 1, C₁ = [1 0]: the scalar reading y₁ = 2 moves
        // x₀ by P₀₀/(P₀₀ + R₁)·2 = 1 and leaves P = diag(0.5, 1). The 2-axis reading
        // y = (4, 2) with R = I then moves x₀ by 0.5/1.5·(4 − 1) = 1 and x₁ by 1/2·2 = 1, and
        // leaves P = diag(1/3, 1/2).
        ExtendedKalmanFilter<Stationary, double> ekf{Stationary{}, 0.1, {.Q = Matrix<2, 2>::zeros()}};

        ekf.update(Component<0>{}, ColVec{2.0}, 1.0);
        REQUIRE(ekf.last_status() == UpdateStatus::ok);
        CHECK(ekf.state()[0] == doctest::Approx(1.0).epsilon(1e-12));
        CHECK(ekf.state()[1] == doctest::Approx(0.0));
        CHECK(ekf.covariance()(0, 0) == doctest::Approx(0.5).epsilon(1e-12));

        ekf.update(BothStates{}, ColVec{4.0, 2.0}, Matrix<2, 2>::identity());
        REQUIRE(ekf.last_status() == UpdateStatus::ok);
        CHECK(ekf.state()[0] == doctest::Approx(2.0).epsilon(1e-12));
        CHECK(ekf.state()[1] == doctest::Approx(1.0).epsilon(1e-12));
        CHECK(ekf.covariance()(0, 0) == doctest::Approx(1.0 / 3.0).epsilon(1e-12));
        CHECK(ekf.covariance()(1, 1) == doctest::Approx(0.5).epsilon(1e-12));
    }

    TEST_CASE("predict-only grows covariance; update shrinks it") {
        ExtendedKalmanFilter<ConstantVelocity, double> ekf{ConstantVelocity{}, 0.1, {.Q = Matrix<2, 2>::identity() * 1e-2}, design::InitialCovariance{.P0 = Matrix<2, 2>::identity() * 0.1}};

        const double p0 = ekf.covariance()(0, 0);
        ekf.predict(kNoInput);
        const double p_after_predict = ekf.covariance()(0, 0);
        CHECK(p_after_predict > p0); // prediction adds uncertainty

        ekf.update(Component<0>{}, ColVec{0.0}, 1e-2);
        REQUIRE(ekf.last_status() == UpdateStatus::ok);
        const double p_after_update = ekf.covariance()(0, 0);
        CHECK(p_after_update < p_after_predict); // measurement removes uncertainty
    }

    TEST_CASE("update returns false on singular innovation covariance") {
        // R = 0 and a measurement that sees nothing makes S = C P Cᵀ + R = 0,
        // not positive definite; the update must fail gracefully (false), not crash.
        ExtendedKalmanFilter<Stationary, double> ekf{Stationary{}, 0.1, {.Q = Matrix<2, 2>::zeros()}, design::InitialCovariance{.P0 = Matrix<2, 2>::zeros()}};
        ekf.predict(kNoInput);
        ekf.update(Blind{}, ColVec{1.0}, 0.0);
        CHECK(ekf.last_status() == UpdateStatus::refused);
        CHECK(ekf.state()[0] == 0.0); // the estimate is unchanged
        CHECK(ekf.reset(ColVec<2>{}, Matrix<2, 2>::identity()));
        CHECK(ekf.last_status() == UpdateStatus::ok);
    }

    TEST_CASE("sequential scalar updates with inter-measurement state clamping") {
        // The intended workflow for constrained estimation: fold in measurements one scalar
        // reading at a time, and clamp the affected state between updates via set_state.
        // Clamping a fused vector update can't enforce the constraint each measurement sees;
        // clamping between scalar updates can. Here state[0] is physically bounded to
        // [0, 1] (e.g. a duty cycle / SoC) and must never leave that box even
        // though a noisy measurement pushes the raw estimate past 1.
        ExtendedKalmanFilter<Stationary, double> ekf{Stationary{}, 0.01, {.Q = Matrix<2, 2>::identity() * 0.1}, design::InitialEstimate{0.5, 0.5}};
        const Matrix<1, 1>                       R{1e-2};

        for (int k = 0; k < 200; ++k) {
            ekf.predict(kNoInput);

            // Scalar update #1: measurement of state[0] sits above its physical
            // bound (1.2 > 1.0). Fuse it, then clamp before the next update.
            ekf.update(Component<0>{}, ColVec{1.2}, R);
            REQUIRE(ekf.last_status() == UpdateStatus::ok);
            ColVec<2> x = ekf.state();
            x[0] = damp::clamp(x[0], 0.0, 1.0);
            CHECK(ekf.set_state(x));

            // The clamped estimate is what the second scalar update sees.
            CHECK(ekf.state()[0] <= 1.0 + 1e-12);
            ekf.update(Component<1>{}, ColVec{0.3}, R);
            REQUIRE(ekf.last_status() == UpdateStatus::ok);
        }

        CHECK(ekf.state()[0] == doctest::Approx(1.0)); // pinned at the bound
        CHECK(ekf.state()[1] == doctest::Approx(0.3).epsilon(0.05));
    }

    TEST_CASE("set_state / reset") {
        ExtendedKalmanFilter<Stationary, double> ekf{};
        CHECK(ekf.set_state(ColVec{1.5, -2.0}));
        CHECK(ekf.state()[0] == doctest::Approx(1.5));
        CHECK(ekf.state()[1] == doctest::Approx(-2.0));

        CHECK(ekf.reset(ColVec{0.5, 7.0}, Matrix<2, 2>::identity() * 3.0));
        CHECK(ekf.state()[1] == doctest::Approx(7.0));
        CHECK(ekf.covariance()(0, 0) == doctest::Approx(3.0));
        CHECK(ekf.covariance()(1, 1) == doctest::Approx(3.0));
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
        ExtendedKalmanFilter<Drift, T>     ekf{Drift{}, Ts, noise, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}};
        const Matrix<2, 2, T>              S0 = ekf.covariance_factor();
        const auto                         run = [&](auto& f) {
            for (int k = 0; k < 10; ++k) {
                f.predict(ColVec<1, T>{});
                f.update(Seen{}, ColVec<1, T>{T{3}}, static_cast<T>(1e-2));
                REQUIRE(f.last_status() == UpdateStatus::ok);
            }
        };
        run(ekf);
        CHECK(ekf.state()[0] != x0[0]); // the updates moved the estimate
        CHECK(ekf.nis() != T{0});
        ekf.reset();
        CHECK(ekf.state() == x0); // the start, held: nothing refactored
        CHECK(ekf.covariance_factor() == S0);
        CHECK(ekf.last_status() == UpdateStatus::ok);
        CHECK(ekf.nis() == T{0});
        CHECK(ekf.reset(ColVec<2, T>{}, Matrix<2, 2, T>::identity())); // elsewhere: the start stays
        run(ekf);
        ekf.reset();
        CHECK(ekf.state() == x0);
        CHECK(ekf.covariance_factor() == S0);

        //! Left out, the start is 0 and the identity.
        ExtendedKalmanFilter<Drift, T> plain{Drift{}, Ts, noise};
        run(plain);
        plain.reset();
        CHECK(plain.state() == ColVec<2, T>{});
        CHECK(plain.covariance() == Matrix<2, 2, T>::identity());

        //! A P₀ that did not factor: valid after a reset with one that does, and not again after reset().
        ExtendedKalmanFilter<Drift, T> unsure{Drift{}, Ts, noise, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = Matrix<2, 2, T>{{T{1}, T{2}}, {T{2}, T{1}}}}};
        CHECK_FALSE(unsure.valid());
        CHECK(unsure.reset(x0, P0));
        CHECK(unsure.valid());
        unsure.reset();
        CHECK_FALSE(unsure.valid());
    }

    TEST_CASE("a Ts that is not finite and positive, a density or a P₀ that is not a covariance: not valid, and the filter changes nothing") {
        const Matrix<2, 2> Qc = Matrix<2, 2>::identity() * 1e-2;
        const ColVec       x0{1.0, 2.0};
        for (const double Ts : {0.0, -0.1, runtime_nan(), runtime_inf()}) {
            ExtendedKalmanFilter<ConstantVelocity, double> ekf{ConstantVelocity{}, Ts, {.Q = Qc}, design::InitialEstimate{x0}};
            CHECK_FALSE(ekf.valid());
            CHECK(ekf.sample_time() == 0.0);
            ekf.predict(kNoInput);
            CHECK(ekf.state()[0] == 1.0);
            CHECK(ekf.state()[1] == 2.0);
            CHECK(ekf.covariance()(0, 0) == 1.0);
            ekf.update(Component<0>{}, ColVec{0.0}, 1e-2);
            CHECK(ekf.last_status() == UpdateStatus::refused);
            CHECK(ekf.state()[0] == 1.0);
        }
        ExtendedKalmanFilter<ConstantVelocity, double> indefinite_noise{ConstantVelocity{}, 0.1, {.Q = Matrix{{-1.0, 0.0}, {0.0, 1.0}}}, design::InitialEstimate{x0}};
        CHECK_FALSE(indefinite_noise.valid());
        ExtendedKalmanFilter<ConstantVelocity, double> nan_noise{ConstantVelocity{}, 0.1, {.Q = Matrix<2, 2>::identity() * runtime_nan()}, design::InitialEstimate{x0}};
        CHECK_FALSE(nan_noise.valid());

        // A P₀ that is not a covariance: the identity, not valid until a reset with one that is.
        ExtendedKalmanFilter<ConstantVelocity, double> ekf{ConstantVelocity{}, 0.1, {.Q = Qc}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = Matrix{{1.0, 2.0}, {2.0, 1.0}}}};
        CHECK_FALSE(ekf.valid());
        CHECK(ekf.covariance()(0, 0) == 1.0);
        CHECK(ekf.reset(x0, Matrix<2, 2>::identity()));
        CHECK(ekf.valid());
        ekf.predict(kNoInput);
        CHECK(ekf.state()[0] == doctest::Approx(1.2)); // p + v·Ts
    }

    TEST_CASE("a lambda model in static constinit, with a lambda and a struct measurement") {
        // Constant velocity from x = 0, v = 0, P = I: a position reading y = 0.5 with R = 1 moves
        // p by P₀₀/(P₀₀ + R)·0.5 = 0.25.
        HoldsFilter    holder{};
        constexpr auto position = [](const ColVec<2, float>& x, const ColVec<1, float>& /*u*/) { return ColVec<1, float>{x[0]}; };
        auto           ekf = kLambdaEKF;
        ekf.update(position, ColVec{0.5F}, 1.0F);
        REQUIRE(ekf.last_status() == UpdateStatus::ok);
        CHECK(ekf.state()[0] == doctest::Approx(0.25).epsilon(1e-5));
        holder.ekf_.update(PositionF{}, ColVec{0.5F}, 1.0F);
        REQUIRE(holder.ekf_.last_status() == UpdateStatus::ok);
        CHECK(holder.ekf_.state()[0] == doctest::Approx(0.25).epsilon(1e-6));
        CHECK(kStructEKF.sample_time() == doctest::Approx(0.1));
    }

    TEST_CASE("the default scalar is the model's") {
        static_assert(std::is_same_v<ExtendedKalmanFilter<ConstantVelocityF>, ExtendedKalmanFilter<ConstantVelocityF, float>>);
        static_assert(std::is_same_v<ExtendedKalmanFilter<ConstantVelocity>, ExtendedKalmanFilter<ConstantVelocity, double>>);
        ExtendedKalmanFilter<ConstantVelocityF> ekf{ConstantVelocityF{}, 0.1F, {.Q = Matrix<2, 2, float>::identity() * 1e-2F}};
        ekf.predict({});
        ekf.update(PositionF{}, ColVec{0.5F}, 1e-2F);
        CHECK(ekf.last_status() == UpdateStatus::ok);
        CHECK(ekf.sample_time() == doctest::Approx(0.1));
    }
}
