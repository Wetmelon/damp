// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <cstddef>

#include "damp/backend.hpp"
#include "damp/controllers/law.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/qp.hpp"
#include "damp/design/state_limits.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/estimation/mhe.hpp"
#include "damp/estimation/sqrt_covariance.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/decomposition.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_inf;
using damp::test::runtime_nan;
using damp::test::within_ulps;

namespace {

// Deterministic "measurement noise": a fixed repeating pattern so the tests
// are reproducible while still exercising the estimator like real noise does.
constexpr damp::array<double, 12> noise_pattern{0.030, -0.050, 0.010, -0.040, 0.050, -0.020, 0.045, -0.035, 0.005, -0.045, 0.025, -0.015};
constexpr double                  noise(size_t k) {
    return noise_pattern[k % noise_pattern.size()];
}

/// The draining tank of the tests: the level drops 10 % a tick, the inflow adds to it, the sensor reads it.
constexpr StateSpace<1, 1, 1, double, 1, 1> kTank{.A = {{0.90}}, .B = {{0.10}}, .C = {{1.0}}, .Ts = 0.1};

/// A level that is never negative, hard: the estimate never leaves it.
constexpr design::StateLimits kHardLevel{.states = {0}, .lower = {0.0}, .lower_ecr = {0.0}};

/// The same lower end, soft (the default ECR of 1).
constexpr design::StateLimits kSoftLevel{.states = {0}, .lower = {0.0}};

/// The tank's noise: a model trusted to 0.01 a tick, a sensor of σ = 0.05.
constexpr design::KalmanNoise<1, 1> kTankNoise{.Q = 1e-4, .R = 2.5e-3};

/// A design at namespace scope, for Law<kRes, T>.
inline constexpr auto kLawRes = design::mhe<4>(kTank, design::KalmanNoise{.Q = 1e-4, .R = 2.5e-3}, kHardLevel);

/// A damped cart, continuous: the position read, the speed decaying at 0.5 /s, the force its input.
constexpr StateSpace kCart{.A = {{0.0, 1.0}, {0.0, -0.5}}, .B = {{0.0}, {1.0}}, .C = {{1.0, 0.0}}};
constexpr double     kTs = 0.1;

/// The cart's noise: a density on each state, the variance of one reading.
constexpr design::KalmanNoise<2, 1> kCartNoise{.Q = Matrix{{1e-4, 0.0}, {0.0, 1e-2}}, .R = 2.5e-3};

/// The tank as a continuous plant, at the sample time kTs about what kTank is.
constexpr StateSpace kTankC{.A = {{-1.0}}, .B = {{1.0}}, .C = {{1.0}}};

/// A delayed design at namespace scope, its arrival recursive, for Law<kRes, T>.
inline constexpr auto kDelayedLawRes = design::mhe<4>(kTankC, kTs, design::KalmanNoise{.Q = 1e-3, .R = 2.5e-3}, kHardLevel, design::InputDelay{0.05}, design::RecursiveArrival{});

/// The ticks a run with a disturbance takes before worst_gap compares: its slowest pole is d's.
constexpr size_t kSettle = 600;

/// The cart's noise with an unknown load on its force; the load's walk (a density, as the plant's noise) is on its model.
constexpr design::KalmanNoise<2, 1> kCartLoadNoise{.Q = Matrix{{1e-4, 0.0}, {0.0, 1e-2}}, .R = 2.5e-3};

/// An offset-free design at namespace scope, the level sensor's offset estimated, a delay and its arrival recursive, for Law<kRes, T>.
inline constexpr auto kOffsetFreeLawRes = design::mhe<4>(
    kTankC, kTs, design::KalmanNoise{.Q = 1e-3, .R = 2.5e-3}, kHardLevel, design::OutputDisturbance{.walk = 1e-3}, design::InputDelay{0.05}, design::RecursiveArrival{}
);

/**
 * The largest gap between an MHE and the KalmanFilter of the same design over the last 60 of
 * @p ticks, relative to the largest estimate: both run on the filter's own model, delay states and
 * all, from the true state @p x0 (a load on d's states), the first input a sine, any measured
 * disturbance after it a slower cosine, the first reading noisy. The MHE runs in its own scalar.
 * Their starts differ (the window primed with the first sample, the filter at 0 with P∞), and the
 * gap from it decays as the filter's slowest pole, a disturbance's when it has one: those runs
 * take more ticks.
 */
template<typename Est, size_t NX, size_t NU, size_t NY, size_t NW, size_t NV, size_t ND>
double worst_gap(Est& est, KalmanFilter<NX, NU, NY, double, NW, NV, ND>& kf, const ColVec<NX>& x0 = ColVec<NX>{}, size_t ticks = 160) {
    using S = Est::Result::scalar;
    const auto sys = kf.model();
    ColVec<NX> x_true = x0;
    double     worst = 0.0;
    double     scale = 0.0;
    for (size_t k = 0; k < ticks; ++k) {
        const double t = static_cast<double>(k);
        ColVec<NU>   u{};
        u(0) = 0.3 * damp::sin(0.7 * t);
        for (size_t j = 1; j < NU; ++j) {
            u(j) = 0.2 * damp::cos(0.3 * t);
        }
        x_true = (sys.A * x_true) + (sys.B * u);
        ColVec<NY> y = sys.C * x_true;
        y(0) += 0.05 * damp::sin(2.3 * t);
        const ColVec<NX> x_mhe{est.step(ColVec<NY, S>{y.template as<S>()}, ColVec<NU, S>{u.template as<S>()}).template as<double>()};
        kf.predict(u);
        kf.update(y);
        REQUIRE(kf.last_status() == UpdateStatus::ok);
        if (k + 60 >= ticks) {
            worst = damp::max(worst, (x_mhe - kf.state()).norm());
            scale = damp::max(scale, kf.state().norm());
        }
    }
    return worst / scale;
}

} // namespace

TEST_CASE("example: tank-level estimator that cannot report a negative level") {
    // ------------------------------------------------------------------
    // The MHE workflow, end to end. Scenario: a draining tank whose level
    // is measured with a noisy sensor. Near empty, sensor noise makes a
    // Kalman filter report physically impossible negative levels; the MHE
    // gets the constraint x >= 0 and cannot.
    // ------------------------------------------------------------------

    // 1. Model the plant, exactly as for a Kalman filter design:
    //    level drains 10%/tick, inflow u adds directly; sensor reads level.
    constexpr StateSpace<1, 1, 1, double, 1, 1> tank{
        .A = {{0.90}},
        .B = {{0.10}},
        .C = {{1.0}},
        .Ts = 0.1,
    };

    // 2. Pick the noise covariances - the SAME numbers a Kalman design uses.
    //    Small Q: the drain model is trusted. R matches the sensor noise
    //    (std ~0.05 -> R = 0.0025).
    const Matrix Q{{1.0e-4}};
    const Matrix R{{2.5e-3}};

    // 3. State the physics the estimate must respect: a level is never
    //    negative, hard (lower_ecr 0). (Left out, every state is unbounded -
    //    this is the only extra input MHE needs over a Kalman filter.)
    const design::StateLimits limits{.states = {0}, .lower = {0.0}, .lower_ecr = {0.0}};

    // 4. Synthesize with an 8-sample window and construct the runtime.
    const auto art = design::mhe<8>(tank, design::KalmanNoise{.Q = Q, .R = R}, limits);
    REQUIRE(art.success);
    MHE estimator{art};
    estimator.reset(ColVec{0.5}); // prior for the first window

    // Reference: the equivalent (unconstrained) steady-state Kalman filter.
    StateSpace<1, 1, 1, double, 1, 1> tank_noise{};
    tank_noise.A = tank.A;
    tank_noise.B = tank.B;
    tank_noise.C = tank.C;
    tank_noise.Ts = tank.Ts;
    const auto kf_design = design::kalman(tank_noise, design::KalmanNoise{.Q = Q, .R = R});
    REQUIRE(kf_design.success);
    KalmanFilter<1, 1, 1, double, 1, 1> kf{kf_design};
    kf.set_state(ColVec{0.5});

    // 5. Run: truth drains from 0.5 toward empty; each tick both estimators
    //    receive the same noisy level reading and the same (zero) inflow.
    double x_true = 0.5;
    double kf_min = 1.0;
    double mhe_min = 1.0;
    double mhe_final = 0.0;
    for (size_t k = 0; k < 80; ++k) {
        const double u = 0.0;
        x_true = (0.90 * x_true) + (0.10 * u);
        const ColVec<1> y{x_true + noise(k)};

        const auto x_mhe = estimator.step(y, ColVec<1>{u});
        CHECK(estimator.last_status() == design::QPStatus::Success);

        kf.predict(ColVec<1>{u});
        kf.update(y);
        REQUIRE(kf.last_status() == UpdateStatus::ok);

        mhe_min = (x_mhe(0) < mhe_min) ? x_mhe(0) : mhe_min;
        kf_min = (kf.state()(0) < kf_min) ? kf.state()(0) : kf_min;
        mhe_final = x_mhe(0);
    }

    // 6. The payoff: the Kalman filter went negative near empty; the MHE
    //    stayed physical, and still converged to the (near-empty) truth.
    CHECK(kf_min < 0.0);
    CHECK(mhe_min >= -1e-9);
    CHECK(mhe_final == doctest::Approx(x_true).epsilon(0.05));
}

TEST_CASE("unconstrained MHE matches the steady-state Kalman filter") {
    // Roadmap #15 acceptance: with no active constraints, the window endpoint
    // reproduces the steady-state Kalman estimate (the arrival cost is the
    // steady-state Kalman covariance, so the two solve the same problem).
    constexpr double Ts = 0.1;

    StateSpace<2, 1, 1, double, 2, 1> plant{};
    plant.A = Matrix<2, 2>{{1.0, Ts}, {0.0, 1.0}};
    plant.B = Matrix<2, 1>{{0.5 * Ts * Ts}, {Ts}};
    plant.C = Matrix{{1.0, 0.0}};
    plant.Ts = Ts;

    const Matrix Q{{1.0e-4, 0.0}, {0.0, 1.0e-3}};
    const Matrix R{{2.5e-3}};

    const auto art = design::mhe<8>(plant, design::KalmanNoise{.Q = Q, .R = R});
    REQUIRE(art.success);
    MHE estimator{art};

    const auto kf_design = design::kalman(plant, design::KalmanNoise{.Q = Q, .R = R});
    REQUIRE(kf_design.success);
    KalmanFilter<2, 1, 1, double, 2, 1> kf{kf_design};

    ColVec x_true{0.2, -0.1};
    for (size_t k = 0; k < 60; ++k) {
        const double u = 0.3 * noise(k + 3); // wiggle the input deterministically
        x_true = ColVec<2>{
            x_true(0) + (Ts * x_true(1)) + (0.5 * Ts * Ts * u),
            x_true(1) + (Ts * u),
        };
        const ColVec<1> y{x_true(0) + (0.3 * noise(k))};

        const auto x_mhe = estimator.step(y, ColVec<1>{u});
        kf.predict(ColVec<1>{u});
        kf.update(y);
        REQUIRE(kf.last_status() == UpdateStatus::ok);

        if (k >= 20) { // after the window has flushed its priming samples
            CHECK(x_mhe(0) == doctest::Approx(kf.state()(0)).epsilon(0.02));
            CHECK(x_mhe(1) == doctest::Approx(kf.state()(1)).epsilon(0.05));
        }
    }
}

TEST_CASE("MHE warm start settles to a few iterations per tick") {
    constexpr StateSpace<1, 1, 1, double, 1, 1> tank{
        .A = {{0.90}},
        .B = {{0.10}},
        .C = {{1.0}},
        .Ts = 0.1,
    };
    const auto art = design::mhe<8>(tank, design::KalmanNoise{.Q = 1e-4, .R = 2.5e-3});
    REQUIRE(art.success);
    MHE estimator{art};

    size_t settled_iterations = 0;
    for (size_t k = 0; k < 40; ++k) {
        (void)estimator.step(ColVec<1>{0.2 + (0.05 * noise(k))}, {});
        if (k >= 30) {
            settled_iterations += estimator.last_iterations();
        }
    }
    // Unconstrained window at steady state: the QP is solved at its
    // unconstrained minimum, no active-set changes at all.
    CHECK(settled_iterations == 0);
}

TEST_CASE("mhe rejects invalid inputs") {
    StateSpace<1, 1, 1, double, 1, 1> continuous{};
    continuous.A = Matrix{{0.9}};
    continuous.B = Matrix{{0.1}};
    continuous.C = Matrix{{1.0}};
    continuous.Ts = 0.0; // not discrete
    const design::KalmanNoise<1, 1> noise{.Q = 1e-4, .R = 1e-3};
    CHECK(design::mhe<4>(continuous, noise).status == design::DesignStatus::invalid_sample_time);

    StateSpace<1, 1, 1, double, 1, 1> feedthrough = continuous;
    feedthrough.Ts = 0.1;
    feedthrough.D = Matrix{{1.0}};
    CHECK(design::mhe<4>(feedthrough, noise).status == design::DesignStatus::bad_weights);

    StateSpace<1, 1, 1, double, 1, 1> ok = feedthrough;
    ok.D = Matrix<1, 1>{};
    CHECK(design::mhe<4>(ok, design::KalmanNoise{.Q = 0.0, .R = 1e-3}).status == design::DesignStatus::bad_weights); // zero Q

    StateSpace<1, 1, 1, double, 1, 1> nan_b = ok;
    nan_b.B(0, 0) = runtime_nan<double>();
    CHECK(design::mhe<4>(nan_b, noise).status == design::DesignStatus::bad_weights);

    //! Limits no window can meet: every tick would be infeasible and return a stale estimate.
    CHECK(design::mhe<4>(ok, noise, design::StateLimits{.states = {0}, .lower = {1.0}, .upper = {0.0}}).status == design::DesignStatus::invalid_parameter);
    design::StateLimits<1> nan_limit{.states = {0}};
    nan_limit.upper(0) = runtime_nan<double>();
    CHECK(design::mhe<4>(ok, noise, nan_limit).status == design::DesignStatus::invalid_parameter);
    design::StateLimits<1> inf_limit{.states = {0}};
    inf_limit.lower(0) = -runtime_inf<double>();
    CHECK(design::mhe<4>(ok, noise, inf_limit).status == design::DesignStatus::invalid_parameter);

    //! A state past the plant's, or one listed twice, as design::mpc refuses them.
    CHECK(design::mhe<4>(ok, noise, design::StateLimits{.states = {1}, .lower = {0.0}}).status == design::DesignStatus::invalid_parameter);
    CHECK(design::mhe<4>(ok, noise, design::StateLimits{.states = {0, 0}}).status == design::DesignStatus::invalid_parameter);

    //! A softness below 0, or not a number, as design::mpc's ECR.
    CHECK(design::mhe<4>(ok, noise, design::StateLimits{.states = {0}, .lower = {0.0}, .lower_ecr = {-1.0}}).status == design::DesignStatus::bad_weights);
    design::StateLimits<1> nan_ecr{.states = {0}, .lower = {0.0}};
    nan_ecr.upper_ecr(0) = runtime_nan<double>();
    CHECK(design::mhe<4>(ok, noise, nan_ecr).status == design::DesignStatus::bad_weights);
}

TEST_CASE("MHE takes the noise through the plant's G and H, as design::kalman") {
    //! Noise on the velocity only, G = [0; 1]: Q is 1 × 1. The unconstrained window endpoint is the
    //! Kalman filter of the same (G, Q, R); it was 0.12 off with Q read as the position's.
    constexpr double                  Ts = 0.1;
    StateSpace<2, 1, 1, double, 1, 1> plant{};
    plant.A = Matrix<2, 2>{{1.0, Ts}, {0.0, 1.0}};
    plant.B = Matrix<2, 1>{{0.5 * Ts * Ts}, {Ts}};
    plant.C = Matrix{{1.0, 0.0}};
    plant.G = Matrix{{0.0}, {1.0}};
    plant.Ts = Ts;
    const design::KalmanNoise<1, 1> noise{.Q = 1e-3, .R = 2.5e-3};

    const auto art = design::mhe<8>(plant, noise);
    REQUIRE(art.success);
    MHE        estimator{art};
    const auto kf_design = design::kalman(plant, noise);
    REQUIRE(kf_design.success);
    KalmanFilter<2, 1, 1, double, 1, 1> kf{kf_design};

    ColVec x_true{0.2, -0.1};
    double max_err = 0.0;
    for (size_t k = 0; k < 120; ++k) {
        const double u = 0.3 * damp::sin(0.7 * static_cast<double>(k));
        x_true = plant.A * x_true + plant.B * ColVec<1>{u};
        const ColVec<1> y{x_true(0) + 0.05 * damp::sin(2.3 * static_cast<double>(k))};
        const auto      x_mhe = estimator.step(y, ColVec<1>{u});
        kf.predict(ColVec<1>{u});
        kf.update(y);
        REQUIRE(kf.last_status() == UpdateStatus::ok);
        if (k >= 80) {
            max_err = damp::max(max_err, (x_mhe - kf.state()).norm());
        }
    }
    CHECK(max_err < 1e-6);
}

TEST_CASE("MHE on a tight QP budget still returns an estimate inside the box") {
    //! The dual active-set iterate at MaxIterations is not primal feasible; it went to −5.7e-3.
    constexpr StateSpace<1, 1, 1, double, 1, 1> tank{
        .A = {{0.90}},
        .B = {{0.10}},
        .C = {{1.0}},
        .Ts = 0.1,
    };
    const auto art = design::mhe<8>(tank, design::KalmanNoise{.Q = 1e-4, .R = 2.5e-3}, kHardLevel, design::QPIterations{2});
    REQUIRE(art.success);
    CHECK(art.max_qp_iterations == 2);
    MHE estimator{art};

    double lowest = 1.0;
    for (size_t k = 0; k < 60; ++k) {
        const double y = (k < 20) ? 0.3 : -0.05 + (0.1 * damp::sin(2.1 * static_cast<double>(k)));
        (void)estimator.step(ColVec<1>{y}, {});
        for (size_t w = 0; w <= 8; ++w) {
            lowest = damp::min(lowest, estimator.window_state(w)(0));
        }
    }
    CHECK(lowest >= 0.0);
}

TEST_CASE("MHE takes its QP budget as QPIterations, in any order with the limits: left out the default, 0 refused") {
    constexpr StateSpace<1, 1, 1, double, 1, 1> tank{.A = {{0.90}}, .B = {{0.10}}, .C = {{1.0}}, .Ts = 0.1};
    const auto                                  plain = design::mhe<8>(tank, design::KalmanNoise{.Q = 1e-4, .R = 2.5e-3});
    REQUIRE(plain.success);
    CHECK(plain.max_qp_iterations == 10 * 9); // 10·(NZ + NI): 9 window states, no rows
    const auto bounded = design::mhe<8>(tank, design::KalmanNoise{.Q = 1e-4, .R = 2.5e-3}, kHardLevel);
    REQUIRE(bounded.success);
    CHECK(bounded.max_qp_iterations == 10 * (10 + 19)); // the 9 window states and ε; 18 box rows and ε ≥ 0

    //! The same window QP, its budget the option's.
    const auto budget = design::mhe<8>(tank, design::KalmanNoise{.Q = 1e-4, .R = 2.5e-3}, design::QPIterations{20});
    REQUIRE(budget.success);
    CHECK(budget.max_qp_iterations == 20);
    CHECK(within_ulps(budget.H, plain.H, 64.0)); // two instantiations of one design: to rounding
    static_assert(design::mhe<3>(tank, design::KalmanNoise{.Q = 1e-4, .R = 2.5e-3}, design::QPIterations{7}).max_qp_iterations == 7);
    const auto either = design::mhe<8>(tank, design::KalmanNoise{.Q = 1e-4, .R = 2.5e-3}, design::QPIterations{20}, kHardLevel);
    REQUIRE(either.success);
    CHECK(either.max_qp_iterations == 20);
    CHECK(within_ulps(either.H, bounded.H, 64.0));
    CHECK(either.b_bound == bounded.b_bound);

    //! Not one active-set step, as design::mpc refuses it.
    const auto none = design::mhe<8>(tank, design::KalmanNoise{.Q = 1e-4, .R = 2.5e-3}, design::QPIterations{0});
    CHECK_FALSE(none.success);
    CHECK(none.status == design::DesignStatus::invalid_parameter);
}

TEST_CASE("MHE with a state pinned at zero by equal limits solves every tick") {
    //! Rows x ≤ 0 and −x ≤ 0: once one is active the other reads x ≈ ±1e-20 against a roundoff
    //! scale of |x| itself, counted as violated, and the solve went Infeasible on 38 of 40 ticks.
    constexpr double                  Ts = 0.1;
    StateSpace<2, 1, 1, double, 2, 1> plant{};
    plant.A = Matrix<2, 2>{{1.0, Ts}, {0.0, 1.0}};
    plant.B = Matrix<2, 1>{{0.5 * Ts * Ts}, {Ts}};
    plant.C = Matrix{{1.0, 0.0}};
    plant.Ts = Ts;
    const design::StateLimits limits{.states = {1}, .lower = {0.0}, .upper = {0.0}, .lower_ecr = {0.0}, .upper_ecr = {0.0}};
    const auto                art = design::mhe<4>(plant, design::KalmanNoise{.Q = Matrix{{1e-4, 0.0}, {0.0, 1e-3}}, .R = 2.5e-3}, limits);
    REQUIRE(art.success);
    MHE estimator{art};

    size_t failed = 0;
    for (size_t k = 0; k < 40; ++k) {
        const auto x_hat = estimator.step(ColVec<1>{0.5 + (0.3 * noise(k))}, {});
        if (estimator.last_status() != design::QPStatus::Success) {
            ++failed;
        }
        CHECK(damp::abs(x_hat(1)) < 1e-12);
    }
    CHECK(failed == 0);
}

TEST_CASE("mhe is constexpr") {
    constexpr StateSpace<1, 1, 1, double, 1, 1> tank{
        .A = {{0.90}},
        .B = {{0.10}},
        .C = {{1.0}},
        .Ts = 0.1,
    };
    constexpr auto art = design::mhe<3>(tank, design::KalmanNoise{.Q = 1e-4, .R = 2.5e-3});
    static_assert(art.success);
    const MHE<1, 1, 1, 3, double> estimator = art; // assign-from-design
    CHECK(estimator.valid());
}

TEST_CASE("MHE deploys in float") {
    constexpr StateSpace<1, 1, 1, double, 1, 1> tank{
        .A = {{0.90}},
        .B = {{0.10}},
        .C = {{1.0}},
        .Ts = 0.1,
    };
    const auto art = design::mhe<6>(tank, design::KalmanNoise{.Q = 1e-4, .R = 2.5e-3}, kHardLevel);
    REQUIRE(art.success);

    MHE   estimator{art.as<float>()};
    float x_true = 0.4F;
    float x_hat = 0.0F;
    for (size_t k = 0; k < 60; ++k) {
        x_true *= 0.90F;
        const auto e = estimator.step(ColVec<1, float>{x_true + (0.05F * static_cast<float>(noise(k)))}, {});
        x_hat = e(0);
        CHECK(x_hat >= -1e-6F);
    }
    CHECK(x_hat == doctest::Approx(x_true).epsilon(0.1));
}

TEST_CASE("MHE refuses a float deployment whose window Hessian does not factor in float") {
    //! Noise on the velocity only (G = [0; 1]) weights the noise-free direction by 1/√ε of the
    //! design scalar: diag(H) spans 2e3 to 2.7e11. as<float>() reported success and every float
    //! tick failed with NotPositiveDefinite, holding x̂ = 0.
    constexpr double                  Ts = 0.1;
    StateSpace<2, 1, 1, double, 1, 1> plant{};
    plant.A = Matrix<2, 2>{{1.0, Ts}, {0.0, 1.0}};
    plant.B = Matrix<2, 1>{{0.5 * Ts * Ts}, {Ts}};
    plant.C = Matrix{{1.0, 0.0}};
    plant.G = Matrix{{0.0}, {1.0}};
    plant.Ts = Ts;
    const auto art = design::mhe<8>(plant, design::KalmanNoise{.Q = 1e-3, .R = 2.5e-3});
    REQUIRE(art.success);

    const auto deployed = art.as<float>();
    CHECK_FALSE(deployed.success);
    CHECK(deployed.status == design::DesignStatus::singular);
    MHE estimator{deployed};
    CHECK_FALSE(estimator.valid());
    estimator.update(ColVec<1, float>{0.1F});
    CHECK(estimator.last_status() == design::QPStatus::Refused); // the reading is refused, not a stale Success
}

TEST_CASE("Unconstrained MHE endpoint equals the steady-state Kalman filter") {
    // Arrival cost weight is P∞⁻¹ (a-priori). Its mean must be the matching
    // a-priori prediction, not the previous smoothed estimate (which already
    // used the measurements still inside the window: double counting).
    constexpr double                  Ts = 0.1;
    StateSpace<2, 1, 1, double, 2, 1> plant{};
    plant.A = Matrix<2, 2>{{1.0, Ts}, {0.0, 1.0}};
    plant.B = Matrix<2, 1>{{0.5 * Ts * Ts}, {Ts}};
    plant.C = Matrix{{1.0, 0.0}};
    plant.Ts = Ts;
    const Matrix Q{{1.0e-4, 0.0}, {0.0, 1.0e-3}};
    const Matrix R{{2.5e-3}};

    const auto art = design::mhe<8>(plant, design::KalmanNoise{.Q = Q, .R = R});
    REQUIRE(art.success);
    MHE        estimator{art};
    const auto kf_design = design::kalman(plant, design::KalmanNoise{.Q = Q, .R = R});
    REQUIRE(kf_design.success);
    KalmanFilter<2, 1, 1, double, 2, 1> kf{kf_design};

    ColVec x_true{0.2, -0.1};
    double max_err = 0.0;
    for (size_t k = 0; k < 120; ++k) {
        const double u = 0.3 * damp::sin(0.7 * static_cast<double>(k));
        x_true = plant.A * x_true + plant.B * ColVec<1>{u};
        const ColVec<1> y{x_true(0) + 0.05 * damp::sin(2.3 * static_cast<double>(k))};
        const auto      x_mhe = estimator.step(y, ColVec<1>{u});
        kf.predict(ColVec<1>{u});
        kf.update(y);
        REQUIRE(kf.last_status() == UpdateStatus::ok);
        if (k >= 80) { // priming transient decays geometrically
            max_err = damp::max(max_err, (x_mhe - kf.state()).norm());
        }
    }
    CHECK(max_err < 1e-6);
}

TEST_CASE("mhe reads a plant with no noise inputs as noise on every state and reading") {
    constexpr double                            Ts = 0.1;
    constexpr StateSpace                        bare{.A = {{1.0, Ts}, {0.0, 1.0}}, .B = {{0.5 * Ts * Ts}, {Ts}}, .C = {{1.0, 0.0}}, .Ts = Ts};
    constexpr StateSpace<2, 1, 1, double, 2, 1> full{.A = bare.A, .B = bare.B, .C = bare.C, .Ts = Ts};
    const Matrix                                Q{{1.0e-4, 0.0}, {0.0, 1.0e-3}};
    const Matrix                                R{{2.5e-3}};

    const auto by_bare = design::mhe<4>(bare, design::KalmanNoise{.Q = Q, .R = R});
    const auto by_full = design::mhe<4>(full, design::KalmanNoise{.Q = Q, .R = R});
    REQUIRE(by_bare.success);
    CHECK((by_bare.H - by_full.H).norm() <= 1e-12 * by_full.H.norm());
}

TEST_CASE("A StateLimits bounds only the states it lists, and the QP carries rows for those alone") {
    constexpr double                            Ts = 0.1;
    constexpr double                            big = damp::numeric_limits<double>::max();
    constexpr StateSpace<2, 1, 1, double, 2, 1> plant{.A = {{1.0, Ts}, {0.0, 1.0}}, .B = {{0.5 * Ts * Ts}, {Ts}}, .C = {{1.0, 0.0}}, .Ts = Ts};
    const design::KalmanNoise<2, 1>             cov{.Q = Matrix{{1e-4, 0.0}, {0.0, 1e-3}}, .R = 2.5e-3};

    //! The speed hard at ±0.05, the position free; then both listed, the position unbounded: the
    //! rows a box on every state carried.
    const design::StateLimits speed{.states = {1}, .lower = {-0.05}, .upper = {0.05}, .lower_ecr = {0.0}, .upper_ecr = {0.0}};
    const design::StateLimits both{.states = {0, 1}, .lower = {-big, -0.05}, .upper = {big, 0.05}, .lower_ecr = {0.0, 0.0}, .upper_ecr = {0.0, 0.0}};
    const auto                one = design::mhe<6>(plant, cov, speed);
    const auto                every = design::mhe<6>(plant, cov, both);
    const auto                free = design::mhe<6>(plant, cov);
    REQUIRE(one.success);
    REQUIRE(every.success);
    REQUIRE(free.success);

    using One = decltype(one);
    using Every = decltype(every);
    using Free = decltype(free);
    static_assert(One::NV == 14 && One::NZ == 15 && One::NIB == 14 && One::NI == 15);         // 7 window states of 2; ε; the speed's 2 rows at each, then ε ≥ 0
    static_assert(Every::NV == 14 && Every::NZ == 15 && Every::NIB == 28 && Every::NI == 29); // twice the box rows
    static_assert(Free::NZ == 14 && Free::NI == 0);                                           // no rows, no slack

    MHE          est_one{one};
    MHE          est_every{every};
    MHE          est_free{free};
    ColVec<2>    x_true{0.0, 0.1}; // twice the speed limit
    double       fastest = 0.0;
    double       worst_gap = 0.0;
    const double u = 0.0;
    for (size_t k = 0; k < 60; ++k) {
        x_true = plant.A * x_true + plant.B * ColVec<1>{u};
        const ColVec<1> y{x_true(0) + (0.3 * noise(k))};
        const auto      a = est_one.step(y, ColVec<1>{u});
        const auto      b = est_every.step(y, ColVec<1>{u});
        (void)est_free.step(y, ColVec<1>{u});
        CHECK(est_one.last_status() == design::QPStatus::Success);
        for (size_t w = 0; w <= 6; ++w) {
            fastest = damp::max(fastest, damp::abs(est_one.window_state(w)(1)));
        }
        worst_gap = damp::max(worst_gap, (a - b).norm());
    }
    CHECK(fastest <= 0.05);                             // the listed state held, at every window state
    CHECK(est_free.state()(1) > 0.08);                  // where the readings put it without the limit
    CHECK(est_one.state()(0) > 0.9 * x_true(0));        // the position follows the readings (0.6): no limit on it
    CHECK(worst_gap <= 1e-12 * est_one.state().norm()); // an unbounded state's rows change nothing
}

TEST_CASE("A soft StateLimits gives way to a strong pull of the readings, a hard one does not") {
    //! The level reads 0.2 below empty, tick after tick: a sensor offset the limit disagrees with.
    const design::KalmanNoise<1, 1> noise{.Q = 1e-4, .R = 1e-3};
    const auto                      hard = design::mhe<8>(kTank, noise, kHardLevel);
    const auto                      soft = design::mhe<8>(kTank, noise, kSoftLevel);
    const auto                      softer = design::mhe<8>(kTank, noise, design::StateLimits{.states = {0}, .lower = {0.0}, .lower_ecr = {10.0}});
    const auto                      free = design::mhe<8>(kTank, noise);
    REQUIRE(hard.success);
    REQUIRE(soft.success);
    REQUIRE(softer.success);
    REQUIRE(free.success);
    static_assert(decltype(hard)::NI == decltype(soft)::NI); // the same rows: the softness is a coefficient on ε

    MHE    h{hard};
    MHE    s{soft};
    MHE    s10{softer};
    MHE    f{free};
    double lowest_hard = 1.0;
    for (size_t k = 0; k < 40; ++k) {
        const ColVec<1> y{-0.2};
        (void)h.step(y, {});
        (void)s.step(y, {});
        (void)s10.step(y, {});
        (void)f.step(y, {});
        for (size_t w = 0; w <= 8; ++w) {
            lowest_hard = damp::min(lowest_hard, h.window_state(w)(0));
        }
    }
    CHECK(lowest_hard >= 0.0);                // hard: never below, at any window state
    CHECK(h.last_slack() == 0.0);             // and no slack taken
    CHECK(s.state()(0) < -1e-3);              // soft: exceeded
    CHECK(s.last_slack() > 0.0);              // through the slack
    CHECK(s.state()(0) > f.state()(0) + 0.1); // still held well above where the readings pull
    CHECK(s10.state()(0) < s.state()(0));     // a larger ECR gives way more readily
    CHECK(s10.state()(0) > f.state()(0));
}

TEST_CASE("mhe(plant, Ts, ...) is mhe(discretize(plant, Ts), ...) with the process-noise density discretized over the period") {
    constexpr double          Ts = 0.1;
    constexpr StateSpace      plant{.A = {{0.0, 1.0}, {0.0, -0.5}}, .B = {{0.0}, {1.0}}, .C = {{1.0, 0.0}}}; // continuous
    const Matrix              Qc{{1e-4, 0.0}, {0.0, 1e-2}};                                                  // a density
    constexpr double          R = 2.5e-3;                                                                    // the variance of one reading, either form
    const design::StateLimits speed{.states = {1}, .lower = {-0.3}, .upper = {0.3}};

    const auto sampled = design::mhe<6>(plant, Ts, design::KalmanNoise{.Q = Qc, .R = R}, speed);
    REQUIRE(sampled.success);
    const auto d = discretize(plant, Ts);
    REQUIRE(d);
    const auto Qd = design::discretize_process_noise(plant.A, Matrix<2, 2>::identity(), Qc, Ts);
    REQUIRE(Qd);
    const auto discrete = design::mhe<6>(*d, design::KalmanNoise{.Q = *Qd, .R = R}, speed);
    REQUIRE(discrete.success);

    //! A few ulps of each matrix: the same window on the same model and noise.
    CHECK(within_ulps(sampled.H, discrete.H, 16.0));
    CHECK(within_ulps(sampled.M_a, discrete.M_a, 16.0));
    CHECK(within_ulps(sampled.M_cy, discrete.M_cy, 16.0));
    CHECK(within_ulps(sampled.M_qu, discrete.M_qu, 16.0));
    CHECK(within_ulps(sampled.M_aqu, discrete.M_aqu, 16.0));
    CHECK(within_ulps(sampled.Ap_x, discrete.Ap_x, 16.0));
    CHECK(within_ulps(sampled.Ap_y, discrete.Ap_y, 16.0));
    CHECK(within_ulps(sampled.Ap_u, discrete.Ap_u, 16.0));
    CHECK(sampled.A_con == discrete.A_con);
    CHECK(sampled.b_bound == discrete.b_bound);

    //! Unbounded, its window endpoint is design::kalman(plant, Ts, …)'s filter on the same density.
    const auto unbounded = design::mhe<8>(plant, Ts, design::KalmanNoise{.Q = Qc, .R = R});
    REQUIRE(unbounded.success);
    const auto kf_design = design::kalman(plant, Ts, design::KalmanNoise{.Q = Qc, .R = R});
    REQUIRE(kf_design.success);
    MHE                                 estimator{unbounded};
    KalmanFilter<2, 1, 1, double, 2, 1> kf{kf_design};
    ColVec                              x_true{0.2, -0.1};
    double                              max_err = 0.0;
    for (size_t k = 0; k < 120; ++k) {
        const double u = 0.3 * damp::sin(0.7 * static_cast<double>(k));
        x_true = d->A * x_true + d->B * ColVec<1>{u};
        const ColVec<1> y{x_true(0) + 0.05 * damp::sin(2.3 * static_cast<double>(k))};
        const auto      x_mhe = estimator.step(y, ColVec<1>{u});
        kf.predict(ColVec<1>{u});
        kf.update(y);
        REQUIRE(kf.last_status() == UpdateStatus::ok);
        if (k >= 80) { // priming transient decays geometrically
            max_err = damp::max(max_err, (x_mhe - kf.state()).norm());
        }
    }
    CHECK(max_err < 1e-6);

    //! One time domain per form: a discrete plant takes no Ts, a continuous one a finite positive one.
    CHECK(design::mhe<4>(kTank, 0.1, design::KalmanNoise{.Q = 1e-4, .R = 1e-3}).status == design::DesignStatus::invalid_sample_time);
    CHECK(design::mhe<4>(plant, design::KalmanNoise{.Q = Qc, .R = R}).status == design::DesignStatus::invalid_sample_time);
    CHECK(design::mhe<4>(plant, 0.0, design::KalmanNoise{.Q = Qc, .R = R}).status == design::DesignStatus::invalid_sample_time);
    CHECK(design::mhe<4>(plant, runtime_nan<double>(), design::KalmanNoise{.Q = Qc, .R = R}).status == design::DesignStatus::invalid_sample_time);
    Matrix<2, 2> Qc_nan = Qc;
    Qc_nan(1, 1) = runtime_nan<double>();
    CHECK(design::mhe<4>(plant, Ts, design::KalmanNoise{.Q = Qc_nan, .R = R}).status == design::DesignStatus::bad_weights);
}

TEST_CASE_TEMPLATE("MHE set_limits moves a bound at run time and refuses one that is not a box", T, double, float) {
    const auto art = design::mhe<6>(kTank, design::KalmanNoise{.Q = 1e-4, .R = 2.5e-3}, kHardLevel).template as<T>();
    REQUIRE(art.success);
    MHE est{art};
    CHECK(est.limits().state.lower(0) == T{0});
    CHECK(est.limits().state.upper(0) == damp::numeric_limits<T>::max());
    const ColVec<1, T> y{static_cast<T>(-0.1)};
    for (size_t k = 0; k < 30; ++k) {
        (void)est.step(y, {});
    }
    CHECK(est.state()(0) >= T{0});
    CHECK(est.state()(0) < static_cast<T>(1e-6));

    //! Not a box: refused, and nothing changes.
    const auto before = est.limits();
    auto       nan_end = before;
    nan_end.state.lower(0) = runtime_nan<T>();
    CHECK_FALSE(est.set_limits(nan_end));
    auto inf_end = before;
    inf_end.state.upper(0) = runtime_inf<T>();
    CHECK_FALSE(est.set_limits(inf_end));
    auto inverted = before;
    inverted.state.lower(0) = T{1};
    inverted.state.upper(0) = static_cast<T>(0.5);
    CHECK_FALSE(est.set_limits(inverted));
    CHECK(est.limits().state.lower(0) == before.state.lower(0));
    CHECK(est.limits().state.upper(0) == before.state.upper(0));
    (void)est.step(y, {});
    CHECK(est.state()(0) >= T{0});

    //! The floor moved to −0.03, above where the readings pull the level (−0.06): it holds there.
    auto lower = before;
    lower.state.lower(0) = static_cast<T>(-0.03);
    REQUIRE(est.set_limits(lower));
    CHECK(est.limits().state.lower(0) == static_cast<T>(-0.03));
    for (size_t k = 0; k < 30; ++k) {
        (void)est.step(y, {});
    }
    CHECK(est.state()(0) >= static_cast<T>(-0.03));
    CHECK(est.state()(0) < static_cast<T>(-0.029));

    //! Unbounded: the estimate goes where the readings put it.
    auto open = before;
    open.state.lower(0) = -damp::numeric_limits<T>::max();
    REQUIRE(est.set_limits(open));
    for (size_t k = 0; k < 40; ++k) {
        (void)est.step(y, {});
    }
    CHECK(est.state()(0) < static_cast<T>(-0.04));

    //! A design without a StateLimits has no state limits to move.
    MHE free{design::mhe<6>(kTank, design::KalmanNoise{.Q = 1e-4, .R = 2.5e-3}).template as<T>()};
    static_assert(damp::is_same_v<typename decltype(free)::Limits, design::MHELimits<0, T>>);
    CHECK(free.set_limits({}));
}

TEST_CASE("Law<kRes, T> of a constexpr design::mhe is its MHE, sized by the design") {
    using Res = damp::remove_cvref_t<decltype(kLawRes)>;
    static_assert(Res::nx == 1 && Res::nu == 1 && Res::ny == 1 && Res::nh == 4 && Res::nxc == 1);
    static_assert(Res::NV == 5 && Res::NZ == 6 && Res::NIB == 10 && Res::NI == 11);
    static_assert(damp::is_same_v<Law<kLawRes, float>::Dense, MHE<1, 1, 1, 4, float, 1>>);
    static_assert(damp::is_same_v<Law<kLawRes, double>::Dense, MHE<1, 1, 1, 4, double, 1>>);

    static constinit MHE constant{kLawRes}; // a constexpr design runs constinit, sized by deduction
    Law<kLawRes, float>  law;
    MHE                  plain{kLawRes.as<float>()};
    CHECK(law.valid());
    CHECK(constant.valid());
    for (size_t k = 0; k < 30; ++k) {
        const float y = -0.05F + (0.1F * static_cast<float>(damp::sin(0.9 * static_cast<double>(k))));
        const auto  x_law = law.step(ColVec<1, float>{y}, {});
        const auto  x_plain = plain.step(ColVec<1, float>{y}, {});
        (void)constant.step(ColVec<1>{static_cast<double>(y)}, {});
        CHECK(x_law(0) == doctest::Approx(x_plain(0)).epsilon(1e-5)); // the same runtime on the same design (to rounding: two inlined copies)
        CHECK(x_law(0) >= 0.0F);
    }
    CHECK(law.limits().state.lower(0) == 0.0F);
}

TEST_CASE("mhe with an InputDelay is design::kalman's filter on the same delayed model, the delay states held, not estimated") {
    constexpr design::InputDelay<2> late{0.15}; // one sample and a half
    const auto                      art = design::mhe<12>(kCart, kTs, kCartNoise, late);
    REQUIRE(art.success);
    using Art = decltype(art);
    static_assert(Art::nxe == 4 && Art::nxw == 2 && Art::nxd == 2 && Art::nuw == 3); // [x; v(k−1); v(k−2)], the window on x alone
    static_assert(Art::NV == 2 * 13);                                                // the plant's window: the delay states are inputs, not unknowns
    const auto kf_design = design::kalman(kCart, kTs, kCartNoise, late);
    REQUIRE(kf_design.success);

    MHE          est{art};
    KalmanFilter kf{kf_design};
    static_assert(damp::is_same_v<decltype(est), MHE<2, 1, 1, 12, double, 0, 2>>);
    CHECK(worst_gap(est, kf) < damp::sqrt(eps<double>())); // the scale of the window's δ = √ε·max Q: 6e-10

    //! The delay states are the inputs applied, as the filter's model shifts them.
    CHECK(est.state()(2) == doctest::Approx(kf.state()(2)).epsilon(1e-12));
    CHECK(est.state()(3) == doctest::Approx(kf.state()(3)).epsilon(1e-12));
}

TEST_CASE("mhe with an OutputDelay estimates the late readings in its window, as design::kalman's filter carries them") {
    //! A sample and a half late, then one whole sample: its delay state holds no noise of its own.
    {
        constexpr design::OutputDelay<2> late{0.15};
        const auto                       art = design::mhe<12>(kCart, kTs, kCartNoise, late);
        REQUIRE(art.success);
        static_assert(decltype(art)::nxe == 4 && decltype(art)::nxw == 4 && decltype(art)::nxd == 0);
        MHE          est{art};
        KalmanFilter kf{design::kalman(kCart, kTs, kCartNoise, late)};
        CHECK(worst_gap(est, kf) < 10.0 * damp::sqrt(eps<double>())); // 1.6e-8: the delay states' shift weighted by 1/δ
    }
    {
        constexpr design::OutputDelay<1> late{kTs};
        const auto                       art = design::mhe<12>(kCart, kTs, kCartNoise, late);
        REQUIRE(art.success);
        MHE          est{art};
        KalmanFilter kf{design::kalman(kCart, kTs, kCartNoise, late)};
        CHECK(worst_gap(est, kf) < 10.0 * damp::sqrt(eps<double>())); // 1.2e-8
    }
}

TEST_CASE("mhe takes a MeasuredDisturbance as a known input after u, with or without delays, as design::kalman") {
    const design::MeasuredDisturbance load{Matrix{{0.0}, {0.5}}}; // a force on the cart, read each tick

    //! Both delays and the load: [x; v; late reading], the input [u; d].
    const auto art = design::mhe<12>(kCart, kTs, kCartNoise, design::InputDelay{0.04}, design::OutputDelay{0.05}, load);
    REQUIRE(art.success);
    using Art = decltype(art);
    static_assert(Art::nxe == 4 && Art::nxw == 3 && Art::nxd == 1 && Art::nut == 2 && Art::nuw == 3);
    MHE          est{art};
    KalmanFilter kf{design::kalman(kCart, kTs, kCartNoise, design::InputDelay{0.04}, design::OutputDelay{0.05}, load)};
    CHECK(worst_gap(est, kf) < damp::sqrt(eps<double>())); // 1.7e-9

    //! On a discrete plant, B_d per step (the level swings through 0 here: no floor on it).
    const design::MeasuredDisturbance inflow{Matrix{{0.05}}};
    const auto                        discrete = design::mhe<8>(kTank, kTankNoise, inflow);
    REQUIRE(discrete.success);
    MHE          tank{discrete};
    KalmanFilter tank_kf{design::kalman(kTank, kTankNoise, inflow)};
    static_assert(damp::is_same_v<decltype(tank), MHE<1, 1, 1, 8, double, 0, 0, 0, 1>>);
    CHECK(worst_gap(tank, tank_kf) < damp::sqrt(eps<double>())); // 2e-11

    //! A channel that is not finite is refused, as design::kalman refuses it.
    Matrix<2, 1> bad{{0.0}, {0.5}};
    bad(1, 0) = runtime_nan<double>();
    CHECK(design::mhe<8>(kCart, kTs, kCartNoise, design::MeasuredDisturbance{bad}).status == design::DesignStatus::bad_weights);
}

TEST_CASE("A StateLimits on a delayed design bounds the plant's states at every window state, and refuses a delay state's index") {
    const design::StateLimits speed{.states = {1}, .lower = {-0.05}, .upper = {0.05}, .lower_ecr = {0.0}, .upper_ecr = {0.0}};
    const auto                art = design::mhe<8>(kCart, kTs, kCartNoise, design::InputDelay<2>{0.15}, design::OutputDelay{0.05}, speed);
    REQUIRE(art.success);
    using Art = decltype(art);
    static_assert(Art::nxe == 5 && Art::nxw == 3); // [x; v(k−1); v(k−2); late reading], the window on [x; late reading]
    static_assert(Art::NIB == 2 * 9);              // the speed's two rows at each of the 9 window states: none on a delay state

    //! The model's indices 2 to 4 are delay states, which no StateLimits lists.
    for (const size_t index : {size_t{2}, size_t{4}}) {
        const design::StateLimits<1> on_delay{.states = {index}, .lower = {-0.05}};
        CHECK(design::mhe<8>(kCart, kTs, kCartNoise, design::InputDelay<2>{0.15}, design::OutputDelay{0.05}, on_delay).status == design::DesignStatus::invalid_parameter);
    }

    //! Twice the limit's speed, held by a constant force: the estimate's speed stays inside it.
    const auto model = discretize(kCart, kTs, design::InputDelay<2>{0.15}, design::OutputDelay{0.05});
    REQUIRE(model);
    MHE          est{art};
    ColVec<5>    x_true{0.0, 0.1, 0.05, 0.05, 0.0};
    const double u = 0.05;
    double       fastest = 0.0;
    for (size_t k = 0; k < 60; ++k) {
        x_true = (model->A * x_true) + (model->B * ColVec<1>{u});
        const ColVec<1> y{(model->C * x_true)(0) + (0.3 * noise(k))};
        (void)est.step(y, ColVec<1>{u});
        CHECK(est.last_status() == design::QPStatus::Success);
        for (size_t w = 0; w <= 8; ++w) {
            fastest = damp::max(fastest, damp::abs(est.window_state(w)(1)));
        }
    }
    CHECK(fastest <= 0.05);
    CHECK(est.state()(0) > 0.9 * x_true(0)); // the position follows the late readings: no limit on it
    CHECK(est.state()(2) == u);              // the delay states hold the force applied, exactly
    CHECK(est.state()(3) == u);
}

TEST_CASE("MHE's update and predict are step split for the low-latency tick, and predict's state is the model's prediction") {
    const auto art = design::mhe<8>(kCart, kTs, kCartNoise, design::InputDelay<2>{0.15}, design::StateLimits{.states = {1}, .lower = {-0.2}, .upper = {0.2}});
    REQUIRE(art.success);
    const auto model = discretize(kCart, kTs, design::InputDelay<2>{0.15});
    REQUIRE(model);
    MHE fused{art};
    MHE split{art};

    ColVec<4> x_true{0.3, 0.0, 0.0, 0.0};
    double    u_prev = 0.0; // nothing applied before the first tick
    for (size_t k = 0; k < 60; ++k) {
        const ColVec<1> y{(model->C * x_true)(0) + (0.3 * noise(k))};
        const auto      x_fused = fused.step(y, ColVec<1>{u_prev});
        split.update(y); // update → control → write → predict
        CHECK(split.last_status() == design::QPStatus::Success);
        CHECK(within_ulps(split.state(), x_fused, 64.0, x_fused.norm() + 1.0));

        const double u = (-0.8 * split.state()(0)) - (1.2 * split.state()(1)) + (0.1 * damp::sin(0.4 * static_cast<double>(k)));
        split.predict(ColVec<1>{u});
        const ColVec<4> predicted = (model->A * x_fused) + (model->B * ColVec<1>{u});
        CHECK(within_ulps(split.state(), predicted, 64.0, (model->A.norm() * x_fused.norm()) + damp::abs(u) + 1.0));
        CHECK(split.state_estimate() == split.state()); // no disturbance model: the whole state, the prediction after predict

        x_true = (model->A * x_true) + (model->B * ColVec<1>{u});
        u_prev = u;
    }

    //! An estimator that is not valid changes nothing.
    MHE<2, 1, 1, 8, double, 1, 2> none{};
    none.predict(ColVec<1>{1.0});
    none.update(ColVec<1>{1.0});
    CHECK(none.last_status() == design::QPStatus::Refused);
    CHECK(none.state() == ColVec<4>{});
}

TEST_CASE("The band factor of the window Hessian is its Cholesky factor") {
    const auto art = design::mhe<6>(kCart, kTs, kCartNoise, design::OutputDelay{0.05}, design::StateLimits{.states = {1}, .lower = {-0.2}, .upper = {0.2}});
    REQUIRE(art.success);
    using Art = decltype(art);
    Matrix<Art::NZ, Art::NZ> L{};
    REQUIRE(damp::detail::mhe_factor<Art::nxw, 7>(art.H, L));
    const auto dense = mat::cholesky(art.H);
    REQUIRE(dense);
    CHECK((L - *dense).norm() <= 64.0 * eps<double>() * dense->norm());

    auto H = art.H;
    H(3, 3) = -1.0; // not positive definite
    CHECK_FALSE(damp::detail::mhe_factor<Art::nxw, 7>(H, L));

    //! The warm-started solver takes the factor in place (what an MHE's RecursiveArrival calls) and
    //! solves as it does on its own factor; refused, it factors H itself on the next call.
    using Solver = design::WarmStartActiveSetSolver<Art::NZ, Art::NI, double>;
    static_assert(requires(Solver& s, bool (&factor)(Matrix<Art::NZ, Art::NZ>&)) { s.refactor(factor); });
    const ColVec<Art::NZ> f{Matrix<Art::NZ, 1>::constant(0.1)};
    Solver                banded{};
    Solver                own{};
    REQUIRE(banded.refactor([&](Matrix<Art::NZ, Art::NZ>& F) { return damp::detail::mhe_factor<Art::nxw, 7>(art.H, F); }));
    const auto by_band = banded(art.H, f, art.A_con, art.b_bound, 100);
    const auto by_own = own(art.H, f, art.A_con, art.b_bound, 100);
    REQUIRE(by_band.status == design::QPStatus::Success);
    CHECK((by_band.x - by_own.x).norm() <= 64.0 * eps<double>() * (by_own.x.norm() + 1.0));
    CHECK_FALSE(banded.refactor([](Matrix<Art::NZ, Art::NZ>&) { return false; }));
    CHECK(banded(art.H, f, art.A_con, art.b_bound, 100).status == design::QPStatus::Success);
}

TEST_CASE("A RecursiveArrival from P∞ is the steady-state estimator, to rounding") {
    const auto steady = design::mhe<8>(kTank, kTankNoise, kHardLevel);
    const auto recursive = design::mhe<8>(kTank, kTankNoise, kHardLevel, design::RecursiveArrival{});
    REQUIRE(steady.success);
    REQUIRE(recursive.success);
    CHECK_FALSE(steady.recursive_arrival);
    CHECK(recursive.recursive_arrival);
    CHECK(within_ulps(recursive.H, steady.H, 64.0)); // the same design, to the rounding of two instantiations: only the runtime's arrival differs

    MHE                                                                   a{steady};
    MHE                                                                   b{recursive};
    MHE<1, 1, 1, 8, double, 1, 0, 0, 0, 0, true, design::ActiveSetSolver> c{recursive}; // a solver with no refactor(): it factors H itself each call
    double                                                                x_true = 0.3;
    double                                                                worst = 0.0;
    double                                                                worst_policy = 0.0;
    for (size_t k = 0; k < 120; ++k) {
        x_true = 0.9 * x_true;
        const ColVec<1> y{x_true + noise(k)}; // near empty the readings go negative: the hard floor binds
        const auto      xa = a.step(y, {});
        const auto      xb = b.step(y, {});
        const auto      xc = c.step(y, {});
        CHECK(b.last_arrival_status() == UpdateStatus::ok);
        CHECK(c.last_status() == design::QPStatus::Success);
        worst = damp::max(worst, (xa - xb).norm());
        worst_policy = damp::max(worst_policy, (xb - xc).norm());
    }
    CHECK(worst <= 1e-12);
    CHECK(worst_policy <= 1e-12);
    CHECK((b.arrival_covariance() - a.arrival_covariance()).norm() <= 1e-12 * a.arrival_covariance().norm());
}

TEST_CASE_TEMPLATE("A RecursiveArrival from an uncertain prior takes the readings at once, where P∞⁻¹ holds a wrong guess", T, double, float) {
    //! The tank held at 0.6 by its inflow, the estimators' guess 0: at start-up, then again after an
    //! outage over which the level fell to 0.25, the estimators restarted from the last estimate. The
    //! model is trusted far more than the sensor (σ = 0.001 a tick against 0.05), so P∞ is small
    //! and its inverse holds a guess hard.
    const design::KalmanNoise<1, 1> trusted{.Q = 1e-6, .R = 2.5e-3};
    MHE                             a{design::mhe<8>(kTank, trusted).template as<T>()};
    MHE                             b{design::mhe<8>(kTank, trusted, design::RecursiveArrival{}).template as<T>()};
    const Matrix<1, 1, T>           unsure{{T{1}}};
    CHECK_FALSE(a.reset(ColVec<1, T>{T{0}}, unsure)); // a steady-state arrival takes no P₀: its weight is P∞⁻¹
    REQUIRE(b.reset(ColVec<1, T>{T{0}}, unsure));

    double     level = 0.6;
    const auto run = [&](size_t ticks, double& err_a, double& err_b) { // the worst error of each over the run
        for (size_t k = 0; k < ticks; ++k) {
            const ColVec<1, T> u{static_cast<T>(level)}; // the inflow that holds the level
            const ColVec<1, T> y{static_cast<T>(level + noise(k))};
            err_a = damp::max(err_a, damp::abs(static_cast<double>(a.step(y, u)(0)) - level));
            err_b = damp::max(err_b, damp::abs(static_cast<double>(b.step(y, u)(0)) - level));
        }
    };
    double start_a = 0.0;
    double start_b = 0.0;
    run(30, start_a, start_b);
    CHECK(start_b < 0.25 * start_a); // 0.018 against 0.25: the recursive one's is the noise of the reading it primes with

    //! Converged, the recursion is at P∞: the two agree.
    double settle_a = 0.0;
    double settle_b = 0.0;
    run(300, settle_a, settle_b);
    const double tol = (sizeof(T) == 4) ? 1e-3 : 1e-9;
    CHECK(damp::abs(static_cast<double>(a.state()(0) - b.state()(0))) < tol);
    CHECK(static_cast<double>((b.arrival_covariance() - a.arrival_covariance()).norm()) < tol * static_cast<double>(a.arrival_covariance().norm()));

    //! The restart: the last estimate is the guess, unsure by 0.3 (P₀ = 0.1).
    const T last = a.state()(0);
    level = 0.25;
    a.reset(ColVec{last}); // a restart: the window of the readings at 0.6 is forgotten
    REQUIRE(b.reset(ColVec<1, T>{last}, Matrix<1, 1, T>{{static_cast<T>(0.1)}}));
    double restart_a = 0.0;
    double restart_b = 0.0;
    run(30, restart_a, restart_b);
    CHECK(restart_b < 0.25 * restart_a); // 0.018 against 0.15
}

TEST_CASE_TEMPLATE("reset(x0) restarts an MHE mid-run: the window forgotten, as reset() then reset(x0)", T, double, float) {
    //! A full window of readings at 0.6, then a restart at 0.25 with readings there: the old
    //! readings would hold the estimate near 0.43 for a window's length.
    for (const bool recursive : {false, true}) {
        CAPTURE(recursive);
        const design::KalmanNoise<1, 1> trusted{.Q = 1e-6, .R = 2.5e-3};
        MHE                             a{recursive ? design::mhe<8>(kTank, trusted, design::RecursiveArrival{}).template as<T>() : design::mhe<8>(kTank, trusted).template as<T>()};
        MHE                             b = a;
        for (size_t k = 0; k < 40; ++k) {
            a.step(ColVec{static_cast<T>(0.6)}, ColVec{static_cast<T>(0.6)});
            b.step(ColVec{static_cast<T>(0.6)}, ColVec{static_cast<T>(0.6)});
        }
        const ColVec<1, T> there{static_cast<T>(0.25)};
        a.reset(there);
        b.reset();
        b.reset(there);
        CHECK(a.state()(0) == there(0));
        for (size_t k = 0; k < 12; ++k) {
            const T xa = a.step(there, there)(0);
            const T xb = b.step(there, there)(0);
            CHECK(within_ulps(xa, xb, T{4}, there(0))); // two inlined copies of one tick: to a few ulps, never bit for bit (AGENTS.md)
            CHECK(damp::abs(xa - there(0)) < static_cast<T>(1e-3));
        }
    }
}

TEST_CASE_TEMPLATE("The arrival step refuses a reading or an input that is not finite, and the estimator recovers once it leaves the window", T, double, float) {
    for (const bool recursive : {false, true}) {
        CAPTURE(recursive);
        const auto art = recursive ? design::mhe<8>(kTank, kTankNoise, kSoftLevel, design::RecursiveArrival{}).template as<T>()
                                   : design::mhe<8>(kTank, kTankNoise, kSoftLevel).template as<T>();
        REQUIRE(art.success);
        MHE est{art};
        MHE twin{art}; // the same samples, the bad ones replaced by good ones: the reference
        for (size_t k = 0; k < 80; ++k) {
            const T            level = static_cast<T>(0.4 + (0.1 * damp::sin(0.05 * static_cast<double>(k))));
            const ColVec<1, T> y_true{static_cast<T>(level + static_cast<T>(noise(k)))};
            const ColVec<1, T> u{level};
            const ColVec<1, T> y = (k == 20) ? ColVec<1, T>{runtime_nan<T>()} : y_true; // a reading dropped as NaN
            const ColVec<1, T> u_est = (k == 50) ? ColVec<1, T>{runtime_nan<T>()} : u;  // an input that is not a number
            (void)twin.step(y_true, u);
            est.predict(u_est);
            est.update(y);
            const bool solved = (est.last_status() == design::QPStatus::Success) || (est.last_status() == design::QPStatus::MaxIterations);
            if (k >= 20 && k <= 28) { // the NaN reading is in the window: no QP, the prediction stands
                CHECK_FALSE(solved);
                CHECK(est.last_status() == design::QPStatus::NonFinite);
                CHECK(damp::isfinite(est.state()(0)));
            } else if (k >= 50 && k <= 57) { // the NaN input is in the window
                CHECK_FALSE(solved);
            } else {
                CHECK(solved);
            }
            if (k == 29 || k == 58) { // it leaves: the arrival step refuses it
                CHECK(est.last_arrival_status() == UpdateStatus::refused);
            } else if (k > 0) {
                CHECK(est.last_arrival_status() == UpdateStatus::ok);
            }
        }
        CHECK(damp::isfinite(est.state()(0)));
        CHECK(damp::abs(static_cast<double>(est.state()(0) - twin.state()(0))) < 2e-3);
    }

    //! A P₀ that is not a covariance is refused, and nothing changes.
    MHE        est{design::mhe<8>(kTank, kTankNoise, design::RecursiveArrival{}).template as<T>()};
    const auto before = est.arrival_covariance();
    CHECK_FALSE(est.reset(ColVec<1, T>{T{1}}, Matrix<1, 1, T>{{runtime_nan<T>()}}));
    CHECK_FALSE(est.reset(ColVec<1, T>{T{1}}, Matrix<1, 1, T>{{runtime_inf<T>()}}));
    CHECK_FALSE(est.reset(ColVec<1, T>{T{1}}, Matrix<1, 1, T>{{T{-1}}}));
    CHECK_FALSE(est.reset(ColVec<1, T>{T{1}}, Matrix<1, 1, T>{{T{0}}})); // no variance at all: no weight
    CHECK(est.arrival_covariance() == before);
    CHECK(est.state()(0) == T{0});
    REQUIRE(est.reset(ColVec<1, T>{T{1}}, Matrix<1, 1, T>{{T{4}}}));
    CHECK(static_cast<double>(est.arrival_covariance()(0, 0)) == doctest::Approx(4.0).epsilon(1e-3)); // P₀ + √ε·P₀
}

TEST_CASE("A delayed MHE deploys in float: the input's delay states cost the window nothing") {
    const auto art = design::mhe<8>(kCart, kTs, kCartNoise, design::InputDelay<2>{0.15}, design::StateLimits{.states = {1}, .lower = {-0.2}, .upper = {0.2}});
    REQUIRE(art.success);
    const auto deployed = art.as<float>();
    REQUIRE(deployed.success);
    const auto model = discretize(kCart, kTs, design::InputDelay<2>{0.15});
    REQUIRE(model);
    MHE       est_d{art};
    MHE       est_f{deployed};
    ColVec<4> x_true{0.3, 0.0, 0.0, 0.0};
    double    worst = 0.0;
    for (size_t k = 0; k < 80; ++k) {
        const double    u = 0.3 * damp::sin(0.7 * static_cast<double>(k));
        const ColVec<1> y{(model->C * x_true)(0) + (0.3 * noise(k))};
        const auto      xd = est_d.step(y, ColVec<1>{u});
        const auto      xf = est_f.step(ColVec<1, float>{static_cast<float>(y(0))}, ColVec<1, float>{static_cast<float>(u)});
        CHECK(est_f.last_status() == design::QPStatus::Success);
        worst = damp::max(worst, (xd - xf.as<double>()).norm());
        x_true = (model->A * x_true) + (model->B * ColVec<1>{u});
    }
    CHECK(worst < 1e-4);

    //! A late reading's delay state with no noise of its own, a whole sample's, weights its shift by
    //! 1/δ: the window does not factor in float. A fraction of a sample holds noise, and does.
    CHECK(design::mhe<8>(kCart, kTs, kCartNoise, design::InputDelay<3>{0.25}).as<float>().success);
    CHECK(design::mhe<8>(kCart, kTs, kCartNoise, design::OutputDelay{0.05}).as<float>().success);
    const auto whole = design::mhe<8>(kCart, kTs, kCartNoise, design::OutputDelay{kTs});
    REQUIRE(whole.success);
    CHECK(whole.as<float>().status == design::DesignStatus::singular);
}

TEST_CASE("Law<kRes, T> of a constexpr design::mhe with a delay and a RecursiveArrival is its MHE") {
    using Res = damp::remove_cvref_t<decltype(kDelayedLawRes)>;
    static_assert(Res::nxe == 2 && Res::nxw == 1 && Res::nxd == 1 && Res::nid == 1);
    static_assert(kDelayedLawRes.success && kDelayedLawRes.recursive_arrival);
    static_assert(damp::is_same_v<Law<kDelayedLawRes, float>::Dense, MHE<1, 1, 1, 4, float, 1, 1>>);

    Law<kDelayedLawRes, float> law;
    MHE                        plain{kDelayedLawRes.as<float>()};
    CHECK(law.valid());
    for (size_t k = 0; k < 30; ++k) {
        const float y = 0.2F + (0.1F * static_cast<float>(damp::sin(0.9 * static_cast<double>(k))));
        const float u = 0.1F * static_cast<float>(k % 3);
        law.predict(ColVec<1, float>{u});
        law.update(ColVec<1, float>{y});
        const auto x_plain = plain.step(ColVec<1, float>{y}, ColVec<1, float>{u});
        CHECK(law.state()(0) == doctest::Approx(x_plain(0)).epsilon(1e-5));
        CHECK(law.state()(1) == u); // the delay state: the input applied
        CHECK(law.state()(0) >= 0.0F);
    }
}

TEST_CASE_TEMPLATE("An offset-free MHE is design::kalman's filter on [x; d] with the same disturbance model, to a tolerance scaled to the data", T, double, float) {
    //! A constant load of 0.4 on the cart's force, which the plant's model does not hold.
    const auto art = design::mhe<20>(kCart, kTs, kCartLoadNoise, design::InputDisturbance{.walk = 1e-2});
    REQUIRE(art.success);
    using Art = decltype(art);
    static_assert(Art::nd == 1 && Art::nxe == 3 && Art::nxw == 3 && Art::holds_input_delay); // each window state [x; d], d last
    static_assert(Art::NDB == 2 * 21 && Art::NI == Art::NDB && Art::NS == 0);                // d̂'s rows, unbounded: no StateLimits, no slack
    const auto kf_design = design::kalman(kCart, kTs, kCartLoadNoise, design::InputDisturbance{.walk = 1e-2});
    REQUIRE(kf_design.success);

    //! The band: √ε of the scalar the MHE runs in, the scale of the window's δ in double (the gap
    //! 5e-12) and above the float QP's rounding (1.4e-5), relative to the largest estimate.
    const double    band = static_cast<double>(damp::sqrt(eps<T>()));
    const ColVec<3> load{0.1, 0.0, 0.4};
    {
        MHE          est{art.template as<T>()};
        KalmanFilter kf{kf_design};
        CHECK(worst_gap(est, kf, load, kSettle) < band);
        CHECK(damp::abs(static_cast<double>(est.disturbance_estimate()(0)) - 0.4) < 0.05); // offset-free: d̂ finds the load
        CHECK(est.disturbance_estimate()(0) == est.state()(2));

        //! state() is the whole model, [x; d]; state_estimate() its states without d, as FixedGainObserver's.
        static_assert(damp::is_same_v<decltype(est.state_estimate()), ColVec<2, T>>);
        CHECK(est.state_estimate()(0) == est.state()(0));
        CHECK(est.state_estimate()(1) == est.state()(1));
    }
    {
        //! A RecursiveArrival from P∞ is the steady-state estimator, to rounding: the same filter.
        const auto recursive = design::mhe<20>(kCart, kTs, kCartLoadNoise, design::InputDisturbance{.walk = 1e-2}, design::RecursiveArrival{});
        REQUIRE(recursive.success);
        MHE          est{recursive.template as<T>()};
        KalmanFilter kf{kf_design};
        CHECK(worst_gap(est, kf, load, kSettle) < band);
    }
}

TEST_CASE("Each disturbance model is design::kalman's, through the same checks, on a discrete plant and from a continuous one") {
    //! A sensor offset on the tank's level (a stable plant: an offset on a reading is detectable).
    {
        const design::KalmanNoise<1, 1> noise{.Q = 1e-3, .R = 2.5e-3};
        const auto                      art = design::mhe<16>(kTankC, kTs, noise, design::OutputDisturbance{.walk = 1e-3});
        REQUIRE(art.success);
        MHE          est{art};
        KalmanFilter kf{design::kalman(kTankC, kTs, noise, design::OutputDisturbance{.walk = 1e-3})};
        CHECK(worst_gap(est, kf, ColVec<2>{0.2, -0.3}, kSettle) < damp::sqrt(eps<double>())); // 8e-12
    }
    //! The plant's own channel, G and H: a force on the cart that also offsets the reading.
    {
        constexpr StateSpace<2, 1, 1, double, 1, 1> cart{.A = kCart.A, .B = kCart.B, .C = kCart.C, .G = {{0.0}, {1.0}}, .H = {{1.0}}};
        const design::KalmanNoise<1, 1>             noise{.Q = 1e-2, .R = 2.5e-3};
        const auto                                  art = design::mhe<16>(cart, kTs, noise, design::PlantDisturbance{.walk = 1e-2});
        REQUIRE(art.success);
        MHE          est{art};
        KalmanFilter kf{design::kalman(cart, kTs, noise, design::PlantDisturbance{.walk = 1e-2})};
        CHECK(worst_gap(est, kf, ColVec<3>{0.1, 0.0, 0.3}, kSettle) < damp::sqrt(eps<double>())); // 4e-12
    }
    //! A custom channel on the discrete tank, B_d per step: an unknown inflow.
    {
        const design::KalmanNoise<1, 1> noise{.Q = 1e-4, .R = 2.5e-3};
        const design::CustomDisturbance inflow{.Bd = Matrix{{0.1}}, .walk = 1e-4};
        const auto                      art = design::mhe<16>(kTank, noise, inflow);
        REQUIRE(art.success);
        MHE          est{art};
        KalmanFilter kf{design::kalman(kTank, noise, inflow)};
        CHECK(worst_gap(est, kf, ColVec<2>{0.3, 0.5}, kSettle) < damp::sqrt(eps<double>())); // 6e-15
    }

    //! The refusals are design::kalman's: an augment that is not detectable (a bias on the reading
    //! of a position, which the integrator could hold as well), a d with no walk, a channel that is
    //! not finite.
    const auto status_pair = [](const auto& mhe, const auto& kf) {
        CHECK(mhe.status == kf.status);
        return mhe.status;
    };
    CHECK(status_pair(design::mhe<8>(kCart, kTs, kCartLoadNoise, design::OutputDisturbance{.walk = 1e-2}), design::kalman(kCart, kTs, kCartLoadNoise, design::OutputDisturbance{.walk = 1e-2})) == design::DesignStatus::not_detectable);
    design::InputDisturbance still{.walk = 0.0};
    CHECK(status_pair(design::mhe<8>(kCart, kTs, kCartLoadNoise, still), design::kalman(kCart, kTs, kCartLoadNoise, still)) == design::DesignStatus::bad_weights);
    still.walk(0, 0) = runtime_nan<double>();
    CHECK(status_pair(design::mhe<8>(kCart, kTs, kCartLoadNoise, still), design::kalman(kCart, kTs, kCartLoadNoise, still)) == design::DesignStatus::bad_weights);
    const design::KalmanNoise<1, 1> tank_noise{.Q = 1e-4, .R = 2.5e-3};
    const design::CustomDisturbance bad{.Bd = Matrix{{runtime_nan<double>()}}, .walk = 1e-4};
    CHECK(design::mhe<8>(kTank, tank_noise, bad).status == design::kalman(kTank, tank_noise, bad).status);
    CHECK(design::mhe<8>(kTank, tank_noise, bad).status == design::DesignStatus::bad_weights); // a channel that is not finite, as steady_state_target says
}

TEST_CASE("An offset-free MHE with delays and a measured disturbance is design::kalman's filter on the same model") {
    //! An InputDisturbance rides u through the input's delay states, so they hold u + d: the window
    //! estimates them, with no noise of their own, and the design does not deploy in float.
    {
        const auto art = design::mhe<16>(kCart, kTs, kCartLoadNoise, design::InputDisturbance{.walk = 1e-2}, design::InputDelay<2>{0.15});
        REQUIRE(art.success);
        using Art = decltype(art);
        static_assert(!Art::holds_input_delay && Art::nxe == 5 && Art::nxw == 5 && Art::nxd == 0 && Art::nuw == 1);
        MHE          est{art};
        KalmanFilter kf{design::kalman(kCart, kTs, kCartLoadNoise, design::InputDisturbance{.walk = 1e-2}, design::InputDelay<2>{0.15})};
        CHECK(worst_gap(est, kf, ColVec<5>{0.1, 0.0, 0.0, 0.0, 0.4}, kSettle) < 10.0 * damp::sqrt(eps<double>())); // 8e-8: the delay states' shift weighted by 1/δ
        CHECK(art.as<float>().status == design::DesignStatus::singular);
    }
    //! A load on the plant itself, CustomDisturbance{.Bd = B}, leaves them held: the window the
    //! plant's and d's, and a float deployment.
    {
        const design::CustomDisturbance load{.Bd = kCart.B, .walk = 1e-2};
        const auto                      art = design::mhe<16>(kCart, kTs, kCartLoadNoise, load, design::InputDelay<2>{0.15});
        REQUIRE(art.success);
        using Art = decltype(art);
        static_assert(Art::holds_input_delay && Art::nxe == 5 && Art::nxw == 3 && Art::nxd == 2);
        MHE          est{art};
        KalmanFilter kf{design::kalman(kCart, kTs, kCartLoadNoise, load, design::InputDelay<2>{0.15})};
        CHECK(worst_gap(est, kf, ColVec<5>{0.1, 0.0, 0.0, 0.0, 0.4}, kSettle) < damp::sqrt(eps<double>())); // 5e-12
        CHECK(est.state()(2) == doctest::Approx(kf.state()(2)).epsilon(1e-12));                             // the delay states: the inputs applied
        CHECK(art.as<float>().success);
    }
    //! Late readings and a measured load beside the estimated one: d reaches each reading as it
    //! was when taken, the measured d a known input after u.
    {
        const design::MeasuredDisturbance measured{Matrix{{0.0}, {0.5}}};
        const auto                        art = design::mhe<16>(kCart, kTs, kCartLoadNoise, design::InputDisturbance{.walk = 1e-2}, design::OutputDelay{0.05}, measured);
        REQUIRE(art.success);
        using Art = decltype(art);
        static_assert(Art::nxe == 4 && Art::nxw == 4 && Art::nut == 2); // [x; late reading; d], the input [u; d_measured]
        MHE          est{art};
        KalmanFilter kf{design::kalman(kCart, kTs, kCartLoadNoise, design::InputDisturbance{.walk = 1e-2}, design::OutputDelay{0.05}, measured)};
        CHECK(worst_gap(est, kf, ColVec<4>{0.1, 0.0, 0.0, 0.4}, kSettle) < damp::sqrt(eps<double>())); // 7e-12
    }
    {
        const design::CustomDisturbance load{.Bd = kCart.B, .walk = 1e-2};
        const auto                      art = design::mhe<16>(kCart, kTs, kCartLoadNoise, load, design::InputDelay{0.04}, design::OutputDelay<2>{0.15});
        REQUIRE(art.success);
        using Art = decltype(art);
        static_assert(Art::nxe == 6 && Art::nxw == 5 && Art::nxd == 1); // [x; v; two late readings; d]
        MHE          est{art};
        KalmanFilter kf{design::kalman(kCart, kTs, kCartLoadNoise, load, design::InputDelay{0.04}, design::OutputDelay<2>{0.15})};
        CHECK(worst_gap(est, kf, ColVec<6>{0.1, 0.0, 0.0, 0.0, 0.0, 0.4}, kSettle) < 10.0 * damp::sqrt(eps<double>())); // 1.6e-8: a whole sample's late reading, its shift weighted by 1/δ
    }
}

TEST_CASE("A StateLimits lists the plant's states only, and MHELimits::disturbance bounds d̂ at every window state, hard") {
    //! d is the window's last state, never a StateLimits': index 2 is refused, as a delay state's.
    const design::StateLimits<1> on_d{.states = {2}, .lower = {-0.1}};
    CHECK(design::mhe<8>(kCart, kTs, kCartLoadNoise, on_d, design::InputDisturbance{.walk = 1e-2}).status == design::DesignStatus::invalid_parameter);

    const design::StateLimits speed{.states = {1}, .lower = {-1.0}, .upper = {1.0}};
    const auto                art = design::mhe<10>(kCart, kTs, kCartLoadNoise, speed, design::InputDisturbance{.walk = 1e-2});
    REQUIRE(art.success);
    using Art = decltype(art);
    static_assert(Art::NIB == 2 * 11 && Art::NDB == 2 * 11 && Art::NI == Art::NIB + Art::NDB + 1); // the speed's rows, d̂'s, then ε ≥ 0
    CHECK(art.limits.disturbance.lower(0) == -damp::numeric_limits<double>::max());                // unbounded from the design: the runtime's
    CHECK(art.limits.disturbance.upper(0) == damp::numeric_limits<double>::max());

    const auto model = discretize(kCart, kTs);
    REQUIRE(model);
    MHE    free{art};
    MHE    capped{art};
    auto   lim = capped.limits();
    double highest = -1.0;
    lim.disturbance.upper(0) = 0.2; // half the load
    REQUIRE(capped.set_limits(lim));
    CHECK(capped.limits().disturbance.upper(0) == 0.2);
    CHECK(capped.limits().state.upper(0) == 1.0);
    ColVec<2> x_true{0.0, 0.0};
    for (size_t k = 0; k < 80; ++k) {
        const double u = 0.3 * damp::sin(0.7 * static_cast<double>(k));
        x_true = (model->A * x_true) + (model->B * ColVec<1>{u + 0.4});
        const ColVec<1> y{(model->C * x_true)(0) + (0.05 * noise(k))};
        (void)free.step(y, ColVec<1>{u});
        (void)capped.step(y, ColVec<1>{u});
        CHECK(capped.last_status() == design::QPStatus::Success);
        for (size_t w = 0; w <= 10; ++w) {
            highest = damp::max(highest, capped.window_state(w)(2));
        }
    }
    CHECK(highest <= 0.2);                                           // held at every window state
    CHECK(capped.disturbance_estimate()(0) == doctest::Approx(0.2)); // on its bound
    CHECK(free.disturbance_estimate()(0) > 0.3);                     // where the readings put it without the bound

    //! An end that is not finite, or a box upside down, is refused and changes nothing.
    auto bad = capped.limits();
    bad.disturbance.lower(0) = runtime_nan<double>();
    CHECK_FALSE(capped.set_limits(bad));
    bad.disturbance.lower(0) = 0.5;
    CHECK_FALSE(capped.set_limits(bad));
    CHECK(capped.limits().disturbance.upper(0) == 0.2);
    CHECK(capped.limits().disturbance.lower(0) == -damp::numeric_limits<double>::max());
}

TEST_CASE("Law<kRes, T> of a constexpr offset-free design::mhe, with a delay and a RecursiveArrival, is its MHE") {
    using Res = damp::remove_cvref_t<decltype(kOffsetFreeLawRes)>;
    static_assert(kOffsetFreeLawRes.success && kOffsetFreeLawRes.recursive_arrival);
    static_assert(Res::nd == 1 && Res::nxe == 3 && Res::nxw == 2 && Res::nxd == 1); // [x; v; d], v held
    static_assert(damp::is_same_v<Law<kOffsetFreeLawRes, float>::Dense, MHE<1, 1, 1, 4, float, 1, 1, 0, 0, 1>>);

    static constinit MHE          constant{kOffsetFreeLawRes};
    Law<kOffsetFreeLawRes, float> law;
    MHE                           plain{kOffsetFreeLawRes.as<float>()};
    CHECK(law.valid());
    CHECK(constant.valid());
    auto lim = law.limits();
    lim.disturbance.lower(0) = -0.5; // the sensor's offset is at most half a unit either way
    lim.disturbance.upper(0) = 0.5;
    REQUIRE(law.set_limits(lim));
    REQUIRE(plain.set_limits(lim));
    for (size_t k = 0; k < 30; ++k) {
        const float y = 0.3F + (0.1F * static_cast<float>(damp::sin(0.9 * static_cast<double>(k)))); // the level reads 0.3 high
        const float u = 0.1F * static_cast<float>(k % 3);
        law.predict(ColVec<1, float>{u});
        law.update(ColVec<1, float>{y});
        const auto x_plain = plain.step(ColVec<1, float>{y}, ColVec<1, float>{u});
        CHECK(law.state()(0) == doctest::Approx(x_plain(0)).epsilon(1e-5));
        CHECK(law.state()(1) == u); // the delay state: the input applied
        CHECK(law.state()(0) >= 0.0F);
        CHECK(damp::abs(law.disturbance_estimate()(0)) <= 0.5F);
    }
}

TEST_CASE("An offset-free MHE's update and predict are step split, and predict holds d̂ and moves x with it") {
    const auto art = design::mhe<8>(kCart, kTs, kCartLoadNoise, design::InputDisturbance{.walk = 1e-2});
    REQUIRE(art.success);
    const auto kf_design = design::kalman(kCart, kTs, kCartLoadNoise, design::InputDisturbance{.walk = 1e-2});
    REQUIRE(kf_design.success);
    const auto& model = kf_design.sys; // [A, B; 0, I] on [x; d]
    MHE         fused{art};
    MHE         split{art};

    ColVec<3> x_true{0.3, 0.0, 0.4};
    double    u_prev = 0.0;
    for (size_t k = 0; k < 40; ++k) {
        const ColVec<1> y{(model.C * x_true)(0) + (0.3 * noise(k))};
        const auto      x_fused = fused.step(y, ColVec<1>{u_prev});
        split.update(y);
        CHECK(split.last_status() == design::QPStatus::Success);
        CHECK(within_ulps(split.state(), x_fused, 64.0, x_fused.norm() + 1.0));

        const double d_hat = split.disturbance_estimate()(0);
        const double u = (-0.8 * split.state()(0)) - (1.2 * split.state()(1)) - d_hat;
        split.predict(ColVec<1>{u});
        const ColVec<3> predicted = (model.A * x_fused) + (model.B * ColVec<1>{u});
        CHECK(within_ulps(split.state(), predicted, 64.0, (model.A.norm() * x_fused.norm()) + damp::abs(u) + 1.0));
        CHECK(split.disturbance_estimate()(0) == d_hat);                                // d's walk has no mean: the prediction holds d̂
        CHECK(split.state_estimate() == ColVec<2>{split.state()(0), split.state()(1)}); // the prediction's x, d left out

        x_true = (model.A * x_true) + (model.B * ColVec<1>{u});
        u_prev = u;
    }
}
