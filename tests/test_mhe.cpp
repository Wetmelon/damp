// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <cstddef>

#include "damp/backend.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/options.hpp"
#include "damp/design/qp.hpp"
#include "damp/design/state_limits.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/estimation/mhe.hpp"
#include "damp/estimation/update_status.hpp"
#include "damp/law.hpp"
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
constexpr design::StateLimits kHardLevel{.states = {0}, .lower = {0.0}, .softness = {.lower = {0.0}}};

/// The same lower end, soft (the default softness of 1).
constexpr design::StateLimits kSoftLevel{.states = {0}, .lower = {0.0}};

/// The tank's noise: a model trusted to 0.01 a tick, a sensor of σ = 0.05.
constexpr design::KalmanNoise<1, 1> kTankNoise{.Q = 1e-4, .R = 2.5e-3};

/// A design at namespace scope, for Law<kRes, T>.
inline constexpr auto kLawRes = design::mhe<4>(kTank, design::KalmanNoise{.Q = 1e-4, .R = 2.5e-3}, kHardLevel);

/**
 * The largest gap between an MHE and the KalmanFilter of the same design over the last 60 of
 * @p ticks, relative to the largest estimate: both run on the filter's own model, delay states and
 * all, from the true state @p x0 (a load on d's states), the first input a sine, any measured
 * disturbance after it a slower cosine, the first reading noisy. The MHE runs in its own scalar.
 * Their starts differ (the window primed with the first sample, the filter at 0 with P∞), and the
 * gap from it decays as the filter's slowest pole, a disturbance's when it has one: those runs
 * take more ticks.
 */
template<typename Est, ObserverShape SK>
double worst_gap(Est& est, KalmanFilter<SK, double>& kf, const ColVec<SK.nx>& x0 = ColVec<SK.nx>{}, size_t ticks = 160) {
    constexpr size_t NX = SK.nx;
    constexpr size_t NU = SK.nu;
    constexpr size_t NY = SK.ny;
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
        const ColVec<NX> x_mhe{damp::as<double>(est.step(ColVec<NY, S>{damp::as<S>(y)}, ColVec<NU, S>{damp::as<S>(u)}))};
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
    //    negative, hard (softness.lower 0). (Left out, every state is unbounded -
    //    this is the only extra input MHE needs over a Kalman filter.)
    const design::StateLimits limits{.states = {0}, .lower = {0.0}, .softness = {.lower = {0.0}}};

    // 4. Synthesize with an 8-sample window and construct the runtime.
    const auto art = design::mhe<8>(tank, design::KalmanNoise{.Q = Q, .R = R}, limits);
    REQUIRE(art.success);
    MHE estimator{art};
    REQUIRE(estimator.reset(ColVec{0.5})); // prior for the first window

    // Reference: the equivalent (unconstrained) steady-state Kalman filter.
    StateSpace<1, 1, 1, double, 1, 1> tank_noise{};
    tank_noise.A = tank.A;
    tank_noise.B = tank.B;
    tank_noise.C = tank.C;
    tank_noise.Ts = tank.Ts;
    const auto kf_design = design::kalman(tank_noise, design::KalmanNoise{.Q = Q, .R = R});
    REQUIRE(kf_design.success);
    KalmanFilter<ObserverShape{.nx = 1, .nu = 1, .ny = 1}, double> kf{kf_design};
    CHECK(kf.set_state(ColVec{0.5}));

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
        CHECK(estimator.last_qp_status() == QPStatus::Success);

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
    KalmanFilter<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, double> kf{kf_design};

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
    CHECK(design::mhe<4>(nan_b, noise).status == design::DesignStatus::non_finite_model);

    //! Limits no window can meet: every tick would be infeasible and return a stale estimate.
    CHECK(design::mhe<4>(ok, noise, design::StateLimits{.states = {0}, .lower = {1.0}, .upper = {0.0}}).status == design::DesignStatus::invalid_parameter);
    design::StateLimits<1> nan_limit{.states = {0}};
    nan_limit.upper(0) = runtime_nan<double>();
    CHECK(design::mhe<4>(ok, noise, nan_limit).status == design::DesignStatus::invalid_parameter);
    design::StateLimits<1> inf_limit{.states = {0}};
    inf_limit.lower(0) = -runtime_inf<double>();
    CHECK(design::mhe<4>(ok, noise, inf_limit).status == design::DesignStatus::invalid_parameter);

    //! A state past the plant's, or one listed twice, as design::mpc refuses them.
    CHECK(design::mhe<4>(ok, noise, design::StateLimits{.states = {1}, .lower = {0.0}}).status == design::DesignStatus::bad_index_lists);
    CHECK(design::mhe<4>(ok, noise, design::StateLimits{.states = {0, 0}}).status == design::DesignStatus::bad_index_lists);

    //! A softness below 0, or not a number, as design::mpc's.
    CHECK(design::mhe<4>(ok, noise, design::StateLimits{.states = {0}, .lower = {0.0}, .softness = {.lower = {-1.0}}}).status == design::DesignStatus::bad_weights);
    design::StateLimits<1> nan_softness{.states = {0}, .lower = {0.0}};
    nan_softness.softness.upper(0) = runtime_nan<double>();
    CHECK(design::mhe<4>(ok, noise, nan_softness).status == design::DesignStatus::bad_weights);

    //! A start that is not finite, in the design's scalar or as given.
    CHECK(design::mhe<4>(ok, noise, design::InitialEstimate{runtime_nan<double>()}).status == design::DesignStatus::invalid_parameter);
    CHECK(design::mhe<4>(ok, noise, design::InitialEstimate{runtime_inf<double>()}).status == design::DesignStatus::invalid_parameter);
    CHECK(design::mhe<4>(ok, noise, design::InitialEstimate{0.5}).success);
}

TEST_CASE_TEMPLATE("An InitialEstimate starts an MHE, and reset() returns to it after updates moved it", T, double, float) {
    constexpr auto started = design::mhe<4>(kTank, kTankNoise, kHardLevel, design::InitialEstimate{0.5}, design::RecursiveArrival{});
    constexpr auto plain = design::mhe<4>(kTank, kTankNoise, kHardLevel, design::RecursiveArrival{});
    static_assert(started.success && plain.success);
    //! Given or left out, the design is one type: the start is a member of every design, 0 where left out.
    static_assert(damp::is_same_v<decltype(plain), const design::MHEResult<MheShape{.nx = 1, .nu = 1, .ny = 1, .nh = 4, .nxc = 1, .parts = Holds::recursive_arrival}, double>> && damp::is_same_v<decltype(started), decltype(plain)>);
    MHE                a{damp::as<T>(started)};
    MHE                b{damp::as<T>(plain)};
    const ColVec<1, T> start{static_cast<T>(0.5)};
    CHECK(a.state()(0) == start(0));
    CHECK(b.state()(0) == T{0}); // left out: 0, as before
    REQUIRE(b.reset(start));
    const auto run = [&](size_t ticks) {
        for (size_t k = 0; k < ticks; ++k) {
            const T y = static_cast<T>((0.4 * damp::pow(0.9, static_cast<double>(k))) + noise(k));
            a.step(ColVec<1, T>{y}, ColVec<1, T>{T{0}});
            b.step(ColVec<1, T>{y}, ColVec<1, T>{T{0}});
            CHECK(within_ulps(a.state()(0), b.state()(0), T{64}, T{1})); // the MHE started there by reset(x0)
        }
    };
    run(20);
    CHECK(a.state()(0) != start(0)); // the updates moved it
    REQUIRE(a.reset(ColVec<1, T>{static_cast<T>(0.25)}, Matrix<1, 1, T>{{static_cast<T>(0.1)}}));
    a.step(ColVec<1, T>{static_cast<T>(0.3)}, ColVec<1, T>{T{0}});
    const MHE fresh{damp::as<T>(started)};
    a.reset(); // back to the design's start, and its steady-state arrival covariance, not reset(x0, P0)'s
    b.reset();
    CHECK(a.state()(0) == start(0));
    CHECK(b.state()(0) == T{0}); // left out: back to 0, as before
    CHECK(within_ulps(a.arrival_covariance()(0, 0), fresh.arrival_covariance()(0, 0), T{4}));
    REQUIRE(b.reset(start));
    run(20);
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
    KalmanFilter<ObserverShape{.nx = 2, .nu = 1, .ny = 1, .nw = 1}, double> kf{kf_design};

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
    CHECK(plain.max_qp_iterations == 10 * 9); // 10·(NZ1 + NI): 9 window states, no rows
    const auto bounded = design::mhe<8>(tank, design::KalmanNoise{.Q = 1e-4, .R = 2.5e-3}, kHardLevel);
    REQUIRE(bounded.success);
    CHECK(bounded.max_qp_iterations == 10 * (10 + 19)); // the 9 window states and ε; 18 box rows and ε ≥ 0

    //! The same window QP, its budget the option's.
    const auto budget = design::mhe<8>(tank, design::KalmanNoise{.Q = 1e-4, .R = 2.5e-3}, design::QPIterations{20});
    REQUIRE(budget.success);
    CHECK(budget.max_qp_iterations == 20);
    CHECK(within_ulps(budget.hessian(), plain.hessian(), 64.0)); // two instantiations of one design: to rounding
    static_assert(design::mhe<3>(tank, design::KalmanNoise{.Q = 1e-4, .R = 2.5e-3}, design::QPIterations{7}).max_qp_iterations == 7);
    const auto either = design::mhe<8>(tank, design::KalmanNoise{.Q = 1e-4, .R = 2.5e-3}, design::QPIterations{20}, kHardLevel);
    REQUIRE(either.success);
    CHECK(either.max_qp_iterations == 20);
    CHECK(within_ulps(either.hessian(), bounded.hessian(), 64.0));
    CHECK(either.b_bound.lower == bounded.b_bound.lower);
    CHECK(either.b_bound.upper == bounded.b_bound.upper);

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
    const design::StateLimits limits{.states = {1}, .lower = {0.0}, .upper = {0.0}, .softness = {.lower = {0.0}, .upper = {0.0}}};
    const auto                art = design::mhe<4>(plant, design::KalmanNoise{.Q = Matrix{{1e-4, 0.0}, {0.0, 1e-3}}, .R = 2.5e-3}, limits);
    REQUIRE(art.success);
    MHE estimator{art};

    size_t failed = 0;
    for (size_t k = 0; k < 40; ++k) {
        const auto x_hat = estimator.step(ColVec<1>{0.5 + (0.3 * noise(k))}, {});
        if (estimator.last_qp_status() != QPStatus::Success) {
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
    const MHE<MheShape{.nx = 1, .nu = 1, .ny = 1, .nh = 3}, double> estimator = art; // assign-from-design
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

namespace {

/** @brief The worst gap between the double estimate of @p art and its float deployment's, over a run on the double integrator's readings, against the largest estimate. */
template<typename Art, typename Deployed>
double float_gap(const Art& art, const Deployed& deployed) {
    MHE    est_d{art};
    auto   est_f = deployed;
    double worst = 0.0;
    double scale = 0.0;
    for (size_t k = 0; k < 80; ++k) {
        const double y = (0.3 * damp::sin(0.3 * static_cast<double>(k))) + noise(k);
        const auto   xd = est_d.step(ColVec<1>{y}, ColVec<1>{0.1});
        const auto   xf = est_f.step(ColVec<1, float>{static_cast<float>(y)}, ColVec<1, float>{0.1F});
        CHECK(est_f.last_qp_status() == QPStatus::Success);
        worst = damp::max(worst, (xd - damp::as<double>(xf)).norm());
        scale = damp::max(scale, xd.norm());
    }
    return worst / scale;
}

} // namespace

TEST_CASE("MHE deploys in float where its window factor holds, though the Hessian does not factor in float") {
    //! A small Q/R on every channel: W = 2Q⁻¹ spans 2e2 to 2e6 against the readings' 2, and
    //! chol(H) fails in float, but the runtime never forms H. Its blocks are W plus a little, and
    //! the float estimate is the double one's to a few float digits.
    const StateSpace cart{.A = {{0.0, 1.0}, {0.0, -0.5}}, .B = {{0.0}, {1.0}}, .C = {{1.0, 0.0}}};
    const auto       art = design::mhe<8>(cart, 0.1, design::KalmanNoise{.Q = Matrix{{1e-6, 0.0}, {0.0, 1e-4}}, .R = 1.0});
    REQUIRE(art.success);
    CHECK_FALSE(mat::cholesky(art.hessian().as<float>()));
    const auto deployed = art.as<float>();
    REQUIRE(deployed.success);
    CHECK(float_gap(art, MHE{deployed}) < 1e-5);
    //! A solver that factors H alone factors it in float, which fails here: that MHE is refused where it is built.
    const MHE other{deployed, ActiveSetSolver{}};
    CHECK_FALSE(other.valid());
    CHECK_FALSE(MHE{deployed, InteriorPointSolver{}}.valid());
    const MHE other_double{art, ActiveSetSolver{}};
    CHECK(other_double.valid());
    //! ADMM factors H + σI + ρAᵀA, not H: it takes no check on H, and runs.
    CHECK(MHE{deployed, AdmmSolver{}}.valid());
}

TEST_CASE("MHE deploys in float with weights far apart: a small Q/R on one channel, and noise on fewer channels than states") {
    //! The weights span 1e8 and more, and the float estimate is the double one's: the window's gradient
    //! is the readings' alone, on the moves from the noise-free states. In absolute states W·B·u was in
    //! it, and its rounding put the first 0.6 % off and the second 4 %.
    constexpr double                  Ts = 0.1;
    StateSpace<2, 1, 1, double, 2, 1> plant{};
    plant.A = Matrix<2, 2>{{1.0, Ts}, {0.0, 1.0}};
    plant.B = Matrix<2, 1>{{0.5 * Ts * Ts}, {Ts}};
    plant.C = Matrix{{1.0, 0.0}};
    plant.Ts = Ts;
    for (const double q : {1e-4, 1e-8}) {
        CAPTURE(q);
        const auto art = design::mhe<8>(plant, design::KalmanNoise{.Q = Matrix{{q, 0.0}, {0.0, 1.0}}, .R = 1.0});
        REQUIRE(art.success);
        REQUIRE(art.as<float>().success);
        CHECK(float_gap(art, MHE{art.as<float>()}) < 1e-5);
    }

    const StateSpace<2, 1, 1, double, 1, 1> push{.A = plant.A, .B = plant.B, .C = plant.C, .G = {{0.0}, {1.0}}, .Ts = Ts};
    const design::StateLimits               speed{.states = {1}, .lower = {-0.2}, .upper = {0.2}, .softness = {.lower = {0.0}, .upper = {0.0}}};
    for (const double q : {1e-1, 1e-3, 1e-6}) {
        CAPTURE(q);
        const auto free = design::mhe<8>(push, design::KalmanNoise{.Q = q, .R = 2.5e-3});
        REQUIRE(free.success);
        REQUIRE(free.as<float>().success);
        CHECK(float_gap(free, MHE{free.as<float>()}) < 1e-5);
        const auto held = design::mhe<8>(push, design::KalmanNoise{.Q = q, .R = 2.5e-3}, speed); // on its limits most ticks
        REQUIRE(held.success);
        REQUIRE(held.as<float>().success);
        CHECK(float_gap(held, MHE{held.as<float>()}) < 5e-3);
    }
}

TEST_CASE("MHE refuses a float deployment whose arrival weight does not factor in float") {
    //! Two states of one pole under one noise: their difference has no noise and no reading of its own,
    //! so P∞ holds them equal to √ε of the double design's, past float's digits.
    static constexpr StateSpace<2, 1, 1, double, 1, 1> twins{.A = {{0.9, 0.0}, {0.0, 0.9}}, .B = {{0.1}, {0.1}}, .C = {{1.0, 0.0}}, .G = {{1.0}, {1.0}}, .Ts = 0.1};
    static constexpr auto                              art = design::mhe<8>(twins, design::KalmanNoise{.Q = 1e-3, .R = 2.5e-3});
    static_assert(art.success);
    static_assert(damp::detail::converted_status<art, float>() == design::DesignStatus::singular); // so Law<art, float> does not compile (#559)
    const auto deployed = art.as<float>();
    CHECK_FALSE(deployed.success);
    CHECK(deployed.status == design::DesignStatus::singular);
    MHE estimator{deployed};
    CHECK_FALSE(estimator.valid());
    estimator.update(ColVec<1, float>{0.1F});
    CHECK(estimator.last_qp_status() == QPStatus::Refused); // the reading is refused, not a stale Success
    //! In the design's own scalar the design's certificate stands.
    CHECK(art.as<double>().success);
    CHECK(MHE{art.as<double>()}.valid());
}

namespace {

/** @brief Whether the QP of @p res solves on each update with a full window, of 40. */
template<typename Result>
bool full_windows_solve(const Result& res) {
    using T = Result::scalar;
    MHE  est{res};
    bool solved = true;
    for (size_t k = 0; k < 40; ++k) {
        est.update(ColVec<1, T>{damp::sin(static_cast<T>(0.3) * static_cast<T>(k))});
        solved = solved && (k < Result::shape.nh || est.last_qp_status() == QPStatus::Success);
        est.predict(ColVec<1, T>{T{0}});
    }
    return solved;
}

} // namespace

TEST_CASE("MHE refuses a float design whose full window does not factor on the tick") {
    //! Its first state's block, the arrival's weight and what the readings say, loses its last pivot to float's
    //! rounding, where the window's other blocks and its Hessian keep theirs. The design succeeded, valid() was
    //! true, and no full window solved.
    static constexpr StateSpace<2, 1, 1, float, 1, 1> plant{
        .A = {{-2.68F, 2.21F}, {0.722F, 0.668F}},
        .B = {{0.0F}, {1.0F}},
        .C = {{0.552F, -0.322F}},
        .G = {{0.105F}, {11.8F}}
    };
    constexpr float                         Ts = 0.028F;
    constexpr design::KalmanNoise           noise{.Q = 4.04F, .R = 3.25F};
    constexpr design::OutputDelay<1, float> late{0.4F * Ts};

    static constexpr auto refused = design::mhe<5>(plant, Ts, noise, late);
    static_assert(refused.status == design::DesignStatus::singular);
    CHECK_FALSE(MHE{refused}.valid());

    //! At run time the rounding depends on the build: refused, or an estimator whose windows solve.
    const auto here = design::mhe<5>(plant, Ts, noise, late);
    CHECK((!here.success || full_windows_solve(here)));

    //! In double it runs.
    const auto fine = design::mhe<5>(damp::as<double>(plant), 0.028, design::KalmanNoise{.Q = 4.04, .R = 3.25}, design::OutputDelay<1>{0.0112});
    REQUIRE(fine.success);
    CHECK(full_windows_solve(fine));
}

TEST_CASE("MHE with a delay state it estimates deploys in float: an InputDisturbance on a delayed input") {
    static constexpr auto art = design::mhe<3>(
        StateSpace{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}}, 0.01,
        design::KalmanNoise{.Q = Matrix{{1e-4, 0.0}, {0.0, 1e-2}}, .R = 1e-4}, design::InputDisturbance{.walk = 1e-2}, design::InputDelay<1>{0.005}
    );
    static_assert(art.success);
    Law<art, double> law;
    CHECK(law.valid());
    CHECK(art.as<float>().success);
    CHECK(float_gap(art, MHE{art.as<float>()}) < 1e-4);
}

namespace {

/** @brief The steady-state Kalman filter of @p res beside the MHE @p est, on a cart whose states are in @p unit of the first ones: the worst gap over the run, in the filter's σ, with every tick's QP solved. Each reading is off by its own @p sensor times the tests' noise. */
template<typename Est, typename Res, typename Plant, size_t NY = 1>
double sigma_gap(Est est, const Res& res, const Plant& plant, const ColVec<NY>& sensor = ColVec{1.0}) {
    using T = Est::Result::scalar;
    ColVec<2> x_true{};
    ColVec<2> x_kf{};
    double    worst = 0.0;
    for (size_t k = 0; k < 600; ++k) {
        const ColVec<1> u{0.3 * damp::sin(0.7 * static_cast<double>(k))};
        x_true = (plant.A * x_true) + (plant.B * u);
        const ColVec<NY> y = (plant.C * x_true) + (sensor * noise(k));
        const auto       x = est.step(ColVec<NY, T>{damp::as<T>(y)}, ColVec<1, T>{damp::as<T>(u)});
        CHECK(est.last_qp_status() == QPStatus::Success);
        x_kf = (plant.A * x_kf) + (plant.B * u);
        x_kf = x_kf + (res.M * (y - (plant.C * x_kf)));
        for (size_t i = 0; i < 2; ++i) {
            worst = damp::max(worst, damp::abs(static_cast<double>(x(i)) - x_kf(i)) / damp::sqrt(res.P(i, i)));
        }
    }
    return worst;
}

/** @brief The cart of the tests with noise on its velocity alone, its position in units of 1/@p a and its velocity in units of 1/@p b. */
StateSpace<2, 1, 1, double, 1, 1> cart_in(double a, double b) {
    constexpr double Ts = 0.1;
    return {.A = {{1.0, Ts * a / b}, {0.0, 1.0}}, .B = {{0.5 * Ts * Ts * a}, {Ts * b}}, .C = {{1.0 / a, 0.0}}, .G = {{0.0}, {b}}, .Ts = Ts};
}

} // namespace

TEST_CASE_TEMPLATE("MHE is the Kalman filter with noise on one channel however small Q/R, and whatever unit each state is in (#542, #491)", T, double, float) {
    //! At Q/R of 1e-8 the double design was refused, or ran and its QP failed on every tick: Q⁻¹ was 1e16
    //! beside the readings' 1. With units 1e5 apart, the variance added to the noise-free position was
    //! the velocity's by its number, and the estimate was off by several σ.
    for (const double q : {1e-3, 1e-8, 1e-10}) {
        for (const auto unit : {ColVec{1.0, 1.0}, ColVec{1e5, 1.0}, ColVec{1.0, 1e5}, ColVec{1e-3, 1e3}}) {
            CAPTURE(q);
            CAPTURE(unit(0));
            CAPTURE(unit(1));
            const auto plant = cart_in(unit(0), unit(1));
            const auto noise = design::KalmanNoise{.Q = q, .R = 1.0};
            const auto kf = design::kalman(plant, noise);
            REQUIRE(kf.success);
            const auto art = design::mhe<8>(plant, noise);
            REQUIRE(art.success);
            REQUIRE(damp::as<T>(art).success);
            CHECK(sigma_gap(MHE{damp::as<T>(art)}, kf, plant) < ((sizeof(T) == 4) ? 3e-3 : 1e-7)); // 7e-4 and 1e-9
        }
    }
}

TEST_CASE_TEMPLATE("MHE with a reading taken as exact is the Kalman filter whatever unit each state and each reading is in (#725)", T, double, float) {
    //! The position read exactly beside a noisy velocity. The variance added to the exact reading was √ε of the
    //! velocity reading's by its number: 1.5σ off with the readings 1e4 apart, and a design in float refused.
    const auto same_in = [](const ColVec<2>& x_unit, const ColVec<2>& y_unit) {
        CAPTURE(x_unit(0));
        CAPTURE(x_unit(1));
        CAPTURE(y_unit(0));
        CAPTURE(y_unit(1));
        const auto                              cart = cart_in(x_unit(0), x_unit(1));
        const StateSpace<2, 1, 2, double, 1, 2> plant{
            .A = cart.A,
            .B = cart.B,
            .C = {{y_unit(0) / x_unit(0), 0.0}, {0.0, y_unit(1) / x_unit(1)}},
            .G = cart.G,
            .H = Matrix<2, 2>::identity(),
            .Ts = cart.Ts
        };
        const design::KalmanNoise noise{.Q = Matrix{{1e-2}}, .R = Matrix{{0.0, 0.0}, {0.0, 1e-2 * y_unit(1) * y_unit(1)}}};
        const ColVec              sensor{0.0, y_unit(1)};
        const auto                kf = design::kalman(plant, noise);
        REQUIRE(kf.success);
        const auto in_double = design::mhe<8>(plant, noise);
        REQUIRE(in_double.success);
        CHECK(sigma_gap(MHE{damp::as<T>(in_double)}, kf, plant, sensor) < ((sizeof(T) == 4) ? 1e-3 : 1e-6));
        const auto in_t = design::mhe<8>(damp::as<T>(plant), damp::as<T>(noise));
        REQUIRE(in_t.success);
        CHECK(sigma_gap(MHE{in_t}, kf, plant, sensor) < ((sizeof(T) == 4) ? 1e-2 : 1e-6));
    };
    same_in({1.0, 1.0}, {1.0, 1.0});
    for (const double c : {1e-4, 1e-2, 1e2, 1e4}) {
        same_in({c, 1.0}, {1.0, 1.0});
        same_in({1.0, c}, {1.0, 1.0});
        same_in({1.0, 1.0}, {c, 1.0});
        same_in({1.0, 1.0}, {1.0, c});
        same_in({c, 1.0 / c}, {1.0 / c, c});
    }
}

TEST_CASE_TEMPLATE("Limits hold the same estimate whatever unit each state is in, a disturbance model's d too (#491)", T, double, float) {
    //! The velocity soft at ±0.1 and d̂ hard at ±0.05, both reached; the states and d in units up to 1e5 apart.
    const auto run = [](double a, double b, double c) {
        StateSpace<2, 1, 1, double, 2, 1> plant{};
        const auto                        cart = cart_in(a, b);
        plant.A = cart.A;
        plant.B = cart.B;
        plant.C = cart.C;
        plant.G = Matrix{{a, 0.0}, {0.0, b}};
        plant.Ts = cart.Ts;
        const auto art = design::mhe<8>(
            plant, design::KalmanNoise{.Q = Matrix{{1e-5, 0.0}, {0.0, 1e-3}}, .R = 2.5e-3},
            design::StateLimits{.states = {1}, .lower = {-0.1 * b}, .upper = {0.1 * b}, .softness = {.lower = {b}, .upper = {b}}},
            design::CustomDisturbance{.Bd = Matrix{{0.5 * 0.01 * a / c}, {0.1 * b / c}}, .walk = 1e-4 * c * c}, design::DisturbanceLimits{.lower = {-0.05 * c}, .upper = {0.05 * c}}
        );
        REQUIRE(art.success);
        REQUIRE(damp::as<T>(art).success);
        MHE                            est{damp::as<T>(art)};
        damp::array<ColVec<3, T>, 120> out{};
        T                              slack{0};
        T                              load{0};
        for (size_t k = 0; k < out.size(); ++k) {
            const double t = static_cast<double>(k);
            (void)est.step(ColVec{static_cast<T>((0.5 * damp::sin(0.08 * t)) + noise(k))}, ColVec{static_cast<T>(0.1 * damp::sin(0.3 * t))});
            CHECK(est.last_qp_status() == QPStatus::Success);
            slack = damp::max(slack, est.last_slack());
            load = damp::max(load, damp::abs(est.state()(2) / static_cast<T>(c)));
            CHECK(damp::abs(est.state()(2)) <= static_cast<T>(0.05 * c));
            out[k] = ColVec{est.state()(0) / static_cast<T>(a), est.state()(1) / static_cast<T>(b), est.state()(2) / static_cast<T>(c)};
        }
        CHECK(slack > T{0});                  // the speed's limit gave way
        CHECK(load > static_cast<T>(0.0499)); // and d̂ was on its own
        return out;
    };
    const auto plain = run(1.0, 1.0, 1.0);
    for (const auto unit : {ColVec{1e5, 1.0, 1.0}, ColVec{1.0, 1e5, 1.0}, ColVec{1.0, 1.0, 1e5}, ColVec{1e-3, 1e2, 1e-2}}) {
        CAPTURE(unit(0));
        CAPTURE(unit(1));
        CAPTURE(unit(2));
        const auto scaled = run(unit(0), unit(1), unit(2));
        T          worst{0};
        for (size_t k = 0; k < plain.size(); ++k) {
            worst = damp::max(worst, (scaled[k] - plain[k]).norm());
        }
        CHECK(worst <= damp::sqrt(eps<T>())); // 3e-4 in float, on a position of 0.5
    }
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
    KalmanFilter<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, double> kf{kf_design};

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
    CHECK((by_bare.hessian() - by_full.hessian()).norm() <= 1e-12 * by_full.hessian().norm());
}

TEST_CASE("A StateLimits bounds only the states it lists, and the QP carries rows for those alone") {
    constexpr double                            Ts = 0.1;
    constexpr double                            big = damp::numeric_limits<double>::max();
    constexpr StateSpace<2, 1, 1, double, 2, 1> plant{.A = {{1.0, Ts}, {0.0, 1.0}}, .B = {{0.5 * Ts * Ts}, {Ts}}, .C = {{1.0, 0.0}}, .Ts = Ts};
    const design::KalmanNoise<2, 1>             cov{.Q = Matrix{{1e-4, 0.0}, {0.0, 1e-3}}, .R = 2.5e-3};

    //! The speed hard at ±0.05, the position free; then both listed, the position unbounded: the
    //! rows a box on every state carried.
    const design::StateLimits speed{.states = {1}, .lower = {-0.05}, .upper = {0.05}, .softness = {.lower = {0.0}, .upper = {0.0}}};
    const design::StateLimits both{.states = {0, 1}, .lower = {-big, -0.05}, .upper = {big, 0.05}, .softness = {.lower = {0.0, 0.0}, .upper = {0.0, 0.0}}};
    const auto                one = design::mhe<6>(plant, cov, speed);
    const auto                every = design::mhe<6>(plant, cov, both);
    const auto                free = design::mhe<6>(plant, cov);
    REQUIRE(one.success);
    REQUIRE(every.success);
    REQUIRE(free.success);

    using One = decltype(one);
    using Every = decltype(every);
    using Free = decltype(free);
    static_assert(One::NV == 14 && One::NZ1 == 15 && One::NIB == 7 && One::NI == 8);           // 7 window states of 2; ε; the speed's row at each, then ε ≥ 0
    static_assert(Every::NV == 14 && Every::NZ1 == 15 && Every::NIB == 14 && Every::NI == 15); // twice the box rows
    static_assert(Free::NZ1 == 14 && Free::NI == 0);                                           // no rows, no slack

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
        CHECK(est_one.last_qp_status() == QPStatus::Success);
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
    const auto                      softer = design::mhe<8>(kTank, noise, design::StateLimits{.states = {0}, .lower = {0.0}, .softness = {.lower = {10.0}}});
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
    CHECK(s10.state()(0) < s.state()(0));     // a larger softness gives way more readily
    CHECK(s10.state()(0) > f.state()(0));
}

TEST_CASE_TEMPLATE("A StateLimits' softness is in the state's units: an end that is not active and the units of the state leave the estimate as it was", T, double, float) {
    //! The level reads 0.2 below empty, and the soft lower end gives way: the estimate depends on its softness.
    const auto run = [](const auto& design, double per_unit) {
        const auto art = damp::as<T>(design);
        REQUIRE(art.success);
        MHE                est{art};
        damp::array<T, 40> out{};
        for (size_t k = 0; k < out.size(); ++k) {
            (void)est.step(ColVec{static_cast<T>(-0.2 + noise(k))}, ColVec{T{0}});
            CHECK(est.last_qp_status() == QPStatus::Success);
            out[k] = est.state()(0) / static_cast<T>(per_unit);
        }
        CHECK(est.last_slack() > T{0});
        // The rows on the slack: the estimate is past its limit by at most its softness times ε, in its own units.
        CHECK(-est.state()(0) <= est.last_slack() * art.softness.lower(0) * static_cast<T>(1.001));
        return out;
    };
    const T    tol = damp::sqrt(eps<T>()) * static_cast<T>(0.1); // 3e-5 in float, on a level of 0.2
    const auto same = [&](const auto& a, const auto& b) {
        T worst{0};
        for (size_t k = 0; k < a.size(); ++k) {
            worst = damp::max(worst, damp::abs(a[k] - b[k]));
        }
        CAPTURE(worst);
        CHECK(worst <= tol);
    };
    const auto one_sided = run(design::mhe<8>(kTank, kTankNoise, design::StateLimits{.states = {0}, .lower = {0.0}, .softness = {.lower = {3.0}}}), 1.0);
    CHECK(one_sided[39] < static_cast<T>(-1e-3));

    //! The upper end, never reached, at 1 to 1000: the lower one is as soft.
    for (const double upper : {1.0, 2.0, 50.0, 1000.0}) {
        CAPTURE(upper);
        same(run(design::mhe<8>(kTank, kTankNoise, design::StateLimits{.states = {0}, .lower = {0.0}, .upper = {upper}, .softness = {.lower = {3.0}, .upper = {3.0}}}), 1.0), one_sided);
    }

    //! The level in another unit, c of them to one of the first, its limits and softness with it.
    for (const double c : {1e-5, 1e-3, 1e2, 1e5}) {
        CAPTURE(c);
        const StateSpace<1, 1, 1, double, 1, 1> tank{.A = {{0.90}}, .B = {{0.10 * c}}, .C = {{1.0 / c}}, .G = {{c}}, .Ts = 0.1};
        same(run(design::mhe<8>(tank, kTankNoise, design::StateLimits{.states = {0}, .lower = {0.0}, .upper = {2.0 * c}, .softness = {.lower = {3.0 * c}, .upper = {3.0 * c}}}), c), one_sided);
    }

    //! A hard end has no softness to rescale: the range of the limits changes nothing, and no slack is taken.
    for (const double upper : {2.0, 1000.0}) {
        const auto art = damp::as<T>(design::mhe<8>(kTank, kTankNoise, design::StateLimits{.states = {0}, .lower = {0.0}, .upper = {upper}, .softness = {.lower = {0.0}, .upper = {0.0}}}));
        REQUIRE(art.success);
        MHE est{art};
        for (size_t k = 0; k < 40; ++k) {
            (void)est.step(ColVec{static_cast<T>(-0.2 + noise(k))}, ColVec{T{0}});
            CHECK(est.state()(0) >= T{0});
            CHECK(est.state()(0) <= tol);
        }
        CHECK(est.last_slack() == T{0});
    }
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
    const auto Qd = design::detail::noise_per_step(plant.A, Matrix<2, 2>::identity(), Qc, Ts);
    REQUIRE(Qd);
    const auto discrete = design::mhe<6>(*d, design::KalmanNoise{.Q = *Qd, .R = R}, speed);
    REQUIRE(discrete.success);

    //! A few ulps of each matrix: the same window on the same model and noise.
    CHECK(within_ulps(sampled.hessian(), discrete.hessian(), 16.0));
    CHECK(within_ulps(sampled.M_a, discrete.M_a, 16.0));
    CHECK(within_ulps(sampled.M_cy, discrete.M_cy, 16.0));
    CHECK(within_ulps(sampled.Ap_x, discrete.Ap_x, 16.0));
    CHECK(within_ulps(sampled.Ap_y, discrete.Ap_y, 16.0));
    CHECK(within_ulps(sampled.Ap_u, discrete.Ap_u, 16.0));
    CHECK(sampled.A_con.A == discrete.A_con.A);
    CHECK(sampled.A_con.lower_offset == discrete.A_con.lower_offset);
    CHECK(sampled.b_bound.lower == discrete.b_bound.lower);
    CHECK(sampled.b_bound.upper == discrete.b_bound.upper);

    //! Unbounded, its window endpoint is design::kalman(plant, Ts, …)'s filter on the same density.
    const auto unbounded = design::mhe<8>(plant, Ts, design::KalmanNoise{.Q = Qc, .R = R});
    REQUIRE(unbounded.success);
    const auto kf_design = design::kalman(plant, Ts, design::KalmanNoise{.Q = Qc, .R = R});
    REQUIRE(kf_design.success);
    MHE                                                            estimator{unbounded};
    KalmanFilter<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, double> kf{kf_design};
    ColVec                                                         x_true{0.2, -0.1};
    double                                                         max_err = 0.0;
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
    const auto art = damp::as<T>(design::mhe<6>(kTank, design::KalmanNoise{.Q = 1e-4, .R = 2.5e-3}, kHardLevel));
    REQUIRE(art.success);
    MHE est{art};
    CHECK(est.state_limits().lower[0] == T{0});
    CHECK(est.state_limits().upper[0] == damp::numeric_limits<T>::max());
    const ColVec<1, T> y{static_cast<T>(-0.1)};
    for (size_t k = 0; k < 30; ++k) {
        (void)est.step(y, {});
    }
    CHECK(est.state()(0) >= T{0});
    CHECK(est.state()(0) < static_cast<T>(1e-6));

    //! Not a box: refused, and nothing changes.
    const auto before = est.state_limits();
    auto       nan_end = before;
    nan_end.lower(0) = runtime_nan<T>();
    CHECK_FALSE(est.set_limits(nan_end));
    auto inf_end = before;
    inf_end.upper(0) = runtime_inf<T>();
    CHECK_FALSE(est.set_limits(inf_end));
    auto inverted = before;
    inverted.lower(0) = T{1};
    inverted.upper(0) = static_cast<T>(0.5);
    CHECK_FALSE(est.set_limits(inverted));
    CHECK(est.state_limits().lower[0] == before.lower(0));
    CHECK(est.state_limits().upper[0] == before.upper(0));
    (void)est.step(y, {});
    CHECK(est.state()(0) >= T{0});

    //! Nor one edited onto the result.
    auto edited = art;
    edited.limits.state = {.lower = inverted.lower, .upper = inverted.upper};
    CHECK_FALSE(MHE{edited}.valid());

    //! The floor moved to −0.03, above where the readings pull the level (−0.06): it holds there.
    auto lower = before;
    lower.lower(0) = static_cast<T>(-0.03);
    REQUIRE(est.set_limits(lower));
    CHECK(est.state_limits().lower[0] == static_cast<T>(-0.03));
    for (size_t k = 0; k < 30; ++k) {
        (void)est.step(y, {});
    }
    CHECK(est.state()(0) >= static_cast<T>(-0.03));
    CHECK(est.state()(0) < static_cast<T>(-0.029));

    //! Unbounded: the estimate goes where the readings put it.
    auto open = before;
    open.lower(0) = -damp::numeric_limits<T>::max();
    REQUIRE(est.set_limits(open));
    for (size_t k = 0; k < 40; ++k) {
        (void)est.step(y, {});
    }
    CHECK(est.state()(0) < static_cast<T>(-0.04));

    //! A design without a StateLimits has no state limits to move.
    MHE free{damp::as<T>(design::mhe<6>(kTank, design::KalmanNoise{.Q = 1e-4, .R = 2.5e-3}))};
    static_assert(!detail::limits_held<decltype(free), design::StateLimits<1, T>> && detail::limits_held<decltype(est), design::StateLimits<1, T>>);
}

TEST_CASE("Law<kRes, T> of a constexpr design::mhe is its MHE, sized by the design") {
    using Res = damp::remove_cvref_t<decltype(kLawRes)>;
    static_assert(Res::shape == MheShape{.nx = 1, .nu = 1, .ny = 1, .nh = 4, .nxc = 1});
    static_assert(Res::NV == 5 && Res::NZ1 == 6 && Res::NIB == 5 && Res::NI == 6);
    static_assert(damp::is_same_v<Law<kLawRes, float>::Dense, MHE<MheShape{.nx = 1, .nu = 1, .ny = 1, .nh = 4, .nxc = 1}, float>>);
    static_assert(damp::is_same_v<Law<kLawRes, double>::Dense, MHE<MheShape{.nx = 1, .nu = 1, .ny = 1, .nh = 4, .nxc = 1}, double>>);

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
    CHECK(law.state_limits().lower[0] == 0.0F);
}

TEST_CASE("The rows on d̂ leave a design only where they bound nothing (#494)") {
    const StateSpace<1, 1, 1, double, 1, 1> plant{.A = {{0.90}}, .B = {{0.10}}, .C = {{1.0}}, .Ts = 0.1};
    const auto                              res = design::mhe<4>(plant, design::KalmanNoise<1, 1>{.Q = 1e-4, .R = 2.5e-3}, design::InputDisturbance{.walk = 1e-2});
    REQUIRE(res.success);
    MHE full{res};
    MHE bare{damp::detail::WithoutUnboundedRows<damp::remove_cvref_t<decltype(res)>>::of(res)};
    CHECK(bare.valid());
    static_assert(decltype(bare)::NI < decltype(full)::NI);
    for (int k = 0; k < 20; ++k) {
        CHECK(within_ulps(bare.step(ColVec{0.4}, ColVec{0.3})(0), full.step(ColVec{0.4}, ColVec{0.3})(0), 64.0, 1.0));
    }
    const auto limited = design::mhe<4>(plant, design::KalmanNoise<1, 1>{.Q = 1e-4, .R = 2.5e-3}, design::InputDisturbance{.walk = 1e-2}, design::DisturbanceLimits{.lower = {-0.5}, .upper = {0.5}});
    REQUIRE(limited.success);
    const auto refused = damp::detail::WithoutUnboundedRows<damp::remove_cvref_t<decltype(limited)>>::of(limited);
    CHECK_FALSE(refused.success);
    CHECK(refused.status == design::DesignStatus::invalid_parameter);
    CHECK_FALSE(MHE{refused}.valid());
}
