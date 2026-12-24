// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <cstddef>

#include "damp/backend.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/qp.hpp"
#include "damp/design/state_limits.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/estimation/mhe.hpp"
#include "damp/estimation/update_status.hpp"
#include "damp/law.hpp"
#include "damp/math/math.hpp"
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

/// A damped cart, continuous: the position read, the speed decaying at 0.5 /s, the force its input.
constexpr StateSpace kCart{.A = {{0.0, 1.0}, {0.0, -0.5}}, .B = {{0.0}, {1.0}}, .C = {{1.0, 0.0}}};
constexpr double     kTs = 0.1;

/// The cart's noise: a density on each state, the variance of one reading.
constexpr design::KalmanNoise<2, 1> kCartNoise{.Q = Matrix{{1e-4, 0.0}, {0.0, 1e-2}}, .R = 2.5e-3};

/// The tank as a continuous plant, at the sample time kTs about what kTank is.
constexpr StateSpace kTankC{.A = {{-1.0}}, .B = {{1.0}}, .C = {{1.0}}};

/// A delayed design at namespace scope, its arrival recursive, for Law<kRes, T>.
inline constexpr auto kDelayedLawRes = design::mhe<4>(kTankC, kTs, design::KalmanNoise{.Q = 1e-3, .R = 2.5e-3}, kHardLevel, design::InputDelay{0.05}, design::RecursiveArrival{});

/// An estimator that restarts from a covariance, reset(x0, P0): one of a RecursiveArrival.
template<typename Est>
concept TakesCovariance = requires(Est& e, const ColVec<Est::NXK, typename Est::Result::scalar>& x0, const Matrix<Est::NXK, Est::NXK, typename Est::Result::scalar>& P0) { e.reset(x0, P0); };

/// The ticks a run with a disturbance takes before worst_gap compares: its slowest pole is d's.
constexpr size_t kSettle = 600;

/// The cart's noise with an unknown load on its force; the load's walk (a density, as the plant's noise) is on its model.
constexpr design::KalmanNoise<2, 1> kCartLoadNoise{.Q = Matrix{{1e-4, 0.0}, {0.0, 1e-2}}, .R = 2.5e-3};

/// An offset-free design at namespace scope, the level sensor's offset estimated, a delay and its arrival recursive, for Law<kRes, T>.
inline constexpr auto kOffsetFreeLawRes = design::mhe<4>(
    kTankC, kTs, design::KalmanNoise{.Q = 1e-3, .R = 2.5e-3}, kHardLevel, design::OutputDisturbance{.walk = 1e-3}, design::InputDelay{0.05}, design::RecursiveArrival{},
    design::DisturbanceLimits{.lower = {-1.0}, .upper = {1.0}}
);

/**
 * The largest gap between an MHE and the KalmanFilter of the same design over the last 60 of
 * @p ticks, relative to the largest estimate: both run on the filter's own model, delay states and
 * all, from the true state @p x0 (a load on d's states), the first input a sine, any measured
 * disturbance after it a slower cosine, the first reading noisy. The MHE runs in its own scalar.
 * Their starts differ (the window's prior has P∞ at the first sample, the filter's a period before), and the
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

TEST_CASE("mhe with an InputDelay is design::kalman's filter on the same delayed model, the delay states held, not estimated") {
    constexpr design::InputDelay<2> late{0.15}; // one sample and a half
    const auto                      art = design::mhe<12>(kCart, kTs, kCartNoise, late);
    REQUIRE(art.success);
    using Art = decltype(art);
    static_assert(Art::shape.nxk() == 4 && Art::NXW == 2 && Art::shape.nxd() == 2 && Art::NUW == 3); // [x; v(k−1); v(k−2)], the window on x alone
    static_assert(Art::NV == 2 * 13);                                                                // the plant's window: the delay states are inputs, not unknowns
    const auto kf_design = design::kalman(kCart, kTs, kCartNoise, late);
    REQUIRE(kf_design.success);

    MHE          est{art};
    KalmanFilter kf{kf_design};
    static_assert(damp::is_same_v<decltype(est), MHE<MheShape{.nx = 2, .nu = 1, .ny = 1, .nh = 12, .nid = 2}, double>>);
    CHECK(worst_gap(est, kf) < damp::sqrt(eps<double>())); // the scale of the window's δ = √ε·max Q: 6e-10

    //! The delay states are the inputs applied, as the filter's model shifts them.
    CHECK(est.state()(2) == doctest::Approx(kf.state()(2)).epsilon(1e-12));
    CHECK(est.state()(3) == doctest::Approx(kf.state()(3)).epsilon(1e-12));

    //! Restarted with two inputs on their way and updated before any predict: the seed is the state
    //! now, so the delay states stay where they are until an input shifts them.
    const ColVec<4> x0{0.2, 0.1, 1.0, -0.5};
    REQUIRE(est.reset(x0));
    CHECK(kf.reset(x0, kf_design.P));
    for (size_t k = 0; k < 8; ++k) {
        CAPTURE(k);
        const ColVec<1> y{0.2 + (0.01 * static_cast<double>(k))};
        est.update(y);
        kf.update(y);
        for (size_t i = 0; i < 4; ++i) {
            CHECK(est.state()(i) == doctest::Approx(kf.state()(i)).epsilon(1e-6));
        }
        est.predict(ColVec{0.3});
        kf.predict(ColVec{0.3});
    }
}

TEST_CASE("mhe with an OutputDelay reads each reading at the window state it was taken at, as design::kalman's filter carries them") {
    //! A sample and a half late, then one whole sample: a shift or a reading taken at a sample is no unknown.
    {
        constexpr design::OutputDelay<2> late{0.15};
        const auto                       art = design::mhe<12>(kCart, kTs, kCartNoise, late);
        REQUIRE(art.success);
        static_assert(decltype(art)::shape.nxk() == 4 && decltype(art)::NXW == 3 && decltype(art)::shape.nxd() == 0); // [x; late; late], the window on [x; the first]
        MHE          est{art};
        KalmanFilter kf{design::kalman(kCart, kTs, kCartNoise, late)};
        CHECK(worst_gap(est, kf) < damp::sqrt(eps<double>()));
    }
    {
        constexpr design::OutputDelay<1> late{kTs};
        const auto                       art = design::mhe<12>(kCart, kTs, kCartNoise, late);
        REQUIRE(art.success);
        MHE          est{art};
        KalmanFilter kf{design::kalman(kCart, kTs, kCartNoise, late)};
        CHECK(worst_gap(est, kf) < damp::sqrt(eps<double>()));
    }
}

TEST_CASE("An MHE with a late reading of any delay deploys in float, its estimate design::kalman's filter's") {
    const auto check = [](const auto& plant, const auto& noise, const auto& late, const auto&... opts) {
        for (const bool recursive : {false, true}) {
            CAPTURE(recursive);
            const auto run = [&](const auto&... arrival) {
                const auto art = design::mhe<12>(plant, kTs, noise, late, opts..., arrival...);
                REQUIRE(art.success);
                const auto art_f = damp::as<float>(art);
                REQUIRE(art_f.status == design::DesignStatus::ok);
                MHE          est{art};
                MHE          est_f{art_f};
                KalmanFilter kf{design::kalman(plant, kTs, noise, late, opts...)};
                KalmanFilter kf_f{design::kalman(plant, kTs, noise, late, opts...)};
                const double gap = worst_gap(est, kf);
                const double gap_f = worst_gap(est_f, kf_f);
                CHECK(gap < damp::sqrt(eps<double>()));                       // 5e-9
                CHECK(gap_f < static_cast<double>(damp::sqrt(eps<float>()))); // 5e-5 at most
            };
            if (recursive) {
                run(design::RecursiveArrival{});
            } else {
                run();
            }
        }
    };
    //! One whole sample, two, a sample and a half, and one shorter than its delay states allow.
    check(kCart, kCartNoise, design::OutputDelay{kTs});
    check(kCart, kCartNoise, design::OutputDelay<2>{2.0 * kTs});
    check(kCart, kCartNoise, design::OutputDelay<2>{0.15});
    check(kCart, kCartNoise, design::OutputDelay<3>{kTs});
    check(kCart, kCartNoise, design::OutputDelay<2>{2.0 * kTs}, design::InputDelay{0.04});

    //! A delay per output: the position at once, the speed a sample and a half late, or two samples.
    constexpr StateSpace          both{.A = kCart.A, .B = kCart.B, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
    constexpr design::KalmanNoise noise{.Q = Matrix{{1e-4, 0.0}, {0.0, 1e-2}}, .R = Matrix{{2.5e-3, 0.0}, {0.0, 1e-2}}};
    check(both, noise, design::OutputDelay<2, ColVec<2>>{{0.0, 0.15}});
    check(both, noise, design::OutputDelay<2, ColVec<2>>{{0.0, 0.2}});
}

TEST_CASE("mhe takes a MeasuredDisturbance as a known input after u, with or without delays, as design::kalman") {
    const design::MeasuredDisturbance load{Matrix{{0.0}, {0.5}}}; // a force on the cart, read each tick

    //! Both delays and the load: [x; v; late reading], the input [u; d].
    const auto art = design::mhe<12>(kCart, kTs, kCartNoise, design::InputDelay{0.04}, design::OutputDelay{0.05}, load);
    REQUIRE(art.success);
    using Art = decltype(art);
    static_assert(Art::shape.nxk() == 4 && Art::NXW == 3 && Art::shape.nxd() == 1 && Art::shape.nut() == 2 && Art::NUW == 3);
    MHE          est{art};
    KalmanFilter kf{design::kalman(kCart, kTs, kCartNoise, design::InputDelay{0.04}, design::OutputDelay{0.05}, load)};
    CHECK(worst_gap(est, kf) < damp::sqrt(eps<double>())); // 1.7e-9

    //! On a discrete plant, B_d per step (the level swings through 0 here: no floor on it).
    const design::MeasuredDisturbance inflow{Matrix{{0.05}}};
    const auto                        discrete = design::mhe<8>(kTank, kTankNoise, inflow);
    REQUIRE(discrete.success);
    MHE          tank{discrete};
    KalmanFilter tank_kf{design::kalman(kTank, kTankNoise, inflow)};
    static_assert(damp::is_same_v<decltype(tank), MHE<MheShape{.nx = 1, .nu = 1, .ny = 1, .nh = 8, .nm = 1}, double>>);
    CHECK(worst_gap(tank, tank_kf) < damp::sqrt(eps<double>())); // 2e-11

    //! A channel that is not finite is refused, as design::kalman refuses it.
    Matrix<2, 1> bad{{0.0}, {0.5}};
    bad(1, 0) = runtime_nan<double>();
    CHECK(design::mhe<8>(kCart, kTs, kCartNoise, design::MeasuredDisturbance{bad}).status == design::DesignStatus::non_finite_model);
}

TEST_CASE("A StateLimits on a delayed design bounds the plant's states at every window state, and refuses a delay state's index") {
    const design::StateLimits speed{.states = {1}, .lower = {-0.05}, .upper = {0.05}, .softness = {.lower = {0.0}, .upper = {0.0}}};
    const auto                art = design::mhe<8>(kCart, kTs, kCartNoise, design::InputDelay<2>{0.15}, design::OutputDelay{0.05}, speed);
    REQUIRE(art.success);
    using Art = decltype(art);
    static_assert(Art::shape.nxk() == 5 && Art::NXW == 3); // [x; v(k−1); v(k−2); late reading], the window on [x; late reading]
    static_assert(Art::NIB == 9);                          // the speed's row at each of the 9 window states: none on a delay state

    //! The model's indices 2 to 4 are delay states, which no StateLimits lists.
    for (const size_t index : {size_t{2}, size_t{4}}) {
        const design::StateLimits<1> on_delay{.states = {index}, .lower = {-0.05}};
        CHECK(design::mhe<8>(kCart, kTs, kCartNoise, design::InputDelay<2>{0.15}, design::OutputDelay{0.05}, on_delay).status == design::DesignStatus::bad_index_lists);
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
        CHECK(est.last_qp_status() == QPStatus::Success);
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
        CHECK(split.last_qp_status() == QPStatus::Success);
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
    MHE<MheShape{.nx = 2, .nu = 1, .ny = 1, .nh = 8, .nid = 2, .nxc = 1}, double> none{};
    none.predict(ColVec<1>{1.0});
    none.update(ColVec<1>{1.0});
    CHECK(none.last_qp_status() == QPStatus::Refused);
    CHECK(none.state() == ColVec<4>{});
}

TEST_CASE_TEMPLATE("The window's factor solves on its Hessian, whichever window state is the first with a sample (#494)", T, double, float) {
    //! A late reading (the last states' is still on its way) and a slack: every block the factor has.
    const auto check = [](const auto& art, T weight) {
        REQUIRE(art.success);
        using Art = damp::remove_cvref_t<decltype(art)>;
        constexpr size_t N = Art::NXW;
        const auto       Ma = Matrix<N, N, T>(weight * art.M_a);
        for (size_t first = 0; first <= Art::shape.nh; ++first) {
            CAPTURE(first);
            const auto H = damp::detail::mhe_hessian(art, Ma, first);
            CHECK(within_ulps(H, Matrix<Art::NZ1, Art::NZ1, T>(H.transpose()), T{16}));
            damp::detail::HessianFactor<N, T> start{};
            if constexpr (Art::shape.recursive_arrival()) {                                                     // the tick factors it
                const Matrix<N, N, T> readings = art.window.first[first] * art.window.first[first].transpose(); // held as its factor
                const auto            factor = damp::detail::factor_hessian(Matrix<N, N, T>(Ma + readings));
                REQUIRE(factor);
                start = *factor;
            } else {
                start = art.window.first[first]; // the design's
            }
            const damp::detail::WindowSolve<N, Art::shape.nh, Art::NZ1, T, Art::kWeight> G{art.window, start, first};
            ColVec<Art::NZ1, T>                                                          rhs{};
            for (size_t i = first * N; i < Art::NZ1; ++i) {
                rhs(i) = static_cast<T>(noise(i));
            }
            const ColVec<Art::NZ1, T> x = G.backward(G.forward(rhs));
            const ColVec<Art::NZ1, T> left = H * x;
            for (size_t i = 0; i < Art::NZ1; ++i) { // each row's residual against its own terms
                T size = damp::abs(rhs(i));
                for (size_t c = 0; c < Art::NZ1; ++c) {
                    size += damp::abs(H(i, c) * x(c));
                }
                CHECK(damp::abs(left(i) - rhs(i)) <= T{64} * eps<T>() * size);
            }
            for (size_t i = 0; i < first * N; ++i) {
                CHECK(x(i) == T{0}); // no sample there
            }
            //! forward and backward are a factor's: ‖G⁻¹b‖² = bᵀH⁻¹b.
            const ColVec<Art::NZ1, T> y = G.forward(rhs);
            CHECK(y.dot(y) == doctest::Approx(static_cast<double>(rhs.dot(x))).epsilon((sizeof(T) == 4) ? 1e-3 : 1e-10));
        }
        CHECK(damp::as<double>(art).hessian().norm() == doctest::Approx(static_cast<double>(art.hessian().norm())));
    };
    const design::StateLimits speed{.states = {1}, .lower = {-0.2}, .upper = {0.2}};
    check(damp::as<T>(design::mhe<6>(kCart, kTs, kCartNoise, design::OutputDelay{0.05}, speed)), T{1});
    check(damp::as<T>(design::mhe<6>(kCart, kTs, kCartNoise, design::OutputDelay{0.05}, speed, design::RecursiveArrival{})), static_cast<T>(0.1)); // an arrival weight that is not the design's
}

TEST_CASE("A RecursiveArrival from P∞ is the steady-state estimator, to rounding") {
    const auto steady = design::mhe<8>(kTank, kTankNoise, kHardLevel);
    const auto recursive = design::mhe<8>(kTank, kTankNoise, kHardLevel, design::RecursiveArrival{});
    REQUIRE(steady.success);
    REQUIRE(recursive.success);
    static_assert(!decltype(steady)::shape.recursive_arrival() && decltype(recursive)::shape.recursive_arrival());
    CHECK(within_ulps(recursive.hessian(), steady.hessian(), 64.0)); // the same design, to the rounding of two instantiations: only the runtime's arrival differs

    MHE    a{steady};
    MHE    b{recursive};
    MHE    c{recursive, ActiveSetSolver{}}; // a solver that factors H itself, each call
    double x_true = 0.3;
    double worst = 0.0;
    double worst_policy = 0.0;
    for (size_t k = 0; k < 120; ++k) {
        x_true = 0.9 * x_true;
        const ColVec<1> y{x_true + noise(k)}; // near empty the readings go negative: the hard floor binds
        const auto      xa = a.step(y, {});
        const auto      xb = b.step(y, {});
        const auto      xc = c.step(y, {});
        CHECK(b.last_arrival_status() == UpdateStatus::ok);
        CHECK(c.last_qp_status() == QPStatus::Success);
        worst = damp::max(worst, (xa - xb).norm());
        worst_policy = damp::max(worst_policy, (xb - xc).norm());
    }
    CHECK(worst <= 1e-12);
    CHECK(worst_policy <= 1e-12);
    CHECK((b.arrival_covariance() - a.arrival_covariance()).norm() <= 1e-12 * a.arrival_covariance().norm());
}

TEST_CASE("A RecursiveArrival in float takes every reading of a window still filling where the states are close to dependent (#778)") {
    //! Two lags 1 % apart that one noise drives: P∞ is nearly singular, and the weight 2P∞⁻¹ is far above what
    //! the first readings say. Their sum lost a pivot in float, and two of the first updates were refused.
    const StateSpace plant{.A = Matrix{{-1.0, 0.0}, {0.0, -1.01}}, .B = Matrix{{0.0}, {0.0}}, .C = Matrix{{1.0, 0.0}}, .G = Matrix{{1.0}, {1.0}}, .H = Matrix{{1.0}}};
    constexpr double Ts = 0.02;
    const auto       design = design::mhe<6>(plant, Ts, design::KalmanNoise{.Q = 1.0, .R = 1.0}, design::RecursiveArrival{});
    REQUIRE(design.success);
    MHE want{design};
    MHE est{design.as<float>()};
    REQUIRE(est.valid());
    for (size_t k = 0; k < 24; ++k) {
        CAPTURE(k);
        const ColVec y{static_cast<float>(1.0 + (20.0 * noise(k)))};
        est.step(y, ColVec{0.0F});
        want.step(damp::as<double>(y), ColVec{0.0});
        CHECK(est.last_status() == UpdateStatus::ok);
        CHECK(est.last_arrival_status() == UpdateStatus::ok);
        for (size_t i = 0; i < 2; ++i) { // over the state's standard deviation
            CHECK(damp::abs(static_cast<double>(est.state()(i)) - want.state()(i)) <= 1e-3 * damp::sqrt(want.arrival_covariance()(i, i)));
        }
    }
}

TEST_CASE("reset(x0, P0) refuses a P0 that float cannot weigh beside a reading (#778)") {
    //! The first reading leaves of P₀ less than ε of it along a mix of the two states: what the readings say,
    //! rounded, would pass for an estimate. In double the same P₀ is taken.
    const StateSpace plant{.A = Matrix{{0.0, 1.0}, {0.0, -0.5}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 1.0}}, .G = Matrix{{0.0}, {1.0}}, .H = Matrix{{1.0}}};
    const auto       design = design::mhe<6>(plant, kTs, design::KalmanNoise{.Q = 1e-2, .R = 1e-4}, design::RecursiveArrival{});
    REQUIRE(design.success);
    MHE        want{design};
    MHE        est{design.as<float>()};
    const auto before = est.arrival_covariance();
    REQUIRE(est.valid());
    CHECK(est.reset(ColVec{0.0F, 0.0F}, Matrix{{1.0F, 0.0F}, {0.0F, 1.0F}}));
    est.reset();
    CHECK_FALSE(est.reset(ColVec{0.0F, 0.0F}, Matrix{{1e6F, 0.0F}, {0.0F, 1e6F}}));
    CHECK(est.arrival_covariance() == before);
    CHECK(want.reset(ColVec{0.0, 0.0}, Matrix{{1e6, 0.0}, {0.0, 1e6}}));
}

TEST_CASE_TEMPLATE("The window grows from the first sample: with no limit active the estimate is the Kalman filter's on every tick", T, double, float) {
    //! Both arrivals, from a seed off the truth: the steady-state one's filter is the observer with
    //! the same gain, the recursive one's the KalmanFilter started at (x₀, P₀). The window used to
    //! start full of copies of the first sample, counted nine times.
    const ColVec<2, T>    x0{static_cast<T>(0.4), static_cast<T>(-0.3)};
    const Matrix<2, 2, T> P0{{static_cast<T>(0.5), static_cast<T>(0.1)}, {static_cast<T>(0.1), static_cast<T>(0.3)}};
    const auto            filter = damp::as<T>(design::kalman(kCart, kTs, kCartNoise));
    const double          tol = (sizeof(T) == 4) ? 2e-3 : 1e-6; // the window's δ, and in float its Hessian's condition
    for (const bool predict_first : {true, false}) {
        CAPTURE(predict_first);
        MHE               steady{damp::as<T>(design::mhe<8>(kCart, kTs, kCartNoise))};
        MHE               recursive{damp::as<T>(design::mhe<8>(kCart, kTs, kCartNoise, design::RecursiveArrival{}))};
        FixedGainObserver observer{filter};
        KalmanFilter      kf{filter};
        REQUIRE(steady.reset(x0));
        REQUIRE(recursive.reset(x0, P0));
        CHECK(observer.reset(x0));
        CHECK(kf.reset(x0, P0));
        const auto model = discretize(kCart, kTs).value();
        ColVec<2>  x_true{0.0, 0.1};
        for (size_t k = 0; k < 24; ++k) {
            CAPTURE(k);
            const double u = 0.3 * damp::sin(0.7 * static_cast<double>(k));
            if (k > 0 || predict_first) { // the low-latency order takes a reading before any input
                x_true = (model.A * x_true) + (model.B * ColVec<1>{u});
                const ColVec<1, T> v{static_cast<T>(u)};
                steady.predict(v);
                recursive.predict(v);
                observer.predict(v);
                kf.predict(v);
            }
            const ColVec<1, T> y{static_cast<T>(x_true(0) + (0.3 * noise(k)))};
            steady.update(y);
            recursive.update(y);
            observer.update(y);
            kf.update(y);
            REQUIRE(steady.last_qp_status() == QPStatus::Success);
            REQUIRE(recursive.last_qp_status() == QPStatus::Success);
            CHECK(static_cast<double>((steady.state() - observer.state()).norm()) < tol);
            CHECK(static_cast<double>((recursive.state() - kf.state()).norm()) < tol);
        }
    }
}

namespace {

/// The start of the InitialCovariance tests, off the truth, its errors correlated.
constexpr ColVec kGuess{0.4, -0.3};
constexpr Matrix kGuessP0{{0.5, 0.1}, {0.1, 0.3}};
constexpr double kGuessTol = 2e-6;  ///< The window's δ, in double
constexpr double kGuessTolF = 2e-3; ///< And in float its Hessian's condition

/// What an InitialCovariance's case compares.
struct GuessCase {
    double y_op = 0.0;          ///< The reading at the point
    double u_op = 0.0;          ///< The input there
    bool   known_state = false; ///< P₀ has a variance of 0: reset(x0, P0) in float adds float's √ε of the largest to it, a design in double its own
    bool   late = false;        ///< The readings are late: after a restart those taken before the first sample are not used, as a KalmanFilter uses them
};

/// The cart with a load, a late command, and a point.
constexpr design::InputDisturbance  kGuessLoad{.walk = 1e-2};
constexpr design::OperatingPoint    kGuessPoint{.x = ColVec{4.0, 0.0}, .u = ColVec{0.5}, .y = ColVec{4.0}};
constexpr design::CustomDisturbance kGuessPlantLoad{.Bd = Matrix{{0.0}, {1.0}}, .Cd = Matrix{{0.0}}, .walk = 1e-2};

/// The largest gap over @p ticks between two estimators of the cart, the first tick with a predict or without: @p b may be a KalmanFilter.
template<typename A, typename B>
double guess_gap(A& a, B& b, bool predict_first, double y_op = 0.0, double u_op = 0.0, size_t ticks = 24) {
    using T = A::Result::scalar;
    double worst = 0.0;
    for (size_t k = 0; k < ticks; ++k) {
        if (k > 0 || predict_first) {
            const ColVec<1, T> u{static_cast<T>(u_op + (0.3 * damp::sin(0.7 * static_cast<double>(k))))};
            a.predict(u);
            b.predict(u);
        }
        const ColVec<1, T> y{static_cast<T>(y_op + 0.1 + (0.3 * noise(k)))};
        a.update(y);
        b.update(y);
        CHECK(a.last_status() == UpdateStatus::ok);
        for (size_t i = 0; i < a.state().size(); ++i) {
            worst = damp::max(worst, damp::abs(static_cast<double>(a.state()(i) - b.state()(i))));
        }
    }
    return worst;
}

} // namespace

TEST_CASE_TEMPLATE("An InitialCovariance starts an MHE as reset(x0, P0) does, and a KalmanFilter of the same options, and reset() returns to it (#707)", T, double, float) {
    constexpr bool kFloat = sizeof(T) == 4;
    const double   tol = kFloat ? kGuessTolF : kGuessTol;
    const auto     check = [&](const auto& x0, const auto& P0, const GuessCase& c, const auto&... opts) {
        const double                    reset_tol = (kFloat && c.known_state) ? 5e-2 : tol;
        const design::InitialEstimate   start{x0};
        const design::InitialCovariance known{.P0 = P0};
        const auto                      art = design::mhe<8>(kCart, kTs, kCartNoise, design::RecursiveArrival{}, start, known, opts...);
        const auto                      filter = design::kalman(kCart, kTs, kCartNoise, start, known, opts...);
        REQUIRE(art.success);
        REQUIRE(damp::as<T>(art).success);
        for (const bool predict_first : {true, false}) {
            CAPTURE(predict_first);
            MHE est{damp::as<T>(art)};
            CHECK((damp::as<double>(est.state()) - x0).norm() < tol);
            for (const bool restarted : {false, true}) { // from its construction, then from reset() after the ticks before it
                CAPTURE(restarted);
                MHE          by_reset{damp::as<T>(design::mhe<8>(kCart, kTs, kCartNoise, design::RecursiveArrival{}, opts...))};
                KalmanFilter kf{damp::as<T>(filter)};
                REQUIRE(by_reset.reset(damp::as<T>(x0), damp::as<T>(P0)));
                CHECK(guess_gap(est, by_reset, predict_first, c.y_op, c.u_op) < reset_tol);
                est.reset();
                CHECK((c.late || guess_gap(est, kf, predict_first, c.y_op, c.u_op) < tol));
                est.reset();
            }
            //! reset(x0) moves the estimate alone: the covariance is the design's again, as a KalmanFilter's
            KalmanFilter kf{damp::as<T>(filter)};
            auto         elsewhere = damp::as<T>(x0);
            elsewhere(0) += T{1};
            REQUIRE(est.reset(elsewhere));
            REQUIRE(kf.reset(elsewhere));
            CHECK((c.late || guess_gap(est, kf, predict_first, c.y_op, c.u_op) < tol));
        }
    };
    SUBCASE("the plant alone") {
        check(kGuess, kGuessP0, {});
    }
    SUBCASE("a state P0 holds as known") {
        check(kGuess, diag(0.5, 0.0), {.known_state = true});
    }
    SUBCASE("a late command, which the estimator holds, and a load, about a point") {
        check(ColVec{4.4, -0.3, 0.5, 0.1}, diag(0.5, 0.3, 0.0, 0.2), {.y_op = 4.0, .u_op = 0.5}, design::InputDelay{0.05}, kGuessPlantLoad, kGuessPoint);
    }
    SUBCASE("a late command that the load adds to, which the window estimates") {
        check(ColVec{0.4, -0.3, 0.0, 0.1}, diag(0.5, 0.3, 0.1, 0.2), {}, design::InputDelay{0.05}, kGuessLoad);
    }
    SUBCASE("a late reading") {
        check(ColVec{0.4, -0.3, 0.4}, Matrix{{0.5, 0.1, 0.5}, {0.1, 0.3, 0.1}, {0.5, 0.1, 0.6}}, {.late = true}, design::OutputDelay{0.05});
    }
}

namespace {

inline constexpr auto kGuessed = design::mhe<4>(kCart, kTs, kCartNoise, design::RecursiveArrival{}, design::InitialEstimate{kGuess}, design::InitialCovariance{.P0 = kGuessP0});
inline constexpr auto kUnguessed = design::mhe<4>(kCart, kTs, kCartNoise, design::RecursiveArrival{}, design::InitialEstimate{kGuess});

/// The estimate of a tank's level from a guess of 1 with a variance of 0.01, after a reading of 0.5 with a variance of 0.0025.
constexpr double first_level() {
    MHE est{design::mhe<4>(kTank, kTankNoise, design::RecursiveArrival{}, design::InitialEstimate{1.0}, design::InitialCovariance{.P0 = 0.01})};
    est.update(ColVec{0.5});
    est.reset();
    est.update(ColVec{0.5});
    return est.state()(0);
}

} // namespace

TEST_CASE("Law<kRes, T> of a constexpr design::mhe with an InitialCovariance starts from it on every store, at no cost in RAM (#707)") {
    static_assert(damp::abs(first_level() - 0.6) < 1e-7); // 1 + (0.5 − 1)·P₀/(P₀ + R)
    static_assert(kGuessed.success && decltype(kGuessed)::shape.start_covariance() && !decltype(kUnguessed)::shape.start_covariance());
    static_assert(sizeof(Law<kGuessed, float>) == sizeof(Law<kUnguessed, float>));
    static_assert(sizeof(Law<kGuessed, float>::Dense) == sizeof(Law<kUnguessed, float>::Dense));

    const auto check = [](auto est) {
        CHECK((est.arrival_covariance() - kGuessP0.as<float>()).norm() < 1e-4F);
        MHE by_reset{kUnguessed.as<float>()};
        REQUIRE(by_reset.reset(kGuess.as<float>(), kGuessP0.as<float>()));
        CHECK(guess_gap(est, by_reset, true) < kGuessTolF);
        est.reset();
        CHECK((est.arrival_covariance() - kGuessP0.as<float>()).norm() < 1e-4F);
    };
    check(Law<kGuessed, float>{});
    check(Law<kGuessed, float>::Tunable{});
    check(Law<kGuessed, float>::Dense{kGuessed.as<float>()});
}

TEST_CASE_TEMPLATE("design::mhe refuses the P0 that reset(x0, P0) refuses, and says which it is (#707)", T, double, float) {
    using design::DesignStatus;
    //! One reading of two states: a loose P₀ leaves the other direction below the reading's rounding
    constexpr bool                     kFloat = sizeof(T) == 4;
    const StateSpace<2, 1, 1, T>       cart{.A = kCart.A.as<T>(), .B = kCart.B.as<T>(), .C = {{T{1}, T{0.5}}}};
    const design::KalmanNoise<2, 1, T> noise{.Q = kCartNoise.Q.as<T>(), .R = static_cast<T>(kFloat ? 1e-4 : 1e-8)};
    const MHE                          plain{design::mhe<6>(cart, static_cast<T>(kTs), noise, design::RecursiveArrival{})};
    REQUIRE(plain.valid());
    const auto status = [&](const Matrix<2, 2, T>& P0) {
        const auto art = design::mhe<6>(cart, static_cast<T>(kTs), noise, design::RecursiveArrival{}, design::InitialCovariance{.P0 = P0});
        MHE        restarted = plain;
        CHECK(art.success == restarted.reset(ColVec<2, T>{}, P0));
        CHECK(MHE{art}.valid() == art.success);
        return art.status;
    };
    CHECK(status(Matrix<2, 2, T>{{T{1}, T{0}}, {T{0}, T{1}}}) == DesignStatus::ok);
    CHECK(status(Matrix<2, 2, T>{}) == DesignStatus::invalid_parameter); // no variance at all: no weight, as reset(x0, P0) has it
    CHECK(status(Matrix<2, 2, T>{{T{1}, T{0}}, {T{0}, T{-1}}}) == DesignStatus::invalid_parameter);
    CHECK(status(Matrix<2, 2, T>{{T{1}, T{0.5}}, {T{0}, T{1}}}) == DesignStatus::invalid_parameter);
    CHECK(status(Matrix<2, 2, T>{{runtime_nan<T>(), T{0}}, {T{0}, T{1}}}) == DesignStatus::invalid_parameter);
    CHECK(status(Matrix<2, 2, T>{{runtime_inf<T>(), T{0}}, {T{0}, T{1}}}) == DesignStatus::invalid_parameter);
    const T loose = static_cast<T>(kFloat ? 1e5 : 1e10);
    CHECK(status(Matrix<2, 2, T>{{loose, T{0}}, {T{0}, loose}}) == DesignStatus::singular);
}

TEST_CASE("A design::mhe in double whose P0 float loses is refused in float, never started from another (#707)") {
    const StateSpace<2, 1, 1> cart{.A = kCart.A, .B = kCart.B, .C = {{1.0, 0.5}}};
    const auto                art = design::mhe<6>(cart, kTs, design::KalmanNoise<2, 1>{.Q = kCartNoise.Q, .R = 1e-4}, design::RecursiveArrival{}, design::InitialCovariance{.P0 = diag(1e5, 1e5)});
    REQUIRE(art.success);
    CHECK(art.as<float>().status == design::DesignStatus::singular);
    CHECK_FALSE(MHE{art.as<float>()}.valid());
    CHECK(design::mhe<6>(cart, kTs, design::KalmanNoise<2, 1>{.Q = kCartNoise.Q, .R = 1e-4}, design::RecursiveArrival{}, design::InitialCovariance{.P0 = diag(1.0, 1.0)}).as<float>().success);
}

TEST_CASE("A window still filling holds the limits where it has a sample, and reads the prior where it has none") {
    //! The hard floor, under readings below it from the first tick; a solver that factors H itself too.
    const auto art = design::mhe<8>(kTank, kTankNoise, kHardLevel);
    REQUIRE(art.success);
    MHE a{art};
    MHE b{art, ActiveSetSolver{}};
    REQUIRE(a.reset(ColVec{0.05}));
    REQUIRE(b.reset(ColVec{0.05}));
    for (size_t k = 0; k < 12; ++k) {
        const ColVec y{-0.2};
        const double xa = a.step(y, {})(0);
        const double xb = b.step(y, {})(0);
        CHECK(a.last_qp_status() == QPStatus::Success);
        CHECK(xa >= 0.0);
        CHECK(within_ulps(xa, xb, 4096.0, 1.0));
        if (k < 8) {
            CHECK(a.window_state(0)(0) == doctest::Approx(0.9 * 0.05)); // no sample there: the first one's prior
        }
        for (size_t w = 0; w <= 8; ++w) {
            CHECK(a.window_state(w)(0) >= 0.0);
        }
    }
}

TEST_CASE_TEMPLATE("A RecursiveArrival from an uncertain prior takes the readings at once, where P∞⁻¹ holds a wrong guess", T, double, float) {
    //! The tank held at 0.6 by its inflow, the estimators' guess 0: at start-up, then again after an
    //! outage over which the level fell to 0.25, the estimators restarted from the last estimate. The
    //! model is trusted far more than the sensor (σ = 0.001 a tick against 0.05), so P∞ is small
    //! and its inverse holds a guess hard.
    const design::KalmanNoise<1, 1> trusted{.Q = 1e-6, .R = 2.5e-3};
    MHE                             a{damp::as<T>(design::mhe<8>(kTank, trusted))};
    MHE                             b{damp::as<T>(design::mhe<8>(kTank, trusted, design::RecursiveArrival{}))};
    const Matrix<1, 1, T>           unsure{{T{1}}};
    static_assert(!TakesCovariance<decltype(a)> && TakesCovariance<decltype(b)>); // a steady-state arrival takes no P₀: its weight is P∞⁻¹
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
    CHECK(start_b < 0.25 * start_a); // the recursive one's is the noise of its first reading, the other's the guess's error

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
    REQUIRE(a.reset(ColVec{last})); // a restart: the window of the readings at 0.6 is forgotten
    REQUIRE(b.reset(ColVec<1, T>{last}, Matrix<1, 1, T>{{static_cast<T>(0.1)}}));
    double restart_a = 0.0;
    double restart_b = 0.0;
    run(30, restart_a, restart_b);
    CHECK(restart_b < 0.25 * restart_a); // 0.018 against 0.15
}

TEST_CASE_TEMPLATE("reset(x0) restarts an MHE mid-run: the window forgotten, as reset() then reset(x0)", T, double, float) {
    //! A full window of readings at 0.6, then a restart at 0.25 with readings there: the old
    //! readings would hold the estimate near 0.43 for a window's length.
    const auto check = [](auto a) {
        CAPTURE(TakesCovariance<decltype(a)>);
        auto b = a;
        for (size_t k = 0; k < 40; ++k) {
            a.step(ColVec{static_cast<T>(0.6)}, ColVec{static_cast<T>(0.6)});
            b.step(ColVec{static_cast<T>(0.6)}, ColVec{static_cast<T>(0.6)});
        }
        const ColVec<1, T> there{static_cast<T>(0.25)};
        REQUIRE(a.reset(there));
        b.reset();
        REQUIRE(b.reset(there));
        CHECK(a.state()(0) == there(0));
        for (size_t k = 0; k < 12; ++k) {
            const T xa = a.step(there, there)(0);
            const T xb = b.step(there, there)(0);
            CHECK(within_ulps(xa, xb, T{4}, there(0))); // two inlined copies of one tick: to a few ulps, never bit for bit (AGENTS.md)
            CHECK(damp::abs(xa - there(0)) < static_cast<T>(1e-3));
        }
    };
    const design::KalmanNoise<1, 1> trusted{.Q = 1e-6, .R = 2.5e-3};
    check(MHE{damp::as<T>(design::mhe<8>(kTank, trusted))});
    check(MHE{damp::as<T>(design::mhe<8>(kTank, trusted, design::RecursiveArrival{}))});
}

TEST_CASE_TEMPLATE("set_state(x) moves an MHE's estimate as it moves the Kalman filter's, the covariance kept (#725)", T, double, float) {
    //! Both arrivals from an uncertain start, the estimate moved after an update or after a predict, before the
    //! window is full, once it is, and before the first sample. A covariance left at P₀ would follow the
    //! readings alone.
    const Matrix<2, 2, T> P0 = Matrix<2, 2, T>::identity() * T{100};
    const auto            filter = damp::as<T>(design::kalman(kCart, kTs, kCartNoise));
    const double          tol = (sizeof(T) == 4) ? 2e-3 : 1e-6; // as while the window grows
    const auto            model = discretize(kCart, kTs).value();
    for (const bool after_predict : {false, true}) {
        CAPTURE(after_predict);
        MHE               steady{damp::as<T>(design::mhe<8>(kCart, kTs, kCartNoise))};
        MHE               recursive{damp::as<T>(design::mhe<8>(kCart, kTs, kCartNoise, design::RecursiveArrival{}))};
        FixedGainObserver observer{filter};
        KalmanFilter      kf{filter};
        REQUIRE(recursive.reset(ColVec<2, T>{}, P0));
        REQUIRE(kf.reset(ColVec<2, T>{}, P0));
        const auto move = [&](size_t k) {
            for (const size_t at : {size_t{0}, size_t{4}, size_t{5}, size_t{20}}) {
                if (k == at) {
                    const ColVec<2, T> jump{T{1}, static_cast<T>(-0.5)};
                    CHECK(steady.set_state(steady.state() + jump));
                    CHECK(observer.set_state(observer.state() + jump));
                    CHECK(recursive.set_state(recursive.state() + jump));
                    CHECK(kf.set_state(kf.state() + jump));
                    CHECK(steady.state() == steady.state_estimate());
                }
            }
        };
        ColVec<2> x_true{0.0, 0.1};
        for (size_t k = 0; k < 40; ++k) {
            CAPTURE(k);
            const double u = 0.3 * damp::sin(0.7 * static_cast<double>(k));
            x_true = (model.A * x_true) + (model.B * ColVec<1>{u});
            const ColVec<1, T> v{static_cast<T>(u)};
            const ColVec<1, T> y{static_cast<T>(x_true(0) + (0.3 * noise(k)))};
            const auto         all = [&](auto tick) {
                tick(steady);
                tick(recursive);
                tick(observer);
                tick(kf);
            };
            all([&](auto& est) { est.predict(v); });
            if (after_predict) {
                move(k);
            }
            all([&](auto& est) { est.update(y); });
            if (!after_predict) {
                move(k);
            }
            REQUIRE(steady.last_qp_status() == QPStatus::Success);
            REQUIRE(recursive.last_qp_status() == QPStatus::Success);
            CHECK(static_cast<double>((steady.state() - observer.state()).norm()) < tol);
            CHECK(static_cast<double>((recursive.state() - kf.state()).norm()) < tol);
        }
    }
}

TEST_CASE_TEMPLATE("The arrival step refuses a reading or an input that is not finite, and the estimator recovers once it leaves the window", T, double, float) {
    const auto check = [](const auto& art) {
        CAPTURE(damp::remove_cvref_t<decltype(art)>::shape.recursive_arrival());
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
            const bool solved = (est.last_qp_status() == QPStatus::Success) || (est.last_qp_status() == QPStatus::MaxIterations);
            CHECK(est.last_status() == (solved ? UpdateStatus::ok : UpdateStatus::refused)); // as on a Kalman filter: the estimate took its reading, or the prediction stands
            if (k >= 20 && k <= 28) {                                                        // the NaN reading is in the window: no QP, the prediction stands
                CHECK_FALSE(solved);
                CHECK(est.last_qp_status() == QPStatus::NonFinite);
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
    };
    check(damp::as<T>(design::mhe<8>(kTank, kTankNoise, kSoftLevel)));
    check(damp::as<T>(design::mhe<8>(kTank, kTankNoise, kSoftLevel, design::RecursiveArrival{})));

    //! A P₀ that is not a covariance is refused, and nothing changes.
    MHE        est{damp::as<T>(design::mhe<8>(kTank, kTankNoise, design::RecursiveArrival{}))};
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

TEST_CASE_TEMPLATE("reset(x0) and reset(x0, P0) return false and change nothing for a state that is not finite or a P0 that is not a covariance (#589)", T, double, float) {
    //! Each refused start on an estimator whose last update was refused, which then runs on as a twin left alone does.
    const auto check = [](const auto& art, auto good) {
        constexpr size_t      N = decltype(good)::rows();
        const Matrix<N, N, T> P0 = Matrix<N, N, T>::identity();
        MHE                   est{art};
        for (size_t k = 0; k < 12; ++k) {
            est.step(ColVec{static_cast<T>(noise(k))}, ColVec{static_cast<T>(0.3)});
        }
        est.update(ColVec{runtime_nan<T>()});
        REQUIRE(est.last_status() == UpdateStatus::refused);
        MHE twin = est;

        for (const T bad : {runtime_nan<T>(), runtime_inf<T>(), -runtime_inf<T>()}) {
            for (size_t i = 0; i < N; ++i) {
                auto x0 = good;
                x0(i) = bad;
                CHECK_FALSE(est.reset(x0));
                if constexpr (TakesCovariance<decltype(est)>) {
                    CHECK_FALSE(est.reset(x0, P0));
                }
            }
        }
        if constexpr (TakesCovariance<decltype(est)>) {
            Matrix<N, N, T> above = P0; // what the factor alone does not read
            above(0, 1) = runtime_nan<T>();
            CHECK_FALSE(est.reset(good, above));
            above(0, 1) = static_cast<T>(0.5);
            CHECK_FALSE(est.reset(good, above)); // not symmetric
            Matrix<N, N, T> negative = P0;
            negative(0, 0) = T{-1};
            CHECK_FALSE(est.reset(good, negative));
        }

        CHECK(est.valid());
        CHECK(est.last_status() == UpdateStatus::refused);
        CHECK(est.last_qp_status() == twin.last_qp_status());
        CHECK(est.last_arrival_status() == twin.last_arrival_status());
        CHECK(est.arrival_covariance() == twin.arrival_covariance());
        CHECK(est.state() == twin.state());
        for (size_t k = 0; k < 20; ++k) { // past the refused reading, which the window holds at first
            for (auto* each : {&est, &twin}) {
                each->step(ColVec{static_cast<T>(0.1 + noise(k))}, ColVec{static_cast<T>(-0.2)});
            }
            CHECK(est.last_status() == twin.last_status());
            CHECK(within_ulps(est.state(), twin.state(), T{64}, T{1}));
        }
        CHECK(est.last_status() == UpdateStatus::ok);

        CHECK(est.reset(good));
        CHECK(est.last_status() == UpdateStatus::ok);
        CHECK(est.state() == good);
        if constexpr (TakesCovariance<decltype(est)>) {
            CHECK(est.reset(good, P0));
            CHECK(est.state() == good);
        }
    };
    check(damp::as<T>(design::mhe<4>(kCart, kTs, kCartNoise)), ColVec<2, T>{T{1}, T{0}});
    check(damp::as<T>(design::mhe<4>(kCart, kTs, kCartNoise, design::RecursiveArrival{})), ColVec<2, T>{T{1}, T{0}});
    //! With a delay state, a disturbance, and an operating point, which x0 is absolute about.
    const design::OperatingPoint point{.x = {0.5, 0.0}, .u = {0.0}, .y = {0.5}};
    check(damp::as<T>(design::mhe<4>(kCart, kTs, kCartNoise, design::InputDelay{0.05}, design::InputDisturbance{.walk = 1e-2}, point, design::RecursiveArrival{})), ColVec<4, T>{T{1}, T{0}, T{0}, T{0}});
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
        CHECK(est_f.last_qp_status() == QPStatus::Success);
        worst = damp::max(worst, (xd - xf.as<double>()).norm());
        x_true = (model->A * x_true) + (model->B * ColVec<1>{u});
    }
    CHECK(worst < 1e-4);

    CHECK(design::mhe<8>(kCart, kTs, kCartNoise, design::InputDelay<3>{0.25}).as<float>().success);
    CHECK(design::mhe<8>(kCart, kTs, kCartNoise, design::OutputDelay{0.05}).as<float>().success);

    //! An InputDisturbance rides u through the input's delay states, which the window then estimates: it deploys too.
    const auto rides = design::mhe<8>(kCart, kTs, kCartLoadNoise, design::InputDisturbance{.walk = 1e-2}, design::InputDelay{kTs});
    REQUIRE(rides.success);
    CHECK(rides.as<float>().success);
}

TEST_CASE("Law<kRes, T> of a constexpr design::mhe with a delay and a RecursiveArrival is its MHE") {
    using Res = damp::remove_cvref_t<decltype(kDelayedLawRes)>;
    static_assert(Res::shape.nxk() == 2 && Res::NXW == 1 && Res::shape.nxd() == 1 && Res::shape.nid == 1);
    static_assert(kDelayedLawRes.success && Res::shape.recursive_arrival());
    static_assert(damp::is_same_v<Law<kDelayedLawRes, float>::Dense, MHE<MheShape{.nx = 1, .nu = 1, .ny = 1, .nh = 4, .nid = 1, .nxc = 1, .parts = Holds::recursive_arrival}, float>>);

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
    static_assert(Art::shape.nd == 1 && Art::shape.nxk() == 3 && Art::NXW == 3 && Art::shape.holds_input_delay()); // each window state [x; d], d last
    static_assert(Art::NDB == 21 && Art::NI == Art::NDB && Art::NS == 0);                                          // d̂'s rows, unbounded: no StateLimits, no slack
    const auto kf_design = design::kalman(kCart, kTs, kCartLoadNoise, design::InputDisturbance{.walk = 1e-2});
    REQUIRE(kf_design.success);

    //! The band: √ε of the scalar the MHE runs in, the scale of the window's δ in double (the gap
    //! 5e-12) and above the float QP's rounding (1.4e-5), relative to the largest estimate.
    const double    band = static_cast<double>(damp::sqrt(eps<T>()));
    const ColVec<3> load{0.1, 0.0, 0.4};
    {
        MHE          est{damp::as<T>(art)};
        KalmanFilter kf{kf_design};
        CHECK(worst_gap(est, kf, load, kSettle) < band);
        CHECK(damp::abs(static_cast<double>(est.disturbance_estimate()) - 0.4) < 0.05); // offset-free: d̂ finds the load
        CHECK(est.disturbance_estimate() == est.state()(2));

        //! state() is the whole model, [x; d]; state_estimate() its states without d, as FixedGainObserver's.
        static_assert(damp::is_same_v<decltype(est.state_estimate()), ColVec<2, T>>);
        CHECK(est.state_estimate()(0) == est.state()(0));
        CHECK(est.state_estimate()(1) == est.state()(1));
    }
    {
        //! A RecursiveArrival from P∞ is the steady-state estimator, to rounding: the same filter.
        const auto recursive = design::mhe<20>(kCart, kTs, kCartLoadNoise, design::InputDisturbance{.walk = 1e-2}, design::RecursiveArrival{});
        REQUIRE(recursive.success);
        MHE          est{damp::as<T>(recursive)};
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
    CHECK(design::mhe<8>(kTank, tank_noise, bad).status == design::DesignStatus::non_finite_model); // a channel that is not finite, as steady_state_target says
}

TEST_CASE("An offset-free MHE with delays and a measured disturbance is design::kalman's filter on the same model") {
    //! An InputDisturbance rides u through the input's delay states, so they hold u + d: the window
    //! estimates them, with no noise of their own, and the design deploys in float all the same.
    {
        const auto art = design::mhe<16>(kCart, kTs, kCartLoadNoise, design::InputDisturbance{.walk = 1e-2}, design::InputDelay<2>{0.15});
        REQUIRE(art.success);
        using Art = decltype(art);
        static_assert(!Art::shape.holds_input_delay() && Art::shape.nxk() == 5 && Art::NXW == 5 && Art::shape.nxd() == 0 && Art::NUW == 1);
        MHE          est{art};
        KalmanFilter kf{design::kalman(kCart, kTs, kCartLoadNoise, design::InputDisturbance{.walk = 1e-2}, design::InputDelay<2>{0.15})};
        CHECK(worst_gap(est, kf, ColVec<5>{0.1, 0.0, 0.0, 0.0, 0.4}, kSettle) < 10.0 * damp::sqrt(eps<double>())); // 8e-8: the delay states' shift weighted by 1/δ
        MHE          est_f{art.as<float>()};
        KalmanFilter again{design::kalman(kCart, kTs, kCartLoadNoise, design::InputDisturbance{.walk = 1e-2}, design::InputDelay<2>{0.15})};
        CHECK(est_f.valid());
        CHECK(worst_gap(est_f, again, ColVec<5>{0.1, 0.0, 0.0, 0.0, 0.4}, kSettle) < 1e-3);
    }
    //! A load on the plant itself, CustomDisturbance{.Bd = B}, leaves them held: the window the
    //! plant's and d's, and a float deployment.
    {
        const design::CustomDisturbance load{.Bd = kCart.B, .walk = 1e-2};
        const auto                      art = design::mhe<16>(kCart, kTs, kCartLoadNoise, load, design::InputDelay<2>{0.15});
        REQUIRE(art.success);
        using Art = decltype(art);
        static_assert(Art::shape.holds_input_delay() && Art::shape.nxk() == 5 && Art::NXW == 3 && Art::shape.nxd() == 2);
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
        static_assert(Art::shape.nxk() == 4 && Art::NXW == 4 && Art::shape.nut() == 2); // [x; late reading; d], the input [u; d_measured]
        MHE          est{art};
        KalmanFilter kf{design::kalman(kCart, kTs, kCartLoadNoise, design::InputDisturbance{.walk = 1e-2}, design::OutputDelay{0.05}, measured)};
        CHECK(worst_gap(est, kf, ColVec<4>{0.1, 0.0, 0.0, 0.4}, kSettle) < damp::sqrt(eps<double>())); // 7e-12
    }
    {
        const design::CustomDisturbance load{.Bd = kCart.B, .walk = 1e-2};
        const auto                      art = design::mhe<16>(kCart, kTs, kCartLoadNoise, load, design::InputDelay{0.04}, design::OutputDelay<2>{0.15});
        REQUIRE(art.success);
        using Art = decltype(art);
        static_assert(Art::shape.nxk() == 6 && Art::NXW == 4 && Art::shape.nxd() == 1); // [x; v; two late readings; d], the window on [x; the first late reading; d]
        MHE          est{art};
        KalmanFilter kf{design::kalman(kCart, kTs, kCartLoadNoise, load, design::InputDelay{0.04}, design::OutputDelay<2>{0.15})};
        CHECK(worst_gap(est, kf, ColVec<6>{0.1, 0.0, 0.0, 0.0, 0.0, 0.4}, kSettle) < damp::sqrt(eps<double>()));
        CHECK(art.as<float>().success);
    }
}

TEST_CASE("A StateLimits lists the plant's states only, and set_limits' DisturbanceLimits bounds d̂ at every window state, hard") {
    //! d is the window's last state, never a StateLimits': index 2 is refused, as a delay state's.
    const design::StateLimits<1> on_d{.states = {2}, .lower = {-0.1}};
    CHECK(design::mhe<8>(kCart, kTs, kCartLoadNoise, on_d, design::InputDisturbance{.walk = 1e-2}).status == design::DesignStatus::bad_index_lists);

    const design::StateLimits speed{.states = {1}, .lower = {-1.0}, .upper = {1.0}};
    const auto                art = design::mhe<10>(kCart, kTs, kCartLoadNoise, speed, design::InputDisturbance{.walk = 1e-2});
    REQUIRE(art.success);
    using Art = decltype(art);
    static_assert(Art::NIB == 11 && Art::NDB == 11 && Art::NI == Art::NIB + Art::NDB + 1); // the speed's rows, d̂'s, then ε ≥ 0
    CHECK(art.limits.disturbance.lower(0) == -damp::numeric_limits<double>::max());        // unbounded without a DisturbanceLimits
    CHECK(art.limits.disturbance.upper(0) == damp::numeric_limits<double>::max());

    const auto model = discretize(kCart, kTs);
    REQUIRE(model);
    MHE    free{art};
    MHE    capped{art};
    auto   lim = capped.disturbance_limits();
    double highest = -1.0;
    lim.upper[0] = 0.2; // half the load
    REQUIRE(capped.set_limits(lim));
    CHECK(capped.disturbance_limits().upper[0] == 0.2);
    CHECK(capped.state_limits().upper[0] == 1.0);
    ColVec<2> x_true{0.0, 0.0};
    for (size_t k = 0; k < 80; ++k) {
        const double u = 0.3 * damp::sin(0.7 * static_cast<double>(k));
        x_true = (model->A * x_true) + (model->B * ColVec<1>{u + 0.4});
        const ColVec<1> y{(model->C * x_true)(0) + (0.05 * noise(k))};
        (void)free.step(y, ColVec<1>{u});
        (void)capped.step(y, ColVec<1>{u});
        CHECK(capped.last_qp_status() == QPStatus::Success);
        for (size_t w = 0; w <= 10; ++w) {
            highest = damp::max(highest, capped.window_state(w)(2));
        }
    }
    CHECK(highest <= 0.2);                                        // held at every window state
    CHECK(capped.disturbance_estimate() == doctest::Approx(0.2)); // on its bound
    CHECK(free.disturbance_estimate() > 0.3);                     // where the readings put it without the bound

    //! A DisturbanceLimits in the design gives the same estimator.
    const auto from_design = design::mhe<10>(kCart, kTs, kCartLoadNoise, speed, design::InputDisturbance{.walk = 1e-2}, design::DisturbanceLimits{.upper = {0.2}});
    REQUIRE(from_design.success);
    CHECK(MHE{from_design}.disturbance_limits().upper[0] == 0.2);
    CHECK(from_design.b_bound.upper(Art::NIB) * from_design.scale_state(Art::NXW - 1) == 0.2); // in the unit the window holds d in
    CHECK(design::mhe<10>(kCart, kTs, kCartLoadNoise, design::InputDisturbance{.walk = 1e-2}, design::DisturbanceLimits{.lower = {0.5}, .upper = {0.2}}).status == design::DesignStatus::invalid_parameter);

    //! An end that is not finite, or a box upside down, is refused and changes nothing.
    auto bad = capped.disturbance_limits();
    bad.lower[0] = runtime_nan<double>();
    CHECK_FALSE(capped.set_limits(bad));
    bad.lower[0] = 0.5;
    CHECK_FALSE(capped.set_limits(bad));
    CHECK(capped.disturbance_limits().upper[0] == 0.2);
    CHECK(capped.disturbance_limits().lower[0] == -damp::numeric_limits<double>::max());
}

TEST_CASE("Law<kRes, T> of a constexpr offset-free design::mhe, with a delay and a RecursiveArrival, is its MHE") {
    using Res = damp::remove_cvref_t<decltype(kOffsetFreeLawRes)>;
    static_assert(kOffsetFreeLawRes.success && Res::shape.recursive_arrival());
    static_assert(Res::shape.nd == 1 && Res::shape.nxk() == 3 && Res::NXW == 2 && Res::shape.nxd() == 1); // [x; v; d], v held
    static_assert(damp::is_same_v<Law<kOffsetFreeLawRes, float>::Dense, MHE<MheShape{.nx = 1, .nu = 1, .ny = 1, .nh = 4, .nd = 1, .nid = 1, .nxc = 1, .parts = Holds::recursive_arrival}, float>>);

    static constinit MHE          constant{kOffsetFreeLawRes};
    Law<kOffsetFreeLawRes, float> law;
    MHE                           plain{kOffsetFreeLawRes.as<float>()};
    CHECK(law.valid());
    CHECK(constant.valid());
    auto lim = law.disturbance_limits();
    lim.lower[0] = -0.5; // the sensor's offset is at most half a unit either way
    lim.upper[0] = 0.5;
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
        CHECK(damp::abs(law.disturbance_estimate()) <= 0.5F);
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
        CHECK(split.last_qp_status() == QPStatus::Success);
        CHECK(within_ulps(split.state(), x_fused, 64.0, x_fused.norm() + 1.0));

        const double d_hat = split.disturbance_estimate();
        const double u = (-0.8 * split.state()(0)) - (1.2 * split.state()(1)) - d_hat;
        split.predict(ColVec<1>{u});
        const ColVec<3> predicted = (model.A * x_fused) + (model.B * ColVec<1>{u});
        CHECK(within_ulps(split.state(), predicted, 64.0, (model.A.norm() * x_fused.norm()) + damp::abs(u) + 1.0));
        CHECK(split.disturbance_estimate() == d_hat);                                   // d's walk has no mean: the prediction holds d̂
        CHECK(split.state_estimate() == ColVec<2>{split.state()(0), split.state()(1)}); // the prediction's x, d left out

        x_true = (model.A * x_true) + (model.B * ColVec<1>{u});
        u_prev = u;
    }
}

TEST_CASE_TEMPLATE("A restart forgets the window's inputs too: its states read the delay states a new estimator's do (#494)", T, double, float) {
    const auto art = damp::as<T>(design::mhe<4>(kCart, kTs, kCartNoise, design::InputDelay{0.05}));
    REQUIRE(art.success);
    MHE       est{art};
    const MHE fresh{art};
    for (size_t k = 0; k < 20; ++k) {
        est.step(ColVec<1, T>{static_cast<T>(noise(k))}, ColVec<1, T>{(k == 19) ? runtime_nan<T>() : T{3}});
    }
    est.reset();
    for (size_t k = 0; k <= 4; ++k) {
        CHECK(est.window_state(k) == fresh.window_state(k));
    }
}

namespace {

/// One tick with no input, out of line: two estimators in the same state stay so bit for bit, however fast-math orders the
/// arithmetic, where two inlined copies would round apart and a prior this loose enlarge it.
template<typename Estimator, typename T>
[[gnu::noinline]] void tick_at_rest(Estimator& e, const ColVec<1, T>& y) {
    e.step(y, ColVec<1, T>{T{0}});
}

} // namespace

TEST_CASE_TEMPLATE("reset(x0, P0) tests P0 on the window it starts, so a restart refuses what a new estimator does, and changes nothing (#494)", T, double, float) {
    //! One reading of two states leaves the other direction to the prior, here below the reading's rounding.
    constexpr bool            kFloat = sizeof(T) == 4;
    const T                   loose = static_cast<T>(kFloat ? 1e5 : 1e10);
    const StateSpace<2, 1, 1> cart{.A = kCart.A, .B = kCart.B, .C = {{1.0, 0.5}}};
    const auto                art = damp::as<T>(design::mhe<6>(cart, kTs, design::KalmanNoise<2, 1>{.Q = kCartNoise.Q, .R = kFloat ? 1e-4 : 1e-8}, design::RecursiveArrival{}));
    REQUIRE(art.success);
    const ColVec<2, T>    guess{T{1}, T{0}};
    const Matrix<2, 2, T> P0{{loose, T{0}}, {T{0}, loose}};
    for (const size_t ticks : {0U, 3U, 20U}) { // new, its window growing, its window full
        CAPTURE(ticks);
        MHE est{art};
        MHE untouched{art};
        for (size_t k = 0; k < ticks; ++k) {
            const ColVec<1, T> y{static_cast<T>(0.3 + (0.01 * noise(k)))};
            tick_at_rest(est, y);
            tick_at_rest(untouched, y);
        }
        CHECK_FALSE(est.reset(guess, P0));
        CHECK(est.state() == untouched.state());
        for (size_t k = 0; k < 10; ++k) {
            const ColVec<1, T> y{static_cast<T>(0.3)};
            tick_at_rest(est, y);
            tick_at_rest(untouched, y);
            CHECK(est.last_qp_status() == QPStatus::Success);
            CHECK(est.state() == untouched.state()); // one function ticks both
        }
    }
}

TEST_CASE_TEMPLATE("A growing window gives the Kalman filter's estimate from a loose prior on every tick, a model trusted far past the sensor included (#497)", T, double, float) {
    //! Q⁻¹ far above what a few readings say of the state. The Hessian's own factor lost that in the
    //! rounding of Q⁻¹, and the window gave no estimate until it had more samples.
    for (const T loose : {T{1}, T{100}, T{10000}}) {
        for (const double q : {1.0, (sizeof(T) == 4) ? 1e-2 : 1e-8}) {
            CAPTURE(loose);
            CAPTURE(q);
            const design::KalmanNoise<2, 1> trusted{.Q = {{0.01 * q, 0.0}, {0.0, q}}, .R = 1.0};
            const Matrix<2, 2, T>           P0{{loose, T{0}}, {T{0}, loose}};
            MHE                             est{damp::as<T>(design::mhe<6>(kCart, kTs, trusted, design::RecursiveArrival{}))};
            KalmanFilter                    kf{design::kalman(kCart, kTs, trusted)};
            REQUIRE(est.valid());
            REQUIRE(est.reset(ColVec<2, T>{T{1}, T{0}}, P0));
            CHECK(kf.reset(ColVec<2>{1.0, 0.0}, damp::as<double>(P0)));
            for (size_t k = 0; k < 40; ++k) {
                CAPTURE(k);
                const double y = 3.0 + noise(k); // the cart at rest at 3, seeded at 1
                const double u = 0.3 * damp::sin(0.7 * static_cast<double>(k));
                est.step(ColVec<1, T>{static_cast<T>(y)}, ColVec<1, T>{static_cast<T>(u)});
                kf.step(ColVec<1>{y}, ColVec<1>{u});
                CHECK(est.last_status() == UpdateStatus::ok);
                CHECK((damp::as<double>(est.state()) - kf.state()).norm() < ((sizeof(T) == 4) ? 1e-2 : 1e-4));
            }
        }
    }
}

TEST_CASE_TEMPLATE("The first sample's input that is not finite is refused, and last_arrival_status() says so (#494)", T, double, float) {
    const auto check = [](auto est) {
        est.step(ColVec{static_cast<T>(0.4)}, ColVec<1, T>{runtime_nan<T>()});
        CHECK(est.last_arrival_status() == UpdateStatus::refused);
        est.reset();
        est.step(ColVec{static_cast<T>(0.4)}, ColVec{static_cast<T>(0.4)});
        CHECK(est.last_arrival_status() == UpdateStatus::ok);
    };
    check(MHE{damp::as<T>(design::mhe<8>(kTank, kTankNoise))});
    check(MHE{damp::as<T>(design::mhe<8>(kTank, kTankNoise, design::RecursiveArrival{}))});
}
