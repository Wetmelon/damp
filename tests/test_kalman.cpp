// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <random>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/estimation/update_status.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/eigen.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/matrix_traits.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "jordan_blocks.hpp"
#include "nonfinite.hpp"

using namespace damp;
using damp::test::runtime_inf;
using damp::test::runtime_nan;

TEST_CASE("Kalman predict/update 1D") {
    StateSpace<1, 1, 1, double, 1, 1> sys{};
    sys.A(0, 0) = 1.0;
    sys.B(0, 0) = 1.0;
    sys.C(0, 0) = 1.0;
    sys.G(0, 0) = 1.0;
    sys.H(0, 0) = 1.0;
    sys.Ts = 1.0; // discrete system

    KalmanFilter kf{sys, {.Q = 0.1, .R = 0.25}};

    ColVec u = {0.0};
    kf.predict(u);

    ColVec y = {1.2};
    kf.update(y);
    CHECK(kf.last_status() == UpdateStatus::ok);
    CHECK(kf.state()[0] == doctest::Approx(0.978).epsilon(1e-3));
    CHECK(kf.covariance()(0, 0) == doctest::Approx(0.204).epsilon(1e-3));
}

TEST_CASE("KalmanFilter from KalmanResult + fused step()") {
    StateSpace<1, 1, 1, double, 1, 1> sys{};
    sys.A(0, 0) = 0.95;
    sys.B(0, 0) = 1.0;
    sys.C(0, 0) = 1.0;
    sys.G(0, 0) = 1.0;
    sys.H(0, 0) = 1.0;
    sys.Ts = 1.0;

    const auto result = design::kalman(sys, design::KalmanNoise{.Q = 0.1, .R = 0.25});
    REQUIRE(result.success);

    KalmanFilter<ObserverShape{.nx = 1, .nu = 1, .ny = 1}, double> kf{result};
    CHECK(kf.covariance()(0, 0) == doctest::Approx(result.P(0, 0)));
    CHECK(kf.model().A(0, 0) == doctest::Approx(0.95));

    const ColVec y{1.0};
    const ColVec u{0.0};
    const auto&  x = kf.step(y, u);
    CHECK(damp::isfinite(x[0]));
    // After a measurement of 1 from a near-zero seed, estimate moves toward y
    CHECK(x[0] > 0.0);
    CHECK(x[0] < 1.5);
}

TEST_CASE("A KalmanFilter copied with its type deduced is the filter it copies, its scalar and its store") {
    static constexpr auto res = design::kalman(StateSpace{.A = Matrix{{0.9}}, .B = Matrix{{0.1}}, .C = Matrix{{1.0}}, .Ts = 0.1}, design::KalmanNoise{.Q = 1e-3, .R = 1e-2});
    const auto            same = [](const auto& kf) {
        KalmanFilter copy = kf; // it was a float filter whatever kf was
        KalmanFilter braced{kf};
        static_assert(is_same_v<decltype(copy), remove_cvref_t<decltype(kf)>> && is_same_v<decltype(braced), decltype(copy)>);
        CHECK(copy.state() == kf.state());
    };
    same(KalmanFilter{res});
    same(KalmanFilter{res.as<float>()});
}

TEST_CASE("FixedGainObserver runs design::kalman's fixed gain M; set_gains and reset") {
    StateSpace<1, 1, 1, double, 1, 1> sys{};
    sys.A(0, 0) = 0.9;
    sys.B(0, 0) = 1.0;
    sys.C(0, 0) = 1.0;
    sys.G(0, 0) = 1.0;
    sys.H(0, 0) = 1.0;
    sys.Ts = 1.0;

    const auto result = design::kalman(sys, design::KalmanNoise{.Q = 0.1, .R = 0.1});
    REQUIRE(result.success);

    FixedGainObserver sskf{result};
    static_assert(std::is_same_v<decltype(sskf), FixedGainObserver<ObserverShape{.nx = 1, .nu = 1, .ny = 1}, double, detail::HeldObserver<detail::ObserverParts::box | detail::ObserverParts::anchor | detail::ObserverParts::whitener>>>); // a Kalman design's: its NIS
    CHECK(sskf.valid());
    CHECK(sskf.gains()(0, 0) == doctest::Approx(result.M(0, 0)));

    const auto& x = sskf.step(ColVec{2.0}, ColVec{0.0});
    CHECK(x[0] != 0.0);

    CHECK_FALSE(sskf.set_gains(Matrix{{0.0}})); // a Kalman design's S, which its NIS reads, follows its gain: set_gains(res)
    CHECK(sskf.reset(ColVec{0.0}));
    CHECK(sskf.state()[0] == 0.0);
    FixedGainObserver open_loop{result.sys, Matrix{{0.0}}}; // a gain of your own, on the same model: no correction
    open_loop.predict(ColVec{0.0});
    open_loop.update(ColVec{5.0});
    CHECK(open_loop.state()[0] == doctest::Approx(0.0)); // M = 0 → state unchanged by y
}

TEST_CASE("Kalman design R!=0, square C (NY=NX=2)") {
    // Double integrator, dt=0.1: position+velocity state, both measured directly.
    // Reference values generated with scipy.linalg.solve_discrete_are.
    constexpr double                  dt = 0.1;
    StateSpace<2, 1, 2, double, 2, 2> sys{};
    sys.A = {{1.0, dt}, {0.0, 1.0}};
    sys.B = {{0.5 * dt * dt}, {dt}};
    sys.C = Matrix<2, 2, double>::identity();
    sys.G = Matrix<2, 2, double>::identity();
    sys.H = Matrix<2, 2, double>::identity();
    sys.Ts = dt;

    Matrix Q_proc = {{1e-4, 0.0}, {0.0, 1e-2}};
    Matrix R_meas = {{1e-2, 0.0}, {0.0, 5e-2}};

    auto result = design::kalman(sys, design::KalmanNoise{.Q = Q_proc, .R = R_meas});
    REQUIRE(result.success);

    // scipy: solve_discrete_are(A.T, C.T, Q, R)
    CHECK(result.P(0, 0) == doctest::Approx(0.002606406390998).epsilon(1e-8));
    CHECK(result.P(0, 1) == doctest::Approx(0.003583502847688).epsilon(1e-8));
    CHECK(result.P(1, 0) == doctest::Approx(0.003583502847688).epsilon(1e-8));
    CHECK(result.P(1, 1) == doctest::Approx(0.027171128304431).epsilon(1e-8));

    CHECK(result.M(0, 0) == doctest::Approx(0.196141710450478).epsilon(1e-8));
    CHECK(result.M(0, 1) == doctest::Approx(0.037327800344898).epsilon(1e-8));
    CHECK(result.M(1, 0) == doctest::Approx(0.186639001724491).epsilon(1e-8));
    CHECK(result.M(1, 1) == doctest::Approx(0.343422566088615).epsilon(1e-8));

    // compile-time version must agree
    constexpr auto dresult = [&]() {
        StateSpace<2, 1, 2, double, 2, 2> s{};
        s.A = {{1.0, dt}, {0.0, 1.0}};
        s.B = {{0.5 * dt * dt}, {dt}};
        s.C = Matrix<2, 2, double>::identity();
        s.G = Matrix<2, 2, double>::identity();
        s.H = Matrix<2, 2, double>::identity();
        s.Ts = dt;
        Matrix Qp = {{1e-4, 0.0}, {0.0, 1e-2}};
        Matrix Rm = {{1e-2, 0.0}, {0.0, 5e-2}};
        return design::kalman(s, design::KalmanNoise{.Q = Qp, .R = Rm});
    }();
    static_assert(dresult.success);
    CHECK(dresult.P(0, 0) == doctest::Approx(0.002606406390998).epsilon(1e-8));
    CHECK(dresult.M(1, 1) == doctest::Approx(0.343422566088615).epsilon(1e-8));
}

TEST_CASE("Kalman design R!=0, non-square C (NY=1, NX=2)") {
    // Same double integrator, only position is measured (velocity is hidden state).
    // Reference values generated with scipy.linalg.solve_discrete_are.
    constexpr double                  dt = 0.1;
    StateSpace<2, 1, 1, double, 2, 1> sys{};
    sys.A = {{1.0, dt}, {0.0, 1.0}};
    sys.B = {{0.5 * dt * dt}, {dt}};
    sys.C = {{1.0, 0.0}}; // 1x2: observe position only
    sys.G = Matrix<2, 2, double>::identity();
    sys.H = Matrix<1, 1, double>::identity();
    sys.Ts = dt;

    Matrix Q_proc = {{1e-4, 0.0}, {0.0, 1e-2}};
    Matrix R_meas = {{5e-2}};

    auto result = design::kalman(sys, design::KalmanNoise{.Q = Q_proc, .R = R_meas});
    REQUIRE(result.success);

    // scipy: solve_discrete_are(A.T, C.T, Q, R) with C = [[1,0]], R = [[0.05]]
    CHECK(result.P(0, 0) == doctest::Approx(0.017691003582802).epsilon(1e-8));
    CHECK(result.P(0, 1) == doctest::Approx(0.026017494803075).epsilon(1e-8));
    CHECK(result.P(1, 0) == doctest::Approx(0.026017494803075).epsilon(1e-8));
    CHECK(result.P(1, 1) == doctest::Approx(0.077996568142721).epsilon(1e-8));

    // L is 2x1: Kalman gain for position measurement
    CHECK(result.M(0, 0) == doctest::Approx(0.261349406072277).epsilon(1e-8));
    CHECK(result.M(1, 0) == doctest::Approx(0.384356759776049).epsilon(1e-8));

    // compile-time version must agree
    constexpr auto dresult = [&]() {
        StateSpace<2, 1, 1, double, 2, 1> s{};
        s.A = {{1.0, dt}, {0.0, 1.0}};
        s.B = {{0.5 * dt * dt}, {dt}};
        s.C = {{1.0, 0.0}};
        s.G = Matrix<2, 2, double>::identity();
        s.H = Matrix<1, 1, double>::identity();
        s.Ts = dt;
        Matrix Qp = {{1e-4, 0.0}, {0.0, 1e-2}};
        Matrix Rm = {{5e-2}};
        return design::kalman(s, design::KalmanNoise{.Q = Qp, .R = Rm});
    }();
    static_assert(dresult.success);
    CHECK(dresult.P(0, 0) == doctest::Approx(0.017691003582802).epsilon(1e-8));
    CHECK(dresult.M(1, 0) == doctest::Approx(0.384356759776049).epsilon(1e-8));
}

TEST_CASE("Kalman design with R=0 (perfect measurements)") {
    // With R=0 (noiseless measurements) the standard DARE cannot be used (R
    // must be positive definite).  kalman() detects this, and for a square
    // invertible C solves analytically: P_ss = 0, L = C^{-1}.

    StateSpace<2, 1, 2, double, 2, 2> sys{};
    sys.A = {{0.9, 0.1}, {0.0, 0.8}};
    sys.B = {{0.0}, {1.0}};
    sys.C = Matrix<2, 2, double>::identity();
    sys.G = Matrix<2, 2, double>::identity();
    sys.H = Matrix<2, 2, double>::identity();
    sys.Ts = 0.01;

    Matrix       Q_proc = {{0.01, 0.0}, {0.0, 0.01}};
    Matrix<2, 2> R_zero = Matrix<2, 2, double>::zeros();

    // kalman() should now succeed for the R=0 + square-C case
    auto result = design::kalman(sys, design::KalmanNoise{.Q = Q_proc, .R = R_zero});
    CHECK(result.success);

    // P_ss = Q_eff = G*Q*G' = Q_proc (G=I here).
    // Scipy confirms: as R->0, solve_discrete_are(A', C', Q, R) -> Q.
    // Intuition: each predict step injects Q; the L=C^{-1}=I update fully
    // removes it, so the steady-state *prior* covariance equals Q.
    CHECK(result.P(0, 0) == doctest::Approx(Q_proc(0, 0)).epsilon(1e-12));
    CHECK(result.P(1, 1) == doctest::Approx(Q_proc(1, 1)).epsilon(1e-12));
    CHECK(result.P(0, 1) == doctest::Approx(0.0).epsilon(1e-12));
    CHECK(result.P(1, 0) == doctest::Approx(0.0).epsilon(1e-12));

    // L = C^{-1} = I (since C = I here): trust the measurement completely
    CHECK(result.M(0, 0) == doctest::Approx(1.0).epsilon(1e-12));
    CHECK(result.M(1, 1) == doctest::Approx(1.0).epsilon(1e-12));
    CHECK(result.M(0, 1) == doctest::Approx(0.0).epsilon(1e-12));
    CHECK(result.M(1, 0) == doctest::Approx(0.0).epsilon(1e-12));

    // Non-square C with R=0 now works through the QZ solver
    StateSpace<2, 1, 1, double, 2, 1> sys1d{};
    sys1d.A = {{0.9, 0.1}, {0.0, 0.8}};
    sys1d.B = {{0.0}, {1.0}};
    sys1d.C = {{1.0, 0.0}};
    sys1d.G = Matrix<2, 2, double>::identity();
    sys1d.H = Matrix<1, 1, double>::identity();
    sys1d.Ts = 0.01;

    Matrix       Q2 = {{0.01, 0.0}, {0.0, 0.01}};
    Matrix<1, 1> R1_zero = Matrix<1, 1, double>::zeros();
    auto         result1d = design::kalman(sys1d, design::KalmanNoise{.Q = Q2, .R = R1_zero});
    CHECK(result1d.success);
}

TEST_CASE("Kalman design R!=0, non-square C (NY=2, NX=4)") {
    // 4-state integrator chain, 2 measurements observing states 0 and 2.
    // Typical of a 2-axis inertial system where position is measured but not velocity.
    // A = chain-of-integrators with dt=0.1, C picks out states 0 and 2.
    // Reference values generated with scipy.linalg.solve_discrete_are.
    StateSpace<4, 1, 2, double, 4, 2> sys{};

    sys.A = {
        {1.0, 0.1, 0.0, 0.0},
        {0.0, 1.0, 0.1, 0.0},
        {0.0, 0.0, 1.0, 0.1},
        {0.0, 0.0, 0.0, 1.0},
    };

    // Single input on the last state
    sys.B = {
        {0.0},
        {0.0},
        {0.0},
        {1.0},
    };

    // 2x4: observe states 0 and 2
    sys.C = {
        {1.0, 0.0, 0.0, 0.0},
        {0.0, 0.0, 1.0, 0.0},
    };

    sys.G = Matrix<4, 4, double>::identity();
    sys.H = Matrix<2, 2, double>::identity();
    sys.Ts = 0.1;

    Matrix<4, 4> Q_proc = Matrix<4, 4, double>::identity();
    for (size_t i = 0; i < 4; ++i) {
        Q_proc(i, i) = 0.01;
    }

    Matrix<2, 2> R_meas = Matrix<2, 2, double>::identity();
    for (size_t i = 0; i < 2; ++i) {
        R_meas(i, i) = 0.1;
    }

    auto result = design::kalman(sys, design::KalmanNoise{.Q = Q_proc, .R = R_meas});
    REQUIRE(result.success);

    // P is 4x4 symmetric
    CHECK(result.P(0, 0) == doctest::Approx(0.050147732129045).epsilon(1e-8));
    CHECK(result.P(0, 1) == doctest::Approx(0.040639610088462).epsilon(1e-8));
    CHECK(result.P(0, 2) == doctest::Approx(0.001193670164291).epsilon(1e-8));
    CHECK(result.P(0, 3) == doctest::Approx(-0.000207024981456).epsilon(1e-8));
    CHECK(result.P(1, 1) == doctest::Approx(0.146757944186451).epsilon(1e-8));
    CHECK(result.P(1, 2) == doctest::Approx(0.010539815102521).epsilon(1e-8));
    CHECK(result.P(1, 3) == doctest::Approx(0.003949387027125).epsilon(1e-8));
    CHECK(result.P(2, 2) == doctest::Approx(0.049606917603299).epsilon(1e-8));
    CHECK(result.P(2, 3) == doctest::Approx(0.038675628845935).epsilon(1e-8));
    CHECK(result.P(3, 3) == doctest::Approx(0.138213910986039).epsilon(1e-8));

    // L is 4x2: Kalman gain
    CHECK(result.M(0, 0) == doctest::Approx(0.333947026467608).epsilon(1e-8));
    CHECK(result.M(0, 1) == doctest::Approx(0.005314243318957).epsilon(1e-8));
    CHECK(result.M(1, 0) == doctest::Approx(0.270121220006257).epsilon(1e-8));
    CHECK(result.M(1, 1) == doctest::Approx(0.068294833054111).epsilon(1e-8));
    CHECK(result.M(2, 0) == doctest::Approx(0.005314243318957).epsilon(1e-8));
    CHECK(result.M(2, 1) == doctest::Approx(0.331539309439724).epsilon(1e-8));
    CHECK(result.M(3, 0) == doctest::Approx(-0.003434213066953).epsilon(1e-8));
    CHECK(result.M(3, 1) == doctest::Approx(0.258542377473313).epsilon(1e-8));

    // compile-time version must agree
    constexpr auto dresult = []() {
        StateSpace<4, 1, 2, double, 4, 2> s{};
        s.A = {{1.0, 0.1, 0.0, 0.0}, {0.0, 1.0, 0.1, 0.0}, {0.0, 0.0, 1.0, 0.1}, {0.0, 0.0, 0.0, 1.0}};
        s.B = {{0.0}, {0.0}, {0.0}, {1.0}};
        s.C = {{1.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 1.0, 0.0}};
        s.G = Matrix<4, 4, double>::identity();
        s.H = Matrix<2, 2, double>::identity();
        s.Ts = 0.1;
        Matrix<4, 4> Qp = Matrix<4, 4, double>::identity();
        for (size_t i = 0; i < 4; ++i) {
            Qp(i, i) = 0.01;
        }
        Matrix<2, 2> Rm = Matrix<2, 2, double>::identity();
        for (size_t i = 0; i < 2; ++i) {
            Rm(i, i) = 0.1;
        }
        return design::kalman(s, design::KalmanNoise{.Q = Qp, .R = Rm});
    }();

    static_assert(dresult.success);
    CHECK(dresult.P(0, 0) == doctest::Approx(0.050147732129045).epsilon(1e-8));
    CHECK(dresult.M(3, 1) == doctest::Approx(0.258542377473313).epsilon(1e-8));
}

TEST_CASE("Kalman design R=0, non-square C (NY=2, NX=4)") {
    // scipy reference (solve_discrete_are(A.T, C.T, Q, zeros(2,2))):
    StateSpace<4, 1, 2, double, 4, 2> sys{};

    sys.A = {
        {1.0, 0.1, 0.0, 0.0},
        {0.0, 1.0, 0.1, 0.0},
        {0.0, 0.0, 1.0, 0.1},
        {0.0, 0.0, 0.0, 1.0},
    };

    sys.B = {
        {0.0},
        {0.0},
        {0.0},
        {1.0},
    };

    sys.C = {
        {1.0, 0.0, 0.0, 0.0},
        {0.0, 0.0, 1.0, 0.0},
    };

    sys.G = Matrix<4, 4, double>::identity();
    sys.H = Matrix<2, 2, double>::identity();
    sys.Ts = 0.1;

    Matrix<4, 4> Q_proc = Matrix<4, 4, double>::identity();
    for (size_t i = 0; i < 4; ++i) {
        Q_proc(i, i) = 0.01;
    }

    Matrix<2, 2> R_zero = Matrix<2, 2, double>::zeros();

    auto result = design::kalman(sys, design::KalmanNoise{.Q = Q_proc, .R = R_zero});
    REQUIRE(result.success);
    CHECK(result.P(0, 0) == doctest::Approx(1.105124921972504e-02).epsilon(1e-8));
    CHECK(result.P(0, 1) == doctest::Approx(1.051249219725040e-02).epsilon(1e-8));
    CHECK(result.P(0, 2) == doctest::Approx(0.0).epsilon(1e-8));
    CHECK(result.P(0, 3) == doctest::Approx(0.0).epsilon(1e-8));
    CHECK(result.P(1, 1) == doctest::Approx(1.151249219725040e-01).epsilon(1e-8));
    CHECK(result.P(1, 2) == doctest::Approx(0.0).epsilon(1e-8));
    CHECK(result.P(1, 3) == doctest::Approx(0.0).epsilon(1e-8));
    CHECK(result.P(2, 2) == doctest::Approx(1.105124921972504e-02).epsilon(1e-8));
    CHECK(result.P(2, 3) == doctest::Approx(1.051249219725037e-02).epsilon(1e-8));
    CHECK(result.P(3, 3) == doctest::Approx(1.151249219725037e-01).epsilon(1e-8));
    CHECK(result.M(0, 0) == doctest::Approx(1.0).epsilon(1e-8));
    CHECK(result.M(0, 1) == doctest::Approx(0.0).epsilon(1e-8));
    CHECK(result.M(1, 0) == doctest::Approx(9.512492197250400e-01).epsilon(1e-8));
    CHECK(result.M(1, 1) == doctest::Approx(0.0).epsilon(1e-8));
    CHECK(result.M(2, 0) == doctest::Approx(0.0).epsilon(1e-8));
    CHECK(result.M(2, 1) == doctest::Approx(1.0).epsilon(1e-8));
    CHECK(result.M(3, 0) == doctest::Approx(0.0).epsilon(1e-8));
    CHECK(result.M(3, 1) == doctest::Approx(9.512492197250375e-01).epsilon(1e-8));
}

TEST_CASE("Kalman design R=0 (NY=1, NX=4)") {
    StateSpace<4, 1, 1, double, 4, 1> sys{};

    sys.A = {
        {1.0000000000000000e+00, 1.2500000000000003e-04, 0.0, 0.0},
        {0.0, 1.0000000000000000e+00, 0.0, 0.0},
        {1.2044286656514691e-01, 7.6886479655468900e-06, 8.7955713343485309e-01, 0.0},
        {7.5633576541031576e-03, 3.2193761045041167e-07, 1.1287950891104376e-01, 8.7955713343485309e-01},
    };

    sys.B = {
        {7.8125000000000030e-09},
        {1.2500000000000003e-04},
        {3.2375688155733029e-10},
        {1.0189648978629236e-11},
    };

    sys.C = {{0.0, 0.0, 2.0, -1.0}};

    sys.G = Matrix<4, 4, double>::identity();
    sys.H = Matrix<1, 1, double>::identity();
    sys.Ts = 1.25e-4;

    // Qd from Van Loan discretization of continuous-time noise model
    Matrix Qd = {
        {6.5104166666666704e-13, 7.8125000000000046e-09, 3.0287979498172528e-14, 1.0167935310197761e-15},
        {7.8125000000000030e-09, 1.2500000000000003e-04, 3.2375688155733029e-10, 1.0189648978629238e-11},
        {3.0287979498172516e-14, 3.2375688155733013e-10, 2.7948205317517660e-10, 1.7167518071887303e-11},
        {1.0167935310197763e-15, 1.0189648978629233e-11, 1.7167518071887290e-11, 1.4368706442600565e-12},
    };

    Matrix<1, 1> R_zero = Matrix<1, 1, double>::zeros();

    auto result = design::kalman(sys, design::KalmanNoise{.Q = Qd, .R = R_zero});
    REQUIRE(result.success);

    // Kalman gain (4x1): scipy reference
    CHECK(result.M(0, 0) == doctest::Approx(5.860848699642386e-01).epsilon(1e-4));
    CHECK(result.M(1, 0) == doctest::Approx(3.213133860108700e+02).epsilon(1e-4));
    CHECK(result.M(2, 0) == doctest::Approx(5.158533783244187e-01).epsilon(1e-4));
    CHECK(result.M(3, 0) == doctest::Approx(3.170675664883725e-02).epsilon(1e-4));

    // Covariance P (spot checks on diagonal and key off-diagonals)
    CHECK(result.P(0, 0) == doctest::Approx(3.1493750780952886e-09).epsilon(1e-4));
    CHECK(result.P(1, 1) == doctest::Approx(1.8865288001709108e-03).epsilon(1e-4));
    CHECK(result.P(2, 2) == doctest::Approx(3.2303061178439298e-10).epsilon(1e-4));
    CHECK(result.P(3, 3) == doctest::Approx(4.6007682900265547e-12).epsilon(1e-4));
    CHECK(result.P(0, 1) == doctest::Approx(1.7788444152705028e-06).epsilon(1e-4));
}

TEST_CASE("Kalman set_state clamps the estimate to a physical bound") {
    // 1D filter; the state represents a physically non-negative quantity (e.g.
    // a concentration / SoC). A measurement pulls the estimate negative; the
    // caller clamps it back to 0 via set_state, and the next predict/update
    // proceeds from the constrained value rather than the non-physical one;
    // reset re-initializes the estimate and re-inflates its covariance.
    StateSpace<1, 1, 1, double, 1, 1> sys{};
    sys.A(0, 0) = 1.0;
    sys.C(0, 0) = 1.0;
    sys.G(0, 0) = 1.0;
    sys.H(0, 0) = 1.0;
    sys.Ts = 1.0;

    KalmanFilter kf{sys, {.Q = 0.1, .R = 0.25}};

    kf.predict({});
    kf.update(ColVec{-5.0}); // measurement drives estimate negative
    REQUIRE(kf.last_status() == UpdateStatus::ok);
    REQUIRE(kf.state()[0] < 0.0);

    if (kf.state()[0] < 0.0) {
        CHECK(kf.set_state(ColVec{0.0})); // clamp to physical floor
    }
    CHECK(kf.state()[0] == doctest::Approx(0.0));

    CHECK(kf.reset(ColVec{0.7}, Matrix{{2.0}}));
    CHECK(kf.state()[0] == doctest::Approx(0.7));
    CHECK(kf.covariance()(0, 0) == doctest::Approx(2.0));
}

TEST_CASE("design::kalman rejects continuous plant (Ts=0)") {
    StateSpace<1, 1, 1, double, 1, 1> sys{};
    sys.A(0, 0) = 0.0;
    sys.B(0, 0) = 1.0;
    sys.C(0, 0) = 1.0;
    sys.G(0, 0) = 1.0;
    sys.H(0, 0) = 1.0;
    sys.Ts = 0.0; // continuous
    auto result = design::kalman(sys, design::KalmanNoise{.Q = 0.1, .R = 0.1});
    CHECK_FALSE(result.success);
}

TEST_CASE("Kalman Joseph update keeps P symmetric; singular S fails closed") {
    StateSpace<2, 1, 1, double, 2, 1> sys{};
    sys.A = {{1.0, 0.1}, {0.0, 1.0}};
    sys.B = {{0.005}, {0.1}};
    sys.C = {{1.0, 0.0}};
    sys.G = Matrix<2, 2, double>::identity();
    sys.H = Matrix<1, 1, double>::identity();
    sys.Ts = 0.1;

    KalmanFilter kf{sys, {.Q = Matrix<2, 2, double>::identity() * 0.01, .R = 0.1}};

    kf.predict(ColVec{0.0});
    kf.update(ColVec{1.0});
    REQUIRE(kf.last_status() == UpdateStatus::ok);
    const auto& P = kf.covariance();
    CHECK(P(0, 1) == doctest::Approx(P(1, 0)).epsilon(1e-14));
    CHECK(P(0, 0) > 0.0);
    CHECK(P(1, 1) > 0.0);

    // Zero R and zero prior on the measured channel → S singular → update rejects.
    KalmanFilter kf_sing{sys, {.Q = Matrix<2, 2, double>::zeros(), .R = 0.0}, design::InitialCovariance{.P0 = Matrix<2, 2, double>::zeros()}};
    kf_sing.predict(ColVec{0.0});
    CHECK(kf_sing.last_status() == UpdateStatus::ok); // no update yet
    kf_sing.update(ColVec{1.0});
    CHECK(kf_sing.last_status() == UpdateStatus::refused);
    kf_sing.reset();                                           // the status back to ok: step's update must write its own
    static_cast<void>(kf_sing.step(ColVec{1.0}, ColVec{0.0})); // step returns the estimate: the status keeps the outcome
    CHECK(kf_sing.last_status() == UpdateStatus::refused);
    kf.update(ColVec{0.5});
    CHECK(kf.last_status() == UpdateStatus::ok);
    kf_sing.reset();
    CHECK(kf_sing.last_status() == UpdateStatus::ok);
}

TEST_CASE_TEMPLATE("KalmanFilter::innovation(): the model's own reading's, kept across a refusal and a reading of another C", T, float, double) {
    StateSpace<2, 1, 1, T, 2, 1> sys{};
    sys.A = Matrix<2, 2, T>::identity();
    sys.B = Matrix<2, 1, T>{{T{0}}, {T{1}}};
    sys.C = Matrix<1, 2, T>{{T{1}, T{0}}};
    sys.G = Matrix<2, 2, T>::identity();
    sys.H = Matrix<1, 1, T>::identity();
    sys.Ts = T{1};
    KalmanFilter kf{sys, {.Q = Matrix<2, 2, T>::identity() * static_cast<T>(1e-3), .R = T{1}}};
    CHECK(kf.innovation()[0] == T{0}); // 0 before the first update

    // The model's own reading: y − C x̂ at the prediction.
    kf.predict(ColVec<1, T>{static_cast<T>(0.5)});
    const T predicted = kf.state()[0];
    kf.update(ColVec<1, T>{static_cast<T>(2.0)});
    REQUIRE(kf.last_status() == UpdateStatus::ok);
    const T kept = kf.innovation()[0];
    CHECK(kept == doctest::Approx(static_cast<double>(T{2} - predicted)));

    // A reading of another C, here of the same size, is not the model's own: the innovation stays.
    kf.update(ColVec<1, T>{T{3}}, Matrix<1, 2, T>{{T{0}, T{1}}}, Matrix<1, 1, T>{T{1}});
    REQUIRE(kf.last_status() == UpdateStatus::ok);
    CHECK(kf.innovation()[0] == kept);

    // A refused reading leaves it; reset(x0, P0) clears it.
    kf.update(ColVec<1, T>{runtime_nan<T>()});
    CHECK(kf.last_status() == UpdateStatus::refused);
    CHECK(kf.innovation()[0] == kept);
    CHECK(kf.reset(ColVec<2, T>{}, Matrix<2, 2, T>::identity()));
    CHECK(kf.innovation()[0] == T{0});
}

TEST_CASE("KalmanFilter fuses a second sensor of another size: update(y, C, R) and update(y, C, D, R)") {
    // A = I, B = [0; 1], the model's own reading y = x₀ (C = [1 0], H = 1, R = 1), Q = 0,
    // x̂₀ = 0, P₀ = I. Every P stays diagonal, so each gain is P_ii / (P_ii + r) per channel.
    StateSpace<2, 1, 1, double, 2, 1> sys{};
    sys.A = Matrix<2, 2, double>::identity();
    sys.B = {{0.0}, {1.0}};
    sys.C = {{1.0, 0.0}};
    sys.G = Matrix<2, 2, double>::identity();
    sys.H = Matrix<1, 1, double>::identity();
    sys.Ts = 1.0;

    KalmanFilter kf{sys, {.Q = Matrix<2, 2, double>::zeros(), .R = 1.0}};
    static_assert(std::is_same_v<decltype(kf), KalmanFilter<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, double>>);
    kf.predict(ColVec{0.0});

    // A 2-axis reading of the full state, y = I x + v, R = diag(1, 3): S = diag(2, 4),
    // K = diag(1/2, 1/4), x̂ = K (2, 4) = (1, 1), P = (I − K)² + K² R = diag(1/2, 3/4).
    kf.update(ColVec{2.0, 4.0}, Matrix<2, 2, double>::identity(), Matrix<2, 2, double>::diagonal({1.0, 3.0}));
    REQUIRE(kf.last_status() == UpdateStatus::ok);
    CHECK(kf.state()[0] == doctest::Approx(1.0).epsilon(1e-14));
    CHECK(kf.state()[1] == doctest::Approx(1.0).epsilon(1e-14));
    CHECK(kf.covariance()(0, 0) == doctest::Approx(0.5).epsilon(1e-14));
    CHECK(kf.covariance()(1, 1) == doctest::Approx(0.75).epsilon(1e-14));
    CHECK(kf.covariance()(0, 1) == doctest::Approx(0.0));

    // The model's own reading y = 1.5: S = 1/2 + 1, K = (1/3, 0), x̂₀ = 1 + (1.5 − 1)/3 = 7/6, P₀₀ = 1/3.
    kf.update(ColVec{1.5});
    REQUIRE(kf.last_status() == UpdateStatus::ok);
    CHECK(kf.state()[0] == doctest::Approx(7.0 / 6.0).epsilon(1e-14));
    CHECK(kf.state()[1] == doctest::Approx(1.0).epsilon(1e-14));
    CHECK(kf.covariance()(0, 0) == doctest::Approx(1.0 / 3.0).epsilon(1e-14));

    // predict(u = 2) moves x̂₁ to 3 and leaves P. A scalar reading of x₁ with feedthrough on the
    // held input, y = x₁ + 0.5 u, R = 3/4: ŷ = 3 + 1 = 4, y = 4.5, S = 3/4 + 3/4, K = (0, 1/2),
    // x̂₁ = 3 + 0.5·0.5 = 3.25, P₁₁ = 3/4 − (3/4)·(1/2) = 3/8.
    kf.predict(ColVec{2.0});
    kf.update(ColVec{4.5}, Matrix{{0.0, 1.0}}, Matrix<1, 1, double>{0.5}, 0.75);
    REQUIRE(kf.last_status() == UpdateStatus::ok);
    CHECK(kf.state()[0] == doctest::Approx(7.0 / 6.0).epsilon(1e-14));
    CHECK(kf.state()[1] == doctest::Approx(3.25).epsilon(1e-14));
    CHECK(kf.covariance()(0, 0) == doctest::Approx(1.0 / 3.0).epsilon(1e-14));
    CHECK(kf.covariance()(1, 1) == doctest::Approx(0.375).epsilon(1e-14));

    // A reading whose S = P + R is not positive definite is refused; the estimate and P stay.
    kf.update(ColVec{0.0, 0.0}, Matrix<2, 2, double>::identity(), Matrix<2, 2, double>::identity() * -1.0);
    CHECK(kf.last_status() == UpdateStatus::refused);
    CHECK(kf.state()[1] == doctest::Approx(3.25).epsilon(1e-14));
    CHECK(kf.covariance()(1, 1) == doctest::Approx(0.375).epsilon(1e-14));
}

TEST_CASE("design::kalman R≈0 square C uses LU solve path (L = C^{-1})") {
    StateSpace<2, 1, 2, double, 2, 2> sys{};
    sys.A = {{0.9, 0.1}, {0.0, 0.8}};
    sys.B = {{0.0}, {1.0}};
    sys.C = Matrix<2, 2, double>::identity();
    sys.G = Matrix<2, 2, double>::identity();
    sys.H = Matrix<2, 2, double>::identity();
    sys.Ts = 0.01;
    // Near-zero R → analytical L = C^{-1} = I
    const auto result = design::kalman(sys, design::KalmanNoise{.Q = Matrix<2, 2, double>::identity() * 0.01, .R = Matrix<2, 2, double>::zeros()});
    REQUIRE(result.success);
    CHECK(result.M(0, 0) == doctest::Approx(1.0).epsilon(1e-9));
    CHECK(result.M(1, 1) == doctest::Approx(1.0).epsilon(1e-9));
    CHECK(result.P(0, 1) == doctest::Approx(result.P(1, 0)).epsilon(1e-14));
}

TEST_CASE("design::kalman matches scipy/control golden data") {
    constexpr Matrix A{{0.9, 0.1}, {0.0, 0.8}};
    constexpr Matrix B{{0.1}, {0.2}};
    constexpr Matrix C{{1.0, 0.0}};
    constexpr Matrix Q{{0.1, 0.0}, {0.0, 0.1}};
    constexpr Matrix R{{0.5}};

    constexpr auto result = design::kalman(
        StateSpace<2, 1, 1, double, 2, 1>{
            A, B, C, Matrix<1, 1>::zeros(), Matrix<2, 2>::identity(), Matrix<1, 1>::identity(), 1.0
        },
        design::KalmanNoise{.Q = Q, .R = R}
    );
    static_assert(result.success);
    CHECK(doctest::Approx(result.M(0, 0)).epsilon(1e-3) == 0.323);
    CHECK(doctest::Approx(result.M(1, 0)).epsilon(1e-3) == 0.057);
    CHECK(result.P(0, 0) > 0.0);
    CHECK(result.P(1, 1) > 0.0);
}

TEST_CASE("KalmanResult carries MATLAB's two gains: the innovation gain M and the predictor gain L = A M") {
    //! The plain filter: M = P Cᵀ (C P Cᵀ + H R Hᵀ)⁻¹, L = A M (MATLAB®'s Mx and L)
    StateSpace<2, 1, 1, double, 2, 1> sys{};
    sys.A = {{0.9, 0.1}, {0.0, 0.8}};
    sys.B = {{0.1}, {0.2}};
    sys.C = {{1.0, 0.0}};
    sys.Ts = 1.0;
    constexpr Matrix Q{{0.1, 0.0}, {0.0, 0.1}};
    constexpr Matrix R{{0.5}};
    const auto       res = design::kalman(sys, design::KalmanNoise{.Q = Q, .R = R});
    REQUIRE(res.success);
    const Matrix<1, 1> S = (sys.C * res.P * sys.C.t()) + R;
    CHECK((res.M * S - (res.P * sys.C.t())).norm() < 1e-14);
    //! L is formed as A·M. This product, evaluated again here, may round differently under FMA
    //! contraction: two evaluations of an n-term product differ by at most n·ε·‖A‖‖M‖.
    CHECK((res.L - (sys.A * res.M)).norm() <= 2.0 * damp::eps<double>() * sys.A.norm() * res.M.norm());

    //! The predictor's error A − L C and the current form's (I − M C) A share their poles.
    const auto   pred = mat::eigenvalues<2, double>(sys.A - (res.L * sys.C)).values;
    const auto   curr = mat::eigenvalues<2, double>((Matrix<2, 2>::identity() - (res.M * sys.C)) * sys.A).values;
    const double p0 = damp::min(pred[0].real(), pred[1].real());
    const double c0 = damp::min(curr[0].real(), curr[1].real());
    CHECK(p0 == doctest::Approx(c0).epsilon(1e-12));

    //! A design on [x; d]: both gains on the augmented model
    const auto aug = design::kalman(sys, design::KalmanNoise{.Q = Q, .R = R}, design::InputDisturbance{.walk = 1e-3});
    REQUIRE(aug.success);
    CHECK((aug.L - (aug.sys.A * aug.M)).norm() <= 3.0 * damp::eps<double>() * aug.sys.A.norm() * aug.M.norm());

    //! as<U>() carries both
    const auto res_f = res.as<float>();
    CHECK(res_f.L(0, 0) == doctest::Approx(static_cast<float>(res.L(0, 0))));
    CHECK(res_f.M(1, 0) == doctest::Approx(static_cast<float>(res.M(1, 0))));
}

TEST_CASE("KalmanResult::as<U>() conversion") {
    constexpr auto kalman_d = design::kalman(
        StateSpace<1, 1, 1, double, 1, 1>{
            Matrix{{1.0}},
            Matrix{{1.0}},
            Matrix{{1.0}},
            Matrix<1, 1>::zeros(),
            Matrix<1, 1>::identity(),
            Matrix<1, 1>::identity(),
            1.0
        },
        design::KalmanNoise{.Q = 0.1, .R = 0.5}
    );
    constexpr auto kalman_f = kalman_d.as<float>();
    static_assert(kalman_f.success);
    CHECK(kalman_f.success);
    CHECK(kalman_f.M(0, 0) != 0.0f);
}

TEST_CASE("design::kalman status: undetectable, continuous, ok") {
    //! The mode at 1.5 is unstable and the sensor does not see it: (A, C) is not detectable.
    StateSpace<2, 1, 1, double, 2, 1> sys{};
    sys.A = Matrix{{1.5, 0.0}, {0.0, 0.5}};
    sys.B = Matrix{{0.0}, {1.0}};
    sys.C = Matrix{{0.0, 1.0}};
    sys.G = Matrix<2, 2>::identity();
    sys.H = Matrix{{1.0}};
    sys.Ts = 0.1;
    const Matrix<2, 2> Q = Matrix<2, 2>::identity();
    const Matrix       R{{1.0}};

    const auto undetectable = design::kalman(sys, design::KalmanNoise{.Q = Q, .R = R});
    CHECK_FALSE(undetectable.success);
    CHECK(undetectable.status == design::DesignStatus::not_detectable);

    //! No continuous-time Kalman design: a continuous plant is refused, not solved as if discrete.
    auto continuous = sys;
    continuous.Ts = 0.0;
    continuous.C = Matrix{{1.0, 1.0}};
    const auto refused = design::kalman(continuous, design::KalmanNoise{.Q = Q, .R = R});
    CHECK_FALSE(refused.success);
    CHECK(refused.status == design::DesignStatus::invalid_sample_time);

    auto detectable = sys;
    detectable.C = Matrix{{1.0, 1.0}};
    const auto ok = design::kalman(detectable, design::KalmanNoise{.Q = Q, .R = R});
    CHECK(ok.success);
    CHECK(ok.status == design::DesignStatus::ok);
    CHECK(ok.as<float>().status == design::DesignStatus::ok);

    //! A non-finite model entry is refused, also one the filter DARE never reads (B, D): the
    //! predictor x̂ = A x̂ + B u would run on it.
    // A run-time NaN, as a model computed on the board would carry: a literal one is a value -ffinite-math-only
    // assumes away, and once the design inlines into this test GCC drops it before the check.
    const double nan = runtime_nan();
    for (int entry = 0; entry < 3; ++entry) {
        auto bad = detectable;
        if (entry == 0) {
            bad.B(1, 0) = nan;
        } else if (entry == 1) {
            bad.C(0, 0) = nan;
        } else {
            bad.D(0, 0) = nan;
        }
        const auto plain = design::kalman(bad, design::KalmanNoise{.Q = Q, .R = R});
        CHECK_FALSE(plain.success);
        CHECK(plain.status == design::DesignStatus::non_finite_model);
        const auto with_disturbance = design::kalman(bad, design::KalmanNoise{.Q = Q, .R = R}, design::InputDisturbance{.walk = 1e-3});
        CHECK(with_disturbance.status == design::DesignStatus::non_finite_model);
    }
}

TEST_CASE("design::kalman refuses process noise that leaves a unit-circle mode unexcited") {
    //! A constant bias (z = 1) with no noise on it: no filter makes its error decay.
    StateSpace<2, 1, 1, double, 1, 1> sys{};
    sys.A = Matrix{{0.9, 0.0}, {0.0, 1.0}};
    sys.B = Matrix{{1.0}, {0.0}};
    sys.C = Matrix{{1.0, 1.0}};
    sys.G = Matrix{{1.0}, {0.0}};
    sys.H = Matrix{{1.0}};
    sys.Ts = 0.1;
    const auto bias = design::kalman(sys, design::KalmanNoise{.Q = 1.0, .R = 1.0});
    CHECK_FALSE(bias.success);
    CHECK(bias.status == design::DesignStatus::bad_weights);

    //! The same for a disturbance state with no walk; any positive walk designs.
    StateSpace<1, 1, 1, double, 1, 1> plant{};
    plant.A = Matrix{{0.9}};
    plant.B = Matrix{{1.0}};
    plant.C = Matrix{{1.0}};
    plant.G = Matrix{{1.0}};
    plant.H = Matrix{{1.0}};
    plant.Ts = 0.1;
    const auto no_walk = design::kalman(plant, design::KalmanNoise{.Q = 1.0, .R = 1.0}, design::InputDisturbance{.walk = 0.0});
    CHECK(no_walk.status == design::DesignStatus::bad_weights);
    CHECK(design::kalman(plant, design::KalmanNoise{.Q = 1.0, .R = 1.0}, design::InputDisturbance{.walk = 1e-12}).success);
}

namespace {
// Continuous damped oscillator, position sensor, process noise on the velocity.
constexpr StateSpace<2, 1, 1, double, 1, 1> make_continuous_oscillator() {
    return StateSpace{
        .A = Matrix{{0.0, 1.0}, {-2.0, -0.5}},
        .B = Matrix{{0.0}, {1.0}},
        .C = Matrix{{1.0, 0.0}},
        .G = Matrix{{0.0}, {1.0}},
        .H = Matrix{{1.0}},
    };
}
} // namespace

TEST_CASE("the noise a continuous plant's design adds per step: Van Loan against SciPy, the double integrator, and Ts → 0") {
    constexpr auto sys = make_continuous_oscillator();
    constexpr auto Qd = design::detail::noise_per_step(sys.A, sys.G, Matrix{{0.3}}, 0.1).value();
    static_assert(Qd(0, 1) == Qd(1, 0)); // symmetrized

    //! scipy.linalg.expm on [−A GQGᵀ; 0 Aᵀ]·Ts
    CHECK(Qd(0, 0) == doctest::Approx(9.5952957935106529e-05).epsilon(1e-12));
    CHECK(Qd(0, 1) == doctest::Approx(1.4176528742916635e-03).epsilon(1e-12));
    CHECK(Qd(1, 1) == doctest::Approx(2.8361612946555551e-02).epsilon(1e-12));

    //! Double integrator: Qd = q·[Ts³/3 Ts²/2; Ts²/2 Ts] exactly.
    const Matrix A_di{{0.0, 1.0}, {0.0, 0.0}};
    const Matrix G_di{{0.0}, {1.0}};
    const double Ts = 0.05;
    const double q = 4.0;
    const auto   Qd_di = design::detail::noise_per_step(A_di, G_di, Matrix<1, 1>{{q}}, Ts).value();
    CHECK(Qd_di(0, 0) == doctest::Approx(q * Ts * Ts * Ts / 3.0).epsilon(1e-12));
    CHECK(Qd_di(0, 1) == doctest::Approx(q * Ts * Ts / 2.0).epsilon(1e-12));
    CHECK(Qd_di(1, 1) == doctest::Approx(q * Ts).epsilon(1e-12));

    //! Short period: Qd → G Qc Gᵀ Ts, the error first order in Ts.
    const double Ts_small = 1e-5;
    const auto   Qd_small = design::detail::noise_per_step(sys.A, sys.G, Matrix{{0.3}}, Ts_small).value();
    CHECK(Qd_small(1, 1) == doctest::Approx(0.3 * Ts_small).epsilon(1e-4));
    CHECK(damp::abs(Qd_small(0, 0)) < 1e-4 * 0.3 * Ts_small);

    //! Float: the same construction at single precision.
    constexpr auto Qd_f = design::detail::noise_per_step(sys.A.as<float>(), sys.G.as<float>(), Matrix{{0.3f}}, 0.1f).value();
    CHECK(Qd_f(1, 1) == doctest::Approx(2.8361612946555551e-02).epsilon(1e-5));
}

TEST_CASE_TEMPLATE("the noise per step keeps a fast stable mode", T, float, double) {
    //! A = [[−1, 1], [0, −40]], G = Qc = I, Ts = 1. One exponential of the Van Loan block holds
    //! e^{40} and its product cancels: Qd₀₁ came out −0.0057 in double and −1048576 in float.
    //! Reference: SciPy quad_vec of ∫₀^Ts e^{At} e^{Aᵀt} dt.
    const Matrix<2, 2, T> A{{T{-1}, T{1}}, {T{0}, T{-40}}};
    const auto            Qd = design::detail::noise_per_step(A, Matrix<2, 2, T>::identity(), Matrix<2, 2, T>::identity(), T{1});
    REQUIRE(Qd.has_value());
    const double tol = std::is_same_v<T, float> ? 1e-4 : 1e-10;
    CHECK(static_cast<double>((*Qd)(0, 0)) == doctest::Approx(0.432592747514223).epsilon(tol));
    CHECK(static_cast<double>((*Qd)(0, 1)) == doctest::Approx(0.000304878048780494).epsilon(tol));
    CHECK(static_cast<double>((*Qd)(1, 1)) == doctest::Approx(0.0125).epsilon(tol));
}

namespace {
/** @brief Whether @p got is @p want rounded to float: each entry within 2 ulps of the two states' standard deviations. */
template<size_t N>
bool is_rounded(const Matrix<N, N, float>& got, const Matrix<N, N>& want) {
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = 0; j < N; ++j) {
            const double size = std::sqrt(want(i, i) * want(j, j));
            if (!damp::isfinite(got(i, j)) || !(std::abs(static_cast<double>(got(i, j)) - want(i, j)) <= 2.0 * static_cast<double>(damp::eps<float>()) * size)) {
                return false;
            }
        }
    }
    return true;
}

/**
 * @brief Random plants whose fastest mode is 50 to 50,000 times 1/Ts and the others slow, their states mixed, with
 *        one noise that drives all of them: the noise per step in float is a covariance, and the one in double
 *        rounded, without a delay and with a late reading
 */
template<size_t N>
void check_fast_plants(int count) {
    std::mt19937 gen(778);
    const auto   uniform = [&gen] { return static_cast<double>(gen() % 100000U) / 100000.0; };
    int          covariances = 0;
    int          rounded = 0;
    int          late = 0;
    for (int k = 0; k < count; ++k) {
        const double Ts = 0.01;
        Matrix<N, N> modes{};
        Matrix<N, 1> G{};
        const Matrix V = test::diagonally_heavy<N>(gen);
        const auto   Vi = mat::solve(V, Matrix<N, N>::identity());
        REQUIRE(Vi.has_value());
        for (size_t i = 0; i < N; ++i) {
            modes(i, i) = -((i == 0) ? std::pow(10.0, 1.7 + (3.0 * uniform())) : std::pow(10.0, -2.0 + (2.0 * uniform()))) / Ts;
            G(i, 0) = (2.0 * uniform()) - 1.0;
        }
        const auto A = damp::as<float>(Matrix<N, N>(V * modes * *Vi));
        const auto Gf = damp::as<float>(G);
        const auto Q = Matrix<1, 1, float>{{1.0F}};

        const auto Qd = design::detail::noise_per_step(A, Gf, Q, static_cast<float>(Ts));
        const auto want = design::detail::noise_per_step(damp::as<double>(A), damp::as<double>(Gf), Matrix{{1.0}}, static_cast<double>(static_cast<float>(Ts)));
        REQUIRE(Qd.has_value());
        REQUIRE(want.has_value());
        covariances += damp::detail::factorable_covariance(*Qd) ? 1 : 0;
        rounded += is_rounded(*Qd, *want) ? 1 : 0;

        Matrix<1, N, float> C{};
        C(0, N - 1) = 1.0F;
        const StateSpace<N, 1, 1, float, 1, 1> plant{.A = A, .B = Gf, .C = C, .G = Gf, .H = Matrix<1, 1, float>{{1.0F}}};
        const auto                             res = design::kalman(plant, static_cast<float>(Ts), design::KalmanNoise<1, 1, float>{.Q = Q, .R = Q}, design::OutputDelay<1, float>{0.004F});
        late += damp::detail::factorable_covariance(res.Q) ? 1 : 0; // the noise per step, which the result holds
    }
    CHECK(covariances == count);
    CHECK(rounded == count);
    CHECK(late == count);
}
} // namespace

TEST_CASE("the noise per step of a plant fast against its period is a covariance in float (#778)") {
    check_fast_plants<2>(200);
    check_fast_plants<3>(200);
    check_fast_plants<4>(200);
}

TEST_CASE("a Kalman design in float on a motor whose current settles within the period (#778)") {
    //! The speed and the current, R/L = 20,000 and 28,000 1/s, under one disturbance that moves both, on a slow
    //! loop. The design refused each: its noise per step was no covariance.
    const auto check = [](const Matrix<2, 2>& A, const Matrix<2, 1>& G, double Ts) {
        const StateSpace plant{.A = A, .B = Matrix{{0.0}, {1000.0}}, .C = Matrix{{1.0, 0.0}}, .G = G, .H = Matrix{{1.0}}};
        const auto       want = design::kalman(plant, Ts, design::KalmanNoise{.Q = 1.0, .R = 0.01});
        const auto       res = design::kalman(plant.as<float>(), static_cast<float>(Ts), design::KalmanNoise{.Q = 1.0F, .R = 0.01F});
        REQUIRE(want.success);
        REQUIRE(res.status == design::DesignStatus::ok);
        CHECK(KalmanFilter{res}.valid());
        CHECK(res.M(0, 0) == doctest::Approx(want.M(0, 0)).epsilon(1e-4));
        CHECK(res.M(1, 0) == doctest::Approx(want.M(1, 0)).epsilon(1e-4));
    };
    check(Matrix{{-0.1, 100.0}, {-70.0, -20000.0}}, Matrix{{2.0}, {-400.0}}, 0.2);
    check(Matrix{{-2.0, 280.0}, {-100.0, -28000.0}}, Matrix{{-7.0}, {700.0}}, 0.7);
}

TEST_CASE("a Kalman design in float on two late readings of states in units far apart (#778)") {
    //! Two lags that one noise drives, the second in a unit 100 times smaller. The first sensor reads their
    //! difference, which the noise moves only as the lags part, or not at all, and the terms of its variance
    //! cancelled to no digit: the design refused the plant.
    const auto check = [](const Matrix<2, 2>& A, const Matrix<2, 2>& C, const ColVec<2, float>& late, double rounding) {
        const StateSpace plant{.A = A, .B = Matrix{{1.0}, {0.0}}, .C = C, .G = Matrix{{2.0}, {200.0}}, .H = Matrix<2, 2>::identity()};
        const auto       want = design::kalman(plant, 0.01, design::KalmanNoise{.Q = Matrix{{1.0}}, .R = Matrix{{0.01, 0.0}, {0.0, 0.01}}}, design::OutputDelay{damp::as<double>(late)});
        const auto       res = design::kalman(plant.as<float>(), 0.01F, design::KalmanNoise{.Q = Matrix{{1.0F}}, .R = Matrix{{0.01F, 0.0F}, {0.0F, 0.01F}}}, design::OutputDelay{late});
        REQUIRE(want.success);
        REQUIRE(res.status == design::DesignStatus::ok);
        CHECK(KalmanFilter{res}.valid());
        const auto terms = [&](size_t i) { // the deviation of a state, or of the two terms of a reading
            return i < 2 ? damp::sqrt(want.Q(i, i)) : (damp::abs(C(i - 2, 0)) * damp::sqrt(want.Q(0, 0))) + (damp::abs(C(i - 2, 1)) * damp::sqrt(want.Q(1, 1)));
        };
        for (size_t i = 0; i < 4; ++i) { // the noise per step, over its standard deviations
            for (size_t j = 0; j < 4; ++j) {
                CHECK(damp::abs(static_cast<double>(res.Q(i, j)) - want.Q(i, j)) <= (1e-4 * damp::sqrt(want.Q(i, i) * want.Q(j, j))) + (rounding * terms(i) * terms(j)));
            }
        }
    };
    check(Matrix{{-2.0, 0.0}, {100.0, -2.0}}, Matrix{{0.1, -0.001}, {1.0, 0.001}}, ColVec{0.004F, 0.004F}, 0.0);
    check(Matrix{{-1.0, 0.0}, {0.0, -1.0}}, Matrix{{1.0, -0.01}, {1.0, 0.01}}, ColVec{0.002F, 0.007F}, static_cast<double>(damp::eps<float>())); // no noise in the first reading: 0, to the rounding of its terms
}

TEST_CASE_TEMPLATE("reading_variance: a reading's variance from its noise density and its filter's noise bandwidth", T, float, double) {
    //! σ² = ASD²·B, in the scalar given, at compile time.
    static_assert(damp::is_same_v<decltype(reading_variance(T{0.5}, T{8})), T>);
    static_assert(reading_variance(T{0.5}, T{8}) == T{2});

    //! A first-order filter at f_c passes the noise of (π/2)·f_c: the −3 dB cutoff in its place
    //! understates the variance by π/2.
    constexpr T asd = static_cast<T>(2e-3); // units/√Hz
    constexpr T fc = T{50};
    constexpr T enbw = damp::numbers::pi_v<T> / T{2} * fc;
    CHECK(reading_variance(asd, enbw) / reading_variance(asd, fc) == doctest::Approx(1.5707963267948966).epsilon(1e-6));

    //! An average over T_avg: B = 1/(2 T_avg), MATLAB's R/Ts with R the two-sided density ASD²/2.
    constexpr T t_avg = static_cast<T>(0.01);
    CHECK(reading_variance(asd, T{1} / (T{2} * t_avg)) == doctest::Approx(asd * asd / T{2} / t_avg).epsilon(1e-6));

    //! Two readings on R's diagonal, which a filter design takes as it is.
    constexpr StateSpace<2, 1, 2, T> plant{.A = {{T{1}, static_cast<T>(0.01)}, {T{0}, T{1}}}, .B = {{T{0}}, {static_cast<T>(0.01)}}, .C = {{T{1}, T{0}}, {T{0}, T{1}}}, .Ts = static_cast<T>(0.01)};
    constexpr auto                   noise = design::KalmanNoise{.Q = diag(static_cast<T>(1e-6), static_cast<T>(1e-4)), .R = diag(reading_variance(asd, enbw), reading_variance(static_cast<T>(1e-4), static_cast<T>(1.11) * fc))};
    static_assert(damp::is_same_v<decltype(noise), const design::KalmanNoise<2, 2, T>>);
    const auto res = design::kalman(plant, noise);
    REQUIRE(res.success);
    CHECK(res.R(0, 0) == reading_variance(asd, enbw));
    CHECK(res.R(1, 1) == reading_variance(static_cast<T>(1e-4), static_cast<T>(1.11) * fc));
    CHECK(res.R(0, 1) == T{0});
}

TEST_CASE("kalman(sys, Ts, noise): a continuous plant and a noise density, against SciPy") {
    constexpr auto   sys = make_continuous_oscillator();
    constexpr Matrix Qc{{0.3}}; // process-noise density
    constexpr Matrix Rd{{0.2}}; // variance of each reading
    constexpr double Ts = 0.1;

    constexpr auto res = design::kalman(sys, Ts, design::KalmanNoise{.Q = Qc, .R = Rd});
    static_assert(res.success && res.status == design::DesignStatus::ok);
    static_assert(res.sys.Ts == Ts);

    //! The model it deploys: ZOH plant, G = I with Q = Qd, and the measurement variance as given.
    CHECK(res.sys.A(0, 0) == doctest::Approx(0.990180930582829).epsilon(1e-12));
    CHECK(res.sys.A(1, 0) == doctest::Approx(-0.19443270467639365).epsilon(1e-12));
    CHECK(res.sys.B(1, 0) == doctest::Approx(0.09721635233819682).epsilon(1e-12));
    CHECK(res.sys.G == Matrix<2, 2>::identity());
    CHECK(res.Q(0, 1) == doctest::Approx(1.4176528742916635e-03).epsilon(1e-12));
    CHECK(res.R(0, 0) == doctest::Approx(0.2).epsilon(1e-14));

    //! scipy.linalg.solve_discrete_are on the discretized problem
    CHECK(res.M(0, 0) == doctest::Approx(0.15876599438771183).epsilon(1e-9));
    CHECK(res.M(1, 0) == doctest::Approx(0.13651425878842288).epsilon(1e-9));
    CHECK(res.P(0, 0) == doctest::Approx(0.0377459763462973).epsilon(1e-9));
    CHECK(res.P(0, 1) == doctest::Approx(0.03245571574084469).epsilon(1e-9));
    CHECK(res.P(1, 1) == doctest::Approx(0.13784428598747336).epsilon(1e-9));

    //! It deploys like any Kalman design, in float: the fixed gain on FixedGainObserver.
    constexpr FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, float> filt{res.as<float>()};
    CHECK(filt.gains()(0, 0) == doctest::Approx(0.15876599438771183).epsilon(1e-5));

    //! A float plant designs in float.
    constexpr auto res_fd = design::kalman(sys.as<float>(), 0.1f, design::KalmanNoise{.Q = Qc.as<float>(), .R = Rd.as<float>()});
    static_assert(res_fd.success);
    CHECK(res_fd.M(0, 0) == doctest::Approx(0.15876599438771183).epsilon(1e-4));
}

TEST_CASE("kalman(sys, Ts, noise) is the discrete design on the ZOH plant, the Van Loan Qd and the unscaled variance") {
    constexpr auto   sys = make_continuous_oscillator();
    constexpr Matrix Qc{{0.3}};
    constexpr Matrix sigma2{{0.05}};

    for (const double Ts : {1e-3, 1e-2, 0.1}) {
        const auto res = design::kalman(sys, Ts, design::KalmanNoise{.Q = Qc, .R = sigma2});
        REQUIRE(res.success);
        CHECK(res.R == sigma2); // no R/Ts: the per-reading variance goes in as given

        const auto       zoh = discretize(StateSpace{.A = sys.A, .B = sys.B, .C = sys.C}, Ts, DiscretizationMethod::ZOH);
        const StateSpace sys_d{.A = zoh->A, .B = zoh->B, .C = sys.C, .D = sys.D, .G = Matrix<2, 2>::identity(), .H = sys.H, .Ts = Ts};
        const auto       by_hand = design::kalman(sys_d, design::KalmanNoise{.Q = design::detail::noise_per_step(sys.A, sys.G, Qc, Ts).value(), .R = sigma2});
        REQUIRE(by_hand.success);
        for (size_t i = 0; i < 2; ++i) {
            CHECK(res.M(i, 0) == doctest::Approx(by_hand.M(i, 0)).epsilon(1e-12));
        }
    }

    //! Constant-evaluated, in double and float.
    constexpr auto res_c = design::kalman(sys, 0.01, design::KalmanNoise{.Q = Qc, .R = sigma2});
    static_assert(res_c.success && res_c.R(0, 0) == 0.05);
    constexpr auto res_f = design::kalman(sys.as<float>(), 0.01f, design::KalmanNoise{.Q = Qc.as<float>(), .R = sigma2.as<float>()});
    static_assert(res_f.success);
    CHECK(res_f.M(0, 0) == doctest::Approx(res_c.M(0, 0)).epsilon(1e-4));
}

TEST_CASE("kalman(sys, Ts, noise) dispatch: one discretization, at a valid Ts") {
    constexpr auto   sys = make_continuous_oscillator();
    constexpr Matrix Qc{{0.3}};
    constexpr Matrix Rc{{0.02}};

    auto discrete = sys;
    discrete.Ts = 0.1;
    const auto twice = design::kalman(discrete, 0.1, design::KalmanNoise{.Q = Qc, .R = Rc}); // even at the same Ts
    CHECK_FALSE(twice.success);
    CHECK(twice.status == design::DesignStatus::invalid_sample_time);

    for (const double bad : {0.0, -0.1, runtime_nan(), runtime_inf()}) {
        const auto refused = design::kalman(sys, bad, design::KalmanNoise{.Q = Qc, .R = Rc});
        CHECK_FALSE(refused.success);
        CHECK(refused.status == design::DesignStatus::invalid_sample_time);
    }

    //! Continuous plant without Ts: still refused (there is no Kalman–Bucy design).
    CHECK(design::kalman(sys, design::KalmanNoise{.Q = Qc, .R = Rc}).status == design::DesignStatus::invalid_sample_time);

    //! The plant takes discretize's status: a non-finite entry, or a model past the range of T.
    auto bad = sys;
    bad.B(1, 0) = runtime_nan();
    CHECK(design::kalman(bad, 0.1, design::KalmanNoise{.Q = Qc, .R = Rc}).status == design::DesignStatus::non_finite_model);
    bad = sys;
    bad.G(1, 0) = runtime_nan();
    CHECK(design::kalman(bad, 0.1, design::KalmanNoise{.Q = Qc, .R = Rc}).status == design::DesignStatus::non_finite_model);
    bad = sys;
    bad.C(0, 0) = runtime_nan(); // not sampled: refused before the DARE
    CHECK(design::kalman(bad, 0.1, design::KalmanNoise{.Q = Qc, .R = Rc}).status == design::DesignStatus::non_finite_model);
    bad = sys;
    bad.A = Matrix{{1000.0, 1.0}, {0.0, 1000.0}};
    CHECK(design::kalman(bad, 10.0, design::KalmanNoise{.Q = Qc, .R = Rc}).status == design::DesignStatus::not_converged);
}

TEST_CASE("A plant with no noise inputs takes noise on every state and reading: G = I, H = I") {
    //! The plant as most are written, with no G or H, and the same plant with G = I and H = I.
    constexpr StateSpace                        bare{.A = {{0.0, 1.0}, {-2.0, -0.5}}, .B = {{0.0}, {1.0}}, .C = {{1.0, 0.0}}};
    constexpr StateSpace<2, 1, 1, double, 2, 1> full{.A = bare.A, .B = bare.B, .C = bare.C}; // G and H default to I when square
    constexpr design::KalmanNoise<2, 1>         noise{.Q = diag(0.1, 0.3), .R = 0.2};
    constexpr design::KalmanNoise<2, 1>         noise_d{.Q = diag(0.1, 0.3), .R = 0.2};
    constexpr double                            Ts = 0.1;
    constexpr design::InputDelay<2>             late{0.15};
    constexpr auto                              bare_d = discretize(bare, Ts).value();
    constexpr StateSpace<2, 1, 1, double, 2, 1> full_d{.A = bare_d.A, .B = bare_d.B, .C = bare_d.C, .Ts = Ts}; // discretize would map G too
    static_assert(full.G == Matrix<2, 2>::identity() && full.H == Matrix<1, 1>::identity());

    //! The noise sized to the states and readings goes in as on the full plant, braced at the call too.
    constexpr auto sampled = design::kalman(bare, Ts, design::KalmanNoise{.Q = diag(0.1, 0.3), .R = 0.2});
    static_assert(sampled.success);
    static_assert(sampled.M == design::kalman(full, Ts, noise).M && sampled.P == design::kalman(full, Ts, noise).P);
    static_assert(design::kalman(bare_d, noise).M == design::kalman(full_d, noise).M);
    static_assert(design::kalman(bare_d, noise_d, design::InputDisturbance{.walk = 0.05}).M == design::kalman(full_d, noise_d, design::InputDisturbance{.walk = 0.05}).M);
    static_assert(design::kalman(bare, Ts, noise_d, design::InputDisturbance{.walk = 0.05}).M == design::kalman(full, Ts, noise_d, design::InputDisturbance{.walk = 0.05}).M);
    static_assert(design::kalman(bare, Ts, noise, late).M == design::kalman(full, Ts, noise, late).M);
    static_assert(design::kalman(bare, Ts, noise_d, design::InputDisturbance{.walk = 0.05}, late).M == design::kalman(full, Ts, noise_d, design::InputDisturbance{.walk = 0.05}, late).M);

    //! A non-finite entry in the plant is refused on this path too.
    auto bad = bare_d;
    bad.B(1, 0) = runtime_nan(); // a run-time NaN (see the status test above)
    CHECK(design::kalman(bad, noise).status == design::DesignStatus::non_finite_model);
    bad = bare_d;
    bad.D(0, 0) = runtime_nan();
    CHECK(design::kalman(bad, noise).status == design::DesignStatus::non_finite_model);

    //! A plant that declares its noise inputs keeps them: one process input, as written.
    constexpr auto one_input = design::kalman(make_continuous_oscillator(), Ts, design::KalmanNoise{.Q = 0.3, .R = 0.2});
    static_assert(one_input.success);
    CHECK(one_input.M != sampled.M);
}

TEST_CASE("KalmanFilter(model, noise) reads a plant with no G or H as the designs do: G = I, H = I") {
    //! It deduced KalmanFilter<ObserverShape{…, .nw = 0, .nv = 0}> and its 0 × 0 noise: a filter with no process noise and
    //! readings without noise, which design::kalman on the same plant and noise is not.
    constexpr StateSpace                        bare{.A = {{1.0, 0.1}, {0.0, 1.0}}, .B = {{0.005}, {0.1}}, .C = {{1.0, 0.0}}, .Ts = 0.1};
    constexpr StateSpace<2, 1, 1, double, 2, 1> full{.A = bare.A, .B = bare.B, .C = bare.C, .Ts = 0.1};
    constexpr design::KalmanNoise<2, 1>         noise{.Q = diag(1e-3, 1e-2), .R = 0.05};
    KalmanFilter                                from_bare{bare, {.Q = diag(1e-3, 1e-2), .R = 0.05}};
    KalmanFilter                                from_full{full, noise};
    static_assert(std::is_same_v<decltype(from_bare), KalmanFilter<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, double>>);
    REQUIRE(from_bare.valid());
    for (int k = 0; k < 400; ++k) {
        const ColVec<1> y{std::sin(0.05 * k)};
        from_bare.predict(ColVec<1>{0.0});
        from_full.predict(ColVec<1>{0.0});
        from_bare.update(y);
        REQUIRE(from_bare.last_status() == UpdateStatus::ok);
        from_full.update(y);
        REQUIRE(from_full.last_status() == UpdateStatus::ok);
    }
    from_bare.predict(ColVec<1>{0.0});
    from_full.predict(ColVec<1>{0.0});
    CHECK((from_bare.covariance() - from_full.covariance()).norm() <= 1e-12 * from_full.covariance().norm());
    const auto steady = design::kalman(bare, noise);
    REQUIRE(steady.success);
    CHECK((from_bare.covariance() - steady.P).norm() <= 1e-4 * steady.P.norm()); // the steady state: P[k|k−1] after a predict, design::kalman's P
}

namespace {

/// An unstable plant (a pole at 1.8 rad/s) read through one sensor, noise on both states.
constexpr StateSpace<2, 1, 1, double, 2, 1> unstable_plant() {
    StateSpace<2, 1, 1, double, 2, 1> s{};
    s.A(0, 1) = 1.0;
    s.A(1, 0) = 4.0;
    s.A(1, 1) = -0.4;
    s.B(1, 0) = 1.0;
    s.C(0, 0) = 1.0;
    s.G = Matrix<2, 2>::identity();
    s.H = Matrix<1, 1>::identity();
    return s;
}

/**
 * KalmanFilter in the scalar T and the delayed LQR gain closed on the exact delayed model from an
 * offset, a known excitation on u, no noise, the loop and the filter in one function as a SIL has
 * them. @return [y; x̂₀] after 400 ticks
 */
template<typename T>
ColVec<2> filtered_regulator_run() {
    constexpr double                Ts = 0.1;
    const design::InputDelay<2>     delay{0.14};
    const design::KalmanNoise<2, 1> noise{.Q = Matrix{{0.01, 0.0}, {0.0, 0.1}}, .R = Matrix{{1e-4}}};
    const design::LQRCost<2, 1>     weights{.Q = Matrix{{10.0, 0.0}, {0.0, 1.0}}, .R = Matrix{{0.1}}};
    const auto                      model = discretize(unstable_plant(), Ts, delay).value();
    const auto                      filter = design::kalman(unstable_plant(), Ts, noise, delay);
    const auto                      lqr = design::state_feedback(unstable_plant(), Ts, weights, delay);
    KalmanFilter                    kf{damp::as<T>(filter)};
    const Matrix<1, 4, T>           K = damp::as<T>(lqr.K);
    ColVec<4>                       z{0.3, 0.0, 0.0, 0.0};
    for (int k = 0; k < 400; ++k) {
        kf.update(ColVec<1, T>{static_cast<T>(ColVec<1>(model.C * z)(0))});
        const ColVec<1, T> u = ColVec<1, T>{static_cast<T>(0.3 * std::sin(0.05 * k))} - ColVec<1, T>(K * kf.state());
        kf.predict(u);
        z = ColVec<4>((model.A * z) + (model.B * ColVec<1>{static_cast<double>(u(0))}));
    }
    return ColVec<2>{ColVec<1>(model.C * z)(0), static_cast<double>(kf.state()(0))};
}

} // namespace

TEST_CASE("a KalmanFilter closing a delayed LQR on an unstable plant holds its estimate on the plant, in double and in float") {
    // Built for x86-64-v3 as well (tests/build/test_v3.exe), the shape #174 broke a FixedGainObserver
    // in: every update runs through detail::correct_estimate, so a copy of x̂ the compiler keeps
    // cannot miss the correction and follow the plant's 1.2 per tick. It did not break here without
    // that barrier (g++ 14 and 15, x86-64-v3): a tripwire, not a reproduction.
    const ColVec<2> d = filtered_regulator_run<double>();
    CHECK(std::abs(d(0)) < 0.1);
    CHECK(d(1) == doctest::Approx(d(0)).epsilon(1e-9));
    const ColVec<2> f = filtered_regulator_run<float>();
    CHECK(f(0) == doctest::Approx(d(0)).epsilon(1e-4));
    CHECK(f(1) == doctest::Approx(f(0)).epsilon(1e-4));
}

namespace {

/// |P − Q| over the entries' standard deviations: a covariance's error, whatever its states' units
template<size_t N, typename T>
double covariance_gap(const Matrix<N, N, T>& P, const Matrix<N, N, double>& reference) {
    double gap = 0.0;
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = 0; j < N; ++j) {
            const double size = std::sqrt(reference(i, i) * reference(j, j));
            gap = damp::max(gap, std::abs(static_cast<double>(P(i, j)) - reference(i, j)) / size);
        }
    }
    return gap;
}

/// |M − M′| in standard deviations of the state per one of the innovation: a gain's error, whatever the units
template<typename Result, typename Reference>
double gain_gap(const Result& res, const Reference& reference) {
    const auto S = reference.sys.C * reference.P * reference.sys.C.t() + reference.sys.H * reference.R * reference.sys.H.t();
    double     gap = 0.0;
    for (size_t i = 0; i < res.M.rows(); ++i) {
        for (size_t j = 0; j < res.M.cols(); ++j) {
            gap = damp::max(gap, std::abs(static_cast<double>(res.M(i, j)) - reference.M(i, j)) * std::sqrt(S(j, j) / reference.P(i, i)));
        }
    }
    return gap;
}

/// A drive and its load on a shaft at 10 kHz: motor 0.01 kg·m², load 1e-4 kg·m², 1000 N·m/rad, the motor's angle read.
/// The model's numbers, not a discretize call: whether the DARE's P comes out indefinite hangs on their last bits.
constexpr StateSpace kDrive{
    .A = Matrix{
        {0.999504268F, 9.99829281e-05F, 0.000495805114F, 1.65785288e-08F},
        {-9.83250809F, 0.999494314F, 9.83250809F, 0.00049563928F},
        {0.0495640896F, 1.65785241e-06F, 0.950435936F, 9.82925703e-05F},
        {982.760071F, 0.0495639257F, -982.759949F, 0.949452937F},
    },
    .B = Matrix{{4.99956968e-07F}, {0.00999829266F}, {4.1518291e-09F}, {0.000165785284F}},
    .C = Matrix{{1.0F, 0.0F, 0.0F, 0.0F}},
    .Ts = 1e-4F,
};

/// Its noise per step: a torque of 0.01 N·m held over each period, one source on four states
constexpr design::KalmanNoise kDriveNoise{.Q = kDrive.B * kDrive.B.t() * 1e-4F, .R = Matrix{{1e-6F}}};

/// Numbers in [0, 1) for random plants, the same with every compiler
struct Draws {
    uint32_t state{1};

    double operator()() {
        state = (state * 1664525U) + 1013904223U;
        return static_cast<double>(state >> 8U) / 16777216.0;
    }
};

/// Five random modes, from 1e-4 inside the unit circle to dead in a step, in mixed states, and one noise on all of them
template<typename T>
struct RandomFilter {
    StateSpace<5, 1, 1, T>       plant{};
    design::KalmanNoise<5, 1, T> noise{.Q = Matrix<5, 5, T>{}, .R = Matrix<1, 1, T>{}};
    Matrix<5, 1, T>              G{}; ///< The noise's one source, of variance 1: noise.Q is G Gᵀ
};

template<typename T>
RandomFilter<T> random_filter(Draws& draw) {
    Matrix<5, 5>    V = Matrix<5, 5>::identity() * 2.0;
    Matrix<5, 5>    modes{};
    ColVec<5>       g{};
    RandomFilter<T> out{};
    for (size_t i = 0; i < 5; ++i) {
        for (size_t j = 0; j < 5; ++j) {
            V(i, j) += (3.0 * draw()) - 1.5;
        }
        modes(i, i) = std::exp(-std::pow(10.0, (4.7 * draw()) - 4.0));
        g(i) = (2.0 * draw()) - 1.0;
        out.plant.C(0, i) = static_cast<T>((2.0 * draw()) - 1.0);
    }
    const auto inverse = mat::solve(V, Matrix<5, 5>::identity());
    if (inverse) {
        out.plant.A = damp::as<T>(Matrix<5, 5>(V * modes * *inverse));
    }
    out.plant.Ts = T{1};
    out.G = damp::as<T>(Matrix<5, 1>(V * g));
    out.noise.Q = out.G * out.G.t();
    out.noise.R(0, 0) = static_cast<T>(std::pow(10.0, (10.0 * draw()) - 8.0));
    return out;
}

} // namespace

TEST_CASE("design::kalman in float: a P that rounding would leave indefinite is a covariance, and its filter runs and settles on it") {
    // The Riccati solver's P has a variance, or a combination of states, below its rounding. It came out negative here,
    // with the design a success and KalmanFilter{res} not valid(). Constant-evaluated, so no flag moves it.
    static constexpr auto kRes = design::kalman(kDrive, kDriveNoise);
    static_assert(kRes.success);
    static_assert(detail::factorable_covariance(kRes.P));
    static constexpr auto kDare = design::detail::solve_dare(
        Matrix<4, 4, float>(kDrive.A.t()), Matrix<4, 1, float>(kDrive.C.t()), Matrix<4, 4, float>(kDriveNoise.Q), Matrix<1, 1, float>(kDriveNoise.R), Matrix<4, 1, float>{}, DAREMethod::Auto
    );
    static_assert(kDare.status == design::DesignStatus::ok);
    static_assert(!detail::factorable_covariance(kDare.X)); // the case this test is for

    static constinit Law<kRes, float>::Recursive in_flash{};
    KalmanFilter                                 filter{kRes};
    REQUIRE(filter.valid());
    CHECK(in_flash.valid());

    // The same design in double, on the noise's one source
    const StateSpace<4, 1, 1, double, 1, 1> plant{
        .A = damp::as<double>(kDrive.A),
        .B = damp::as<double>(kDrive.B),
        .C = damp::as<double>(kDrive.C),
        .G = damp::as<double>(kDrive.B),
        .H = Matrix{{1.0}},
        .Ts = static_cast<double>(kDrive.Ts),
    };
    const auto exact = design::kalman(plant, design::KalmanNoise{.Q = 1e-4, .R = 1e-6});
    REQUIRE(exact.success);
    CHECK(covariance_gap(kRes.P, exact.P) < 5e-3);
    for (size_t i = 0; i < 4; ++i) {
        CHECK(static_cast<double>(kRes.M(i, 0)) == doctest::Approx(exact.M(i, 0)).epsilon(5e-3));
    }

    for (int k = 0; k < 1000; ++k) {
        filter.predict(ColVec{0.0F});
        filter.update(ColVec{0.0F});
        REQUIRE(filter.last_status() == UpdateStatus::ok);
    }
    filter.predict(ColVec{0.0F});
    CHECK(covariance_gap(filter.covariance(), damp::as<double>(kRes.P)) < 5e-3);
}

TEST_CASE("design::kalman in float: P and the gain keep their digits, whether or not the Riccati solver's P is a covariance (#797)") {
    // The drive's load speed is known far better than its other states. One ulp in the model decides whether the
    // solver's P comes out indefinite, and where it did not, that variance was 14 % off at the median.
    Draws      draw{};
    const auto nudged = [&](float x) {
        const double u = draw();
        return std::nextafter(x, (u < 1.0 / 3.0) ? -1e30F : ((u < 2.0 / 3.0) ? x : 1e30F));
    };
    for (int n = 0; n < 60; ++n) {
        StateSpace<4, 1, 1, float, 1, 1> drive{.C = kDrive.C, .H = Matrix{{1.0F}}, .Ts = kDrive.Ts};
        for (size_t i = 0; i < 4; ++i) {
            for (size_t j = 0; j < 4; ++j) {
                drive.A(i, j) = nudged(kDrive.A(i, j));
            }
            drive.G(i, 0) = nudged(kDrive.B(i, 0));
        }
        const auto res = design::kalman(drive, design::KalmanNoise{.Q = 1e-4F, .R = 1e-6F});
        const auto exact = design::kalman(damp::as<double>(drive), design::KalmanNoise{.Q = 1e-4, .R = 1e-6});
        REQUIRE(res.success);
        REQUIRE(exact.success);
        CHECK(covariance_gap(res.P, exact.P) < 1e-3);
        CHECK(gain_gap(res, exact) < 1e-3);
    }
}

TEST_CASE("design::kalman in float: an unstable mode that a late reading barely sees keeps its gain (#797)") {
    // A - L C is far from normal here. Its powers, squared in the plant's own coordinates, lose their digits, and the
    // gain then ran off from the solver's, which is close.
    static constexpr StateSpace<2, 1, 1, float, 1, 1> plant{
        .A = {{-2.68F, 2.21F}, {0.722F, 0.668F}},
        .B = {{0.0F}, {1.0F}},
        .C = {{0.552F, -0.322F}},
        .G = {{0.105F}, {11.8F}}
    };
    constexpr float       kTs = 0.028F;
    static constexpr auto kLate = design::kalman(plant, kTs, design::KalmanNoise{.Q = 4.04F, .R = 3.25F}, design::OutputDelay<1, float>{0.4F * kTs});
    static_assert(kLate.success);
    const auto exact = design::kalman(
        damp::as<double>(plant), static_cast<double>(kTs), design::KalmanNoise{.Q = static_cast<double>(4.04F), .R = 3.25}, design::OutputDelay<1>{static_cast<double>(0.4F * kTs)}
    );
    const auto here = design::kalman(plant, kTs, design::KalmanNoise{.Q = 4.04F, .R = 3.25F}, design::OutputDelay<1, float>{0.4F * kTs});
    REQUIRE(exact.success);
    CHECK(gain_gap(kLate, exact) < 1e-3);
    CHECK(covariance_gap(kLate.P, exact.P) < 1e-2);
    // At run time the rounding depends on the build: refused, or the same gain
    CHECK((here.status == design::DesignStatus::not_converged || (gain_gap(here, exact) < 1e-3 && covariance_gap(here.P, exact.P) < 1e-2)));
}

TEST_CASE("design::kalman in float: P and the gain are the double design's on random plants (#797)") {
    // A gain that rests on a variance the solver lost was off by up to 15 standard deviations, with the design a success.
    Draws draw{};
    int   designs = 0;
    int   off = 0;
    for (int n = 0; n < 1000; ++n) {
        const auto                             drawn = random_filter<float>(draw);
        const StateSpace<5, 1, 1, float, 1, 1> plant{.A = drawn.plant.A, .C = drawn.plant.C, .G = drawn.G, .H = Matrix{{1.0F}}, .Ts = 1.0F};
        const float                            R = drawn.noise.R(0, 0);

        const auto res = design::kalman(plant, design::KalmanNoise{.Q = 1.0F, .R = R});
        const auto exact = design::kalman(damp::as<double>(plant), design::KalmanNoise{.Q = 1.0, .R = static_cast<double>(R)});
        if (!res.success || !exact.success) {
            continue;
        }
        ++designs;
        off += (damp::max(covariance_gap(res.P, exact.P), gain_gap(res, exact)) > 1e-2) ? 1 : 0;
    }
    CHECK(designs > 500);
    CHECK(off * 100 < designs); // 1 or 2 of 612, by the compiler's flags, and 24 before
}

TEST_CASE_TEMPLATE("a design::kalman that succeeds gives a KalmanFilter that runs, converted to float too, on random plants", T, float, double) {
    Draws draw{};
    int   designs = 0;
    int   refused = 0;
    for (int n = 0; n < 400; ++n) {
        const auto [plant, noise, G] = random_filter<T>(draw);
        const auto res = design::kalman(plant, noise);
        if (!res.success) {
            continue;
        }
        ++designs;
        refused += KalmanFilter{res}.valid() ? 0 : 1;
        refused += KalmanFilter{res.template as<float>()}.valid() ? 0 : 1;
    }
    CHECK(designs > 100);
    CHECK(refused == 0);
}

TEST_CASE_TEMPLATE("design::kalman refuses a Q its filter cannot factor: bad_weights, not a success whose KalmanFilter is not valid()", T, float, double) {
    // Two states of small variance whose covariance is three times theirs: no covariance, but indefinite by little
    // enough beside the first state's variance that the DARE takes it for one.
    const T                      e = eps<T>();
    const StateSpace<3, 1, 1, T> plant{
        .A = Matrix<3, 3, T>::identity() * static_cast<T>(0.9),
        .B = Matrix<3, 1, T>{{T{1}}, {T{0}}, {T{0}}},
        .C = Matrix<1, 3, T>{{T{1}, T{1}, T{1}}},
        .Ts = static_cast<T>(0.01),
    };
    Matrix<3, 3, T> Q = Matrix<3, 3, T>::diagonal({T{1}, T{85} * e, T{85} * e});
    Q(1, 2) = Q(2, 1) = T{255} * e;
    CHECK(design::kalman(plant, design::KalmanNoise{.Q = Q, .R = Matrix<1, 1, T>{{T{1}}}}).status == design::DesignStatus::bad_weights);

    // Covariances that small are fine
    Q(1, 2) = Q(2, 1) = T{42} * e;
    const auto res = design::kalman(plant, design::KalmanNoise{.Q = Q, .R = Matrix<1, 1, T>{{T{1}}}});
    REQUIRE(res.success);
    CHECK(KalmanFilter{res}.valid());
}
