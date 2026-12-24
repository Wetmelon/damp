// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_measured_disturbance.cpp
 * @brief MeasuredDisturbance in both families: the LQ laws' target under the measured d, the
 *        filter that takes it as a known input after u, and a measured and an estimated
 *        disturbance together, in the LQG and the MPC with a disturbance model; and design::detail::steady_state_target
 *        under it, the target those laws hold.
 */

#include <cmath>
#include <cstddef>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/controllers/detail/steady_state_target.hpp"
#include "damp/controllers/lqg.hpp"
#include "damp/controllers/lqi.hpp"
#include "damp/controllers/lqr.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/design/detail/target_design.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/riccati.hpp"
#include "damp/design/status.hpp"
#include "damp/design/tracked_outputs.hpp"
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;
using damp::test::runtime_nan;

namespace {

constexpr double kTs = 0.1;

/// Two lags in a row, both read: x₁' = −x₁ + u, x₂' = x₁ − x₂; at rest x₂ = x₁ = u.
constexpr StateSpace<2, 1, 2> kLagsC{.A = {{-1.0, 0.0}, {1.0, -1.0}}, .B = {{1.0}, {0.0}}, .C = Matrix<2, 2>::identity()};

/// Sampled at kTs.
constexpr auto kLags = discretize(kLagsC, kTs);

/// The same with noise on both states and both readings, for a filter.
constexpr StateSpace<2, 1, 2, double, 2, 2> kNoisyLags{.A = kLags->A, .B = kLags->B, .C = kLags->C, .Ts = kTs};

/// The lags read at x₂ alone, sampled at kTs: one output per input, so a regulator holds every output.
constexpr StateSpace<2, 1, 1> kSecond{.A = kLags->A, .B = kLags->B, .C = {{0.0, 1.0}}, .Ts = kTs};

/// The same, continuous.
constexpr StateSpace<2, 1, 1> kSecondC{.A = kLagsC.A, .B = kLagsC.B, .C = {{0.0, 1.0}}};

/// A load on the second lag, per step: x₂ takes kTs·w more each period.
constexpr Matrix<2, 1> kLoadOnX2{{0.0}, {kTs}};

/// The plant a step on: the lags under @p u, the load @p w on x₂.
ColVec<2> lags_step(const ColVec<2>& x, double u, double w) {
    return (kLags->A * x) + (kLags->B * ColVec<1>{u}) + (kLoadOnX2 * ColVec<1>{w});
}

constexpr design::LQRCost<2, 1> kWeights{.Q = Matrix<2, 2>::identity(), .R = {1.0}};

constexpr design::KalmanNoise kNoise{.Q = Matrix<2, 2>::identity() * 1e-4, .R = Matrix<2, 2>::identity() * 1e-6};
constexpr double              kLoadWalk = 1e-2; ///< The estimated load's walk, per step

/// Both outputs weighed, the second the more; Ru damps the input.
constexpr auto both_weighed() {
    design::MPCCost w{.Qy = diag(1.0, 10.0), .Rdu = 0.1, .Ru = 0.5};
    return w;
}

/// Whether two maps agree to roundoff: different instantiations of one formula may round apart.
template<size_t R, size_t C>
bool same_map(const Matrix<R, C>& a, const Matrix<R, C>& b, double tol = 1e-12) {
    return Matrix<R, C>(a - b).norm() <= tol * (1.0 + a.norm());
}

/// A load on x₂, continuous: x₂' gains w.
constexpr Matrix kLoadOnX2C{{0.0}, {1.0}};

//! #258: a scalar B_d is one state's, one measured input's, as a scalar Gain{.K} is; here, in a
//! function template and in a generic lambda (clang's llvm/llvm-project#114870 case).
constexpr design::MeasuredDisturbance kScalarLoad{.Bd = 0.5};
static_assert(damp::is_same_v<decltype(kScalarLoad), const design::MeasuredDisturbance<1, 1>> && kScalarLoad.Bd(0, 0) == 0.5);
static_assert(damp::is_same_v<decltype(design::MeasuredDisturbance{.Bd = 0.5f}), design::MeasuredDisturbance<1, 1, float>>);
constexpr StateSpace kOneLag{.A = {{-1.0}}, .B = {{1.0}}, .C = {{1.0}}};
static_assert(design::state_feedback(kOneLag, kTs, design::LQRCost{.Q = 1.0, .R = 1.0}, kScalarLoad).target.target_d == design::state_feedback(kOneLag, kTs, design::LQRCost{.Q = 1.0, .R = 1.0}, design::MeasuredDisturbance{.Bd = Matrix{{0.5}}}).target.target_d);

template<typename T>
constexpr bool scalar_load_deduces_in_a_template() {
    constexpr design::MeasuredDisturbance literal{.Bd = T{0.5}};
    return damp::is_same_v<decltype(literal), const design::MeasuredDisturbance<1, 1, T>>;
}
static_assert(scalar_load_deduces_in_a_template<float>() && scalar_load_deduces_in_a_template<double>());

constexpr auto kScalarLoadInALambda = [](auto zero) {
    using T = decltype(zero);
    constexpr design::MeasuredDisturbance literal{.Bd = T{0.5}};
    return damp::is_same_v<decltype(literal), const design::MeasuredDisturbance<1, 1, T>>;
};
static_assert(kScalarLoadInALambda(0.0f) && kScalarLoadInALambda(0.0));

/// Whether two targets hold the same maps of d and r.
template<typename A, typename B>
bool same_target(const A& a, const B& b) {
    return same_map(a.target_d, b.target_d) && same_map(a.target_y_ref, b.target_y_ref);
}

} // namespace

TEST_SUITE("MeasuredDisturbance") {
    TEST_CASE("an LQR holds its output at r under a measured load with no offset; the same LQR without it does not") {
        const auto md = design::state_feedback(*kLags, kWeights, design::TrackedOutputs{{1}}, design::MeasuredDisturbance{kLoadOnX2});
        const auto plain = design::state_feedback(*kLags, kWeights, design::TrackedOutputs{{1}});
        REQUIRE(md.success);
        REQUIRE(plain.success);
        CHECK(same_map(md.K, plain.K)); // the gain does not depend on d
        static_assert(std::is_same_v<decltype(md.target.target_d), Matrix<3, 1>>);

        //! The target is the MPC's: steady_state_target's under d, on the same held output.
        const auto same = design::detail::steady_state_target(*kLags, design::TrackedOutputs{{1}}, design::MeasuredDisturbance{kLoadOnX2});
        CHECK(same_map(md.target.target_d, same.target_d));
        CHECK(same_map(md.target.target_y_ref, same.target_y_ref));
        const auto mpc = design::mpc<20, 5>(*kLags, both_weighed(), design::MeasuredDisturbance{kLoadOnX2}, design::TrackedOutputs{{1}});
        REQUIRE(mpc.success);
        CHECK(same_map(md.target.target_d, mpc.target.target_d));

        LQR          law{md};
        LQR          blind{plain};
        ColVec<2>    x{};
        ColVec<2>    xb{};
        const double w = 0.4;
        for (size_t k = 0; k < 400; ++k) {
            x = lags_step(x, law.step(0.7, ColVec<1>{w}, x), w);
            xb = lags_step(xb, blind.step(0.7, xb), w);
        }
        CHECK(x(1) == doctest::Approx(0.7).epsilon(1e-9));
        const double u_t = (md.target.target_y_ref(2, 0) * 0.7) + (md.target.target_d(2, 0) * w);
        // step's reading isn't kept: control() reads update()'s
        law.update(x);
        CHECK(law.control(0.7, ColVec<1>{w}) == doctest::Approx(u_t).epsilon(1e-9)); // the steady input is the target's
        CHECK(std::abs(xb(1) - 0.7) > 0.1);                                          // without it: the load's offset
    }

    TEST_CASE("the regulator holds every output at 0 under d: control(d) and step(d, x), and its feedforward form") {
        //! One reading, x₂: the regulator's target holds it at 0 under the load.
        const auto md = design::state_feedback(kSecond, kWeights, design::MeasuredDisturbance{kLoadOnX2});
        REQUIRE(md.success);
        static_assert(std::is_same_v<decltype(md.target.target_y_ref), Matrix<3, 0>>); // no r
        LQR       law{md};
        LQR       blind{design::state_feedback(kSecond, kWeights)};
        ColVec<2> x{};
        ColVec<2> xb{};
        for (size_t k = 0; k < 400; ++k) {
            x = lags_step(x, law.step(ColVec{0.4}, x), 0.4);
            xb = lags_step(xb, blind.step(xb), 0.4);
        }
        CHECK(std::abs(x(1)) < 1e-9);
        CHECK(std::abs(xb(1)) > 0.05);

        //! About a planned point: u = u_ref + u_t − K·(x − x_ref − x_t).
        const ColVec x_ref{0.1, -0.2};
        const ColVec u_ref{0.3};
        const ColVec d{0.25};
        law.update(x);
        const ColVec<3> t = md.target.target_d * d;
        const ColVec<2> dev{x(0) - x_ref(0) - t(0), x(1) - x_ref(1) - t(1)};
        CHECK(law.control(x_ref, u_ref, d) == doctest::Approx(u_ref(0) + t(2) - (md.K * dev)(0)).epsilon(1e-12));
    }

    TEST_CASE("a regulator with more outputs than inputs lists the one it holds under d: TrackedOutputs with r = 0") {
        //! At rest x₂ = x₁ + d: no steady state holds both readings at 0. Holding both took the
        //! least squares, x = (−0.5·d, 0.5·d), which held neither, and no longer compiles.
        //! Listed, x₂ is held at r = 0, and x₁ sits at −d.
        constexpr Matrix load_c{{0.0}, {1.0}};
        const auto       one = design::state_feedback(kLagsC, kTs, kWeights, design::TrackedOutputs{{1}}, design::MeasuredDisturbance{load_c});
        REQUIRE(one.success);
        CHECK(one.target.target_d(0, 0) == doctest::Approx(-1.0).epsilon(1e-9));
        CHECK(std::abs(one.target.target_d(1, 0)) < 1e-9);
        const auto load = discretize(StateSpace<2, 1, 1>{.A = kLagsC.A, .B = load_c}, kTs).value();
        LQR        law{one};
        ColVec<2>  x{};
        for (size_t k = 0; k < 400; ++k) {
            x = (kLags->A * x) + (kLags->B * law.step(0.0, ColVec{0.4}, x)) + (load.B * ColVec{0.4});
        }
        CHECK(std::abs(x(1)) < 1e-9);                       // the listed reading at 0
        CHECK(x(0) == doctest::Approx(-0.4).epsilon(1e-9)); // the other where the steady state puts it
    }

    TEST_CASE("an LQI feeds the measured load forward: the same steady state with its integrators where they were") {
        const design::IntegralAction action{.Q = 10.0, .outputs = {1}};
        const auto                   md = design::state_feedback(*kLags, kWeights, action, design::MeasuredDisturbance{kLoadOnX2});
        const auto                   plain = design::state_feedback(*kLags, kWeights, action);
        REQUIRE(md.success);
        REQUIRE(plain.success);
        CHECK(same_map(md.K, plain.K));
        LQI          law{md};
        LQI          blind{plain};
        ColVec<2>    x{};
        ColVec<2>    xb{};
        double       xi_before = 0.0;
        double       peak = 0.0;
        double       peak_blind = 0.0;
        const double r = 0.7;
        for (size_t k = 0; k < 900; ++k) {
            const double w = (k < 300) ? 0.0 : 0.4;
            if (k == 300) {
                xi_before = law.integral.xi(0);
            }
            x = lags_step(x, law.step(r, ColVec<1>{w}, x), w);
            xb = lags_step(xb, blind.step(r, xb), w);
            if (k >= 300) {
                peak = std::max(peak, std::abs(x(1) - r));
                peak_blind = std::max(peak_blind, std::abs(xb(1) - r));
            }
        }
        CHECK(x(1) == doctest::Approx(r).epsilon(1e-9));
        CHECK(xb(1) == doctest::Approx(r).epsilon(1e-6));                      // integral action holds it too, in time
        CHECK(law.integral.xi(0) == doctest::Approx(xi_before).epsilon(1e-9)); // the feedforward carried the load, not the integrators
        CHECK(peak < 0.5 * peak_blind);
    }

    TEST_CASE("an LQG takes the measured d as its filter's input: no bias in the estimate, no offset") {
        const auto md = design::state_feedback(kNoisyLags, kWeights, kNoise, design::TrackedOutputs{{1}}, design::MeasuredDisturbance{kLoadOnX2});
        const auto plain = design::state_feedback(kNoisyLags, kWeights, kNoise, design::TrackedOutputs{{1}});
        REQUIRE(md.success);
        REQUIRE(plain.success);
        //! The filter's model: B = [B, B_d], D = [D, 0]; its gain the one without d, which is not noise.
        static_assert(std::is_same_v<decltype(md.estimator.sys.B), Matrix<2, 2>>);
        CHECK(same_map(md.estimator.M, plain.estimator.M));
        CHECK(md.estimator.sys.B(1, 1) == kLoadOnX2(1, 0));
        CHECK(md.estimator.sys.B(0, 0) == plain.estimator.sys.B(0, 0));
        LQG          law{md};
        LQG          blind{plain};
        ColVec<2>    x{};
        ColVec<2>    xb{};
        const double w = 0.4;
        for (size_t k = 0; k < 600; ++k) {
            x = lags_step(x, law.step(0.7, ColVec<1>{w}, x), w);
            xb = lags_step(xb, blind.step(0.7, xb), w);
        }
        CHECK(x(1) == doctest::Approx(0.7).epsilon(1e-9));
        CHECK(Matrix<2, 1>(law.state_estimate() - x).norm() < 1e-9);
        CHECK(std::abs(xb(1) - 0.7) > 0.05);
        CHECK(Matrix<2, 1>(blind.state_estimate() - xb).norm() > 1e-4); // the load read as a model error
    }

    TEST_CASE("an LQG with a measured and an estimated disturbance: d̂ settles at the unmeasured part only") {
        const design::CustomDisturbance dm{.Bd = kLoadOnX2, .outputs = {1}, .walk = kLoadWalk};
        const auto                      md = design::state_feedback(kNoisyLags, kWeights, kNoise, dm, design::MeasuredDisturbance{kLoadOnX2});
        const auto                      plain = design::state_feedback(kNoisyLags, kWeights, kNoise, dm);
        REQUIRE(md.success);
        REQUIRE(plain.success);
        //! The target is under [d̂; d]: the estimated column the LQG's own, the measured one the same channel's.
        static_assert(std::is_same_v<decltype(md.target.target_d), Matrix<3, 2>>);
        const Matrix<3, 1> est = md.target.target_d.block<3, 1>(0, 0);
        const Matrix<3, 1> mea = md.target.target_d.block<3, 1>(0, 1);
        CHECK(same_map(est, plain.target.target_d));
        CHECK(same_map(mea, plain.target.target_d));

        LQG          law{md};
        LQG          blind{plain};
        ColVec<2>    x{};
        ColVec<2>    xb{};
        const double w_measured = 0.4;
        const double w_unmeasured = 0.15;
        for (size_t k = 0; k < 800; ++k) {
            const double w = w_measured + w_unmeasured;
            x = lags_step(x, law.step(0.7, ColVec<1>{w_measured}, x), w);
            xb = lags_step(xb, blind.step(0.7, xb), w);
        }
        CHECK(x(1) == doctest::Approx(0.7).epsilon(1e-9));
        CHECK(law.disturbance_estimate() == doctest::Approx(w_unmeasured).epsilon(1e-7));
        CHECK(blind.disturbance_estimate() == doctest::Approx(w_measured + w_unmeasured).epsilon(1e-7));
        CHECK(law.last_command() == doctest::Approx(blind.last_command()).epsilon(1e-7)); // the same steady input
    }

    TEST_CASE("an MPC with a KalmanNoise and a measured d, refused before, settles where the measured-state MPC does") {
        const design::CustomDisturbance dm{.Bd = kLoadOnX2, .outputs = {1}, .walk = kLoadWalk};
        const auto                      of = design::mpc<20, 5>(kNoisyLags, both_weighed(), kNoise, dm, design::MeasuredDisturbance{kLoadOnX2});
        const auto                      ms = design::mpc<20, 5>(*kLags, both_weighed(), design::MeasuredDisturbance{kLoadOnX2}, design::TrackedOutputs{{1}});
        REQUIRE(of.success);
        REQUIRE(ms.success);
        static_assert(std::is_same_v<decltype(of.target.target_d), Matrix<3, 2>>); // [d̂; d]
        CHECK(same_map(Matrix(of.target.target_d.block<3, 1>(0, 1)), ms.target.target_d));
        CHECK(same_map(of.target.target_y_ref, ms.target.target_y_ref));

        MPC filtered{of};
        MPC measured{ms};
        static_assert(decltype(filtered)::NM == 1);
        ColVec<2> xf{};
        ColVec<2> xm{};
        for (size_t k = 0; k < 400; ++k) {
            const double w = (k < 100) ? 0.0 : 0.4;
            xf = lags_step(xf, filtered.step(0.7, ColVec<1>{w}, xf), w);
            xm = lags_step(xm, measured.step(0.7, ColVec<1>{w}, xm), w);
        }
        CHECK(xf(1) == doctest::Approx(0.7).epsilon(1e-9));
        CHECK(Matrix<2, 1>(xf - xm).norm() < 1e-9);
        CHECK(filtered.last_command() == doctest::Approx(measured.last_command()).epsilon(1e-9));
        CHECK(std::abs(filtered.disturbance_estimate()) < 1e-9); // every load measured: nothing left to estimate

        //! With a part it does not measure, d̂ takes that part.
        MPC       partial{of};
        ColVec<2> xp{};
        for (size_t k = 0; k < 600; ++k) {
            xp = lags_step(xp, partial.step(0.7, ColVec{0.4}, xp), 0.55);
        }
        CHECK(xp(1) == doctest::Approx(0.7).epsilon(1e-9));
        CHECK(partial.disturbance_estimate() == doctest::Approx(0.15).epsilon(1e-7));
    }

    TEST_CASE("an unconstrained MPC with the DARE's terminal weight is the LQR under the same measured d") {
        //! Both are u = u_t(r, d) − K·(x − x_t(r, d)), the MPC holding d over its horizon: for a d
        //! held constant the target alone is the LQ-optimal feedforward.
        constexpr StateSpace<2, 1, 2>     di{.A = {{1.0, kTs}, {0.0, 1.0}}, .B = {{0.5 * kTs * kTs}, {kTs}}, .C = Matrix<2, 2>::identity(), .Ts = kTs};
        const Matrix<2, 2>                Q = diag(1.0, 0.1);
        const Matrix                      R{{0.5}};
        const design::MeasuredDisturbance load{.Bd = di.B};
        const auto                        lq = design::state_feedback(di, design::LQRCost{.Q = Q, .R = R}, design::TrackedOutputs{{0}}, load);
        REQUIRE(lq.success);
        const design::MPCCost w{.Qy = Q, .Rdu = Matrix<1, 1>{}, .Ru = R};
        const auto            art = design::mpc<8, 8>(di, w, design::TrackedOutputs{{0}}, load, design::TerminalCost{.Qy = design::detail::discrete_lqr(di.A, di.B, Q, R).S});
        REQUIRE(art.success);
        LQR    lqr{lq};
        MPC    mpc{art};
        ColVec x{1.0, -0.5};
        for (size_t k = 0; k < 40; ++k) {
            const double    r = (k < 20) ? 0.0 : 0.3;
            const ColVec<1> d{(k < 10) ? 0.0 : 0.2};
            const ColVec<2> x_ref{0.05 * std::sin(0.2 * static_cast<double>(k)), 0.0};
            const ColVec    u_ref{0.02};
            lqr.update(x);
            const double u_lqr = lqr.control(r, x_ref, u_ref, d);
            const double u_mpc = mpc.step(r, x_ref, u_ref, d, x);
            CHECK(u_mpc == doctest::Approx(u_lqr).epsilon(1e-6));
            x = (di.A * x) + (di.B * ColVec<1>{u_mpc + d(0)});
        }
    }

    TEST_CASE("the measured forms are predict, update and control, and the filter takes [u; d] by hand") {
        const auto md = design::state_feedback(kNoisyLags, kWeights, kNoise, design::TrackedOutputs{{1}}, design::MeasuredDisturbance{kLoadOnX2});
        REQUIRE(md.success);
        LQG                                                                 law{md};
        LQG                                                                 split{md};
        FixedGainObserver<ObserverShape{.nx = 2, .nu = 2, .ny = 2}, double> obs{md.estimator};
        ColVec                                                              x{0.2, -0.1};
        double                                                              u_prev = 0.0;
        double                                                              d_prev = 0.0;
        for (size_t k = 0; k < 30; ++k) {
            const double    r = (k < 10) ? 0.0 : 0.5;
            const ColVec<1> d{0.3 * std::sin(0.3 * static_cast<double>(k))};
            const double    u = law.step(r, d, x);
            split.predict();
            split.update(x);
            CHECK(split.control(r, d) == doctest::Approx(u).epsilon(1e-12));
            //! By hand: predict with the input and the d the plant held, update, then the law about the target under d.
            obs.predict(ColVec<2>{u_prev, d_prev});
            obs.update(x);
            const ColVec<3> t = (md.target.target_y_ref * ColVec<1>{r}) + (md.target.target_d * d);
            const ColVec<2> dev{obs.state()(0) - t(0), obs.state()(1) - t(1)};
            CHECK(u == doctest::Approx(t(2) - (md.K * dev)(0)).epsilon(1e-12));
            u_prev = u;
            d_prev = d(0);
            x = lags_step(x, u, d(0));
        }

        //! The LQG and the MPC with a disturbance model the same way.
        const design::CustomDisturbance dm{.Bd = kLoadOnX2, .outputs = {1}, .walk = kLoadWalk};
        const auto                      of = design::state_feedback(kNoisyLags, kWeights, kNoise, dm, design::MeasuredDisturbance{kLoadOnX2});
        const auto                      ofm = design::mpc<10, 4>(kNoisyLags, both_weighed(), kNoise, dm, design::MeasuredDisturbance{kLoadOnX2});
        REQUIRE(of.success);
        REQUIRE(ofm.success);
        LQG       a{of};
        LQG       b{of};
        MPC       c{ofm};
        MPC       e{ofm};
        ColVec<2> z{};
        for (size_t k = 0; k < 30; ++k) {
            const ColVec<1> d{0.2 + (0.01 * static_cast<double>(k))};
            const ColVec<2> x_ref{0.0, 0.01 * static_cast<double>(k)};
            const ColVec    u_ref{0.01};
            const double    u = a.step(0.6, x_ref, u_ref, d, z);
            b.predict();
            b.update(z);
            CHECK(b.control(0.6, x_ref, u_ref, d) == doctest::Approx(u).epsilon(1e-12));
            const double v = c.step(0.6, d, z);
            e.predict();
            e.update(z);
            CHECK(e.control(0.6, d) == doctest::Approx(v).epsilon(1e-12));
            z = lags_step(z, u, d(0) + 0.05);
        }
    }

    TEST_CASE("to_state_space is the law at d = 0, its filter on the plant's inputs: the block of the design without it") {
        const auto                      lqg = design::state_feedback(kNoisyLags, kWeights, kNoise, design::TrackedOutputs{{1}}, design::MeasuredDisturbance{kLoadOnX2});
        const auto                      lqg_plain = design::state_feedback(kNoisyLags, kWeights, kNoise, design::TrackedOutputs{{1}});
        const design::CustomDisturbance dm{.Bd = kLoadOnX2, .outputs = {1}, .walk = kLoadWalk};
        const auto                      of = design::state_feedback(kNoisyLags, kWeights, kNoise, dm, design::MeasuredDisturbance{kLoadOnX2});
        const auto                      of_plain = design::state_feedback(kNoisyLags, kWeights, kNoise, dm);
        const auto                      lqgi = design::state_feedback(kNoisyLags, kWeights, kNoise, design::IntegralAction{.Q = 10.0, .outputs = {1}}, design::MeasuredDisturbance{kLoadOnX2});
        const auto                      lqgi_plain = design::state_feedback(kNoisyLags, kWeights, kNoise, design::IntegralAction{.Q = 10.0, .outputs = {1}});
        REQUIRE((lqg.success && of.success && lqgi.success));
        const auto a = lqg.to_state_space();
        const auto b = lqg_plain.to_state_space();
        CHECK((same_map(a.A, b.A) && same_map(a.B, b.B) && same_map(a.C, b.C) && same_map(a.D, b.D)));
        const auto c = of.to_state_space();
        const auto e = of_plain.to_state_space();
        CHECK(same_map(c.A, e.A));
        CHECK(same_map(c.C, e.C));
        const auto g = lqgi.to_state_space();
        const auto h = lqgi_plain.to_state_space();
        CHECK((same_map(g.A, h.A) && same_map(g.B, h.B) && same_map(g.C, h.C) && same_map(g.D, h.D)));
    }

    TEST_CASE("with an InputDelay d enters the plant, not the delay states, and a late reading as the plant moved under it") {
        constexpr Matrix load_c{{0.0}, {1.0}}; // continuous: x₂' gains w
        const auto       d = discretize(StateSpace<2, 1, 1>{.A = kLagsC.A, .B = load_c}, kTs).value();
        const auto       lqg = design::state_feedback(kLagsC, kTs, kWeights, kNoise, design::TrackedOutputs{{1}}, design::MeasuredDisturbance{load_c}, design::InputDelay<2>{0.15});
        REQUIRE(lqg.success);
        static_assert(std::is_same_v<decltype(lqg.estimator.sys.B), Matrix<4, 2>>); // [x; v(k−1); v(k−2)], then [u, d]
        CHECK(lqg.estimator.sys.B(0, 1) == doctest::Approx(d.B(0, 0)).epsilon(1e-14));
        CHECK(lqg.estimator.sys.B(1, 1) == doctest::Approx(d.B(1, 0)).epsilon(1e-14));
        CHECK(lqg.estimator.sys.B(2, 1) == 0.0);
        CHECK(lqg.estimator.sys.B(3, 1) == 0.0);
        //! At the target under d each delay state holds u_t.
        CHECK(lqg.target.target_d(2, 0) == doctest::Approx(lqg.target.target_d(4, 0)).epsilon(1e-12));
        CHECK(lqg.target.target_d(3, 0) == doctest::Approx(lqg.target.target_d(4, 0)).epsilon(1e-12));

        //! A measured-state LQR on the delayed plant holds the output under the load.
        const auto lqr = design::state_feedback(kLagsC, kTs, kWeights, design::TrackedOutputs{{1}}, design::MeasuredDisturbance{load_c}, design::InputDelay<2>{0.15});
        REQUIRE(lqr.success);
        const auto model = discretize(kLagsC, kTs, design::InputDelay<2>{0.15}).value();
        LQR        law{lqr};
        ColVec<4>  s{};
        for (size_t k = 0; k < 600; ++k) {
            const double u = law.step(0.7, ColVec{0.3}, ColVec<2>{s(0), s(1)});
            ColVec<4>    load{};
            load(0) = d.B(0, 0) * 0.3;
            load(1) = d.B(1, 0) * 0.3;
            s = (model.A * s) + (model.B * ColVec<1>{u}) + load;
        }
        CHECK(s(1) == doctest::Approx(0.7).epsilon(1e-9));

        //! A late reading: its delay state at the target is the steady output, C·x_t.
        const auto late = design::state_feedback(kLagsC, kTs, kWeights, kNoise, design::TrackedOutputs{{1}}, design::MeasuredDisturbance{load_c}, design::OutputDelay{0.04});
        REQUIRE(late.success);
        static_assert(std::is_same_v<decltype(late.target.target_d), Matrix<5, 1>>); // [x; z] then u
        CHECK(late.target.target_d(2, 0) == doctest::Approx(late.target.target_d(0, 0)).epsilon(1e-12));
        CHECK(late.target.target_d(3, 0) == doctest::Approx(late.target.target_d(1, 0)).epsilon(1e-12));
    }

    TEST_CASE("design::kalman takes a MeasuredDisturbance as known inputs after u, its gain unchanged") {
        const auto kf = design::kalman(kNoisyLags, kNoise, design::MeasuredDisturbance{kLoadOnX2});
        const auto plain = design::kalman(kNoisyLags, kNoise);
        REQUIRE(kf.success);
        static_assert(std::is_same_v<decltype(kf), const design::KalmanResult<ObserverShape{.nx = 2, .nu = 2, .ny = 2}, double>>);
        CHECK(same_map(kf.M, plain.M));
        CHECK(same_map(kf.P, plain.P));
        CHECK(kf.sys.B(1, 1) == kLoadOnX2(1, 0));
        CHECK(kf.sys.D(0, 1) == 0.0);
        //! With a disturbance model: d's rows of the measured column are zero, d̂ does not move with d.
        const auto both = design::kalman(kNoisyLags, kNoise, design::InputDisturbance{.walk = kLoadWalk}, design::MeasuredDisturbance{kLoadOnX2});
        REQUIRE(both.success);
        static_assert(std::is_same_v<decltype(both.sys.B), Matrix<3, 2>>);
        CHECK(both.sys.B(2, 1) == 0.0);
        CHECK(both.sys.B(1, 1) == kLoadOnX2(1, 0));
    }

    TEST_CASE("a non-finite B_d is refused, as a non-finite channel of a disturbance model is") {
        Matrix<2, 1> bad = kLoadOnX2;
        bad(1, 0) = runtime_nan();
        CHECK(design::state_feedback(*kLags, kWeights, design::TrackedOutputs{{1}}, design::MeasuredDisturbance{bad}).status == design::DesignStatus::non_finite_model);
        CHECK(design::state_feedback(kNoisyLags, kWeights, kNoise, design::TrackedOutputs{{1}}, design::MeasuredDisturbance{bad}).status == design::DesignStatus::non_finite_model);
        CHECK(design::kalman(kNoisyLags, kNoise, design::MeasuredDisturbance{bad}).status == design::DesignStatus::non_finite_model);
        CHECK(design::mpc<10, 4>(kNoisyLags, both_weighed(), kNoise, design::InputDisturbance{.outputs = {1}, .walk = kLoadWalk}, design::MeasuredDisturbance{bad}).status == design::DesignStatus::non_finite_model);
        CHECK(design::mpc<10, 4>(*kLags, both_weighed(), design::TrackedOutputs{{1}}, design::MeasuredDisturbance{bad}).status == design::DesignStatus::non_finite_model);
    }

    TEST_CASE("Law<kRes, T>::Tunable of a constexpr design with a measured disturbance runs on its constants as the runtime does") {
        static constexpr auto kLqgDist = design::state_feedback(kNoisyLags, kWeights, kNoise, design::CustomDisturbance{.Bd = kLoadOnX2, .outputs = {1}, .walk = kLoadWalk}, design::MeasuredDisturbance{kLoadOnX2});
        static constexpr auto kLqr = design::state_feedback(kSecond, kWeights, design::MeasuredDisturbance{kLoadOnX2});
        static constexpr auto kMpcDist = design::mpc<6, 2>(kNoisyLags, both_weighed(), kNoise, design::InputDisturbance{.outputs = {1}, .walk = kLoadWalk}, design::MeasuredDisturbance{kLoadOnX2});
        static_assert(kLqgDist.success && kLqr.success && kMpcDist.success);
        Law<kMpcDist, float>::Tunable f;
        MPC                           g{kMpcDist.as<float>()};
        Law<kLqgDist, float>::Tunable a;
        LQG                           b{kLqgDist.as<float>()};
        Law<kLqr, float>::Tunable     c;
        LQR                           e{kLqr.as<float>()};
        ColVec<2, float>              x{};
        for (size_t k = 0; k < 50; ++k) {
            const ColVec d{0.3f};
            const float  u = a.step(0.5f, d, x);
            CHECK(static_cast<double>(u) == doctest::Approx(static_cast<double>(b.step(0.5f, d, x))).epsilon(1e-5));
            CHECK(static_cast<double>(c.step(d, x)) == doctest::Approx(static_cast<double>(e.step(d, x))).epsilon(1e-5));
            CHECK(static_cast<double>(f.step(0.5f, d, x)) == doctest::Approx(static_cast<double>(g.step(0.5f, d, x))).epsilon(1e-4));
            const ColVec<2> next = lags_step(ColVec<2>{static_cast<double>(x(0)), static_cast<double>(x(1))}, static_cast<double>(u), 0.4);
            x = ColVec<2, float>{static_cast<float>(next(0)), static_cast<float>(next(1))};
        }
    }

    TEST_CASE("a law without a MeasuredDisturbance is the one it was: its type and its filter's inputs") {
        const auto lqr = design::state_feedback(*kLags, kWeights);
        const auto lqrt = design::state_feedback(*kLags, kWeights, design::TrackedOutputs{{1}});
        const auto lqi = design::state_feedback(*kLags, kWeights, design::IntegralAction{.Q = 10.0, .outputs = {1}});
        const auto lqg = design::state_feedback(kNoisyLags, kWeights, kNoise);
        const auto lqgt = design::state_feedback(kNoisyLags, kWeights, kNoise, design::TrackedOutputs{{1}});
        const auto lqgi = design::state_feedback(kNoisyLags, kWeights, kNoise, design::IntegralAction{.Q = 10.0, .outputs = {1}});
        const auto lqg_dist = design::state_feedback(kNoisyLags, kWeights, kNoise, design::CustomDisturbance{.Bd = kLoadOnX2, .outputs = {1}, .walk = kLoadWalk});
        const auto mpc = design::mpc<10, 4>(*kLags, design::MPCCost{}, design::TrackedOutputs{{1}});
        const auto mpcm = design::mpc<10, 4>(*kLags, design::MPCCost{}, design::TrackedOutputs{{1}}, design::MeasuredDisturbance{kLoadOnX2});
        const auto mpc_dist = design::mpc<10, 4>(kNoisyLags, design::MPCCost{}, kNoise, design::CustomDisturbance{.Bd = kLoadOnX2, .outputs = {1}, .walk = kLoadWalk});
        static_assert(std::is_same_v<decltype(lqr), const design::StateFeedbackResult<LqShape{.nx = 2, .nu = 1}, double>>);
        static_assert(std::is_same_v<decltype(LQR{lqr}), LQR<LqShape{.nx = 2, .nu = 1}, double>>);
        static_assert(std::is_same_v<decltype(LQG{lqg}), LQG<LqShape{.nx = 2, .nu = 1}, FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 2}, double>, double>>); // no input column for d
        static_assert(std::is_same_v<decltype(lqg_dist.estimator), design::KalmanResult<ObserverShape{.nx = 3, .nu = 1, .ny = 2, .nd = 1}, double>>);
        static_assert(std::is_same_v<decltype(LQI{lqi}), LQI<LqShape{.nx = 2, .nu = 1, .ni = 1, .nz = 1}, double>>);
        static_assert(std::is_same_v<decltype(LQG{lqgt}), LQG<LqShape{.nx = 2, .nu = 1, .nz = 1}, FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 2}, double>, double>>);
        static_assert(std::is_same_v<decltype(LQGI{lqgi}), LQGI<LqShape{.nx = 2, .nu = 1, .ni = 1, .nz = 1}, FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 2}, double>, double>>);
        static_assert(decltype(MPC{mpc})::NM == 0 && decltype(MPC{mpcm})::NM == 1 && decltype(MPC{mpc_dist})::NM == 0);
        //! A measured d on a measured state adds the target's map of it and nothing to keep between ticks.
        const auto lqrm = design::state_feedback(*kLags, kWeights, design::TrackedOutputs{{1}}, design::MeasuredDisturbance{kLoadOnX2});
        CHECK(sizeof(LQR{lqrm}) <= sizeof(LQR{lqrt}) + (3 * sizeof(double)));
    }

    TEST_CASE("steady_state_target holds the outputs a TrackedOutputs lists: the LQR's and the MPC's target, with and without a MeasuredDisturbance") {
        const design::TrackedOutputs      held{{1}}; // one output of the two
        const design::MeasuredDisturbance load{kLoadOnX2};
        const auto                        tg = design::detail::steady_state_target(*kLags, held);
        const auto                        lqr = design::state_feedback(*kLags, kWeights, held);
        const auto                        mpc = design::mpc<20, 5>(*kLags, both_weighed(), held);
        REQUIRE(tg.success);
        REQUIRE(lqr.success);
        REQUIRE(mpc.success);
        static_assert(std::is_same_v<decltype(tg), const detail::SteadyStateTargetResult<2, 1, 0, 1, double>>);
        static_assert(std::is_same_v<decltype(tg), const decltype(lqr.target)>); // the laws' own target
        static_assert(std::is_same_v<decltype(tg), const decltype(mpc.target)>);
        CHECK(same_target(tg, lqr.target));
        CHECK(same_target(tg, mpc.target));
        CHECK(tg.target_y_ref(1, 0) == doctest::Approx(1.0).epsilon(1e-12)); // x₂ at r: the listed output

        //! Under a measured d: d's column after the disturbance model's (none), r's map the same.
        const auto tgm = design::detail::steady_state_target(*kLags, held, load);
        const auto lqrm = design::state_feedback(*kLags, kWeights, held, load);
        const auto mpcm = design::mpc<20, 5>(*kLags, both_weighed(), held, load);
        REQUIRE(tgm.success);
        REQUIRE(lqrm.success);
        REQUIRE(mpcm.success);
        static_assert(std::is_same_v<decltype(tgm), const decltype(lqrm.target)>);
        static_assert(std::is_same_v<decltype(tgm), const decltype(mpcm.target)>);
        CHECK(same_target(tgm, lqrm.target));
        CHECK(same_target(tgm, mpcm.target));
        CHECK(same_map(tgm.target_y_ref, tg.target_y_ref));

        //! TrackedOutputs{}, every output, on a plant with no more outputs than inputs: the list of
        //! all of them, and the LQR's and the MPC's with TrackedOutputs{}.
        const auto every = design::detail::steady_state_target(kSecond, design::TrackedOutputs{});
        static_assert(std::is_same_v<decltype(every), const decltype(design::detail::steady_state_target(kSecond, design::TrackedOutputs{{0}}))>);
        CHECK(same_target(every, design::detail::steady_state_target(kSecond, design::TrackedOutputs{{0}})));
        CHECK(same_target(every, design::state_feedback(kSecond, kWeights, design::TrackedOutputs{}).target));
        CHECK(same_target(every, design::mpc<10, 4>(kSecond, design::MPCCost{}, design::TrackedOutputs{}).target));

        //! The steady state it gives under d is the one both laws hold, and their command there.
        const detail::SteadyStateTarget target{tgm};
        const double                    r = 0.7;
        const double                    w = 0.4;
        const auto                      p = target.equilibrium(ColVec<1>{r}, ColVec<1>{w});
        LQR                             law{lqrm};
        MPC                             ctl{mpcm};
        ColVec<2>                       x{};
        ColVec<2>                       xm{};
        for (size_t k = 0; k < 400; ++k) {
            x = lags_step(x, law.step(r, ColVec<1>{w}, x), w);
            xm = lags_step(xm, ctl.step(r, ColVec<1>{w}, xm), w);
        }
        CHECK(Matrix<2, 1>(x - p.x).norm() < 1e-9);
        CHECK(Matrix<2, 1>(xm - p.x).norm() < 1e-9);
        // step's reading isn't kept: control() reads update()'s
        law.update(x);
        CHECK(law.control(r, ColVec<1>{w}) == doctest::Approx(p.u(0)).epsilon(1e-9));
        CHECK(ctl.last_command() == doctest::Approx(p.u(0)).epsilon(1e-9));
    }

    TEST_CASE("with a disturbance model, steady_state_target is under [d̂; d], the target of the LQG and the MPC") {
        const design::CustomDisturbance   dm{.Bd = kLoadOnX2, .outputs = {1}, .walk = kLoadWalk};
        const design::MeasuredDisturbance load{kLoadOnX2};
        const auto                        tg = design::detail::steady_state_target(kNoisyLags, dm, load);
        const auto                        of = design::state_feedback(kNoisyLags, kWeights, kNoise, dm, load);
        const auto                        ofm = design::mpc<20, 5>(kNoisyLags, both_weighed(), kNoise, dm, load);
        REQUIRE(tg.success);
        REQUIRE(of.success);
        REQUIRE(ofm.success);
        static_assert(std::is_same_v<decltype(tg.target_d), Matrix<3, 2>>); // d̂'s column, then d's
        CHECK(same_target(tg, of.target));
        CHECK(same_target(tg, ofm.target));
        //! Its measured column is the target's without the disturbance model, on the output the model holds, and the model's own on that channel.
        const Matrix<3, 1> measured = tg.target_d.block<3, 1>(0, 1);
        CHECK(same_map(measured, design::detail::steady_state_target(*kLags, design::TrackedOutputs{{1}}, load).target_d));
        CHECK(same_map(measured, design::detail::steady_state_target(*kLags, design::CustomDisturbance{.Bd = kLoadOnX2, .outputs = {1}}).target_d));

        //! The LQG settles at its steady state under [d̂; d], d̂ the part not measured.
        const detail::SteadyStateTarget target{tg};
        LQG                             law{of};
        ColVec<2>                       x{};
        for (size_t k = 0; k < 800; ++k) {
            x = lags_step(x, law.step(0.7, ColVec{0.4}, x), 0.55);
        }
        const auto p = target.equilibrium(ColVec{0.7}, ColVec<2>{law.disturbance_estimate(), 0.4});
        CHECK(Matrix<2, 1>(x - p.x).norm() < 1e-9);
        CHECK(law.last_command() == doctest::Approx(p.u(0)).epsilon(1e-9));
    }

    TEST_CASE("steady_state_target with an InputDelay: the laws' target on the delayed model, d on the plant, not the delay states") {
        const design::TrackedOutputs      held{{1}};
        const design::MeasuredDisturbance load{kLoadOnX2C};
        const design::InputDelay<2>       late{0.15};
        const auto                        plain = design::detail::steady_state_target(kLagsC, kTs, held, late);
        REQUIRE(plain.success);
        CHECK(same_target(plain, design::state_feedback(kLagsC, kTs, kWeights, held, late).target));
        CHECK(same_target(plain, design::mpc<20, 5>(kLagsC, kTs, both_weighed(), held, late).target));

        const auto tg = design::detail::steady_state_target(kLagsC, kTs, held, load, late);
        const auto lqr = design::state_feedback(kLagsC, kTs, kWeights, held, load, late);
        const auto mpc = design::mpc<20, 5>(kLagsC, kTs, both_weighed(), held, load, late);
        REQUIRE(tg.success);
        REQUIRE(lqr.success);
        REQUIRE(mpc.success);
        static_assert(std::is_same_v<decltype(tg.target_d), Matrix<5, 1>>); // [x; v(k−1); v(k−2)] then u
        static_assert(std::is_same_v<decltype(tg), const decltype(lqr.target)>);
        CHECK(same_target(tg, lqr.target));
        CHECK(same_target(tg, mpc.target));
        //! Each delay state holds u_t under d: d does not travel through them.
        CHECK(tg.target_d(2, 0) == doctest::Approx(tg.target_d(4, 0)).epsilon(1e-12));
        CHECK(tg.target_d(3, 0) == doctest::Approx(tg.target_d(4, 0)).epsilon(1e-12));

        //! With an input disturbance estimated beside it, holding the same output: the LQG's and the MPC's.
        const design::InputDisturbance dm{.outputs = {1}, .walk = kLoadWalk};
        const auto                     dm_tg = design::detail::steady_state_target(kLagsC, kTs, dm, load, late);
        const auto                     of = design::state_feedback(kLagsC, kTs, kWeights, kNoise, dm, load, late);
        const auto                     ofm = design::mpc<20, 5>(kLagsC, kTs, both_weighed(), kNoise, dm, load, late);
        REQUIRE(dm_tg.success);
        REQUIRE(of.success);
        REQUIRE(ofm.success);
        static_assert(std::is_same_v<decltype(dm_tg.target_d), Matrix<5, 2>>);
        CHECK(same_target(dm_tg, of.target));
        CHECK(same_target(dm_tg, ofm.target));
    }

    TEST_CASE("steady_state_target with an OutputDelay: the filter's model, d on the late readings' delay states") {
        const design::TrackedOutputs      held{{1}};
        const design::MeasuredDisturbance load{kLoadOnX2C};
        const design::OutputDelay<1>      reading{0.04};
        const auto                        tg = design::detail::steady_state_target(kLagsC, kTs, held, load, reading);
        const auto                        lqg = design::state_feedback(kLagsC, kTs, kWeights, kNoise, held, load, reading);
        const auto                        mpc = design::mpc<20, 5>(kLagsC, kTs, both_weighed(), kNoise, held, load, reading);
        REQUIRE(tg.success);
        REQUIRE(lqg.success);
        REQUIRE(mpc.success);
        static_assert(std::is_same_v<decltype(tg.target_d), Matrix<5, 1>>); // [x; both readings on their way] then u
        CHECK(same_target(tg, lqg.target));
        CHECK(same_target(tg, mpc.target));
        //! Each late reading holds the steady output, C·x_t = x_t.
        CHECK(tg.target_d(2, 0) == doctest::Approx(tg.target_d(0, 0)).epsilon(1e-12));
        CHECK(tg.target_d(3, 0) == doctest::Approx(tg.target_d(1, 0)).epsilon(1e-12));

        //! Both delays, and an input disturbance estimated beside d.
        const design::InputDisturbance dm{.outputs = {1}, .walk = kLoadWalk};
        const design::InputDelay<1>    in{0.05};
        const auto                     dm_tg = design::detail::steady_state_target(kLagsC, kTs, dm, load, in, reading);
        const auto                     of = design::state_feedback(kLagsC, kTs, kWeights, kNoise, dm, load, in, reading);
        const auto                     ofm = design::mpc<20, 5>(kLagsC, kTs, both_weighed(), kNoise, dm, load, in, reading);
        REQUIRE(dm_tg.success);
        REQUIRE(of.success);
        REQUIRE(ofm.success);
        static_assert(std::is_same_v<decltype(dm_tg.target_d), Matrix<6, 2>>); // [x; v(k−1); the readings] then u
        CHECK(same_target(dm_tg, of.target));
        CHECK(same_target(dm_tg, ofm.target));
    }

    TEST_CASE("steady_state_target takes a law's whole pack: what does not move the target is ignored, the law's target the same") {
        const design::InputDisturbance    dm{.outputs = {1}, .walk = kLoadWalk};
        const design::MeasuredDisturbance load{kLoadOnX2C};
        const design::InputDelay<1>       late{0.05};
        const design::OutputDelay<1>      reading{0.04};
        const design::ActuatorLimits      u_lim{.lower = {-2.0}, .upper = {2.0}};
        const design::ActuatorRateLimits  du_lim{.lower = {-5.0 / kTs}, .upper = {5.0 / kTs}};                             // 5 a tick
        const auto                        own = design::detail::steady_state_target(kLagsC, kTs, dm, load, late, reading); // the target's options alone
        REQUIRE(own.success);

        //! The pack of an LQG with a disturbance model: its filter, its limits, a demand limit and a handover beside the target's options.
        const design::StateLimits demand{.states = {1}, .outer = {0}, .lower = -1.0, .upper = 1.0};
        const design::Handover    fade{.fade_time = 0.2};
        const auto                of_tg = design::detail::steady_state_target(kLagsC, kTs, kNoise, u_lim, dm, du_lim, load, demand, late, fade, reading);
        const auto                of = design::state_feedback(kLagsC, kTs, kWeights, kNoise, u_lim, dm, du_lim, load, demand, late, fade, reading);
        REQUIRE(of_tg.success);
        REQUIRE(of.success);
        static_assert(std::is_same_v<decltype(of_tg), decltype(own)>);
        CHECK(same_target(of_tg, own));
        CHECK(same_target(of_tg, of.target));

        //! An MPC's with a disturbance model: its filter, its limits on u, Δu, an output and a state, its terminal cost and its QP budget.
        const design::OutputLimits y_lim{.outputs = {1}, .lower = {-3.0}, .upper = {3.0}};
        const design::StateLimits  x_lim{.states = {0}, .lower = {-5.0}, .upper = {5.0}};
        const auto                 ofm_tg = design::detail::steady_state_target(kLagsC, kTs, design::QPIterations{60}, kNoise, dm, u_lim, du_lim, y_lim, x_lim, design::DareCost{}, load, late, reading);
        const auto                 ofm = design::mpc<20, 5>(kLagsC, kTs, both_weighed(), design::QPIterations{60}, kNoise, dm, u_lim, du_lim, y_lim, x_lim, design::DareCost{}, load, late, reading);
        REQUIRE(ofm_tg.success);
        REQUIRE(ofm.success);
        static_assert(std::is_same_v<decltype(ofm_tg), decltype(own)>);
        CHECK(same_target(ofm_tg, own));
        CHECK(same_target(ofm_tg, ofm.target));

        //! An LQI's pack: its target holds the outputs it integrates at r, under a measured d too, here x₂ of the two, so its
        //! IntegralAction moves the target as a TrackedOutputs would and is read, not ignored. Without it the plant's two
        //! outputs are more than its one input: steady_state_target(kLagsC, kTs, load, late) does not compile.
        const design::IntegralAction action{.Q = 10.0, .outputs = {1}};
        const design::AntiWindup     unwind{.tracking_time = 0.1};
        const auto                   lqi_tg = design::detail::steady_state_target(kLagsC, kTs, action, unwind, load, late, u_lim, du_lim, demand);
        const auto                   lqi = design::state_feedback(kLagsC, kTs, kWeights, action, unwind, load, late, u_lim, du_lim, demand);
        REQUIRE(lqi_tg.success);
        REQUIRE(lqi.success);
        static_assert(std::is_same_v<decltype(lqi_tg), const decltype(lqi.target)>);
        CHECK(same_target(lqi_tg, lqi.target));
        CHECK(same_map(lqi_tg.target_d, design::detail::steady_state_target(kLagsC, kTs, design::TrackedOutputs{{1}}, load, late).target_d)); // x₂ held at r = 0 under d
        CHECK(design::detail::steady_state_target(kLagsC, kTs, design::IntegralAction{.Q = 10.0, .outputs = {2}}, load).status == design::DesignStatus::bad_index_lists);
        CHECK(design::state_feedback(kLagsC, kTs, kWeights, design::IntegralAction{.Q = 10.0, .outputs = {2}}, load).status == design::DesignStatus::bad_index_lists);
    }

    TEST_CASE("steady_state_target refuses what the designs refuse: an option twice, a disturbance model beside integrators, a bad list, a non-finite B_d") {
        using M = design::MeasuredDisturbance<2, 1>;
        using Held = design::TrackedOutputs<1>;
        using Targets = design::detail::steady_state_target_kinds;
        static_assert(Targets::known<M, Held, design::InputDelay<>, design::OutputDelay<>>);
        static_assert(!Targets::unique<M, M> && !Targets::unique<Held, Held>);
        static_assert(!design::detail::state_feedback_options::unique<M, M> && !design::detail::mpc_options::unique<M, M> && !design::detail::observer_options::unique<M, M>);
        //! A disturbance model follows a TrackedOutputs beside it, in every design that holds r.
        static_assert(Targets::apart<design::InputDisturbance<>, Held> && design::detail::mpc_options::apart<design::InputDisturbance<>, Held>);
        static_assert(Targets::apart<Held, design::CustomDisturbance<2, 0, 1, 0>, M> && design::detail::state_feedback_options::apart<Held, design::CustomDisturbance<2, 0, 1, 0>, M>);
        static_assert(Targets::apart<Held, M, design::InputDelay<>> && Targets::apart<design::detail::Absent, Held>); // Absent stands for no model: beside a TrackedOutputs
        static_assert(design::detail::state_feedback_options::apart<design::detail::Absent, Held> && design::detail::mpc_options::apart<design::detail::Absent, Held>);
        static_assert(!Targets::unique<design::InputDisturbance<1>, design::detail::Absent>); // a model and none: still two of one kind
        //! Absent given is the default left out: the same target, and an LQR without a filter.
        CHECK(design::detail::steady_state_target(*kLags, design::detail::Absent{}, design::TrackedOutputs{{0}}).target_y_ref == design::detail::steady_state_target(*kLags, design::TrackedOutputs{{0}}).target_y_ref);

        //! An output out of range or listed twice, as the LQR refuses it.
        CHECK(design::detail::steady_state_target(*kLags, design::TrackedOutputs{{2}}).status == design::DesignStatus::bad_index_lists);
        constexpr StateSpace<2, 2, 2> two{.A = kLagsC.A, .B = Matrix<2, 2>::identity(), .C = Matrix<2, 2>::identity()}; // two listed: two inputs
        CHECK(design::detail::steady_state_target(two, kTs, design::TrackedOutputs{{1, 1}}).status == design::DesignStatus::bad_index_lists);
        CHECK(design::state_feedback(*kLags, kWeights, design::TrackedOutputs{{2}}).status == design::DesignStatus::bad_index_lists);

        Matrix<2, 1> bad = kLoadOnX2;
        bad(1, 0) = runtime_nan();
        const design::MeasuredDisturbance nan{bad};
        const design::TrackedOutputs      held{{1}};
        CHECK(design::detail::steady_state_target(*kLags, held, nan).status == design::DesignStatus::non_finite_model);
        CHECK(design::detail::steady_state_target(kNoisyLags, design::InputDisturbance{{1}}, nan).status == design::DesignStatus::non_finite_model);
        CHECK(design::detail::steady_state_target(kLagsC, kTs, held, nan).status == design::DesignStatus::non_finite_model);
        CHECK(design::detail::steady_state_target(kLagsC, kTs, held, nan, design::InputDelay<2>{0.15}, design::OutputDelay{0.04}).status == design::DesignStatus::non_finite_model);
        CHECK(design::state_feedback(*kLags, kWeights, held, nan).status == design::DesignStatus::non_finite_model);
        //! A sample time the plant refuses is refused first, as the designs refuse it.
        const design::MeasuredDisturbance load{kLoadOnX2C};
        const auto                        sf = design::state_feedback(kLagsC, 0.0, kWeights, held, load);
        CHECK(sf.status == design::DesignStatus::invalid_sample_time);
        CHECK(design::detail::steady_state_target(kLagsC, 0.0, held, load).status == sf.status);
        CHECK(design::detail::steady_state_target(kLagsC, 0.0, held, nan).status == sf.status);
    }

    TEST_CASE("a target without a MeasuredDisturbance is the one it was: its type, so no column and no member for d") {
        const auto a = design::detail::steady_state_target(kSecond, design::TrackedOutputs{});
        const auto b = design::detail::steady_state_target(*kLags, design::CustomDisturbance{.Bd = kLoadOnX2, .outputs = {1}});
        const auto c = design::detail::steady_state_target(kLagsC, kTs, design::InputDisturbance{{1}}, design::InputDelay<2>{0.15});
        const auto e = design::detail::steady_state_target(kLagsC, kTs, design::InputDisturbance{{1}}, design::InputDelay{0.05}, design::OutputDelay{0.04});
        const auto f = design::detail::steady_state_target(kSecondC, kTs, design::TrackedOutputs{});
        static_assert(std::is_same_v<decltype(a), const detail::SteadyStateTargetResult<2, 1, 0, 1, double>>);
        static_assert(std::is_same_v<decltype(b), const detail::SteadyStateTargetResult<2, 1, 1, 1, double>>);
        static_assert(std::is_same_v<decltype(c), const detail::SteadyStateTargetResult<4, 1, 1, 1, double>>);
        static_assert(std::is_same_v<decltype(e), const detail::SteadyStateTargetResult<5, 1, 1, 1, double>>);
        static_assert(std::is_same_v<decltype(f), const detail::SteadyStateTargetResult<2, 1, 0, 1, double>>);
        static_assert(std::is_same_v<decltype(detail::SteadyStateTarget{a}), detail::SteadyStateTarget<2, 1, 0, 1, double>>);
        //! A TrackedOutputs sizes r's map by its list, and a MeasuredDisturbance adds d's NM columns after the disturbance model's.
        static_assert(std::is_same_v<decltype(design::detail::steady_state_target(kLagsC, kTs, design::TrackedOutputs{{1}})), detail::SteadyStateTargetResult<2, 1, 0, 1, double>>);
        static_assert(std::is_same_v<decltype(design::detail::steady_state_target(kSecond, design::TrackedOutputs{}, design::MeasuredDisturbance{kLoadOnX2})), detail::SteadyStateTargetResult<2, 1, 1, 1, double>>);
        static_assert(std::is_same_v<decltype(design::detail::steady_state_target(kSecond, design::MeasuredDisturbance{kLoadOnX2})), detail::SteadyStateTargetResult<2, 1, 1, 0, double>>); // the regulator's: no r
        static_assert(std::is_same_v<decltype(design::detail::steady_state_target(*kLags, design::InputDisturbance{{1}}, design::MeasuredDisturbance{kLoadOnX2})), detail::SteadyStateTargetResult<2, 1, 2, 1, double>>);
    }
}
