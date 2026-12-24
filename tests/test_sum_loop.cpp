// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_sum_loop.cpp
 * @brief The block of a law with terms added to its command (design::augment, design::feedforward) and of a disturbance
 *        observer against their ticks, and design::close_loop and design::loop_margins on such a sum (#432)
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <type_traits>

#include "damp/control.hpp"
#include "doctest.h"

using namespace damp;

namespace {

constexpr double     kTs = 1e-3;
constexpr StateSpace kLag{.A = Matrix{{-10.0}}, .B = Matrix{{10.0}}, .C = Matrix{{1.0}}};
/** @brief A cart: the force to its position, with drag; and with its speed read too. */
constexpr StateSpace kCart{.A = Matrix{{0.0, 1.0}, {0.0, -5.0}}, .B = Matrix{{0.0}, {20.0}}, .C = Matrix{{1.0, 0.0}}};
constexpr StateSpace kCartBoth{.A = kCart.A, .B = kCart.B, .C = Matrix<2, 2>::identity()};
/** @brief A lag whose reading has a share of the input before it. */
constexpr StateSpace kFed{.A = Matrix{{-10.0}}, .B = Matrix{{10.0}}, .C = Matrix{{1.0}}, .D = Matrix{{0.2}}};

// the laws
constexpr auto kPi = design::pid(design::Parallel{.Kp = 2.0, .Ki = 30.0}, kTs);
constexpr auto kCost = design::LQRCost{.Q = diag(100.0, 1.0), .R = 0.1};
constexpr auto kNoise = design::KalmanNoise{.Q = diag(0.0, 1.0), .R = 1e-5};
constexpr auto kLqi = design::state_feedback(kCart, kTs, kCost, design::IntegralAction{.Q = 1e3});
constexpr auto kLqg = design::state_feedback(kCart, kTs, kCost, kNoise, design::TrackedOutputs{0});
constexpr auto kLqgLoad = design::state_feedback(kCart, kTs, kCost, kNoise, design::InputDisturbance{.walk = 10.0});
constexpr auto kLqgi = design::state_feedback(kCart, kTs, kCost, kNoise, design::IntegralAction{.Q = 1e3});
constexpr auto kLqgiLate = design::state_feedback(kCart, kTs, kCost, kNoise, design::IntegralAction{.Q = 1e3}, design::InputDelay<2>{1.5e-3});
constexpr auto kLqgiFed = design::state_feedback(kFed, kTs, design::LQRCost{.Q = Matrix{{1.0}}, .R = 0.1}, design::KalmanNoise{.Q = Matrix{{1.0}}, .R = 1e-4}, design::IntegralAction{.Q = 100.0});
constexpr auto kLqgiBoth = design::state_feedback(kCartBoth, kTs, kCost, design::KalmanNoise{.Q = diag(0.0, 1.0), .R = diag(1e-5, 1e-3)}, design::IntegralAction{.Q = 1e3, .outputs = {0}}, design::TrackedOutputs{0});
constexpr auto kAdrc = design::adrc(kLag, kTs, design::ADRCSpec{.bandwidth = 30.0, .observer_bandwidth = 150.0});
constexpr auto kSmith = design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 0.1}, kTs, design::InputDelay<6>{4.4e-3});
constexpr auto kSmithNow = design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 0.1}, kTs, design::InputDelay<2>{0.4e-3});

// the terms
constexpr auto kDob = design::dob<2>(kLag, kTs, design::DOBSpec{.bandwidth = 100.0});
constexpr auto kDobCart = design::dob(kCart, kTs, design::DOBSpec{.bandwidth = 50.0});
constexpr auto kPr = design::pr(design::PRSpec{.Kp = 0.0, .Ki = 40.0, .frequency = 50.0, .bandwidth = 1.0}, kTs);
constexpr auto kLagTerm = design::lag(design::LagSpec{.crossover = 20.0, .dc_gain_boost = 5.0}, kTs);
constexpr auto kSmooth = design::lowpass_1st({.cutoff = 20.0}, kTs);

// A repetitive controller's states are its period's samples, whose number no type has: a sum with one has no block.
constexpr auto kRep = design::augment(kPi, design::repetitive<24>({.frequency = 50.0}, kTs));
static_assert(kRep.success && !design::detail::has_block<std::remove_cv_t<decltype(kRep)>> && design::detail::has_block<decltype(design::augment(kPi, kPr))>);

/** @brief A signal with no pattern, in ±1. */
double noise(size_t k, size_t channel) { return std::sin((1.7 * static_cast<double>(k * k)) + (static_cast<double>(channel) * 0.9)); }

/** @brief The largest difference between the block of @p res and @p tick(r, z) on inputs with no pattern, relative to the largest command. */
template<typename R, typename Tick>
double apart(const R& res, Tick tick) {
    REQUIRE(res.status == design::DesignStatus::ok);
    const auto       ss = res.to_state_space();
    constexpr size_t NZ = decltype(ss)::inputs - 1;
    CHECK(ss.Ts == kTs);
    ColVec<decltype(ss)::states> x{};
    double                       worst = 0.0;
    double                       size = 0.0;
    for (size_t k = 0; k < 400; ++k) {
        ColVec<1 + NZ> in{};
        ColVec<NZ>     z{};
        in[0] = noise(k, 0);
        for (size_t i = 0; i < NZ; ++i) {
            in[i + 1] = z[i] = 0.1 * noise(k, i + 1);
        }
        const double u = ColVec<1>((ss.C * x) + (ss.D * in))[0];
        const double ticked = tick(in[0], z);
        worst = std::max(worst, std::abs(u - ticked));
        size = std::max(size, std::abs(ticked));
        x = (ss.A * x) + (ss.B * in);
    }
    REQUIRE(size > 0.1);
    return worst / size;
}

/** @brief The tick of the sum @p res on the one output it reads. */
template<typename R>
auto on_output(const R& res) {
    return [law = Sum{res}](double r, const auto& z) mutable { return law.step(r, z[0]); };
}

/** @brief The tick of the sum @p res, whose law reads z and whose terms read z's first entry. */
template<typename R>
auto on_both(const R& res) {
    return [law = Sum{res}](double r, const auto& z) mutable { return law.step(r, z[0], z); };
}

constexpr double kTol = 1e-9;

} // namespace

TEST_SUITE("sum in a loop") {
    TEST_CASE("a disturbance observer's block is its tick, from the input and the reading to the estimate") {
        const auto check = [](const auto& res) {
            REQUIRE(res.success);
            const auto                   ss = res.to_state_space();
            ColVec<decltype(ss)::states> x{};
            DOB                          dob{res};
            double                       worst = 0.0;
            double                       size = 0.0;
            for (size_t k = 0; k < 400; ++k) {
                const double y = noise(k, 1);
                const double u = dob.step(y, noise(k, 0)); // the input over the period after the reading
                const auto   in = ColVec{u, y};
                const double d = ColVec<1>((ss.C * x) + (ss.D * in))[0];
                worst = std::max(worst, std::abs(d - dob.disturbance_estimate()));
                size = std::max(size, std::abs(d));
                x = (ss.A * x) + (ss.B * in);
            }
            CHECK(worst < kTol * size);
        };
        check(kDob);
        check(kDobCart);
        check(design::dob<3>(kLag, kTs, design::DOBSpec{.bandwidth = 10.0}));

        // constant-evaluated: at rest under u = −1 the plant at 1 less a load of 2 reads as d̂ = 2
        constexpr auto   kBlock = kDob.to_state_space();
        constexpr auto   kRest = *mat::solve(Matrix<3, 3>::identity() - kBlock.A, Matrix<3, 1>(kBlock.B * ColVec{-1.0, 1.0}));
        constexpr double kEstimate = ((kBlock.C * kRest) + (kBlock.D * ColVec{-1.0, 1.0}))(0, 0);
        static_assert(damp::abs(kEstimate - 2.0) < 1e-9);
        CHECK(design::dob(kLag, kTs, design::DOBSpec{.bandwidth = -1.0}).to_state_space().A.norm() == 0.0); // a failed design's block is zeros
    }

    TEST_CASE("the block of a law with terms is its tick, an estimator or a model in the law told of the whole input") {
        const auto one = [](const auto& res) { CHECK(apart(res, on_output(res)) < kTol); };
        one(design::augment(kPi, kDob));
        one(design::augment(kPi, kLagTerm, kDob, kPr));
        one(design::augment(kLqg, kPr));
        one(design::augment(kLqgLoad, kPr));
        one(design::augment(kLqgi, kPr, kDobCart));
        one(design::augment(kLqgiLate, kPr));
        one(design::augment(kLqgiFed, kPr));
        one(design::augment(kAdrc, kPr));
        one(design::augment(kSmith, kPr, kDob));
        one(design::augment(kSmithNow, kPr));

        const auto both = [](const auto& res) { CHECK(apart(res, on_both(res)) < kTol); };
        both(design::augment(kLqi, kPr, kDobCart));
        both(design::augment(kLqgiBoth, kPr, kDobCart));
    }

    TEST_CASE("the block of a feedforward beside a law, and of a sum in a sum") {
        const auto gain = design::feedforward(kLqi, 0.5);
        CHECK(apart(gain, [law = Sum{gain}](double r, const auto& z) mutable { return law.step(r, z); }) < kTol);
        const auto filter = design::feedforward(kLqgi, kSmooth);
        CHECK(apart(filter, on_output(filter)) < kTol);
        const auto nested = design::feedforward(design::augment(kLqgi, kDobCart), kSmooth);
        CHECK(apart(nested, on_output(nested)) < kTol);
        const auto terms = design::augment(design::feedforward(kLqgi, 0.5), kPr, kDobCart);
        CHECK(apart(terms, on_output(terms)) < kTol);
    }

    TEST_CASE("close_loop on a sum is its law ticked on the plant, on a reading and on the state") {
        const auto run = [](const auto& plant, const auto& res, auto tick, size_t ticks) {
            const auto model = design::close_loop(plant, res, design::InnerTicks{ticks});
            REQUIRE(model.status == design::DesignStatus::ok);
            const auto                                                            sys = *discretize(plant, kTs);
            ColVec<std::remove_cvref_t<decltype(plant)>::states>                  x{};
            ColVec<std::remove_cvref_t<decltype(model.to_state_space())>::states> xm{};
            double                                                                worst = 0.0;
            for (size_t k = 0; k < 100; ++k) {
                worst = std::max(worst, std::abs(ColVec<1>(sys.C * x)[0] - ColVec<1>(model.loop.C * xm)[0]));
                const double r = noise(k, 0);
                for (size_t n = 0; n < ticks; ++n) {
                    x = (sys.A * x) + (sys.B * tick(r, ColVec<1>(sys.C * x)[0], x));
                }
                xm = (model.loop.A * xm) + (model.loop.B * r);
            }
            CHECK(worst < 1e-9);
        };
        const auto on_y = [](const auto& res) { return [law = Sum{res}](double r, double y, const auto& /*x*/) mutable { return law.step(r, y); }; };
        const auto on_x = [](const auto& res) { return [law = Sum{res}](double r, double y, const auto& x) mutable { return law.step(r, y, x); }; };

        const auto pi = design::augment(kPi, kDob, kPr);
        run(kLag, pi, on_y(pi), 1);
        run(kLag, pi, on_y(pi), 4);
        const auto lqgi = design::feedforward(design::augment(kLqgi, kDobCart), kSmooth);
        run(kCart, lqgi, on_y(lqgi), 3);
        const auto lqi = design::augment(kLqi, kDobCart);
        run(kCart, lqi, on_x(lqi), 3);

        // The terms beside a law on the state read y, whose feedthrough the state does not show.
        auto fed = kCart;
        fed.D(0, 0) = 0.1;
        CHECK(design::close_loop(fed, lqi).status == design::DesignStatus::invalid_parameter);
        CHECK(design::loop_margins(fed, lqi).status == design::DesignStatus::invalid_parameter);
        CHECK(design::loop_margins(fed, kLqi).success); // the law alone reads no y
    }

    TEST_CASE("the closed loop of a sum about a point rests there, with the law's reference at the output's value") {
        const auto lin = design::linearize(
            [](const auto& x, const auto& u) { return ColVec{x[1], (-5.0 * x[1]) - (30.0 * damp::sin(x[0])) + (20.0 * u[0])}; },
            [](const auto& x, const auto& /*u*/) { return ColVec{x[0]}; },
            design::OperatingPoint{.x = {0.5, 0.0}, .u = {1.5 * damp::sin(0.5)}, .y = {0.5}}
        );
        REQUIRE(lin.at_rest());
        const auto dob = design::dob(lin.to_state_space(), kTs, design::DOBSpec{.bandwidth = 50.0});
        const auto check = [&](const auto& res) {
            const auto model = design::close_loop(lin, res);
            REQUIRE(model.status == design::DesignStatus::ok);
            CHECK(model.operating_point.u[0] == doctest::Approx(0.5));
            CHECK(model.operating_point.y[0] == doctest::Approx(0.5));
        };
        const auto lqgi = design::state_feedback(lin, kTs, kCost, kNoise, design::IntegralAction{.Q = 1e3});
        check(design::augment(lqgi, dob));
        check(design::feedforward(lqgi, 0.5));
        const auto shape = design::LoopShape{.crossover = 20.0, .mode = PIDMode::PID};
        check(design::augment(design::pid(lin, kTs, shape), dob));
        // A law about no point has its own states, the observer's too, where the sum gives u_op at y_op.
        const auto plain = design::augment(design::pid(lin.to_state_space(), kTs, shape), dob);
        check(plain);
        const auto model = design::close_loop(lin, plain);
        const auto block = plain.to_state_space();
        const auto xc = mat::segment<decltype(block)::states>(model.operating_point.x, 2);
        CHECK(ColVec<1>((block.C * xc) + (block.D * ColVec{0.5, 0.5}))[0] == doctest::Approx(1.5 * std::sin(0.5)));
    }

    TEST_CASE("loop_margins of a sum are the ones the closed loop has, and a feedforward leaves its law's") {
        const auto check = [](const auto& plant, const auto& res) {
            const auto m = design::loop_margins(plant, res);
            REQUIRE(m.status == design::DesignStatus::ok);
            REQUIRE(m.gain_margin_db < 60.0);
            for (const double off : {-0.02, 0.02}) { // a gain that short of the edge holds, and past it does not
                auto louder = plant;
                louder.B *= damp::pow(10.0, (m.gain_margin_db + off) / 20.0);
                CHECK(design::close_loop(louder, res).success == (off < 0.0));
            }
            return m;
        };
        const auto alone = check(kLag, kPi);
        const auto observed = check(kLag, design::augment(kPi, kDob));
        CHECK(observed.gain_margin_db < alone.gain_margin_db);
        CHECK(observed.phase_margin < alone.phase_margin - 5.0); // what the terms cost, which the law's own design does not say
        static_cast<void>(check(kCart, design::augment(kLqgi, kDobCart)));
        static_cast<void>(check(kCart, design::augment(kLqi, kDobCart)));

        const auto forward = design::loop_margins(kLag, design::feedforward(kPi, kSmooth));
        CHECK(forward.phase_margin == doctest::Approx(alone.phase_margin).epsilon(1e-6));
        CHECK(forward.gain_margin_db == doctest::Approx(alone.gain_margin_db).epsilon(1e-6));

        // a step test's lag, its dead time no states of the loop, against the same delay as states
        const auto exact = design::loop_margins(design::FOPDT{.K = 1.0, .L = 3e-3, .tau = 0.1}, design::augment(kPi, kDob));
        const auto states = design::loop_margins(kLag, design::augment(kPi, kDob), design::InputDelay<3>{3e-3});
        REQUIRE(exact.status == design::DesignStatus::ok);
        CHECK(exact.phase_margin == doctest::Approx(states.phase_margin).epsilon(1e-6));
        CHECK(exact.gain_margin_db == doctest::Approx(states.gain_margin_db).epsilon(1e-6));

        constexpr auto kInFloat = design::loop_margins(damp::as<float>(kLag), design::augment(kPi, kDob).as<float>());
        static_assert(kInFloat.success);
        CHECK(static_cast<double>(kInFloat.phase_margin) == doctest::Approx(observed.phase_margin).epsilon(1e-3));
    }

    TEST_CASE("a cascade runs on the closed loop of a sum, its Separation measured") {
        static constexpr auto kInner = design::close_loop(kLag, design::augment(kPi, kDob), design::InnerTicks{5});
        static constexpr auto kOuter = design::pid(kInner, design::LoopShape{.crossover = 20.0, .mode = PIDMode::PI});
        static constexpr auto kDrive = design::cascade(kOuter, kInner, design::Separation{.min_ratio = 2.0});
        static_assert(kDrive.success);
        constexpr auto kAlone = design::close_loop(kLag, kPi, design::InnerTicks{5}); // whose loop is the slower one without the observer
        CHECK(design::cascade(kOuter, kAlone, design::Separation{.min_ratio = 2.0}).status == design::DesignStatus::margins_not_met);
        Law<kDrive, double> drive;
        const auto          sys = *discretize(kLag, kTs);
        double              y = 0.0;
        for (size_t k = 0; k < 5000; ++k) {
            y = (sys.A(0, 0) * y) + (sys.B(0, 0) * (drive.step(1.0, y, y) + 0.3)); // under a load
        }
        CHECK(y == doctest::Approx(1.0));
    }
}
