// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_disturbance_units.cpp
 * @brief Every disturbance_estimate() on one plant under one load: what adds to u, in u's units, a number
 *        for one disturbance, so that u − d̂ cancels it (#587). And whether a load can be estimated at all,
 *        whatever the units it comes in (#819)
 */

#include <type_traits>

#include "damp/control.hpp"
#include "doctest.h"

using namespace damp;

namespace {

constexpr double     kTs = 1e-3;
constexpr double     kLoad = -0.6; // what the plant receives beside u, in u's units
constexpr StateSpace kPlant{.A = Matrix{{-10.0}}, .B = Matrix{{100.0}}, .C = Matrix{{1.0}}};
constexpr StateSpace kStep = *discretize(kPlant, kTs);

constexpr design::KalmanNoise kNoise{.Q = 1.0, .R = 1e-4};
constexpr design::LQRCost     kCost{.Q = 1.0, .R = 1.0};

constexpr auto kEso = design::eso(kPlant, kTs, design::ESOSpec{.bandwidth = 100.0});
constexpr auto kAdrc = design::adrc(kPlant, kTs, design::ADRCSpec{.bandwidth = 20.0, .observer_bandwidth = 100.0});
constexpr auto kDob = design::dob<1>(kPlant, kTs, design::DOBSpec{.bandwidth = 100.0});
constexpr auto kInnovationDob = design::innovation_dob({.bandwidth = 100.0}, kTs);
constexpr auto kKalman = design::kalman(kPlant, kTs, kNoise, design::InputDisturbance{.walk = 10.0});
constexpr auto kObserver = design::observer(kPlant, kTs, design::ObserverPoles{-80.0, -100.0}, design::InputDisturbance{});
constexpr auto kMhe = design::mhe<4>(kPlant, kTs, kNoise, design::InputDisturbance{.walk = 10.0});
constexpr auto kLqg = design::state_feedback(kPlant, kTs, kCost, kNoise, design::InputDisturbance{.walk = 10.0});
constexpr auto kMpc = design::mpc<10, 3>(kPlant, kTs, design::MPCCost{.Qy = 1.0, .Rdu = 0.1}, kNoise, design::InputDisturbance{.walk = 10.0});

/** @brief 5 s of the plant under kLoad, `tick(y, u_last)` giving each period's u; the output it ends at. */
template<typename T, typename Tick>
double settle(Tick tick) {
    double y = 0.0;
    double u = 0.0;
    for (int k = 0; k < 5000; ++k) {
        u = static_cast<double>(tick(static_cast<T>(y), static_cast<T>(u)));
        y = (kStep.A(0, 0) * y) + (kStep.B(0, 0) * (u + kLoad));
    }
    return y;
}

/** @brief A cart of @p m kg pushed by a force in N, its position read. */
template<typename T>
constexpr StateSpace<2, 1, 1, T> cart(double m) {
    return damp::as<T>(StateSpace{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0 / m}}, .C = Matrix{{1.0, 0.0}}});
}

/** @brief A mass on a spring and a damper, its velocity read: a constant force leaves no trace in it (a zero at DC). */
template<typename T>
constexpr StateSpace<2, 1, 1, T> sprung(double m) {
    return damp::as<T>(StateSpace{.A = Matrix{{0.0, 1.0}, {-400.0, -8.0}}, .B = Matrix{{0.0}, {1.0 / m}}, .C = Matrix{{0.0, 1.0}}});
}

/** @brief @p x² in T, as a 1×1 weight. */
template<typename T>
constexpr Matrix<1, 1, T> squared(double x) {
    return damp::as<T>(Matrix{{x * x}});
}

template<typename T>
constexpr auto kReadings = design::KalmanNoise{.Q = damp::as<T>(diag(0.0, 1e-2)), .R = squared<T>(1e-3)};

template<typename T>
constexpr auto load_filter(const StateSpace<2, 1, 1, T>& plant, double m, double Ts) {
    return design::kalman(plant, static_cast<T>(Ts), kReadings<T>, design::InputDisturbance{.walk = squared<T>(0.1 * m)});
}

} // namespace

TEST_SUITE("Disturbance units") {
    TEST_CASE_TEMPLATE("every estimator and law reads one load alike: added to u, in u's units, as a number", T, float, double) {
        constexpr double kTol = std::is_same_v<T, float> ? 1e-4 : 1e-8;
        constexpr T      kHeld = static_cast<T>(0.7);

        const auto reads = [&](const auto& estimator, double expected) {
            const auto d_hat = estimator.disturbance_estimate();
            static_assert(std::is_same_v<decltype(d_hat), const T>);
            CHECK(static_cast<double>(d_hat) == doctest::Approx(expected).epsilon(kTol));
        };

        //! The estimators that model the plant: the load itself.
        SUBCASE("DOB") {
            DOB dob{damp::as<T>(kDob)};
            (void)settle<T>([&](T y, T) {
                (void)dob.step(y, kHeld);
                dob.back_calculate(kHeld); // d̂ is only read
                return kHeld;
            });
            reads(dob, kLoad);
        }
        SUBCASE("InnovationDOB") {
            InnovationDOB dob{damp::as<T>(kInnovationDob)};
            const T       a = static_cast<T>(kStep.A(0, 0));
            const T       b = static_cast<T>(kStep.B(0, 0));
            T             y_last{0};
            (void)settle<T>([&](T y, T u_last) {
                dob.update((a * y_last / b) + u_last + dob.disturbance_estimate(), y / b);
                y_last = y;
                return kHeld;
            });
            reads(dob, kLoad);
        }
        SUBCASE("KalmanFilter") {
            KalmanFilter filter{damp::as<T>(kKalman)};
            (void)settle<T>([&](T y, T u_last) {
                filter.step(y, u_last);
                return kHeld;
            });
            reads(filter, kLoad);
        }
        SUBCASE("FixedGainObserver") {
            FixedGainObserver observer{damp::as<T>(kObserver)};
            (void)settle<T>([&](T y, T u_last) {
                (void)observer.step(y, u_last);
                return kHeld;
            });
            reads(observer, kLoad);
        }
        SUBCASE("MHE") {
            MHE estimator{damp::as<T>(kMhe)};
            (void)settle<T>([&](T y, T u_last) {
                (void)estimator.step(y, u_last);
                return kHeld;
            });
            reads(estimator, kLoad);
        }
        SUBCASE("LQG") {
            LQG law{damp::as<T>(kLqg)};
            CHECK(settle<T>([&](T y, T) { return law.step(T{1}, y); }) == doctest::Approx(1.0).epsilon(kTol));
            reads(law, kLoad);
        }
        SUBCASE("MPC") {
            MPC law{damp::as<T>(kMpc)};
            CHECK(settle<T>([&](T y, T) { return law.step(T{1}, y); }) == doctest::Approx(1.0).epsilon(kTol));
            reads(law, kLoad);
        }

        //! The ones that take the plant for y' = f + b₀u: f holds −10y too, so d̂ = f/b₀ is the load less y/10.
        SUBCASE("ESO") {
            ESO          eso{damp::as<T>(kEso)};
            const double y_end = settle<T>([&](T y, T u_last) {
                eso.step(y, u_last);
                return kHeld;
            });
            reads(eso, kLoad - (y_end / 10.0));
            CHECK(static_cast<double>(eso.state()[1]) == doctest::Approx((100.0 * kLoad) - (10.0 * y_end)).epsilon(kTol)); // f̂, in y's units per second
        }
        SUBCASE("ADRC") {
            ADRC law{damp::as<T>(kAdrc)};
            CHECK(settle<T>([&](T y, T) { return law.step(T{1}, y); }) == doctest::Approx(1.0).epsilon(kTol));
            reads(law, kLoad - 0.1);
        }
    }

    TEST_CASE_TEMPLATE("u − d̂ cancels the load on an ESO, on members and on a Law's constants", T, float, double) {
        ESO          dense{damp::as<T>(kEso)};
        Law<kEso, T> constant;
        const auto   cancelled = [](auto& eso) {
            return settle<T>([&](T y, T u_last) {
                eso.step(y, u_last);
                return static_cast<T>(-eso.disturbance_estimate() + (T{20} * (T{1} - y) / T{100})); // y' = 20(1 − y)
            });
        };
        const double tol = std::is_same_v<T, float> ? 1e-4 : 1e-8;
        CHECK(cancelled(dense) == doctest::Approx(1.0).epsilon(tol));
        CHECK(cancelled(constant) == doctest::Approx(1.0).epsilon(tol));
    }

    TEST_CASE_TEMPLATE("a load on a cart is estimated whatever the cart weighs, by every design (#819)", T, float, double) {
        constexpr double kEach = std::is_same_v<T, float> ? 2e-2 : 1e-6;
        for (const double Ts : {1e-2, 1e-3}) {
            const auto one = load_filter(cart<T>(1.0), 1.0, Ts);
            REQUIRE(one.success);
            for (const double m : {1e-4, 1e2, 1e4, 1e6, 1e8}) { // under float's tolerance from 1e4 kg on
                CAPTURE(m);
                CAPTURE(Ts);
                const auto res = load_filter(cart<T>(m), m, Ts);
                REQUIRE(res.status == design::DesignStatus::ok);
                CHECK(static_cast<double>(res.L(2, 0)) / m == doctest::Approx(static_cast<double>(one.L(2, 0))).epsilon(kEach)); // the same filter, d in N

                const design::InputDisturbance load{.walk = squared<T>(0.1 * m)};
                const design::LQRCost          lqr{.Q = Matrix<2, 2, T>::identity(), .R = squared<T>(1.0 / m)};
                const design::MPCCost          mpc{.Qy = squared<T>(1.0), .Rdu = squared<T>(1.0 / m)};
                CHECK(design::state_feedback(cart<T>(m), static_cast<T>(Ts), lqr, kReadings<T>, load).status == design::DesignStatus::ok);
                CHECK(design::mpc<10, 3>(cart<T>(m), static_cast<T>(Ts), mpc, kReadings<T>, load).status == design::DesignStatus::ok);
            }
        }
        static_assert(load_filter(cart<T>(1e6), 1e6, 1e-3).success);
    }

    TEST_CASE_TEMPLATE("a load that a reading holds nothing of at rest is refused in any units, at 10 kHz too (#819)", T, float, double) {
        for (const double Ts : {1e-2, 1e-3, 1e-4}) {
            for (const double m : {1e-6, 1.0, 1e6}) {
                CAPTURE(m);
                CAPTURE(Ts);
                CHECK(load_filter(sprung<T>(m), m, Ts).status == design::DesignStatus::not_detectable);
                auto position = sprung<T>(m); // which the force does move at rest
                position.C = cart<T>(m).C;
                CHECK(load_filter(position, m, Ts).status == design::DesignStatus::ok);
            }
        }
        static_assert(load_filter(sprung<T>(1.0), 1.0, 1e-4).status == design::DesignStatus::not_detectable);
    }

    TEST_CASE("one disturbance is a number, several a ColVec, and ColVec{d̂} is the vector of either") {
        constexpr StateSpace kTwo{.A = diag(-10.0, -5.0), .B = diag(100.0, 50.0), .C = Matrix<2, 2>::identity()};
        constexpr auto       kRes = design::kalman(kTwo, kTs, design::KalmanNoise{.Q = diag(1.0, 1.0), .R = diag(1e-4, 1e-4)}, design::InputDisturbance{.walk = diag(10.0, 10.0)});
        KalmanFilter         two{kRes};
        KalmanFilter         one{kKalman};
        MHE                  window{kMhe};
        MHE                  windows{design::mhe<2>(kTwo, kTs, design::KalmanNoise{.Q = diag(1.0, 1.0), .R = diag(1e-4, 1e-4)}, design::InputDisturbance{.walk = diag(10.0, 10.0)})};
        static_assert(std::is_same_v<decltype(windows.disturbance_estimate()), ColVec<2>>);
        static_assert(std::is_same_v<decltype(window.disturbance_estimate()), double>);
        REQUIRE(window.set_state(ColVec{0.0, 0.25}));
        REQUIRE(windows.set_state(ColVec{0.0, 0.0, 0.25, 0.5}));
        static_assert(std::is_same_v<decltype(two.disturbance_estimate()), ColVec<2>>);
        static_assert(std::is_same_v<decltype(one.disturbance_estimate()), double>);
        REQUIRE(one.set_state(ColVec{0.0, 0.25}));
        REQUIRE(two.set_state(ColVec{0.0, 0.0, 0.25, 0.5}));
        const auto last = []<size_t N>(const ColVec<N>& d) { return d(N - 1); }; // code over the number of disturbances
        CHECK(last(ColVec{one.disturbance_estimate()}) == 0.25);
        CHECK(last(ColVec{two.disturbance_estimate()}) == 0.5);
        CHECK(last(ColVec{window.disturbance_estimate()}) == 0.25);
        CHECK(last(ColVec{windows.disturbance_estimate()}) == 0.5);
    }
}
