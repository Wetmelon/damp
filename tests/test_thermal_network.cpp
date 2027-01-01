// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <cmath>
#include <cstddef>

#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/thermal/network.hpp"
#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"

using namespace damp;

TEST_SUITE("Cauer ambient thermal SS") {

    TEST_CASE("single-node steady state is Tamb + P*R") {
        constexpr double R = 0.8;
        constexpr double C = 0.02;
        constexpr double P = 10.0;
        constexpr double Tamb = 40.0;
        constexpr double Ts = 1e-3;

        const auto sys = *discretize(
            *thermal::cauer_ambient_network<0>(damp::array{R}, damp::array{C}), Ts, DiscretizationMethod::ZOH
        );

        ColVec<1, double>       x{Tamb}; // start at ambient
        const ColVec<2, double> u{P, Tamb};
        for (int k = 0; k < 100000; ++k) {
            x = sys.A * x + sys.B * u;
        }
        const double y = (sys.C * x)(0, 0);
        CHECK(y == doctest::Approx(Tamb + P * R).epsilon(1e-6));
    }

    TEST_CASE("multi-stage steady state Tj = Tamb + P*sum(R)") {
        constexpr double P = 50.0;
        constexpr double Tamb = 25.0;
        constexpr double Ts = 1e-4;
        const auto       sys = *discretize(
            *thermal::cauer_ambient_network<0>(damp::array{0.2, 0.3, 0.1}, damp::array{0.005, 0.02, 0.05}),
            Ts,
            DiscretizationMethod::ZOH
        );

        ColVec<3, double> x{};
        for (size_t i = 0; i < 3; ++i) {
            x[i] = Tamb;
        }
        const ColVec<2, double> u{P, Tamb};
        for (int k = 0; k < 200000; ++k) {
            x = sys.A * x + sys.B * u;
        }
        CHECK(x[0] == doctest::Approx(Tamb + P * (0.2 + 0.3 + 0.1)).epsilon(1e-5));
        // Case end (node 2) sits one stage above ambient.
        CHECK(x[2] == doctest::Approx(Tamb + P * 0.1).epsilon(1e-5));
    }

    TEST_CASE("the nodes named are the outputs, the junction without any") {
        constexpr auto junc = *thermal::cauer_ambient_network<0>(damp::array{0.4, 0.6}, damp::array{0.02, 0.1});
        constexpr auto case_ntc = *thermal::cauer_ambient_network<1>(damp::array{0.4, 0.6}, damp::array{0.02, 0.1});
        static_assert(junc.C(0, 0) == 1.0);
        static_assert(junc.C(0, 1) == 0.0);
        static_assert(case_ntc.C(0, 0) == 0.0);
        static_assert(case_ntc.C(0, 1) == 1.0);
        static_assert((*thermal::cauer_ambient_network(damp::array{0.4, 0.6}, damp::array{0.02, 0.1})).C == junc.C);
        constexpr auto both = *thermal::cauer_ambient_network<1, 0>(damp::array{0.4, 0.6}, damp::array{0.02, 0.1});
        static_assert(both.C(0, 1) == 1.0 && both.C(1, 0) == 1.0 && both.C(0, 0) == 0.0);
        CHECK(junc.is_continuous());
        CHECK(case_ntc.B(0, 0) == doctest::Approx(1.0 / 0.02));
        CHECK(case_ntc.B(1, 1) == doctest::Approx((1.0 / 0.6) / 0.1));
    }

    TEST_CASE("every node listed outputs every node temperature") {
        constexpr auto sys = *thermal::cauer_ambient_network<0, 1>(damp::array{0.5, 0.5}, damp::array{0.01, 0.05});
        static_assert(sys.C(0, 0) == 1.0);
        static_assert(sys.C(1, 1) == 1.0);
        static_assert(sys.C(0, 1) == 0.0);
        CHECK(sys.B(0, 0) == doctest::Approx(100.0)); // 1/C0
    }

    TEST_CASE("invalid R or C is refused") {
        static_assert(!thermal::cauer_ambient_network<0>(damp::array{0.5}, damp::array{0.0}));
        static_assert(!thermal::cauer_ambient_network<0>(damp::array{0.0}, damp::array{0.01}));
        static_assert(!thermal::cauer_ambient_network(damp::array{0.5}, damp::array{-1.0}));
    }

    TEST_CASE("ambient form is constexpr") {
        constexpr auto sys = *thermal::cauer_ambient_network<0>(damp::array{0.5}, damp::array{0.01});
        static_assert(sys.is_continuous());
        static_assert(sys.B(0, 0) == 100.0);
        static_assert(sys.B(0, 1) == 200.0); // 1/(R C) = 1/(0.5*0.01)
    }
}

TEST_SUITE("Thermal Kalman observer") {

    TEST_CASE("KF observer tracks junction under correct model") {
        constexpr double Ts = 1e-3;
        constexpr double P = 20.0;
        constexpr double Tamb = 30.0;

        const auto cont = *thermal::cauer_ambient_network<1>( // measure case
            damp::array{0.4, 0.6}, damp::array{0.02, 0.08}
        );
        const auto plant = *discretize(cont, Ts, DiscretizationMethod::ZOH);
        const auto kf_res = design::kalman(cont, Ts, design::KalmanNoise{.Q = diag(50.0, 50.0), .R = 0.25});
        REQUIRE(kf_res.success);

        FixedGainObserver obs{kf_res};
        REQUIRE(obs.reset(ColVec<2, double>{Tamb, Tamb}));

        // True plant = same dynamics; measure case (node 1).
        ColVec<2, double>       x_true{Tamb, Tamb};
        const ColVec<2, double> u{P, Tamb};
        double                  err_sum = 0.0;
        constexpr int           Nsteps = 5000;
        for (int k = 0; k < Nsteps; ++k) {
            x_true = plant.A * x_true + plant.B * u;
            const double y_case = x_true[1];
            obs.predict(u);
            obs.update(ColVec<1, double>{y_case});
            err_sum += std::abs(obs.state()[0] - x_true[0]);
        }
        const double mean_err = err_sum / static_cast<double>(Nsteps);
        // After settling, junction error should be small (exact model, clean y).
        CHECK(mean_err < 0.5);
        CHECK(obs.state()[0] == doctest::Approx(x_true[0]).epsilon(1e-2));
    }

    TEST_CASE("KF reduces junction error vs open-loop when model R is wrong") {
        constexpr double Ts = 1e-3;
        constexpr double P = 20.0;
        constexpr double Tamb = 35.0;
        constexpr double R_true = 1.0;
        constexpr double R_model = 0.6;
        constexpr double Cth = 0.05;

        const auto plant = *discretize(
            *thermal::cauer_ambient_network<0>(damp::array{R_true}, damp::array{Cth}), Ts, DiscretizationMethod::ZOH
        );
        const auto cont = *thermal::cauer_ambient_network<0>(damp::array{R_model}, damp::array{Cth});
        const auto model = *discretize(cont, Ts, DiscretizationMethod::ZOH);
        const auto kf_res = design::kalman(cont, Ts, design::KalmanNoise{.Q = 1000.0, .R = 0.25});
        REQUIRE(kf_res.success);

        FixedGainObserver obs{kf_res};
        REQUIRE(obs.reset(ColVec<1, double>{Tamb}));

        ColVec<1, double>       x_ol{Tamb};
        ColVec<1, double>       x_true{Tamb};
        const ColVec<2, double> u_true{P, Tamb};
        const ColVec<2, double> u_model{P, Tamb};

        double        err_ol = 0.0;
        double        err_kf = 0.0;
        constexpr int Nsteps = 8000;
        constexpr int burn = 2000;

        for (int k = 0; k < Nsteps; ++k) {
            x_true = plant.A * x_true + plant.B * u_true;
            x_ol = model.A * x_ol + model.B * u_model;

            obs.predict(u_model);
            obs.update(ColVec<1, double>{x_true[0]}); // junction NTC

            if (k >= burn) {
                err_ol += std::abs(x_ol[0] - x_true[0]);
                err_kf += std::abs(obs.state()[0] - x_true[0]);
            }
        }

        const double n = static_cast<double>(Nsteps - burn);
        err_ol /= n;
        err_kf /= n;

        // Open-loop bias ≈ P*(R_true − R_model) = 8 K; KF should nearly kill it.
        CHECK(err_ol > 4.0);
        CHECK(err_kf < err_ol * 0.25);
        CHECK(err_kf < 1.0);
    }

    TEST_CASE("the header's example: a junction filter from the case reading, at compile time") {
        constexpr double kTs = 1e-3;
        constexpr auto   cont = *thermal::cauer_ambient_network<1>(damp::array{0.4, 0.6}, damp::array{0.02, 0.1});
        constexpr auto   kf = design::kalman(cont, kTs, design::KalmanNoise{.Q = diag(10.0, 1.0), .R = 1.0});
        static_assert(kf.success);
        static constinit FixedGainObserver obs{kf.as<float>()};
        obs.predict(ColVec<2, float>{10.0f, 25.0f});
        obs.update(ColVec<1, float>{25.0f});
        CHECK(obs.valid());
    }
}
