// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)


#include <cmath>

#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/update_status.hpp"
#include "damp/identification/rls.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "nonfinite.hpp"
#include "ulps.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"

using namespace damp;
using design::DesignStatus;
using design::InitialEstimate;
using design::ParameterLimits;

namespace {

constexpr double kTs = 1e-3;

/** @brief The memory τ whose forgetting factor at kTs is @p lambda: λ = e^{−Ts/τ}. */
constexpr double memory_for(double lambda) {
    return -kTs / damp::log(lambda);
}

//! #258: the estimate takes one pair of braces, as Poles{…} does, the scalar its first entry's (an
//! integer's double); {{…}} still deduces, the scalar its entries'. Here, in a function template
//! and in a generic lambda (clang's llvm/llvm-project#114870 case: a guide deduces there).
constexpr InitialEstimate kFlat{2.0, 7.0};
static_assert(damp::is_same_v<decltype(kFlat), const InitialEstimate<2>> && kFlat.values[1] == 7.0);
static_assert(damp::is_same_v<decltype(InitialEstimate{1.25f}), InitialEstimate<1, float>> && damp::is_same_v<decltype(InitialEstimate{0, 0.5}), InitialEstimate<2>>);
static_assert(damp::is_same_v<decltype(InitialEstimate{{2.0, 7.0}}), InitialEstimate<2>> && damp::is_same_v<decltype(InitialEstimate{{1, 2}}), InitialEstimate<2, int>>);
static_assert(damp::is_same_v<decltype(InitialEstimate{.values = {1.0f}}), InitialEstimate<1, float>> && damp::is_same_v<decltype(InitialEstimate{}), InitialEstimate<1>>);
static_assert(design::rls<2>({.p0 = 10.0}, kTs, kFlat).theta0[1] == design::rls<2>({.p0 = 10.0}, kTs, InitialEstimate{{2.0, 7.0}}).theta0[1]);

template<typename T>
constexpr bool estimate_deduces_in_a_template() {
    constexpr InitialEstimate flat{T{2}, T{0.5}};
    constexpr InitialEstimate braced{{T{2}, T{0.5}}};
    constexpr InitialEstimate outside{kTs, kTs};
    return damp::is_same_v<decltype(flat), const InitialEstimate<2, T>> && damp::is_same_v<decltype(braced), const InitialEstimate<2, T>> && damp::is_same_v<decltype(outside), const InitialEstimate<2>> && design::rls<2, T>({.p0 = T{10}}, T{1} / T{1024}, flat).theta0[1] == T{0.5};
}
static_assert(estimate_deduces_in_a_template<float>() && estimate_deduces_in_a_template<double>());

constexpr auto kEstimateInALambda = [](auto zero) {
    using T = decltype(zero);
    constexpr InitialEstimate flat{T{2}, T{0.5}};
    return damp::is_same_v<decltype(flat), const InitialEstimate<2, T>>;
};
static_assert(kEstimateInALambda(0.0f) && kEstimateInALambda(0.0));

} // namespace

TEST_SUITE("Recursive Least Squares") {
    TEST_CASE("Scalar RLS converges to the true parameter") {
        RLS<1, double> rls(design::rls<1>({.p0 = 1000.0}, kTs)); // never forgets; a large prior trusts the data

        // y = theta_true * phi, theta_true = 3
        constexpr double theta_true = 3.0;
        for (int k = 1; k <= 50; ++k) {
            const double phi = 0.1 * k;
            rls.update(phi, theta_true * phi);
            REQUIRE(rls.last_status() == UpdateStatus::ok);
        }

        CHECK(rls.state().theta[0] == doctest::Approx(theta_true).epsilon(1e-4));
        CHECK(rls.output(2.0) == doctest::Approx(2.0 * theta_true).epsilon(1e-4));
        CHECK(rls.valid());
        CHECK(rls.last_status() == UpdateStatus::ok);
    }

    TEST_CASE("The forgetting factor is e^(−Ts/τ): the same memory at any sample rate") {
        // A memory left out never forgets, exactly.
        static_assert(design::rls<1>({.p0 = 10.0}, kTs).lambda == 1.0);
        static_assert(design::rls<2>({.p0 = 10.0}, kTs).success);

        constexpr double tau = 0.25;
        const auto       fast = design::rls<1>({.memory = tau}, 1e-3);
        const auto       slow = design::rls<1>({.memory = tau}, 1e-2);
        REQUIRE(fast.success);
        REQUIRE(slow.success);
        CHECK(test::within_ulps(fast.lambda, damp::exp(-1e-3 / tau)));
        // After 0.1 s the past weighs e^(−0.1/τ) at either rate: 100 updates at 1 kHz, 10 at 100 Hz.
        CHECK(test::within_ulps(damp::pow(fast.lambda, 100.0), damp::pow(slow.lambda, 10.0), 256.0));
        CHECK(test::within_ulps(damp::pow(fast.lambda, 100.0), damp::exp(-0.1 / tau), 256.0));
        CHECK(fast.Ts == kTs);
        CHECK(fast.gains.memory == tau);
    }

    TEST_CASE("design::rls refuses what it cannot run, and its runtime is inert") {
        CHECK(design::rls<1>({.memory = 1.0}, 0.0).status == DesignStatus::invalid_sample_time);
        CHECK(design::rls<1>({.memory = 1.0}, -kTs).status == DesignStatus::invalid_sample_time);
        CHECK(design::rls<1>({.memory = 0.0}, kTs).status == DesignStatus::invalid_parameter);
        CHECK(design::rls<1>({.memory = -1.0}, kTs).status == DesignStatus::invalid_parameter);
        CHECK(design::rls<1>({.memory = 1.0, .p0 = 0.0}, kTs).status == DesignStatus::invalid_parameter);
        CHECK(design::rls<1>({.memory = kTs / 1000.0}, kTs).status == DesignStatus::invalid_parameter); // λ = e^(−1000) underflows
        // λ = e^(−95) in float is subnormal, too small to invert: an update scales P by 1/λ, formed where λ is set.
        static_assert(!design::rls<1>(design::RLSGains<float>{.memory = 1.0f, .p0 = 1e-10f}, 95.0f).success);
        CHECK(design::rls<1>({.memory = 1.0}, kTs, ParameterLimits{.lower = {1.0}, .upper = {0.0}}).status == DesignStatus::invalid_parameter);

        const auto refused = design::rls<1>({.memory = -1.0}, kTs);
        CHECK_FALSE(refused.success);
        CHECK_FALSE(static_cast<bool>(refused));
        RLS<1, double> inert(refused);
        CHECK_FALSE(inert.valid());
        inert.update(1.0, 1.0);
        CHECK(inert.last_status() == UpdateStatus::refused);
        CHECK_FALSE(inert.set_gains({.memory = 1.0, .p0 = 1.0}));
        inert.reset();
        CHECK_FALSE(inert.valid()); // reset keeps the failed design inert
        inert.update(1.0, 1.0);
        CHECK(inert.last_status() == UpdateStatus::refused);

        CHECK_FALSE(RLS<2, float>{}.valid()); // no design to run
    }

    TEST_CASE_TEMPLATE("design::rls refuses a value that is not finite, by its bits", T, float, double) {
        const T nan = test::runtime_nan<T>();
        const T inf = test::runtime_inf<T>();
        const T ts = static_cast<T>(kTs);
        for (const T bad : {nan, inf, -inf}) {
            CHECK(design::rls<1>({.memory = T{1}}, bad).status == DesignStatus::invalid_sample_time);
            CHECK(design::rls<1>({.memory = bad}, ts).status == DesignStatus::invalid_parameter);
            CHECK(design::rls<1>({.memory = T{1}, .p0 = bad}, ts).status == DesignStatus::invalid_parameter);
            CHECK(design::rls<1>({.memory = T{1}}, ts, InitialEstimate<1, T>{{bad}}).status == DesignStatus::invalid_parameter);
            CHECK(design::rls<1>({.memory = T{1}}, ts, ParameterLimits<1, T>{.lower = {bad}, .upper = {T{1}}}).status == DesignStatus::invalid_parameter);
        }
    }

    TEST_CASE_TEMPLATE("An update with a regressor or reading that is not finite is refused, θ and P left as they were", T, float, double) {
        const T    nan = test::runtime_nan<T>();
        const T    inf = test::runtime_inf<T>();
        RLS<2, T>  rls(design::rls<2>({.memory = T{1}, .p0 = T{10}}, static_cast<T>(kTs)));
        const auto refused = [&rls](const ColVec<2, T>& phi, T y) { // after a good sample, so the refusal must write the status
            rls.update(ColVec{T{1}, T{0.5}}, T{2});
            REQUIRE(rls.last_status() == UpdateStatus::ok);
            const auto before = rls.state();
            rls.update(phi, y);
            CHECK(rls.last_status() == UpdateStatus::refused);
            CHECK((rls.state().theta - before.theta).norm() == T{0});
            CHECK(test::within_ulps(rls.state().covariance, before.covariance)); // S·Sᵀ, formed at each read
        };
        for (const T bad : {nan, inf}) {
            refused(ColVec{T{1}, T{0.5}}, bad);
            refused(ColVec{bad, T{0.5}}, T{2});
        }
        rls.update(ColVec{T{1}, T{0.5}}, T{2}); // the next finite sample is taken
        CHECK(rls.last_status() == UpdateStatus::ok);
    }

    TEST_CASE("ParameterLimits projects the estimate, and limits() / set_limits() move the box") {
        const auto res = design::rls<1>({.p0 = 1000.0}, kTs, ParameterLimits{.lower = {0.0}, .upper = {1.0}});
        REQUIRE(res.success);
        CHECK(res.limits.parameters.upper(0) == 1.0);
        RLS<1, double> rls(res);
        // True parameter (5) is well above the box → the estimate is clamped.
        for (int k = 1; k <= 50; ++k) {
            const double phi = 0.1 * k;
            rls.update(phi, 5.0 * phi);
            REQUIRE(rls.last_status() == UpdateStatus::ok);
        }
        CHECK(rls.state().theta[0] == 1.0);

        auto lim = rls.limits();
        lim.parameters.upper(0) = 10.0;
        REQUIRE(rls.set_limits(lim));
        for (int k = 1; k <= 200; ++k) {
            const double phi = 0.1 * k;
            rls.update(phi, 5.0 * phi);
            REQUIRE(rls.last_status() == UpdateStatus::ok);
        }
        CHECK(rls.state().theta[0] > 1.0); // free to move past the old bound, toward 5
        CHECK(rls.state().theta[0] <= 5.0);

        auto bad = rls.limits();
        bad.parameters.lower(0) = 20.0; // above its upper end
        CHECK_FALSE(rls.set_limits(bad));
        CHECK(rls.limits().parameters.upper(0) == 10.0); // nothing changed
        bad.parameters.lower(0) = test::runtime_nan<double>();
        CHECK_FALSE(rls.set_limits(bad));
    }

    TEST_CASE("InitialEstimate starts the estimate, projected into the box, and reset() returns to it") {
        const auto res = design::rls<2>({.p0 = 10.0}, kTs, InitialEstimate{{2.0, 7.0}}, ParameterLimits{.upper = {5.0, 5.0}});
        REQUIRE(res.success);
        CHECK(res.theta0[0] == 2.0);
        CHECK(res.theta0[1] == 5.0); // projected
        RLS<2, double> rls(res);
        CHECK(rls.state().theta[1] == 5.0);
        rls.update(ColVec{1.0, 1.0}, 0.0);
        REQUIRE(rls.last_status() == UpdateStatus::ok);
        rls.reset();
        CHECK(rls.state().theta[0] == 2.0);
        CHECK(rls.state().theta[1] == 5.0);
        CHECK(rls.state().covariance(0, 0) == doctest::Approx(10.0)); // (√p₀)²
        CHECK_FALSE(rls.state().initialized);
        CHECK(rls.reset(ColVec{-1.0, 9.0}));
        CHECK(rls.state().theta[0] == -1.0);
        CHECK(rls.state().theta[1] == 5.0);
    }

    TEST_CASE_TEMPLATE("A reset to a θ₀ that is not finite is refused, nothing changed, with ParameterLimits and without (#570)", T, float, double) {
        const auto check = [](auto rls, auto nan, auto inf) { // the box turned a NaN into its lower limit
            using S = decltype(nan);
            rls.update(ColVec{S{T{1}}, S{T{0.5}}}, S{T{0.75}});
            REQUIRE(rls.last_status() == UpdateStatus::ok);
            const auto before = rls.state();
            for (const S bad : {nan, inf}) {
                CHECK_FALSE(rls.reset(ColVec{bad, S{T{1}}}));
                CHECK_FALSE(rls.reset(ColVec{S{T{1}}, bad}));
                CHECK(rls.state().theta == before.theta);
                CHECK(rls.state().covariance == before.covariance);
                CHECK(rls.state().initialized);
            }
            CHECK(rls.reset(decltype(before.theta){}));
            CHECK_FALSE(rls.state().initialized);
        };
        const T    nan = test::runtime_nan<T>();
        const T    inf = test::runtime_inf<T>();
        const auto free = damp::as<T>(design::rls<2>({.p0 = 10.0}, kTs));
        const auto boxed = damp::as<T>(design::rls<2>({.p0 = 10.0}, kTs, ParameterLimits{.lower = {-1.0, -1.0}, .upper = {5.0, 5.0}}));
        check(RLS<2, T>{free}, nan, inf);
        check(RLS<2, T>{boxed}, nan, inf);
        check(RLS<2, damp::complex<T>>{free}, damp::complex<T>{T{0}, nan}, damp::complex<T>{inf, T{0}});
    }

    TEST_CASE("Scalar RLS reset restores the prior") {
        RLS<1, double> rls(design::rls<1>({.p0 = 10.0}, kTs));

        rls.update(1.0, 2.0);
        REQUIRE(rls.last_status() == UpdateStatus::ok);
        REQUIRE(rls.reset(0.5));
        CHECK(rls.state().theta[0] == doctest::Approx(0.5));
        CHECK(rls.state().covariance(0, 0) == doctest::Approx(10.0));
    }

    TEST_CASE("Vector RLS converges to the true parameter vector") {
        RLS<2, double> rls(design::rls<2>({.p0 = 1000.0}, kTs));

        const ColVec theta_true{2.0, -1.0};
        // Persistently exciting regressors.
        for (int k = 0; k < 100; ++k) {
            const double      a = damp::sin(0.3 * k);
            const double      b = damp::cos(0.17 * k);
            ColVec<2, double> phi{a, b};
            const double      y = dot(phi, theta_true);
            rls.update(phi, y);
            REQUIRE(rls.last_status() == UpdateStatus::ok);
        }

        CHECK(rls.state().theta[0] == doctest::Approx(2.0).epsilon(1e-4));
        CHECK(rls.state().theta[1] == doctest::Approx(-1.0).epsilon(1e-4));

        // Covariance stays symmetric after the update.
        const auto& P = rls.state().covariance;
        CHECK(P(0, 1) == doctest::Approx(P(1, 0)).epsilon(1e-9));
    }

    TEST_CASE("Vector RLS with forgetting tracks a parameter jump") {
        RLS<2, double> rls(design::rls<2>({.memory = memory_for(0.9), .p0 = 100.0}, kTs)); // λ = 0.9: discount old data

        ColVec theta{1.0, 1.0};
        for (int k = 0; k < 400; ++k) {
            if (k == 200) {
                theta = ColVec{-2.0, 3.0}; // parameters jump
            }
            ColVec<2, double> phi{damp::sin(0.3 * k), damp::cos(0.11 * k)};
            rls.update(phi, dot(phi, theta));
            REQUIRE(rls.last_status() == UpdateStatus::ok);
        }

        // After the jump, forgetting lets the estimate catch up.
        CHECK(rls.state().theta[0] == doctest::Approx(-2.0).epsilon(1e-3));
        CHECK(rls.state().theta[1] == doctest::Approx(3.0).epsilon(1e-3));
    }

    TEST_CASE("gains() and set_gains() retune the memory, all or none") {
        RLS<2, double> rls(design::rls<2>({.p0 = 100.0}, kTs)); // never forgets
        CHECK(rls.forgetting_factor() == 1.0);
        CHECK(rls.sample_time() == kTs);

        auto g = rls.gains();
        CHECK(g.p0 == 100.0);
        g.memory = memory_for(0.9);
        REQUIRE(rls.set_gains(g));
        CHECK(test::within_ulps(rls.forgetting_factor(), 0.9));
        CHECK(rls.gains().memory == g.memory);

        // With the shorter memory it tracks a jump it could not follow before.
        ColVec theta{1.0, 1.0};
        for (int k = 0; k < 400; ++k) {
            if (k == 200) {
                theta = ColVec{-2.0, 3.0};
            }
            ColVec<2, double> phi{damp::sin(0.3 * k), damp::cos(0.11 * k)};
            rls.update(phi, dot(phi, theta));
            REQUIRE(rls.last_status() == UpdateStatus::ok);
        }
        CHECK(rls.state().theta[0] == doctest::Approx(-2.0).epsilon(1e-3));

        const auto kept = rls.gains();
        CHECK_FALSE(rls.set_gains({.memory = -1.0, .p0 = 100.0}));
        CHECK_FALSE(rls.set_gains({.memory = 1.0, .p0 = 0.0}));
        CHECK_FALSE(rls.set_gains({.memory = test::runtime_nan<double>(), .p0 = 1.0}));
        CHECK(rls.gains().memory == kept.memory); // nothing changed
        CHECK(test::within_ulps(rls.forgetting_factor(), 0.9));
    }

    TEST_CASE("RLS design payload round-trips through as<float>()") {
        const auto res = design::rls<1>({.memory = memory_for(0.98), .p0 = 50.0}, kTs, InitialEstimate{{1.25}});
        REQUIRE(res.success);

        const auto    design_f = res.as<float>();
        RLS<1, float> rls(design_f);
        CHECK(rls.state().theta[0] == doctest::Approx(1.25f));
        CHECK(rls.state().covariance(0, 0) == doctest::Approx(50.0f));
        CHECK(test::within_ulps(rls.forgetting_factor(), 0.98f));
        CHECK(rls.valid());

        // An unbounded memory stays unbounded in float; a tuning whose covariance one update would
        // overflow in float is refused there.
        CHECK(design::rls<1>({.p0 = 1.0}, kTs).as<float>().gains.memory == damp::numeric_limits<float>::max());
        CHECK(design::rls<1>({.p0 = 1.0}, kTs).as<float>().lambda == 1.0f);
        const auto wide = design::rls<1>({.memory = kTs / 50.0, .p0 = 1e30}, kTs); // NP·p₀/λ ≈ 5e51
        REQUIRE(wide.success);
        CHECK(wide.as<float>().status == DesignStatus::invalid_parameter);
    }

    TEST_CASE("Scalar RLS zero regressor does not move theta") {
        RLS<1, double> rls(design::rls<1>({.p0 = 1.0}, kTs));
        REQUIRE(rls.reset(3.0));
        // phi = 0 ⇒ gain = 0; denom = λ > 0 so the sample is accepted but is not PE.
        rls.update(0.0, 99.0);
        REQUIRE(rls.last_status() == UpdateStatus::ok);
        CHECK(rls.state().theta[0] == doctest::Approx(3.0));
        CHECK(rls.state().gain[0] == doctest::Approx(0.0));
    }

    TEST_CASE("Vector RLS zero regressor leaves theta unchanged") {
        RLS<2, double> rls(design::rls<2>({.p0 = 10.0}, kTs));
        rls.update(ColVec{1.0, 0.0}, 1.0);
        REQUIRE(rls.last_status() == UpdateStatus::ok);
        const auto theta0 = rls.state().theta;
        rls.update(ColVec{0.0, 0.0}, 99.0); // no PE this sample
        REQUIRE(rls.last_status() == UpdateStatus::ok);
        CHECK(rls.state().theta[0] == doctest::Approx(theta0[0]));
        CHECK(rls.state().theta[1] == doctest::Approx(theta0[1]));
    }

    TEST_CASE("RLS forgetting does not wind the covariance up without excitation") {
        // λ < 1 with no information divides P by λ every sample: unbounded growth
        // (inf in float after a few hundred samples, then NaN gains).
        const float   p0 = 10.0f;
        const auto    gains = design::RLSGains<float>{.memory = static_cast<float>(memory_for(0.9)), .p0 = p0};
        RLS<1, float> rls(design::rls<1>(gains, static_cast<float>(kTs)));
        RLS<2, float> rlsv(design::rls<2>(gains, static_cast<float>(kTs)));
        for (int k = 0; k < 1000; ++k) {
            rls.update(0.0f, 1.0f);
            REQUIRE(rls.last_status() == UpdateStatus::ok);
            rlsv.update(ColVec{0.0f, 0.0f}, 1.0f);
            REQUIRE(rlsv.last_status() == UpdateStatus::ok);
        }
        CHECK(rls.state().covariance(0, 0) <= p0 * (1.0f + 1e-6f));
        CHECK(rlsv.state().covariance.trace() <= 2.0f * p0 * (1.0f + 1e-6f));
        // Still able to learn afterwards.
        for (int k = 0; k < 50; ++k) {
            rls.update(1.0f, 2.0f);
            REQUIRE(rls.last_status() == UpdateStatus::ok);
        }
        CHECK(rls.state().theta[0] == doctest::Approx(2.0f).epsilon(1e-3));
    }

    TEST_CASE_TEMPLATE("RLS covariance is the textbook (P − k φᵀP)/λ, exactly symmetric at every update", T, float, double) {
        constexpr auto kRes = design::rls<3>({.memory = 0.2, .p0 = 100.0}, 1e-2);
        RLS<3, T>      rls{damp::as<T>(kRes)};
        Matrix         P = Matrix<3, 3>::identity() * 100.0;
        const double   lambda = kRes.lambda;
        for (int n = 0; n < 200; ++n) {
            const ColVec phi{std::sin(0.3 * n), std::cos(0.71 * n), 1.0};
            rls.update(damp::as<T>(phi), static_cast<T>(phi(0) - (2.0 * phi(1)) + 0.5));
            REQUIRE(rls.last_status() == UpdateStatus::ok);
            const ColVec k = (P * phi) / (lambda + dot(phi, P * phi));
            P = (P - (k * phi.transpose() * P)) / lambda;
            P = P * std::min(1.0, 300.0 / P.trace());
            const auto& got = rls.state().covariance;
            for (size_t i = 0; i < 3; ++i) {
                for (size_t j = 0; j < 3; ++j) {
                    CHECK(got(i, j) == got(j, i));
                    CHECK(std::fabs(static_cast<double>(got(i, j)) - P(i, j)) <= 200.0 * static_cast<double>(std::numeric_limits<T>::epsilon()) * 100.0);
                }
            }
        }
    }

    TEST_CASE_TEMPLATE("RLS at rest for a minute keeps its covariance positive and learns again when excited", T, float, double) {
        // y⁺ = a·y + b·u: at a constant u the regressor has one direction, the other's variance grows to the cap.
        constexpr double a = 0.9934;
        constexpr double b = 0.0199;
        RLS<2, T>        rls{damp::as<T>(design::rls<2>({.memory = 2.0, .p0 = 1e4}, 1e-3))};
        double           y = 0.0;
        int              refused = 0;
        const auto       run = [&](int n, bool excited) {
            for (int k = 0; k < n; ++k) {
                const double u = (excited && ((k / 50) % 2 != 0 || (k / 350) % 2 != 0)) ? -1.0 : 1.0;
                const double next = (a * y) + (b * u);
                rls.update(ColVec{static_cast<T>(y), static_cast<T>(u)}, static_cast<T>(next));
                refused += (rls.last_status() == UpdateStatus::ok) ? 0 : 1;
                y = next;
            }
        };
        run(20000, true);
        run(60000, false); // at rest, 30 memories
        run(20000, true);
        CHECK(refused == 0);
        CHECK(static_cast<double>(rls.state().theta[0]) == doctest::Approx(a).epsilon(1e-3));
        CHECK(static_cast<double>(rls.state().theta[1]) == doctest::Approx(b).epsilon(1e-2));
        CHECK(rls.state().covariance(0, 0) < T{1}); // the data shrank it again
        CHECK(rls.state().covariance(1, 1) < T{1});
    }

    TEST_CASE("RLS accepts a valid tiny forgetting factor") {
        // λ + φᵀPφ ≥ λ > 0 for any valid design; an absolute threshold rejected it.
        const auto res = design::rls<1>({.memory = memory_for(1e-13), .p0 = 1.0}, kTs);
        REQUIRE(res.success);
        RLS<1, double> rls(res);
        rls.update(0.0, 1.0);
        CHECK(rls.last_status() == UpdateStatus::ok);
    }

    TEST_CASE("A complex regression runs on a real design converted with as<>()") {
        using C = damp::complex<double>;
        RLS<1, C> rls(design::rls<1>({.p0 = 1e6}, kTs)); // the converting constructor: .as<C>()
        const C   theta_true{2.0, -0.5};
        for (int k = 1; k <= 40; ++k) {
            const C phi{damp::cos(0.3 * k), damp::sin(0.3 * k)};
            rls.update(ColVec<1, C>{phi}, damp::conj(phi) * theta_true); // y = φᴴθ
            REQUIRE(rls.last_status() == UpdateStatus::ok);
        }
        CHECK(damp::abs(rls.state().theta[0] - theta_true) < 1e-4); // the prior θ₀ = 0 weighs 1/(1 + 40·p₀)
        CHECK(rls.last_status() == UpdateStatus::ok);
    }

    TEST_CASE("RLS deploys with static constinit") {
        // The state is built in the member-initializer list: an assignment there compared the
        // constinit object's address with the design's, which g++ rejects as non-constant.
        static constexpr auto           res = design::rls<2>({.memory = memory_for(0.99), .p0 = 100.0}, kTs);
        static constinit RLS<2, double> r{res};
        static constinit RLS<2, float>  rf{res};
        static constinit RLS            deduced{res};
        static_assert(damp::is_same_v<decltype(deduced), RLS<2, double>>);
        CHECK(r.valid());
        CHECK(r.state().covariance(1, 1) == doctest::Approx(100.0));
        CHECK(rf.state().covariance(0, 0) == doctest::Approx(100.0f));
    }
}
