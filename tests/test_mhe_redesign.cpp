// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_mhe_redesign.cpp
 * @brief MHE::set_gains(res) (#810): the window on the new model against the Kalman filters of the two designs, what it
 *        keeps, and what it refuses
 */

#include <cmath>
#include <cstddef>

#include "damp/control.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "ulps.hpp"

using namespace damp;
using damp::test::within_ulps;

namespace {

constexpr double kTs = 0.1; // [s]
constexpr size_t kNH = 4;   // the window's periods

/** @brief A mass with a drag, pushed with the gain @p p, its position read. */
constexpr StateSpace<2, 1, 1> axis_at(double p) { return {.A = Matrix{{0.0, 1.0}, {0.0, -0.3 * p}}, .B = Matrix{{0.0}, {p}}, .C = Matrix{{1.0, 0.0}}}; }

/** @brief The noise, both parts @p s² times it: the same gains, and another covariance, so another unit of the window's states. */
constexpr design::KalmanNoise<2, 1> noise_at(double s) { return {.Q = diag(1e-4 * s * s, 1e-2 * s * s), .R = 1e-3 * s * s}; }

constexpr design::InputDisturbance kLoad{.walk = 0.05};

// each family of designs as a function of the plant's gain and of the noise's scale, with the Kalman filter on the same options
constexpr auto plain = [](double p, double s = 1.0) { return design::mhe<kNH>(axis_at(p), kTs, noise_at(s)); };
constexpr auto plain_filter = [](double p) { return design::kalman(axis_at(p), kTs, noise_at(1.0)); };
constexpr auto loaded = [](double p, double s = 1.0) { return design::mhe<kNH>(axis_at(p), kTs, noise_at(s), design::InputDisturbance{.walk = 0.05 * s * s}); };
constexpr auto loaded_filter = [](double p) { return design::kalman(axis_at(p), kTs, noise_at(1.0), kLoad); };
constexpr auto delayed = [](double p, double s = 1.0) { return design::mhe<kNH>(axis_at(p), kTs, noise_at(s), design::InputDelay<2>{0.13}); };
constexpr auto delayed_filter = [](double p) { return design::kalman(axis_at(p), kTs, noise_at(1.0), design::InputDelay<2>{0.13}); };
constexpr auto recursive = [](double p, double = 1.0) { return design::mhe<kNH>(axis_at(p), kTs, noise_at(1.0), design::RecursiveArrival{}); };

/** @brief A point that moves with the plant's gain, at rest. */
constexpr auto point_at = [](double p) { return design::OperatingPoint<2, 1, 1, double>{.x = {300.0 * p, 0.0}, .u = {2.0}, .y = {300.0 * p}}; };
constexpr auto about = [](double p, double s = 1.0) { return design::mhe<kNH>(axis_at(p), kTs, noise_at(s), design::InputDisturbance{.walk = 0.05 * s * s}, point_at(p)); };
constexpr auto about_filter = [](double p) { return design::kalman(axis_at(p), kTs, noise_at(1.0), kLoad, point_at(p)); };

/** @brief Hard limits on the speed: a soft one gives by the noise's scale. */
constexpr auto limited = [](double p, double s = 1.0) {
    return design::mhe<kNH>(axis_at(p), kTs, noise_at(s), design::StateLimits{.states = {1}, .lower = -0.4, .upper = 0.4, .softness = {.lower = {0.0}, .upper = {0.0}}}, design::InputDisturbance{.walk = 0.05 * s * s});
};

double push_at(int k) { return std::sin(0.4 * k) + ((k % 13) < 6 ? 0.7 : -0.2); }
double read_at(int k) { return (0.8 * std::sin(0.09 * k)) + (0.02 * std::cos(2.3 * k)); }

/** @brief Ticks @p from to @p to of @p filter, an MHE or a Kalman filter, on readings about @p base. */
template<typename Filter>
void run(Filter& filter, int from, int to, double base) {
    for (int k = from; k <= to; ++k) {
        static_cast<void>(filter.step(ColVec{base + read_at(k)}, ColVec{push_at(k - 1)}));
    }
}

template<size_t N>
double gap(const ColVec<N>& a, const ColVec<N>& b) {
    double worst = 0.0;
    for (size_t i = 0; i < N; ++i) {
        worst = damp::max(worst, damp::abs(a(i) - b(i)));
    }
    return worst;
}

/**
 * @brief The estimator of `make(1.0)`, redesigned to `make(1.7)` after tick @p at, against the filters of the two designs:
 *        the old one up to the window's first sample, and the new one from there on
 */
template<typename Make, typename MakeFilter>
void against_filters(const Make& make, const MakeFilter& make_filter, int at, double base) {
    CAPTURE(at);
    MHE estimator{make(1.0)};
    run(estimator, 1, at, base);
    REQUIRE(estimator.set_gains(make(1.7)));
    run(estimator, at + 1, at + 1, base);
    CHECK(estimator.last_status() == UpdateStatus::ok);

    const int         first = damp::max(at - static_cast<int>(kNH), 1); // the window's first sample at the redesign
    FixedGainObserver before{make_filter(1.0)};
    FixedGainObserver after{make_filter(1.7)};
    run(before, 1, first - 1, base);
    before.predict(ColVec{push_at(first - 1)});
    REQUIRE(after.set_state(before.state()));
    after.update(ColVec{base + read_at(first)});
    run(after, first + 1, at + 1, base);
    CHECK(gap(ColVec(estimator.state()), ColVec(after.state())) < 1e-9 * (1.0 + base));

    run(estimator, at + 2, at + 40, base); // and on, past the window
    run(after, at + 2, at + 40, base);
    CHECK(gap(ColVec(estimator.state()), ColVec(after.state())) < 1e-9 * (1.0 + base));
}

} // namespace

TEST_SUITE("MHE redesign") {
    TEST_CASE("the window is fitted on the new model, and what left it stays on the old one, as the two designs' filters do") {
        for (const int at : {1, 3, 4, 5, 6, 30}) { // a window that fills, one just full, and one that slides
            against_filters(plain, plain_filter, at, 0.0);
            against_filters(loaded, loaded_filter, at, 0.0);
            against_filters(delayed, delayed_filter, at, 0.0);
            against_filters(about, about_filter, at, 300.0);
        }
    }

    TEST_CASE("with a RecursiveArrival the covariance goes on propagating, on the new model from the window's first sample") {
        for (const int at : {5, 6, 30}) {
            CAPTURE(at);
            MHE estimator{recursive(1.0)};
            run(estimator, 1, at, 0.0);
            const Matrix<2, 2> P0 = estimator.arrival_covariance();
            REQUIRE(estimator.set_gains(recursive(1.7)));
            CHECK(estimator.arrival_covariance() == P0); // held in other units, by powers of two

            const int         first = at - static_cast<int>(kNH);
            FixedGainObserver before{plain_filter(1.0)}; // from P∞, as the recursive arrival starts
            run(before, 1, first - 1, 0.0);
            before.predict(ColVec{push_at(first - 1)});
            KalmanFilter after{plain_filter(1.7)};
            REQUIRE(after.reset(before.state(), P0));
            after.update(ColVec{read_at(first)});
            run(after, first + 1, at + 1, 0.0);
            run(estimator, at + 1, at + 1, 0.0);
            CHECK(gap(ColVec(estimator.state()), ColVec(after.state())) < 1e-7);
            run(after, at + 2, at + 30, 0.0);
            run(estimator, at + 2, at + 30, 0.0);
            CHECK(estimator.last_arrival_status() == UpdateStatus::ok);
            CHECK(gap(ColVec(estimator.state()), ColVec(after.state())) < 1e-7);
        }
        // Before the first sample there is nothing to keep: it runs as one built from the design.
        MHE fresh{recursive(1.7)};
        MHE moved{recursive(1.0)};
        REQUIRE(moved.set_gains(recursive(1.7)));
        run(fresh, 1, 12, 0.0);
        run(moved, 1, 12, 0.0);
        CHECK(gap(ColVec(moved.state()), ColVec(fresh.state())) < 1e-12);
    }

    TEST_CASE_TEMPLATE("a design whose window has other units leaves the estimate where it was, limits active", T, float, double) {
        const auto check = [](const auto& make, const auto&... solver) {
            const auto base = damp::as<T>(make(1.0));
            const auto scaled = make(1.0, 16.0); // every variance 256 times it: the same estimate
            REQUIRE(scaled.success);
            REQUIRE_FALSE(scaled.scale_state == make(1.0).scale_state);
            MHE  left{base, solver...};
            auto moved = left;
            for (int k = 1; k <= 60; ++k) {
                if (k == 3 || k == 25 || k == 26) {
                    REQUIRE(moved.set_gains((k == 25) ? make(1.0) : scaled));
                }
                const ColVec<1, T> y{static_cast<T>(read_at(k))};
                const ColVec<1, T> u{static_cast<T>(push_at(k - 1))};
                left.step(y, u);
                moved.step(y, u);
                CHECK(within_ulps(ColVec(moved.state()), ColVec(left.state()), T{64}, T{1}));
            }
        };
        check(plain);
        check(loaded);
        check(delayed);
        check(limited);
    }

    TEST_CASE("another solver takes the new design too") {
        MHE warm{limited(1.0)};
        MHE split{limited(1.0), AdmmSolver{}};
        for (int k = 1; k <= 60; ++k) {
            if (k == 20) {
                REQUIRE(warm.set_gains(limited(1.7)));
                REQUIRE(split.set_gains(limited(1.7)));
            }
            run(warm, k, k, 0.0);
            run(split, k, k, 0.0);
            CHECK(gap(ColVec(split.state()), ColVec(warm.state())) < 2e-2); // ADMM's own tolerance
        }
    }

    TEST_CASE("the limits in force stay, and the estimate stays inside them") {
        MHE estimator{limited(1.0)};
        run(estimator, 1, 20, 0.0);
        auto speed = estimator.state_limits();
        speed.upper = {0.1};
        REQUIRE(estimator.set_limits(speed));
        const ColVec before = estimator.state();
        REQUIRE(estimator.set_gains(limited(1.7)));
        CHECK(ColVec(estimator.state()) == before);
        CHECK(estimator.state_limits().upper(0) == 0.1);
        CHECK(estimator.state_limits().lower(0) == -0.4);
        double fastest = -1.0;
        for (int k = 21; k <= 90; ++k) {
            run(estimator, k, k, 0.0);
            REQUIRE(estimator.last_status() == UpdateStatus::ok);
            fastest = damp::max(fastest, estimator.state()(1));
        }
        CHECK(fastest <= 0.1);
        CHECK(fastest > 0.09); // the limit was reached
    }

    TEST_CASE("a refused design changes nothing, and an estimator without one starts on it") {
        MHE estimator{limited(1.0)};
        run(estimator, 1, 20, 0.0);
        auto       twin = estimator;
        const auto unchanged = [&] {
            CHECK(ColVec(estimator.state()) == ColVec(twin.state()));
            MHE a = estimator;
            MHE b = twin;
            run(a, 21, 24, 0.0);
            run(b, 21, 24, 0.0);
            CHECK(ColVec(a.state()) == ColVec(b.state()));
        };
        auto failed = limited(1.7);
        failed.success = false;
        CHECK_FALSE(estimator.set_gains(failed));
        unchanged();
        CHECK_FALSE(estimator.set_gains(design::mhe<kNH>(axis_at(1.7), 0.05, noise_at(1.0), design::StateLimits{.states = {1}, .lower = -0.4, .upper = 0.4, .softness = {.lower = {0.0}, .upper = {0.0}}}, kLoad))); // another period
        unchanged();
        CHECK_FALSE(estimator.set_gains(design::mhe<kNH>(axis_at(1.7), kTs, noise_at(1.0), design::StateLimits{.states = {0}, .lower = -0.4, .upper = 0.4, .softness = {.lower = {0.0}, .upper = {0.0}}}, kLoad))); // another state
        unchanged();

        decltype(estimator) none{};
        CHECK_FALSE(none.valid());
        REQUIRE(none.set_gains(limited(1.7)));
        CHECK(none.valid());
        MHE fresh{limited(1.7)};
        run(none, 1, 12, 0.0);
        run(fresh, 1, 12, 0.0);
        CHECK(ColVec(none.state()) == ColVec(fresh.state()));
    }

    TEST_CASE("a plant whose gain steps: the estimator that is told follows it, the other does not") {
        MHE          told{plain(1.0)};
        MHE          untold{plain(1.0)};
        ColVec<2>    x{};
        double       worst_told = 0.0;
        double       worst_untold = 0.0;
        const double kGain[] = {1.0, 3.0};
        for (int k = 1; k <= 160; ++k) {
            const double p = kGain[k > 80 ? 1 : 0];
            if (k == 81) {
                REQUIRE(told.set_gains(plain(p)));
            }
            const auto   step = discretize(axis_at(p), kTs).value();
            const double u = push_at(k - 1);
            x = (step.A * x) + (step.B * ColVec{u});
            told.step(ColVec{x(0)}, ColVec{u});
            untold.step(ColVec{x(0)}, ColVec{u});
            if (k > 80 + (2 * static_cast<int>(kNH))) {
                worst_told = damp::max(worst_told, damp::abs(told.state()(1) - x(1)));
                worst_untold = damp::max(worst_untold, damp::abs(untold.state()(1) - x(1)));
            }
        }
        CHECK(worst_told < 0.02);
        CHECK(worst_untold > 0.1);
    }

    TEST_CASE("design::adaptive makes the redesign from the plant") {
        static constexpr auto kLoop = design::adaptive(axis_at(1.0), [](const auto& plant) { return design::mhe<kNH>(plant, kTs, noise_at(1.0)); });
        Law<kLoop, double>    estimator;
        MHE                   by_hand{plain(1.0)};
        run(estimator, 1, 10, 0.0);
        run(by_hand, 1, 10, 0.0);
        REQUIRE(estimator.set_plant(axis_at(1.7)));
        REQUIRE(by_hand.set_gains(plain(1.7)));
        run(estimator, 11, 30, 0.0);
        run(by_hand, 11, 30, 0.0);
        CHECK(within_ulps(ColVec(estimator.state()), ColVec(by_hand.state()), 64.0, 1.0));
    }

    TEST_CASE("a redesign goes in under constant evaluation, on ::Dense and ::Tunable") {
        static constexpr auto kRes = design::mhe<2>(axis_at(1.0), kTs, noise_at(1.0));
        constexpr auto        ends = [](auto estimator) {
            estimator.step(ColVec{0.1F}, ColVec{1.0F});
            const ColVec before = estimator.state();
            const bool   taken = estimator.set_gains(design::mhe<2>(axis_at(2.0), kTs, noise_at(1.0)));
            const bool   kept = estimator.state() == before;
            estimator.step(ColVec{0.2F}, ColVec{1.0F});
            return taken && kept && estimator.last_status() == UpdateStatus::ok;
        };
        static_assert(ends(Law<kRes, float>::Tunable{}));
        static_assert(ends(Law<kRes, float>::Dense{kRes.as<float>()}));
    }
}
