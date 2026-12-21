// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// Gain scheduling (#93): design::schedule's checks, the Law of a table at and between its grid
// points against each point's own law, and the command across a sweep of the scheduling variable.

#include <cmath>
#include <cstddef>

#include "damp/backend.hpp"
#include "damp/controllers/lqi.hpp"
#include "damp/controllers/lqr.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/controllers/scheduled.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/estimation/observer.hpp"
#include "damp/law.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/state_space.hpp"
#include "ulps.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"

using namespace damp;
using damp::test::within_ulps;

namespace {

constexpr double kTs = 0.01; // [s]

// A PI per grid point, its gains growing with the point, inside ±10
constexpr auto pi_at(double p) {
    return design::pid(design::Parallel{.Kp = 1.0 + p, .Ki = 4.0 + (2.0 * p)}, kTs, design::ActuatorLimits{.lower = {-10.0}, .upper = {10.0}});
}

static constexpr auto kPiTable = design::schedule({0.0, 1.0, 3.0}, pi_at);

// A first-order plant whose gain moves with the point: x⁺ = a·x + b(p)·u, y = x
constexpr StateSpace<1, 1, 1, double, 1, 1> plant_at(double p) {
    return StateSpace<1, 1, 1, double, 1, 1>{.A = Matrix{{0.9}}, .B = Matrix{{0.1 * (1.0 + p)}}, .C = Matrix{{1.0}}, .Ts = 0.1};
}

constexpr auto lqi_at(double p) {
    return design::state_feedback(plant_at(p), design::LQRCost{.Q = 1.0, .R = 1.0}, design::IntegralAction{.Q = 2.0});
}

static constexpr auto kLqiTable = design::schedule({0.0, 1.0}, lqi_at);

constexpr auto lqr_at(double p) { return design::state_feedback(plant_at(p), design::LQRCost{.Q = 1.0, .R = 1.0}); }

static constexpr auto kLqrTable = design::schedule({0.0, 2.0}, lqr_at);

// A Kalman filter per grid point on the plant there, its process noise growing with the point
constexpr auto kalman_at(double p) { return design::kalman(plant_at(p), design::KalmanNoise{.Q = 0.01 * (1.0 + p), .R = 0.1}); }

static constexpr auto kKalmanTable = design::schedule({0.0, 1.0}, kalman_at);

// The same plant's error pole placed per grid point
constexpr auto placed_at(double p) { return design::observer(plant_at(p), design::ObserverPoles{0.5 - (0.2 * p)}); }

static constexpr auto kPlacedTable = design::schedule({0.0, 1.0}, placed_at);

// An LQGI per grid point: the law and its filter both on the plant there
constexpr auto lqgi_at(double p) {
    return design::state_feedback(plant_at(p), design::LQRCost{.Q = 1.0, .R = 1.0}, design::KalmanNoise{.Q = 0.01 * (1.0 + p), .R = 0.1}, design::IntegralAction{.Q = 2.0});
}

static constexpr auto kLqgiTable = design::schedule({0.0, 1.0}, lqgi_at);

/** @brief A reading and an input that move every tick. */
template<typename T>
T wave(int k) {
    return static_cast<T>(std::sin(0.3 * k));
}

} // namespace

TEST_SUITE("Gain scheduling") {
    TEST_CASE("design::schedule checks its points and its designs") {
        static_assert(kPiTable.success);
        static_assert(kPiTable.failed_point == 3);
        static_assert(kLqiTable.success && kLqrTable.success);

        constexpr auto unordered = design::schedule({0.0, 2.0, 1.0}, pi_at);
        static_assert(!unordered.success && unordered.status == design::DesignStatus::invalid_parameter && unordered.failed_point == 2);

        // a failed point fails the table, with its index and its own status
        constexpr auto failed = design::schedule({0.0, 1.0, 2.0}, [](double p) { return design::pid(design::Parallel{.Kp = (p > 1.5) ? damp::numeric_limits<double>::infinity() : 1.0}, kTs); });
        CHECK_FALSE(failed.success);
        CHECK(failed.failed_point == 2);
        CHECK(failed.status == design::DesignStatus::invalid_parameter);

        // a design whose limits move with the point is not a table's
        constexpr auto moving = design::schedule({0.0, 1.0}, [](double p) { return design::pid(design::Parallel{.Kp = 1.0}, kTs, design::ActuatorLimits{.lower = {-p}, .upper = {10.0}}); });
        static_assert(!moving.success && moving.status == design::DesignStatus::not_schedulable && moving.failed_point == 1);
    }

    TEST_CASE_TEMPLATE("A scheduled PI at a grid point is the point's own law, and the blend between", T, double, float) {
        Law<kPiTable, T>      law;
        static constexpr auto kAt1 = pi_at(1.0);
        Law<kAt1, T>          own;
        REQUIRE(law.set_schedule(T{1}));
        CHECK(law.schedule() == T{1});
        for (int k = 0; k < 20; ++k) {
            const T r = T{1};
            const T y = static_cast<T>(0.05 * k);
            CHECK(within_ulps(law.step(r, y), own.step(r, y), T{4}));
        }
        REQUIRE(law.set_schedule(T{2})); // halfway between 1 and 3
        CHECK(within_ulps(law.gains().Kp, T{3}, T{4}));
        CHECK(within_ulps(law.gains().Ki, T{8}, T{4}));
        REQUIRE(law.set_schedule(T{9})); // clamped to the last point
        CHECK(law.schedule() == T{3});
        CHECK(within_ulps(law.gains().Kp, T{4}, T{4}));
        CHECK_FALSE(law.set_schedule(damp::numeric_limits<T>::quiet_NaN()));
        CHECK(law.schedule() == T{3});
    }

    TEST_CASE_TEMPLATE("A scheduled LQI's integrators keep their share of the command across a blend", T, double, float) {
        Law<kLqiTable, T> law;
        // run to rest under an input disturbance, so the integrators carry it
        T x{0};
        T u{0};
        for (int k = 0; k < 400; ++k) {
            u = law.step(T{1}, x);
            x = static_cast<T>(0.9) * x + static_cast<T>(0.1) * (u + T{2});
        }
        const T before = law.gains()(0, 1) * law.integral.xi(0);
        REQUIRE(law.set_schedule(static_cast<T>(0.5)));
        const T after = law.gains()(0, 1) * law.integral.xi(0);
        CHECK(within_ulps(after, before, T{16}));
    }

    TEST_CASE_TEMPLATE("A scheduled PI's command does not move as the variable sweeps across a grid point at rest", T, double, float) {
        Law<kPiTable, T> law;
        REQUIRE(law.set_schedule(static_cast<T>(0.8)));
        T y{0};
        T u{0};
        for (int k = 0; k < 3000; ++k) { // a plant the table does not move: y⁺ = 0.9·y + 0.1·(u + 1)
            u = law.step(T{1}, y);
            y = static_cast<T>(0.9) * y + static_cast<T>(0.1) * (u + T{1});
        }
        T largest{0};
        for (int k = 0; k <= 40; ++k) { // 0.8 to 1.2, across the point at 1, at rest
            REQUIRE(law.set_schedule(static_cast<T>(0.8 + (0.01 * k))));
            const T next = law.step(T{1}, y);
            largest = damp::max(largest, damp::abs(next - u));
            u = next;
            y = static_cast<T>(0.9) * y + static_cast<T>(0.1) * (u + T{1});
        }
        CHECK(largest <= T{64} * damp::eps<T>());
    }

    TEST_CASE_TEMPLATE("A scheduled LQI at a grid point is the point's own law", T, double, float) {
        Law<kLqiTable, T>     law;
        static constexpr auto kAt1 = lqi_at(1.0);
        Law<kAt1, T>          own;
        REQUIRE(law.set_schedule(T{1})); // at rest: the integrators hold 0
        CHECK(within_ulps(law.gains(), own.gains(), T{4}));
        T x{0};
        for (int k = 0; k < 30; ++k) {
            const T a = law.step(T{1}, x);
            const T b = own.step(T{1}, x);
            CHECK(within_ulps(a, b, T{16}, T{1}));
            x = static_cast<T>(0.9) * x + static_cast<T>(0.2) * a;
        }
    }

    TEST_CASE_TEMPLATE("A scheduled LQR's gain between grid points is the blend of theirs", T, double, float) {
        Law<kLqrTable, T>     law;
        static constexpr auto kAt0 = lqr_at(0.0);
        static constexpr auto kAt2 = lqr_at(2.0);
        REQUIRE(law.set_schedule(static_cast<T>(0.5))); // a quarter of the way
        const T k0 = static_cast<T>(kAt0.K(0, 0));
        const T k2 = static_cast<T>(kAt2.K(0, 0));
        CHECK(within_ulps(law.gains()(0, 0), k0 + (static_cast<T>(0.25) * (k2 - k0)), T{8}));
    }

    TEST_CASE_TEMPLATE("A scheduled LQI's command moves by its target's feedforward alone on a switch at rest", T, double, float) {
        Law<kLqiTable, T> law;
        T                 x{0};
        T                 u{0};
        for (int k = 0; k < 600; ++k) { // a plant the table does not move, under an input disturbance the integrators carry
            u = law.step(T{1}, x);
            x = static_cast<T>(0.9) * x + static_cast<T>(0.1) * (u + T{2});
        }
        REQUIRE(damp::abs(law.integral.xi(0)) > static_cast<T>(0.1));
        const T ff_before = law.target.equilibrium(ColVec{T{1}}).u(0);
        REQUIRE(law.set_schedule(T{1})); // the whole way in one switch
        const T ff_after = law.target.equilibrium(ColVec{T{1}}).u(0);
        const T next = law.step(T{1}, x);
        CHECK(within_ulps(next, u + (ff_after - ff_before), T{256}, T{4}));
    }

    TEST_CASE_TEMPLATE("A scheduled Kalman filter at a grid point is the point's own, and its estimate stays on a switch", T, double, float) {
        Law<kKalmanTable, T>  law;
        static constexpr auto kAt1 = kalman_at(1.0);
        Law<kAt1, T>          own;
        REQUIRE(law.set_schedule(T{1}));
        CHECK(within_ulps(law.gains(), own.gains(), T{4}));
        for (int k = 0; k < 30; ++k) {
            law.predict(ColVec{wave<T>(k)});
            own.predict(ColVec{wave<T>(k)});
            law.update(ColVec{wave<T>(k + 7)});
            own.update(ColVec{wave<T>(k + 7)});
            CHECK(within_ulps(law.state()(0), own.state()(0), T{16}, T{1}));
            CHECK(within_ulps(law.nis(), own.nis(), T{64}, T{1})); // the whitener is the point's too
        }
        const ColVec<1, T> before = law.state();
        REQUIRE(law.set_schedule(static_cast<T>(0.5))); // halfway: the model's B and the gain blended
        CHECK(law.state() == before);
        CHECK(within_ulps(law.model().B(0, 0), static_cast<T>(0.15), T{4}));
        static constexpr auto kAt0 = kalman_at(0.0);
        CHECK(within_ulps(law.gains()(0, 0), static_cast<T>(0.5 * (kAt0.M(0, 0) + kAt1.M(0, 0))), T{8}));
    }

    TEST_CASE_TEMPLATE("A scheduled observer's placed gain is blended, and every store agrees", T, double, float) {
        Law<kPlacedTable, T>                   law;
        typename Law<kPlacedTable, T>::Dense   dense{kPlacedTable.as<T>()};
        typename Law<kPlacedTable, T>::Tunable tunable;
        for (int k = 0; k < 30; ++k) {
            const T p = static_cast<T>(0.04 * k); // a sweep across the grid
            REQUIRE(law.set_schedule(p));
            REQUIRE(dense.set_schedule(p));
            REQUIRE(tunable.set_schedule(p));
            law.step(ColVec{wave<T>(k + 3)}, ColVec{wave<T>(k)});
            dense.step(ColVec{wave<T>(k + 3)}, ColVec{wave<T>(k)});
            tunable.step(ColVec{wave<T>(k + 3)}, ColVec{wave<T>(k)});
            CHECK(within_ulps(law.state()(0), dense.state()(0), T{16}, T{1}));
            CHECK(within_ulps(law.state()(0), tunable.state()(0), T{16}, T{1}));
        }
    }

    TEST_CASE_TEMPLATE("A scheduled LQGI at a grid point is the point's own law, and its filter's estimate stays on a switch", T, double, float) {
        Law<kLqgiTable, T>    law;
        static constexpr auto kAt1 = lqgi_at(1.0);
        Law<kAt1, T>          own;
        REQUIRE(law.set_schedule(T{1}));
        T x{0};
        for (int k = 0; k < 30; ++k) {
            const T a = law.step(ColVec{T{1}}, ColVec{x});
            const T b = own.step(ColVec{T{1}}, ColVec{x});
            CHECK(within_ulps(a, b, T{64}, T{1}));
            x = (static_cast<T>(0.9) * x) + (static_cast<T>(0.2) * a);
        }
        const auto before = law.estimator.state();
        REQUIRE(law.set_schedule(static_cast<T>(0.25)));
        CHECK(law.estimator.state() == before);
        CHECK(within_ulps(law.estimator.model().B(0, 0), static_cast<T>(0.125), T{4}));
    }

    TEST_CASE("The spellings of a scheduled law") {
        using Dense = Law<kPiTable, float>::Dense;
        Dense dense{kPiTable.as<float>()};
        CHECK(dense.valid());
        Scheduled deduced{kPiTable.as<float>()};
        static_assert(damp::is_same_v<decltype(deduced), Dense>);
        CHECK(dense.set_schedule(2.0f));
        CHECK(within_ulps(dense.gains().Kp, 3.0f, 4.0f));

        // ::Tunable takes another table of the same type, at the variable in force
        static constexpr auto         kDoubled = design::schedule({0.0, 1.0, 3.0}, [](double p) {
            return design::pid(design::Parallel{.Kp = 2.0 * (1.0 + p), .Ki = 4.0 + (2.0 * p)}, kTs, design::ActuatorLimits{.lower = {-10.0}, .upper = {10.0}});
        });
        Law<kPiTable, float>::Tunable tunable;
        REQUIRE(tunable.set_schedule(2.0f));
        CHECK(tunable.set_gains(kDoubled));
        CHECK(within_ulps(tunable.gains().Kp, 6.0f, 4.0f));

        // a law with no table takes one whole
        Dense none{};
        CHECK_FALSE(none.valid());
        CHECK_FALSE(none.set_schedule(1.0f));
        CHECK(none.set_gains(kPiTable));
        CHECK(none.valid());

        // pay for use: the Law's table is in flash, ::Dense holds it in RAM
        static_assert(sizeof(Law<kPiTable, float>) < sizeof(Dense));
    }
}
