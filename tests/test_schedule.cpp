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
#include "nonfinite.hpp"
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

// The PI table about a point far from 0 that moves with the grid point, as a linearization's does
constexpr design::OperatingPoint<0, 1, 1, double> pid_point_at(double p) { return {.x = {}, .u = {2.0 + p}, .y = {4096.0 + (8.0 * p)}}; }

// A PI tuned by SIMC on a first-order plant with dead time whose gain moves with the grid point, about the point and about none
constexpr design::FOPDT<double> fopdt_at(double p) { return {.K = 2.0 + p, .L = 0.1, .tau = 1.0}; }

static constexpr auto kPiFarTable = design::schedule({0.0, 1.0, 3.0}, [](double p) { return design::pid(fopdt_at(p), kTs, design::SIMC{}, pid_point_at(p)); });
static constexpr auto kPiNearTable = design::schedule({0.0, 1.0, 3.0}, [](double p) { return design::pid(fopdt_at(p), kTs, design::SIMC{}); });

// The LQR table about a far point that moves with the grid point
constexpr design::OperatingPoint<1, 1, 1, double> lq_point_at(double p) { return {.x = {4096.0 + (8.0 * p)}, .u = {2.0 + p}, .y = {4096.0 + (8.0 * p)}}; }

static constexpr auto kLqrFarTable = design::schedule({0.0, 2.0}, [](double p) { return design::state_feedback(plant_at(p), design::LQRCost{.Q = 1.0, .R = 1.0}, lq_point_at(p)); });

// The LQGI table about the same far points
static constexpr auto kLqgiFarTable = design::schedule({0.0, 2.0}, [](double p) {
    return design::state_feedback(plant_at(p), design::LQRCost{.Q = 1.0, .R = 1.0}, design::KalmanNoise{.Q = 0.01, .R = 0.1}, design::IntegralAction{.Q = 2.0}, lq_point_at(p));
});

// A continuous lag whose gain moves with the point, ẋ = −x + (1 + p)·u, its input one period late: the
// filter's model holds a delay state, where its point holds u_op
constexpr StateSpace<1, 1, 1, double, 1, 1> lag_at(double p) { return StateSpace<1, 1, 1, double, 1, 1>{.A = Matrix{{-1.0}}, .B = Matrix{{1.0 + p}}, .C = Matrix{{1.0}}}; }

constexpr auto late_kalman_at(double p) { return design::kalman(lag_at(p), kTs, design::KalmanNoise{.Q = 0.01 * (1.0 + p), .R = 0.1}, design::InputDelay<1>{kTs}); }

// The Kalman table about a far point that moves with the grid point, and the same table about none
static constexpr auto kKalmanFarTable = design::schedule({0.0, 1.0}, [](double p) {
    return design::kalman(lag_at(p), kTs, design::KalmanNoise{.Q = 0.01 * (1.0 + p), .R = 0.1}, design::InputDelay<1>{kTs}, lq_point_at(p));
});
static constexpr auto kKalmanNearTable = design::schedule({0.0, 1.0}, late_kalman_at);

// A double integrator whose input gain moves with the point, its LQR capped in what the position asks of the speed
constexpr StateSpace<2, 1, 1, double, 2, 1> axis_at(double p) {
    return StateSpace<2, 1, 1, double, 2, 1>{.A = Matrix{{1.0, 0.1}, {0.0, 1.0}}, .B = Matrix{{0.0}, {0.1 * (1.0 + p)}}, .C = Matrix{{1.0, 0.0}}, .Ts = 0.1};
}

constexpr auto capped_at(double p, double cap) {
    return design::state_feedback(axis_at(p), design::LQRCost{.Q = Matrix{{4.0, 0.0}, {0.0, 1.0}}, .R = 1.0}, design::StateLimits{.states = {1}, .outer = {0}, .lower = -cap, .upper = cap});
}

static constexpr auto kCappedTable = design::schedule({0.0, 1.0}, [](double p) { return capped_at(p, 0.5); });

/** @brief @p v as a sensor hands it over: read back from memory the compiler cannot see through. */
template<typename T>
T handed_over(T v) {
    volatile T held = v;
    return held;
}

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

    TEST_CASE("Designs whose y_ref holds different outputs are not schedulable, about no point as about one (#666)") {
        // One input and two outputs: y_ref is on either, and one of the two at every grid point
        constexpr auto two_outputs = [](double p) {
            return StateSpace<2, 1, 2, double, 2, 2>{.A = Matrix{{1.0, 0.1}, {-0.2, 0.9}}, .B = Matrix{{0.0}, {0.1 * (1.0 + p)}}, .C = Matrix{{1.0, 0.0}, {0.5, 1.0}}, .Ts = 0.1};
        };
        constexpr design::LQRCost     weights{.Q = Matrix{{4.0, 0.0}, {0.0, 1.0}}, .R = 1.0};
        constexpr design::KalmanNoise noise{.Q = Matrix{{0.01, 0.0}, {0.0, 0.01}}, .R = Matrix{{0.1, 0.0}, {0.0, 0.1}}};
        constexpr auto                refused = [](const auto& table) { return !table.success && table.status == design::DesignStatus::not_schedulable && table.failed_point == 1; };

        constexpr auto lqr = design::schedule({0.0, 1.0}, [=](double p) { return design::state_feedback(two_outputs(p), weights, design::TrackedOutputs{static_cast<size_t>(p)}); });
        static_assert(lqr.designs[0].success && lqr.designs[1].success && refused(lqr));
        constexpr auto same = design::schedule({0.0, 1.0}, [=](double p) { return design::state_feedback(two_outputs(p), weights, design::TrackedOutputs{1}); });
        static_assert(same.success);
        static_assert(same.designs[0].target.outputs[0] == 1 && same.as<float>().designs[1].target.outputs[0] == 1);

        constexpr auto lqg = design::schedule({0.0, 1.0}, [=](double p) { return design::state_feedback(two_outputs(p), weights, noise, design::TrackedOutputs{static_cast<size_t>(p)}); });
        static_assert(refused(lqg));
        constexpr auto load = design::schedule({0.0, 1.0}, [=](double p) {
            return design::state_feedback(two_outputs(p), weights, noise, design::InputDisturbance{.outputs = {static_cast<size_t>(p)}, .walk = 0.1});
        });
        static_assert(refused(load));
        constexpr auto integrated = design::schedule({0.0, 1.0}, [=](double p) {
            return design::state_feedback(two_outputs(p), weights, design::IntegralAction{.Q = 1.0, .outputs = {static_cast<size_t>(p)}});
        });
        static_assert(refused(integrated));

        constexpr auto about_a_point = design::schedule({0.0, 1.0}, [=](double p) {
            return design::state_feedback(two_outputs(p), weights, design::TrackedOutputs{static_cast<size_t>(p)}, design::OperatingPoint{.x = {1.0, 0.0}, .u = {2.0}, .y = {1.0, 0.5}});
        });
        static_assert(refused(about_a_point));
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
        CHECK_FALSE(law.set_schedule(damp::test::runtime_nan<T>()));
        CHECK(law.schedule() == T{3});
    }

    TEST_CASE_TEMPLATE("A scheduled LQI's IntegralLimits hold the share of the command at every point of the table (#701)", T, double, float) {
        static constexpr auto kTable = design::schedule({0.0, 1.0}, [](double p) {
            return design::state_feedback(plant_at(p), design::LQRCost{.Q = 1.0, .R = 1.0}, design::IntegralAction<double>{.Q = 2.0}, design::IntegralLimits{.lower = -0.3, .upper = 0.25});
        });
        static_assert(kTable.success);
        Law<kTable, T> law;
        for (int k = 0; k < 400; ++k) { // an error that winds ξ up, as the gain on it moves
            REQUIRE(law.set_schedule(static_cast<T>(0.5) + (static_cast<T>(0.5) * damp::sin(static_cast<T>(0.05) * static_cast<T>(k)))));
            static_cast<void>(law.step((k < 200) ? T{5} : T{-5}, T{0}));
            const T share = -law.gains()(0, 1) * law.integral.xi(0);
            CHECK(share <= static_cast<T>(0.25) + (T{8} * eps<T>()));
            CHECK(share >= static_cast<T>(-0.3) - (T{8} * eps<T>()));
        }
        CHECK(-law.gains()(0, 1) * law.integral.xi(0) == doctest::Approx(-0.3).epsilon(1e-5));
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

    TEST_CASE_TEMPLATE("A scheduled PI about a moving far point is the hand-offset table, its I term taking back the move of u_op", T, double, float) {
        Law<kPiFarTable, T>  law;
        Law<kPiNearTable, T> hand; // the same table without the point, ticked on the deviations
        REQUIRE(law.set_schedule(T{2}));
        REQUIRE(hand.set_schedule(T{2}));
        const auto p = damp::as<T>(pid_point_at(2.0)); // the point is linear in p: the blend is the point at 2
        CHECK(within_ulps(law.operating_point().u(0), p.u(0), T{4}));
        CHECK(within_ulps(law.operating_point().y(0), p.y(0), T{4}));
        CHECK(within_ulps(law.i_term(), T{2} - p.u(0), T{4})); // u_op + I, the command at rest, stays
        hand.set_i_term(law.i_term());
        for (int k = 0; k < 20; ++k) {
            const T y = handed_over(p.y(0) + static_cast<T>(0.05 * k));
            const T r = handed_over(p.y(0) + T{1});
            const T u = law.step(r, y);
            const T u_hand = hand.step(handed_over(r - p.y(0)), handed_over(y - p.y(0))) + p.u(0);
            CHECK(within_ulps(u, u_hand, T{8}, T{16}));
        }
        const T at_rest = law.operating_point().u(0) + law.i_term();
        REQUIRE(law.set_schedule(static_cast<T>(2.5)));
        CHECK(within_ulps(law.operating_point().u(0) + law.i_term(), at_rest, T{8}));
    }

    TEST_CASE_TEMPLATE("A scheduled LQR about a moving far point is the hand-offset table", T, double, float) {
        Law<kLqrFarTable, T> law;
        Law<kLqrTable, T>    hand; // the same table without the point, ticked on the deviations
        REQUIRE(law.set_schedule(static_cast<T>(0.5)));
        REQUIRE(hand.set_schedule(static_cast<T>(0.5)));
        const auto p = damp::as<T>(lq_point_at(0.5));
        CHECK(within_ulps(law.operating_point().x(0), p.x(0), T{4}));
        CHECK(within_ulps(law.operating_point().u(0), p.u(0), T{4}));
        for (int k = 0; k < 20; ++k) {
            const T x = handed_over(p.x(0) + static_cast<T>(0.1 * k));
            const T u = law.step(ColVec{x});
            const T u_hand = hand.step(ColVec{handed_over(x - p.x(0))}) + p.u(0);
            CHECK(within_ulps(u, u_hand, T{8}, T{4}));
        }
    }

    TEST_CASE_TEMPLATE("A scheduled LQGI about a moving far point keeps its filter's estimate absolute on a switch", T, double, float) {
        Law<kLqgiFarTable, T> law;
        const auto            p0 = damp::as<T>(lq_point_at(0.0));
        for (int k = 0; k < 20; ++k) {
            static_cast<void>(law.step(ColVec{handed_over(p0.y(0) + T{1})}, ColVec{handed_over(p0.y(0) + static_cast<T>(0.01 * k))}));
        }
        const auto before = law.estimator.state();
        REQUIRE(law.set_schedule(T{1}));
        const auto p = damp::as<T>(lq_point_at(1.0));
        CHECK(within_ulps(law.operating_point().x(0), p.x(0), T{4}));
        CHECK(within_ulps(law.operating_point().y(0), p.y(0), T{4}));
        CHECK(within_ulps(law.estimator.state()(0), before(0), T{4}));
        const T u = law.step(ColVec{handed_over(p.y(0))}, ColVec{handed_over(p.y(0))});
        CHECK(damp::isfinite(u));
    }

    TEST_CASE_TEMPLATE("A scheduled Kalman filter about a moving far point is the hand-offset table, its estimate absolute on a switch", T, double, float) {
        Law<kKalmanFarTable, T>  law;
        Law<kKalmanNearTable, T> hand; // the same table without the point, ticked on the deviations
        REQUIRE(law.set_schedule(static_cast<T>(0.5)));
        REQUIRE(hand.set_schedule(static_cast<T>(0.5)));
        const auto p = damp::as<T>(lq_point_at(0.5));                                                        // the point is linear in p: the blend is the point at 0.5
        static_assert(damp::is_same_v<decltype(law.operating_point()), design::OperatingPoint<1, 1, 1, T>>); // the plant's point, not the model's
        CHECK(within_ulps(law.operating_point().x(0), p.x(0), T{4}));
        CHECK(within_ulps(law.operating_point().u(0), p.u(0), T{4}));
        CHECK(within_ulps(law.operating_point().y(0), p.y(0), T{4}));
        law.reset(); // to the point in force: x_op, and u_op in the delay state
        hand.reset();
        for (int k = 0; k < 20; ++k) {
            const T u = handed_over(p.u(0) + wave<T>(k));
            const T y = handed_over(p.y(0) + wave<T>(k + 7));
            law.predict(ColVec{u});
            law.update(ColVec{y});
            hand.predict(ColVec{handed_over(u - p.u(0))});
            hand.update(ColVec{handed_over(y - p.y(0))});
            CHECK(within_ulps(law.state()(0), hand.state()(0) + p.x(0), T{8}, T{4096}));
            CHECK(within_ulps(law.state()(1), hand.state()(1) + p.u(0), T{8}, T{4}));
        }
        const auto before = law.state();
        REQUIRE(law.set_schedule(static_cast<T>(0.75)));
        CHECK(within_ulps(law.operating_point().x(0), static_cast<T>(lq_point_at(0.75).x(0)), T{4}));
        CHECK(within_ulps(law.state()(0), before(0), T{4}));
        CHECK(within_ulps(law.state()(1), before(1), T{4}));

        // a point on the model that no plant's point places there: the delay state away from u_op
        static constexpr auto kOffPlant = design::schedule({0.0, 1.0}, [](double q) {
            auto d = design::kalman(lag_at(q), kTs, design::KalmanNoise{.Q = 0.01, .R = 0.1}, design::InputDelay<1>{kTs}, lq_point_at(q));
            if (q > 0.5) {
                d.operating_point.x(1) += 1.0;
            }
            return d;
        });
        static_assert(!kOffPlant.success && kOffPlant.status == design::DesignStatus::not_schedulable && kOffPlant.failed_point == 1);
    }

    TEST_CASE_TEMPLATE("A scheduled LQR with a demand limit at a grid point is the point's own law", T, double, float) {
        static_assert(kCappedTable.success);
        constexpr auto moving = design::schedule({0.0, 1.0}, [](double p) { return capped_at(p, 0.5 + p); });
        static_assert(!moving.success && moving.status == design::DesignStatus::not_schedulable && moving.failed_point == 1);

        Law<kCappedTable, T>  law;
        static constexpr auto kAt1 = capped_at(1.0, 0.5);
        Law<kAt1, T>          own;
        REQUIRE(law.set_schedule(T{1}));
        for (int k = 0; k < 10; ++k) {
            const ColVec<2, T> x{static_cast<T>(3.0 - (0.5 * k)), static_cast<T>(0.1 * k)}; // far enough that the cap holds
            CHECK(within_ulps(law.step(x), own.step(x), T{16}, T{1}));
        }
    }

    TEST_CASE("A table is in its designs' scalar, whatever numbers its points are given as") {
        static constexpr auto kInt = design::schedule({0, 1, 2}, pi_at);
        static constexpr auto kDouble = design::schedule({0.0, 1.0, 2.0}, pi_at);
        static constexpr auto kSingle = design::schedule({0.0, 1.0, 2.0}, [](double p) { return pi_at(p).template as<float>(); });
        static_assert(kInt.success && kDouble.success && kSingle.success);
        static_assert(damp::is_same_v<decltype(kInt), decltype(kDouble)> && kInt.points == kDouble.points);
        static_assert(damp::is_same_v<decltype(Scheduled{kDouble}.step(1.0, 0.0)), double>);
        static_assert(damp::is_same_v<decltype(Scheduled{kSingle}.step(1.0F, 0.0F)), float>);
        Scheduled in_float{kSingle};
        REQUIRE(in_float.set_schedule(0.5F));
        Law<kInt, float> law;
        REQUIRE(law.set_schedule(0.5F));
        CHECK(within_ulps(in_float.step(1.0F, 0.25F), law.step(1.0F, 0.25F)));

        // two points that the designs' float does not tell apart are one point there
        constexpr auto close = design::schedule({0.0, 1.0, 1.0 + 1e-9}, [](double p) { return pi_at(p).template as<float>(); });
        static_assert(!close.success && close.status == design::DesignStatus::invalid_parameter && close.failed_point == 2);
    }

    TEST_CASE("Grid points that float does not tell apart are refused in float") {
        // 1 and 1 + 1e-9 are two points in double and one in float
        static constexpr auto kClose = design::schedule({0.0, 1.0, 1.0 + 1e-9}, pi_at);
        static_assert(kClose.success);
        constexpr auto in_float = kClose.as<float>();
        static_assert(!in_float.success && in_float.status == design::DesignStatus::invalid_parameter && in_float.failed_point == 2);
        static_assert(kClose.as<double>().success);

        // a runtime in float built from the double table does not run, and takes no such table; Law<kClose, float> does not compile
        // (checks/refusals/schedule_float_points.cpp)
        Law<kClose, double>::Dense in_double{kClose};
        CHECK(in_double.valid());
        Law<kPiTable, float>::Dense dense{kClose}; // the same type: a table of three PIs in float
        CHECK_FALSE(dense.valid());
        Law<kPiTable, float>::Dense other{kPiTable};
        REQUIRE(other.valid());
        CHECK_FALSE(other.set_gains(kClose));
        CHECK(other.set_gains(kPiTable));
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

        // the rule of every law (#716): it starts with the table's limits, and a running one refuses a table for another period
        CHECK(none.actuator_limits().upper[0] == 10.0f);
        const auto refuses_another_period = [](auto law, auto table) {
            CAPTURE(law.sample_time());
            const auto Ts = law.sample_time();
            for (auto& d : table.designs) {
                if constexpr (requires { d.Ts; }) {
                    d.Ts *= 2.0;
                } else {
                    d.sys.Ts *= 2.0;
                }
            }
            REQUIRE(law.valid());
            const auto before = law.gains();
            CHECK_FALSE(law.set_gains(table));
            CHECK(law.sample_time() == Ts);
            const auto after = law.gains();
            CHECK(__builtin_memcmp(&after, &before, sizeof(after)) == 0);
        };
        refuses_another_period(tunable, kPiTable);
        refuses_another_period(Law<kLqrTable, float>::Dense{kLqrTable}, kLqrTable);
        refuses_another_period(Law<kLqiTable, float>::Dense{kLqiTable}, kLqiTable);
        refuses_another_period(Law<kLqgiTable, float>::Dense{kLqgiTable}, kLqgiTable);
        refuses_another_period(Law<kKalmanTable, float>::Dense{kKalmanTable}, kKalmanTable);

        // pay for use: the Law's table is in flash, ::Dense holds it in RAM
        static_assert(sizeof(Law<kPiTable, float>) < sizeof(Dense));
    }
}
