// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)


// MHE about an operating point (#336): checked against the same design on deviations by hand.

#include "damp/design/disturbance.hpp"
#include "damp/design/options.hpp"
#include "damp/design/state_limits.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/estimation/mhe.hpp"
#include "damp/law.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/systems/state_space.hpp"
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_nan;
using damp::test::within_ulps;

namespace {

constexpr double kTs = 0.05;

// A cart on a slope: a double integrator, its point the one a slope's pull of 2 holds at x = 0.5,
// read by a sensor with its own offset (y off C·x).
constexpr StateSpace               kCart{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
constexpr design::OperatingPoint   kPoint{.x = {0.5, 0.0}, .u = {2.0}, .y = {0.7}};
constexpr design::KalmanNoise      kNoise{.Q = Matrix{{1e-4, 0.0}, {0.0, 1e-2}}, .R = 1e-4};
constexpr design::InputDisturbance kLoad{.walk = 1e-2};
// The MHE: a hard floor under the position, absolute 0.3, by hand 0.3 − 0.5.
constexpr design::StateLimits kFloor{.states = {0}, .lower = {0.3}, .softness = {.lower = {0.0}}};
constexpr design::StateLimits kFloorHand{.states = {0}, .lower = {0.3 - 0.5}, .softness = {.lower = {0.0}}};
constexpr auto                kMhe = design::mhe<6>(kCart, kTs, kNoise, kFloor, kPoint);
constexpr auto                kMheHand = design::mhe<6>(kCart, kTs, kNoise, kFloorHand);
constexpr auto                kMheLoad = design::mhe<6>(kCart, kTs, kNoise, kFloor, kLoad, kPoint);
constexpr auto                kMheLoadHand = design::mhe<6>(kCart, kTs, kNoise, kFloorHand, kLoad);
static_assert(kMhe.success && kMheHand.success && kMheLoad.success && kMheLoadHand.success);

constexpr StateSpace             kLag{.A = Matrix{{0.0, 1.0}, {-2.0, -3.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
constexpr design::OperatingPoint kHeld{.x = {0.4, 0.0}, .u = {0.8}, .y = {0.45}};
constexpr design::OperatingPoint kHeldMoved{.x = {0.6, 0.0}, .u = {1.2}, .y = {0.65}};
// The MHE on the lag at those two points, which differ in x, u and y and are both steady states of
// its model (u = 2x): the estimator moved from one to the other is the one designed there.
constexpr auto kMheLag = design::mhe<6>(kLag, kTs, kNoise, kFloor, kHeld);
constexpr auto kMheLagMoved = design::mhe<6>(kLag, kTs, kNoise, kFloor, kHeldMoved);
constexpr auto kMheLagDelayed = design::mhe<6>(kLag, kTs, kNoise, kFloor, design::InputDelay<2>{0.08}, kHeld);
constexpr auto kMheLagDelayedMoved = design::mhe<6>(kLag, kTs, kNoise, kFloor, design::InputDelay<2>{0.08}, kHeldMoved);
static_assert(kMheLag.success && kMheLagMoved.success && kMheLagDelayed.success && kMheLagDelayedMoved.success);

// A point far from 0 against the loop's resolution in float: x_op = 4096, where a float resolves
// 4.9e-4.
constexpr design::OperatingPoint kFar{.x = {4096.0, 0.0}, .u = {2.0}, .y = {4096.0}};
// The MHE there, with an InputDelay: the delay states are the inputs applied. Its floor is 0.25
// under the point, on the float grid at 4096: a limit is given absolute, and one off that grid is
// another limit in float than its hand one less the point.
constexpr design::StateLimits kFarFloor{.states = {0}, .lower = {4096.0 - 0.25}, .softness = {.lower = {0.0}}};
constexpr design::StateLimits kFarFloorHand{.states = {0}, .lower = {-0.25}, .softness = {.lower = {0.0}}};
constexpr auto                kMheFar = design::mhe<6>(kCart, kTs, kNoise, kFarFloor, design::InputDelay<2>{0.08}, kFar);
constexpr auto                kMheFarHand = design::mhe<6>(kCart, kTs, kNoise, kFarFloorHand, design::InputDelay<2>{0.08});
static_assert(kMheFar.success && kMheFarHand.success);
// The same two started 0.125 above the point, the delay states at the inputs applied: absolute on
// the one about the point, in deviations on the hand one.
constexpr auto kMheFarStart = design::mhe<6>(kCart, kTs, kNoise, kFarFloor, design::InputDelay<2>{0.08}, kFar, design::InitialEstimate{4096.125, 0.0, 2.0, 2.0});
constexpr auto kMheFarStartHand = design::mhe<6>(kCart, kTs, kNoise, kFarFloorHand, design::InputDelay<2>{0.08}, design::InitialEstimate{0.125, 0.0, 0.0, 0.0});
static_assert(kMheFarStart.success && kMheFarStartHand.success);

// The model the loops run on, in deviations from the point.
constexpr auto kModel = *discretize(kCart, kTs);

/** @brief The point @p op's x, u and y in the scalar @p T. */
template<typename T>
struct Point {
    ColVec<2, T> x;
    ColVec<1, T> u;
    ColVec<1, T> y;

    template<typename P>
    explicit Point(const P& op) : x(damp::as<T>(op.x)), u(damp::as<T>(op.u)), y(damp::as<T>(op.y)) {}
};

/** @brief The cart's next deviation from the point under the absolute input @p u, and a push @p push on it. */
template<typename T>
ColVec<2, T> next(const ColVec<2, T>& dx, T u, const Point<T>& p, T push = T{0}) {
    return ColVec<2, T>((kModel.A.as<T>() * dx) + (kModel.B.as<T>() * ColVec<1, T>{u - p.u(0) + push}));
}

/** @brief An MHE about the point against the hand one: absolute readings and inputs, an absolute estimate held off its floor. */
template<typename T, typename About, typename Hand>
void check_mhe(About& about, Hand& hand) {
    const Point<T> p{kPoint};
    ColVec<2, T>   dx{static_cast<T>(-0.15), static_cast<T>(-0.4)}; // heading for the floor
    for (int k = 0; k < 60; ++k) {
        const T            u = p.u(0) + static_cast<T>(0.5) * static_cast<T>((k / 10) % 2);
        const ColVec<1, T> noise{static_cast<T>(0.01) * static_cast<T>((k * 7) % 5 - 2)};
        dx = next(dx, u, p);
        const ColVec<1, T> dy = ColVec<1, T>(kModel.C.as<T>() * dx) + noise;
        about.step(ColVec<1, T>(dy + p.y), ColVec<1, T>{u});
        hand.step(dy, ColVec<1, T>{u - p.u(0)});
        CHECK(about.last_qp_status() == hand.last_qp_status());
        CHECK(within_ulps(about.state_estimate(), ColVec<2, T>(hand.state_estimate() + p.x), T{1024}, T{1}));
        CHECK(about.state()(0) >= static_cast<T>(0.3) - static_cast<T>(1e-5)); // the floor, absolute
    }
    CHECK(within_ulps(about.window_state(0), ColVec<2, T>(hand.window_state(0) + p.x), T{1024}, T{1}));
}

/** @brief @p v as a sensor or a setpoint hands it over: read back from memory the compiler cannot see through, so no arithmetic of the test's folds into the law's. */
template<typename T>
T handed_over(T v) {
    volatile T held = v;
    return held;
}


} // namespace

TEST_SUITE("Operating point: MHE") {
    TEST_CASE("An MHE about a point is the one on deviations by hand: absolute readings, inputs and estimate, its floor absolute") {
        {
            Law<kMhe, float>     about;
            Law<kMheHand, float> hand;
            check_mhe<float>(about, hand);
        }
        {
            MHE about{kMhe};
            MHE hand{kMheHand};
            check_mhe<double>(about, hand);
            CHECK(about.limits().state.lower(0) == 0.3);
            auto lim = about.limits();
            auto lim_hand = hand.limits();
            lim.state.lower(0) = 0.35;
            lim_hand.state.lower(0) = 0.35 - 0.5;
            REQUIRE(about.set_limits(lim));
            REQUIRE(hand.set_limits(lim_hand));
            check_mhe<double>(about, hand);
            about.reset();
            hand.reset();
            CHECK(within_ulps(about.state(), hand.state() + kPoint.x, 1.0, 1.0)); // the point, the deviation window's 0
            REQUIRE(about.reset(ColVec{0.6, 0.1}));
            REQUIRE(hand.reset(ColVec{0.1, 0.1}));
            check_mhe<double>(about, hand);
        }
        {
            Law<kMheLoad, double>     about;
            Law<kMheLoadHand, double> hand;
            const Point<double>       p{kPoint};
            ColVec<2>                 dx{};
            for (int k = 0; k < 40; ++k) {
                dx = next(dx, 2.1, p, -0.2);
                const ColVec<1> dy = kModel.C * dx;
                about.step(dy + p.y, ColVec{2.1});
                hand.step(dy, ColVec{0.1});
                CHECK(within_ulps(about.state_estimate(), hand.state_estimate() + p.x, 1024.0, 1.0));
                CHECK(within_ulps(ColVec{about.disturbance_estimate()}, ColVec{hand.disturbance_estimate()}, 1024.0, 1.0)); // d has no point
            }
        }
    }

    TEST_CASE("set_operating_point moves an MHE's point and keeps its window absolute: the estimator designed at the new point") {
        // Both points are steady states of the model, so the two estimators are one on the same absolute data, whatever
        // the data: the readings, the inputs (the delay states with them), the arrival prior and the floor all move.
        const auto check_moved = [](auto moved, auto there, const auto& x0, int at) {
            REQUIRE(moved.reset(x0)); // the same prior, absolute
            REQUIRE(there.reset(x0));
            for (int k = 0; k < 60; ++k) {
                if (k == at) {
                    REQUIRE(moved.set_operating_point(kHeldMoved));
                    CHECK(moved.operating_point().u(0) == kHeldMoved.u(0));
                }
                const ColVec<1> u{1.0 + (0.3 * ((k / 7) % 2))};
                const ColVec<1> y{0.5 + (0.02 * (k % 5)) - (0.004 * k)}; // down to the floor at 0.3
                moved.step(y, u);
                there.step(y, u);
                CHECK(moved.last_qp_status() == there.last_qp_status());
                CHECK(within_ulps(moved.state(), there.state(), 1024.0, 1.0));
            }
        };
        for (int at = 0; at < 30; at += 29) {
            check_moved(MHE{kMheLag}, MHE{kMheLagMoved}, ColVec{0.6, 0.0}, at);
            check_moved(MHE{kMheLagDelayed}, MHE{kMheLagDelayedMoved}, ColVec{0.6, 0.0, 1.1, 0.9}, at);
            for (const double delay : {0.08, 0.1}) { // the readings late, taken within a period and at a sample
                const design::OutputDelay<2> late{delay};
                check_moved(MHE{design::mhe<6>(kLag, kTs, kNoise, kFloor, late, kHeld)}, MHE{design::mhe<6>(kLag, kTs, kNoise, kFloor, late, kHeldMoved)}, ColVec{0.6, 0.0, 0.65, 0.64}, at);
            }
        }
        MHE about{kMhe};
        CHECK_FALSE(about.set_operating_point(design::OperatingPoint{.x = {0.5, 0.0}, .u = {runtime_nan()}, .y = {0.7}}));
        CHECK(about.operating_point().u(0) == 2.0);

        // x and u left out are 0, as on the LQ laws and the MPC; the readings are about y_op, which is given.
        MHE left_out{kMhe};
        MHE spelled{kMhe};
        REQUIRE(left_out.set_operating_point(design::OperatingPoint{.x = {}, .u = {}, .y = {1.0}}));
        REQUIRE(spelled.set_operating_point(design::OperatingPoint{.x = {0.0, 0.0}, .u = {0.0}, .y = {1.0}}));
        CHECK(left_out.operating_point().x(0) == 0.0);
        CHECK(left_out.operating_point().u(0) == 0.0);
        CHECK(left_out.step(ColVec{1.1}, ColVec{0.2}) == spelled.step(ColVec{1.1}, ColVec{0.2}));
    }

    TEST_CASE_TEMPLATE("An MHE at a point far from 0 keeps its window in deviations: the estimate off the point is the hand one's", T, float, double) {
        const Point<T> p{kFar};
        for (int pass = 0; pass < 2; ++pass) {
            Law<kMheFar, T>     about;
            Law<kMheFarHand, T> hand;
            if (pass == 1) {
                ColVec<4, T> x0 = about.state(); // the point: reset(x0) takes the seed less it
                ColVec<4, T> x0_hand = hand.state();
                x0(0) = handed_over(p.x(0) + static_cast<T>(0.125));
                x0_hand(0) = handed_over(x0(0) - p.x(0));
                REQUIRE(about.reset(x0));
                REQUIRE(hand.reset(x0_hand));
            }
            ColVec<2, T> dx{static_cast<T>(0.1), static_cast<T>(-0.4)}; // heading for the floor
            for (int k = 0; k < 200; ++k) {
                const T push = static_cast<T>(0.5) * static_cast<T>(((k / 10) % 2 == 0) ? 1 : -1);
                const T u = handed_over(p.u(0) + push + (static_cast<T>(1e-3) * static_cast<T>(k % 7)));
                dx = next(dx, u, p);
                const T y = handed_over(dx(0) + p.y(0) + (static_cast<T>(0.01) * static_cast<T>((k * 7) % 5 - 2)));
                about.step(ColVec{y}, ColVec{u});
                hand.step(ColVec{handed_over(y - p.y(0))}, ColVec{handed_over(u - p.u(0))});
                CHECK(about.last_qp_status() == hand.last_qp_status());
                CHECK(within_ulps(about.state()(0), hand.state()(0) + p.x(0), T{1})); // the position: the point added once, an ulp of x_op
                // The velocity, whose point is 0, is what the window holds: to the rounding of the window's positions, where
                // fast-math regrouping u − u_op with the window's terms left 140 ε.
                CHECK(within_ulps(about.state()(1), hand.state()(1), T{16}, T{1} + damp::abs(hand.state()(0))));
                CHECK(within_ulps(about.state()(2), hand.state()(2) + p.u(0), T{2})); // the delay states: the inputs applied
                CHECK(about.state()(0) >= p.x(0) - static_cast<T>(0.25));             // the floor, absolute
            }
        }
    }

    TEST_CASE_TEMPLATE("An MHE at a far point starts from its absolute InitialEstimate, and reset() returns there: the hand one's start in deviations", T, float, double) {
        const Point<T>           p{kFar};
        Law<kMheFarStart, T>     about;
        Law<kMheFarStartHand, T> hand;
        const ColVec<4, T>       start{static_cast<T>(4096.125), T{0}, T{2}, T{2}};
        for (int pass = 0; pass < 2; ++pass) {
            CHECK(about.state() == start); // as given: no point added to a deviation formed from it
            ColVec<2, T> dx{static_cast<T>(0.125), T{0}};
            for (int k = 0; k < 120; ++k) {
                const T push = static_cast<T>(0.5) * static_cast<T>(((k / 10) % 2 == 0) ? 1 : -1);
                const T u = handed_over(p.u(0) + push + (static_cast<T>(1e-3) * static_cast<T>(k % 7)));
                dx = next(dx, u, p);
                const T y = handed_over(dx(0) + p.y(0) + (static_cast<T>(0.01) * static_cast<T>((k * 7) % 5 - 2)));
                about.step(ColVec{y}, ColVec{u});
                hand.step(ColVec{handed_over(y - p.y(0))}, ColVec{handed_over(u - p.u(0))});
                CHECK(about.last_qp_status() == hand.last_qp_status());
                CHECK(within_ulps(about.state()(0), hand.state()(0) + p.x(0), T{1}));
                CHECK(within_ulps(about.state()(1), hand.state()(1), T{16}, T{1} + damp::abs(hand.state()(0))));
                CHECK(within_ulps(about.state()(2), hand.state()(2) + p.u(0), T{2}));
            }
            CHECK(about.state()(0) != start(0)); // the updates moved it
            about.reset();
            hand.reset();
        }
    }

    TEST_CASE("An MHE design without a point pays nothing for it: no storage, and the type it was") {
        static_assert(!decltype(kMheHand)::shape.about_point());
        static_assert(sizeof(Law<kMheHand, float>) < sizeof(Law<kMhe, float>));
        CHECK(kMheHand.success);
    }
}
