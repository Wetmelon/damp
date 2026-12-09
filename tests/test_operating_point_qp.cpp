// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The MPC, the MHE and the model inverses about an operating point (#336): the linearization as the
// plant, or an OperatingPoint option, and a runtime in absolute units. Each is checked against the
// same design on the deviations by hand, its limits less the point, ticked on x − x_op, y − y_op and
// r − y_op with the point added back to what it reports, to a few ulps.

#include <type_traits>

#include "damp/backend.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/input_limits.hpp"
#include "damp/design/linearization.hpp"
#include "damp/design/model_inverse.hpp"
#include "damp/design/state_limits.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/mhe.hpp"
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
// read by a sensor with its own offset (y off C·x). kMoved is another point of the same model: the
// cart 0.3 further up, the same pull, the reading 0.3 more.
constexpr StateSpace             kCart{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
constexpr design::OperatingPoint kPoint{.x = {0.5, 0.0}, .u = {2.0}, .y = {0.7}};
constexpr design::OperatingPoint kMoved{.x = {0.8, 0.0}, .u = {2.0}, .y = {1.0}};
constexpr double                 kLow = 0.5;
constexpr double                 kHigh = 3.5;
constexpr design::MPCCost        kCost{.Qy = 10.0, .Rdu = 0.5, .Ru = 0.05};

// The limits about the point, and by hand on the deviations: u, its rate, the output and the position.
constexpr design::InputLimits     kInput{.lower = {kLow}, .upper = {kHigh}};
constexpr design::InputLimits     kInputHand{.lower = {kLow - 2.0}, .upper = {kHigh - 2.0}};
constexpr design::InputRateLimits kRate{.lower = {-20.0}, .upper = {20.0}};
constexpr design::OutputLimits    kOutput{.outputs = {0}, .lower = {0.2}, .upper = {1.6}};
constexpr design::OutputLimits    kOutputHand{.outputs = {0}, .lower = {0.2 - 0.7}, .upper = {1.6 - 0.7}};
constexpr design::StateLimits     kState{.states = {0}, .lower = {0.1}, .upper = {1.5}};
constexpr design::StateLimits     kStateHand{.states = {0}, .lower = {0.1 - 0.5}, .upper = {1.5 - 0.5}};

constexpr auto kMpc = design::mpc<12, 4>(kCart, kTs, kCost, design::TrackedOutputs{}, kInput, kRate, kOutput, kState, kPoint);
constexpr auto kMpcHand = design::mpc<12, 4>(kCart, kTs, kCost, design::TrackedOutputs{}, kInputHand, kRate, kOutputHand, kStateHand);
constexpr auto kMpcMoved = design::mpc<12, 4>(kCart, kTs, kCost, design::TrackedOutputs{}, kInput, kRate, kOutput, kState, kMoved);
static_assert(kMpc.success && kMpcHand.success && kMpcMoved.success);

constexpr design::KalmanNoise      kNoise{.Q = Matrix{{1e-4, 0.0}, {0.0, 1e-2}}, .R = 1e-4};
constexpr design::InputDisturbance kLoad{.walk = 1e-2};
constexpr auto                     kOffsetFree = design::mpc<12, 4>(kCart, kTs, kCost, kNoise, kLoad, kInput, kOutput, kPoint);
constexpr auto                     kOffsetFreeHand = design::mpc<12, 4>(kCart, kTs, kCost, kNoise, kLoad, kInputHand, kOutputHand);
constexpr auto                     kOffsetFreeMoved = design::mpc<12, 4>(kCart, kTs, kCost, kNoise, kLoad, kInput, kOutput, kMoved);
static_assert(kOffsetFree.success && kOffsetFreeHand.success && kOffsetFreeMoved.success);

// A filter and no disturbance model: the regulator, and with a target.
constexpr auto kFiltered = design::mpc<12, 4>(kCart, kTs, kCost, kNoise, kInput, kPoint);
constexpr auto kFilteredHand = design::mpc<12, 4>(kCart, kTs, kCost, kNoise, kInputHand);
constexpr auto kFilteredTracked = design::mpc<12, 4>(kCart, kTs, kCost, kNoise, design::TrackedOutputs{}, kInput, kPoint);
constexpr auto kFilteredTrackedHand = design::mpc<12, 4>(kCart, kTs, kCost, kNoise, design::TrackedOutputs{}, kInputHand);
static_assert(kFiltered.success && kFilteredHand.success && kFilteredTracked.success && kFilteredTrackedHand.success);

constexpr auto kRegulator = design::mpc<12, 4>(kCart, kTs, kCost, kInput, kPoint);
constexpr auto kRegulatorHand = design::mpc<12, 4>(kCart, kTs, kCost, kInputHand);
constexpr auto kDelayed = design::mpc<12, 4>(kCart, kTs, kCost, design::TrackedOutputs{}, kInput, design::InputDelay<2>{0.08}, kPoint);
constexpr auto kDelayedHand = design::mpc<12, 4>(kCart, kTs, kCost, design::TrackedOutputs{}, kInputHand, design::InputDelay<2>{0.08});
static_assert(kRegulator.success && kRegulatorHand.success && kDelayed.success && kDelayedHand.success);

// The MHE: a hard floor under the position, absolute 0.3, by hand 0.3 − 0.5.
constexpr design::StateLimits kFloor{.states = {0}, .lower = {0.3}, .lower_ecr = {0.0}};
constexpr design::StateLimits kFloorHand{.states = {0}, .lower = {0.3 - 0.5}, .lower_ecr = {0.0}};
constexpr auto                kMhe = design::mhe<6>(kCart, kTs, kNoise, kFloor, kPoint);
constexpr auto                kMheHand = design::mhe<6>(kCart, kTs, kNoise, kFloorHand);
constexpr auto                kMheMoved = design::mhe<6>(kCart, kTs, kNoise, kFloor, kMoved);
constexpr auto                kMheLoad = design::mhe<6>(kCart, kTs, kNoise, kFloor, kLoad, kPoint);
constexpr auto                kMheLoadHand = design::mhe<6>(kCart, kTs, kNoise, kFloorHand, kLoad);
static_assert(kMhe.success && kMheHand.success && kMheMoved.success && kMheLoad.success && kMheLoadHand.success);

// The inverses, on a lag that the stable inverse takes (the sampled double integrator's zero at −1
// it refuses): 1/((s + 1)(s + 2)), held at x = 0.4 by u = 0.8.
constexpr StateSpace             kLag{.A = Matrix{{0.0, 1.0}, {-2.0, -3.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
constexpr design::OperatingPoint kHeld{.x = {0.4, 0.0}, .u = {0.8}, .y = {0.45}};
constexpr design::OperatingPoint kHeldMoved{.x = {0.6, 0.0}, .u = {1.2}, .y = {0.65}};
constexpr auto                   kForward = design::state_feedforward(kLag, kTs, kHeld);
constexpr auto                   kForwardHand = design::state_feedforward(kLag, kTs);
constexpr auto                   kForwardMoved = design::state_feedforward(kLag, kTs, kHeldMoved);
constexpr auto                   kInverse = design::output_inverse<4>(kLag, kTs, kHeld);
constexpr auto                   kInverseHand = design::output_inverse<4>(kLag, kTs);
constexpr auto                   kInverseMoved = design::output_inverse<4>(kLag, kTs, kHeldMoved);
static_assert(kForward.success && kForwardHand.success && kForwardMoved.success && kInverse.success && kInverseHand.success && kInverseMoved.success);

// The model the loops run on, in deviations from the point.
constexpr auto kModel = *discretize(kCart, kTs);

/** @brief The point @p op's x, u and y in the scalar @p T. */
template<typename T>
struct Point {
    ColVec<2, T> x;
    ColVec<1, T> u;
    ColVec<1, T> y;

    template<typename P>
    explicit Point(const P& op) : x(op.x.template as<T>()), u(op.u.template as<T>()), y(op.y.template as<T>()) {}
};

/** @brief The cart's next deviation from the point under the absolute input @p u, and a push @p push on it. */
template<typename T>
ColVec<2, T> next(const ColVec<2, T>& dx, T u, const Point<T>& p, T push = T{0}) {
    return ColVec<2, T>((kModel.A.as<T>() * dx) + (kModel.B.as<T>() * ColVec<1, T>{u - p.u(0) + push}));
}

/** @brief A measured-state MPC about the point against the one on deviations by hand: r in y's units, steps that ride the limits. */
template<typename T, typename Law, typename Hand>
void check_measured(Law& law, Hand& hand, int ticks = 160) {
    const Point<T> p{kPoint};
    ColVec<2, T>   dx{static_cast<T>(-0.3), T{0}};
    for (int k = 0; k < ticks; ++k) {
        const T r = (k < 80) ? static_cast<T>(1.4) : static_cast<T>(0.4); // up to near the output's ceiling, then down
        const T u = law.step(r, ColVec<2, T>(dx + p.x));
        const T u_hand = hand.step(r - p.y(0), dx) + p.u(0);
        CHECK(within_ulps(u, u_hand, T{512}, static_cast<T>(kHigh)));
        CHECK(u >= static_cast<T>(kLow));
        CHECK(u <= static_cast<T>(kHigh));
        CHECK(law.last_status() == hand.last_status());
        dx = next(dx, u, p);
    }
    CHECK(within_ulps(law.applied(), hand.applied() + p.u(0), T{512}, static_cast<T>(kHigh)));
}

/** @brief An offset-free MPC about the point against the hand one: absolute readings and r, a load it learns, an absolute estimate. */
template<typename T, typename Law, typename Hand>
void check_offset_free(Law& law, Hand& hand) {
    const Point<T> p{kPoint};
    ColVec<2, T>   dx{static_cast<T>(0.2), T{0}};
    const T        r = static_cast<T>(1.1);
    for (int k = 0; k < 200; ++k) {
        const ColVec<1, T> dy = kModel.C.as<T>() * dx;
        const T            u = law.step(r, ColVec<1, T>(dy + p.y));
        const T            u_hand = hand.step(r - p.y(0), dy) + p.u(0);
        CHECK(within_ulps(u, u_hand, T{1024}, static_cast<T>(kHigh)));
        dx = next(dx, u, p, static_cast<T>(-0.3)); // a load the model does not know
    }
    CHECK(within_ulps(law.state_estimate(), ColVec<2, T>(hand.state_estimate() + p.x), T{1024}, T{1}));
    CHECK(within_ulps(law.disturbance_estimate(), hand.disturbance_estimate(), T{1024}, T{1}));
    CHECK(damp::abs((dx(0) + p.y(0)) - r) < static_cast<T>(1e-2)); // offset-free: the reading at r despite the load
}

/** @brief Two MPCs fed the same absolute data, to a few ulps of the input's range. */
template<typename T, typename A, typename B, typename Read>
void check_alike(A& a, B& b, const Point<T>& p, Read read, int ticks = 120) {
    ColVec<2, T> dx{static_cast<T>(-0.25), T{0}};
    for (int k = 0; k < ticks; ++k) {
        const T u = a.step(static_cast<T>(1.3), read(dx, p));
        const T v = b.step(static_cast<T>(1.3), read(dx, p));
        CHECK(within_ulps(u, v, T{1024}, static_cast<T>(kHigh)));
        dx = next(dx, u, p);
    }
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
        CHECK(about.last_status() == hand.last_status());
        CHECK(within_ulps(about.state_estimate(), ColVec<2, T>(hand.state_estimate() + p.x), T{1024}, T{1}));
        CHECK(about.state()(0) >= static_cast<T>(0.3) - static_cast<T>(1e-5)); // the floor, absolute
    }
    CHECK(within_ulps(about.window_state(0), ColVec<2, T>(hand.window_state(0) + p.x), T{1024}, T{1}));
}

/** @brief Whether @p L takes set_operating_point. */
template<typename L>
concept moves_point = requires(L law) { law.set_operating_point(kPoint); };

} // namespace

TEST_SUITE("Operating point: MPC, MHE and the model inverses") {
    TEST_CASE("An MPC about a point is the one on deviations by hand, its limits absolute: the Law and ::Dense, float and double") {
        {
            Law<kMpc, float>     law;
            Law<kMpcHand, float> hand;
            check_measured<float>(law, hand);
        }
        {
            Law<kMpc, double>::Dense     law{kMpc.as<double>()};
            Law<kMpcHand, double>::Dense hand{kMpcHand.as<double>()};
            check_measured<double>(law, hand);
            CHECK(law.limits().input.lower(0) == kLow); // absolute, as the design gave them
            CHECK(law.limits().output.upper(0) == 1.6);
            CHECK(law.limits().state.lower(0) == 0.1);
            CHECK(kMpc.limits.input.upper(0) == kHigh);
            CHECK(within_ulps(kMpc.mpc.b_bound, kMpcHand.mpc.b_bound, 4.0, 1.0)); // the QP's rows: the limits less the point
            CHECK(within_ulps(law.operating_point().y, kPoint.y, 1.0));
        }
    }

    TEST_CASE("set_limits takes absolute limits about a point: the hand MPC with them less the point") {
        Law<kMpc, float>::Dense     law{kMpc.as<float>()};
        Law<kMpcHand, float>::Dense hand{kMpcHand.as<float>()};
        auto                        lim = law.limits();
        auto                        lim_hand = hand.limits();
        lim.output.upper(0) = 1.2f;
        lim_hand.output.upper(0) = 1.2f - 0.7f;
        lim.input.upper(0) = 3.0f;
        lim_hand.input.upper(0) = 1.0f;
        REQUIRE(law.set_limits(lim));
        REQUIRE(hand.set_limits(lim_hand));
        CHECK(law.limits().output.upper(0) == 1.2f);
        check_measured<float>(law, hand);
    }

    TEST_CASE("An offset-free MPC about a point: the filter's absolute readings and estimate, its d̂ learning the load") {
        {
            Law<kOffsetFree, float>     law;
            Law<kOffsetFreeHand, float> hand;
            check_offset_free<float>(law, hand);
        }
        {
            Law<kOffsetFree, double>::Tunable     law;
            Law<kOffsetFreeHand, double>::Tunable hand;
            check_offset_free<double>(law, hand);
        }
        {
            Law<kOffsetFree, float>::Dense     law{kOffsetFree.as<float>()};
            Law<kOffsetFreeHand, float>::Dense hand{kOffsetFreeHand.as<float>()};
            check_offset_free<float>(law, hand);
        }
    }

    TEST_CASE_TEMPLATE("An MPC on a filter with no disturbance model about a point: the estimate read absolute, with a target or without", T, float, double) {
        const Point<T> p{kPoint};
        {
            Law<kFiltered, T>     law;
            Law<kFilteredHand, T> hand;
            ColVec<2, T>          dx{static_cast<T>(0.1), T{0}};
            for (int k = 0; k < 60; ++k) {
                const ColVec<1, T> dy = kModel.C.as<T>() * dx;
                const T            u = law.step(ColVec<1, T>(dy + p.y));
                CHECK(within_ulps(u, hand.step(dy) + p.u(0), T{512}, static_cast<T>(kHigh))); // the estimate's deviation read as absolute: x_op off twice
                dx = next(dx, u, p);
            }
        }
        typename Law<kFilteredTracked, T>::Dense     law{kFilteredTracked.as<T>()};
        typename Law<kFilteredTrackedHand, T>::Dense hand{kFilteredTrackedHand.as<T>()};
        ColVec<2, T>                                 dx{static_cast<T>(-0.2), T{0}};
        for (int k = 0; k < 60; ++k) {
            const ColVec<1, T> dy = kModel.C.as<T>() * dx;
            const T            u = law.step(static_cast<T>(1.1), ColVec<1, T>(dy + p.y));
            CHECK(within_ulps(u, hand.step(static_cast<T>(1.1) - p.y(0), dy) + p.u(0), T{512}, static_cast<T>(kHigh)));
            dx = next(dx, u, p);
        }
    }

    TEST_CASE("reset() about a point keeps the measured state, as without one: the held input returns to u_op") {
        Law<kRegulator, double>     law;
        Law<kRegulatorHand, double> hand;
        const Point<double>         p{kPoint};
        const ColVec<2>             dx{0.2, 0.0};
        law.update(ColVec<2>(dx + p.x));
        hand.update(dx);
        law.reset();
        hand.reset();
        CHECK(within_ulps(law.control(), hand.control() + p.u(0), 512.0, kHigh)); // reset() put x_op in the state's place
        CHECK(law.applied() != doctest::Approx(p.u(0)));                          // a command off u_op: the state was kept
    }

    TEST_CASE("A regulator about a point takes the planned trajectory absolute, and holds the point without one") {
        Law<kRegulator, double>     law;
        Law<kRegulatorHand, double> hand;
        const Point<double>         p{kPoint};
        ColVec<2>                   dx{0.2, 0.0};
        for (int k = 0; k < 120; ++k) {
            const ColVec<2> x = dx + p.x;
            const double    s = 0.004 * k;
            const ColVec<2> x_ref{0.5 + s, 0.08}; // absolute
            const ColVec<1> u_ref{2.0};
            const double    u = (k < 60) ? law.step(x) : law.step(x_ref, u_ref, x);
            const double    u_hand = ((k < 60) ? hand.step(dx) : hand.step(x_ref - p.x, u_ref - p.u, dx)) + p.u(0);
            CHECK(within_ulps(u, u_hand, 512.0, kHigh));
            dx = next(dx, u, p);
        }
    }

    TEST_CASE("An MPC with an InputDelay about a point: the delay states at u_op from the start and after reset()") {
        for (int pass = 0; pass < 2; ++pass) {
            Law<kDelayed, double>     law;
            Law<kDelayedHand, double> hand;
            if (pass == 1) {
                check_measured<double>(law, hand, 20);
                law.reset();
                hand.reset();
                CHECK(law.applied() == 2.0); // the point's u: the deviation law's 0
            }
            check_measured<double>(law, hand);
        }
    }

    TEST_CASE("set_operating_point moves an MPC's point: the law designed at the new point, its limits kept") {
        const Point<double> p{kMoved};
        const auto          state = [](const ColVec<2>& dx, const Point<double>& q) { return dx + q.x; };
        const auto          reading = [](const ColVec<2>& dx, const Point<double>& q) { return (kModel.C * dx) + q.y; };
        {
            Law<kMpc, double>::Dense moved{kMpc.as<double>()};
            REQUIRE(moved.set_operating_point(kMoved));
            Law<kMpcMoved, double>::Dense there{kMpcMoved.as<double>()};
            check_alike<double>(moved, there, p, state);
            CHECK(moved.limits().input.lower(0) == kLow);
        }
        {
            Law<kOffsetFree, double>::Tunable moved;
            REQUIRE(moved.set_operating_point(kMoved));
            Law<kOffsetFreeMoved, double>::Tunable there;
            moved.estimator.reset(kMoved.x); // the filter's estimate stayed at the old point's: both from the same absolute state
            there.estimator.reset(kMoved.x);
            check_alike<double>(moved, there, p, reading);
        }
        {
            Law<kOffsetFree, float>::Dense moved{kOffsetFree.as<float>()};
            REQUIRE(moved.set_operating_point(kMoved));
            Law<kOffsetFreeMoved, float>::Dense there{kOffsetFreeMoved.as<float>()};
            moved.estimator.reset(kMoved.x.as<float>());
            there.estimator.reset(kMoved.x.as<float>());
            check_alike<float>(moved, there, Point<float>{kMoved}, [](const ColVec<2, float>& dx, const Point<float>& q) { return (kModel.C.as<float>() * dx) + q.y; });
        }
        static_assert(moves_point<Law<kMpc, float>>);         // the measured state's Law: its QP and point are members
        static_assert(!moves_point<Law<kOffsetFree, float>>); // its filter's point is a constant of the type
        static_assert(moves_point<Law<kOffsetFree, float>::Tunable>);
        static_assert(!moves_point<Law<kMpcHand, float>>); // no point to move

        Law<kMpc, double>::Dense law{kMpc.as<double>()};
        CHECK_FALSE(law.set_operating_point(design::OperatingPoint{.x = {runtime_nan(), 0.0}, .u = {2.0}, .y = {0.7}}));
        CHECK(law.operating_point().x(0) == 0.5); // nothing changed
    }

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
            about.reset(ColVec{0.6, 0.1});
            hand.reset(ColVec{0.1, 0.1});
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
                CHECK(within_ulps(about.disturbance_estimate(), hand.disturbance_estimate(), 1024.0, 1.0)); // d has no point
            }
        }
    }

    TEST_CASE("set_operating_point moves an MHE's point and keeps its window absolute: the estimator designed at the new point") {
        for (int at = 0; at < 30; at += 29) {
            MHE                 moved{kMhe};
            MHE                 there{kMheMoved};
            const Point<double> p{kMoved};
            ColVec<2>           dx{-0.1, -0.2};
            moved.reset(ColVec{0.6, 0.0}); // the same prior, absolute
            there.reset(ColVec{0.6, 0.0});
            for (int k = 0; k < 60; ++k) {
                if (k == at) {
                    REQUIRE(moved.set_operating_point(kMoved));
                }
                dx = next(dx, 2.2, p);
                const ColVec<1> y = (kModel.C * dx) + p.y;
                moved.step(y, ColVec{2.2});
                there.step(y, ColVec{2.2});
                if (k >= at) {
                    CHECK(within_ulps(moved.state(), there.state(), 1024.0, 1.0));
                }
            }
        }
        MHE about{kMhe};
        CHECK_FALSE(about.set_operating_point(design::OperatingPoint{.x = {0.5, 0.0}, .u = {runtime_nan()}, .y = {0.7}}));
        CHECK(about.operating_point().u(0) == 2.0);
    }

    TEST_CASE("The model inverses about a point: x*, u* and y* absolute, the Law, ::Tunable and ::Dense, float and double") {
        const auto check_forward = [](auto& about, auto& hand, auto one) {
            using T = decltype(one);
            const Point<T> p{kHeld};
            for (int k = 0; k < 20; ++k) {
                const T            s = static_cast<T>(0.01) * static_cast<T>(k);
                const ColVec<2, T> x{static_cast<T>(0.45) + s, static_cast<T>(0.2)};
                const ColVec<2, T> x_next{static_cast<T>(0.46) + s, static_cast<T>(0.2)};
                const T            u = about.control(x, x_next);
                const T            u_hand = hand.control(ColVec<2, T>(x - p.x), ColVec<2, T>(x_next - p.x)) + p.u(0);
                CHECK(within_ulps(u, u_hand, T{64}, T{1}));
            }
            const ColVec<2, T> at = p.x;
            CHECK(within_ulps(T(about.control(at, at)), p.u(0), T{16}, T{1})); // held at the point: its input
        };
        {
            Law<kForward, float>     about;
            Law<kForwardHand, float> hand;
            check_forward(about, hand, 1.0f);
        }
        {
            Law<kForward, double>::Tunable     about;
            Law<kForwardHand, double>::Tunable hand;
            check_forward(about, hand, 1.0);
        }
        {
            StateFeedforward about{kForward.as<float>()};
            StateFeedforward hand{kForwardHand.as<float>()};
            check_forward(about, hand, 1.0f);
        }

        const auto check_inverse = [](auto& about, auto& hand, auto one) {
            using T = decltype(one);
            using Preview = typename std::remove_cvref_t<decltype(about)>::Preview;
            const Point<T> p{kHeld};
            for (int k = 0; k < 30; ++k) {
                Preview ahead{};
                Preview ahead_hand{};
                for (size_t j = 0; j < ahead.size(); ++j) {
                    const T y = static_cast<T>(0.45) + (static_cast<T>(0.01) * static_cast<T>(k + static_cast<int>(j)));
                    ahead[j] = ColVec<1, T>{y};
                    ahead_hand[j] = ColVec<1, T>{y - p.y(0)};
                }
                const auto q = about.step(ahead);
                const auto q_hand = hand.step(ahead_hand);
                CHECK(within_ulps(q.x, ColVec<2, T>(q_hand.x + p.x), T{256}, T{16})); // u* runs to 10: its terms' size
                CHECK(within_ulps(q.u, ColVec<1, T>(q_hand.u + p.u), T{256}, T{16}));
            }
            about.reset();
            hand.reset();
            Preview rest{};
            for (auto& r : rest) {
                r = p.y;
            }
            const auto q = about.step(rest);
            CHECK(within_ulps(q.x, p.x, T{64}, T{1})); // at rest at y_op: the point
            CHECK(within_ulps(q.u, p.u, T{64}, T{1}));
        };
        {
            Law<kInverse, float>     about;
            Law<kInverseHand, float> hand;
            check_inverse(about, hand, 1.0f);
        }
        {
            Law<kInverse, double>::Tunable     about;
            Law<kInverseHand, double>::Tunable hand;
            check_inverse(about, hand, 1.0);
        }
        {
            OutputInverse about{kInverse.as<double>()};
            OutputInverse hand{kInverseHand.as<double>()};
            check_inverse(about, hand, 1.0);
        }
    }

    TEST_CASE("set_gains(res) installs an inverse's redesign at a new point, its offset with it") {
        StateFeedforward ff{kForward};
        REQUIRE(ff.set_gains(kForwardMoved));
        CHECK(within_ulps(ff.control(kHeldMoved.x, kHeldMoved.x), kHeldMoved.u(0), 16.0, 1.0));
        OutputInverse inverse{kInverse};
        REQUIRE(inverse.set_gains(kInverseMoved));
        typename decltype(inverse)::Preview rest{};
        for (auto& r : rest) {
            r = kHeldMoved.y;
        }
        const auto q = inverse.step(rest);
        CHECK(within_ulps(q.x, kHeldMoved.x, 64.0, 1.0));
        CHECK(within_ulps(q.u, kHeldMoved.u, 64.0, 1.0));
    }

    TEST_CASE("The linearization as the plant is the StateSpace with its point as an option; a failed one is refused") {
        static constexpr auto f = [](const ColVec<2>& x, const ColVec<1>& u) { return ColVec{x(1), u(0) - 2.0}; }; // the slope's pull of 2
        static constexpr auto h = [](const ColVec<2>& x, const ColVec<1>& /*u*/) { return ColVec{x(0) + 0.2}; };
        static constexpr auto lin = design::linearize(f, h, design::OperatingPoint{.x = {0.5, 0.0}, .u = {2.0}});
        const auto            mpc = design::mpc<12, 4>(lin, kTs, kCost, design::TrackedOutputs{}, kInput, kRate, kOutput, kState);
        const auto            mhe = design::mhe<6>(lin, kTs, kNoise, kFloor);
        const auto            ff = design::state_feedforward(lin, kTs);
        const auto            inv = design::output_inverse<4>(lin, kTs);
        REQUIRE(mpc.success);
        REQUIRE(mhe.success);
        REQUIRE(ff.success);
        CHECK(inv.status == design::DesignStatus::singular); // the sampled double integrator's zero at −1, as on the StateSpace
        CHECK(within_ulps(mpc.operating_point.y, kPoint.y, 8.0));
        CHECK(within_ulps(mhe.operating_point.x, kPoint.x, 8.0));
        MPC a{mpc};
        MPC b{kMpc};
        for (int k = 0; k < 20; ++k) {
            const ColVec<2> x{0.4 + (0.02 * k), 0.0};
            CHECK(within_ulps(a.step(1.2, x), b.step(1.2, x), 1e9, 1.0)); // the Jacobians are central differences
        }

        const double nan = runtime_nan();
        const auto   failed = design::linearize(f, h, design::OperatingPoint{.x = {nan, 0.0}, .u = {2.0}});
        REQUIRE_FALSE(failed.success);
        CHECK(design::mpc<12, 4>(failed, kTs, kCost, design::TrackedOutputs{}).status == failed.status);
        CHECK(design::mhe<6>(failed, kTs, kNoise).status == failed.status);
        CHECK(design::state_feedforward(failed, kTs).status == failed.status);
        CHECK(design::output_inverse<4>(failed, kTs).status == failed.status);
        CHECK(design::mpc<12, 4>(kCart, kTs, kCost, design::TrackedOutputs{}, design::OperatingPoint{.x = {nan, 0.0}}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::mhe<6>(kCart, kTs, kNoise, design::OperatingPoint{.x = {0.5, 0.0}, .u = {nan}}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::state_feedforward(kLag, kTs, design::OperatingPoint{.x = {nan, 0.0}}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::output_inverse<4>(kLag, kTs, design::OperatingPoint{.x = {0.4, 0.0}, .u = {0.8}, .y = {nan}}).status == design::DesignStatus::invalid_parameter);
    }

    TEST_CASE("A design without a point pays nothing for it: no storage, and the type it was") {
        static_assert(!decltype(kMpcHand)::kPoint && !decltype(kMheHand)::kPoint && !decltype(kForwardHand)::kPoint && !decltype(kInverseHand)::kPoint);
        static_assert(std::is_same_v<std::remove_cvref_t<decltype(kMpcHand.target)>, design::SteadyStateTargetResult<2, 1, 0, 1, double>>);
        static_assert(sizeof(Law<kMpcHand, float>) < sizeof(Law<kMpc, float>)); // the MPC holds its point as members, as its QP
        static_assert(sizeof(Law<kOffsetFreeHand, float>::Dense) < sizeof(Law<kOffsetFree, float>::Dense));
        static_assert(sizeof(Law<kMheHand, float>) < sizeof(Law<kMhe, float>));
        static_assert(sizeof(Law<kForward, float>) == sizeof(Law<kForwardHand, float>)); // the inverses' offsets: constants of the type
        static_assert(sizeof(Law<kInverse, float>) == sizeof(Law<kInverseHand, float>));
        static_assert(sizeof(Law<kForwardHand, float>::Dense) < sizeof(Law<kForward, float>::Dense));
        static_assert(sizeof(Law<kInverseHand, float>::Dense) < sizeof(Law<kInverse, float>::Dense));
        CHECK(kMpcHand.success);
    }
}
