// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// A design about an operating point (#336): the linearization as the plant, or an OperatingPoint
// option, and a law in absolute units. Each law is checked against the hand-offset law it
// replaces, the same design without the point ticked on x − x_op, y − y_op and r − y_op with
// u_op added to its command and its limits shifted by u_op, to a few ulps.

#include <type_traits>

#include "damp/backend.hpp"
#include "damp/controllers/lqg.hpp"
#include "damp/controllers/lqi.hpp"
#include "damp/controllers/lqr.hpp"
#include "damp/controllers/oflqg.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/input_limits.hpp"
#include "damp/design/linearization.hpp"
#include "damp/design/status.hpp"
#include "damp/design/steady_state_target.hpp"
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/estimation/observer.hpp"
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

constexpr double kTs = 0.01;

// A cart on a slope: a double integrator, its point the one a slope's pull of 2 holds at x = 0.5.
constexpr StateSpace      kCart{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
constexpr OperatingPoint  kPoint{.x = {0.5, 0.0}, .u = {2.0}, .y = {0.7}}; // y off C·x: a sensor with its own offset
constexpr double          kLow = -1.0;
constexpr double          kHigh = 3.0;
constexpr design::LQRCost kWeights{.Q = Matrix{{4.0, 0.0}, {0.0, 0.5}}, .R = 0.2};

constexpr auto kLqr = design::state_feedback(kCart, kTs, kWeights, design::InputLimits{.lower = {kLow}, .upper = {kHigh}}, kPoint);
constexpr auto kLqrHand = design::state_feedback(kCart, kTs, kWeights, design::InputLimits{.lower = {kLow - 2.0}, .upper = {kHigh - 2.0}});
constexpr auto kLqrZero = design::state_feedback(kCart, kTs, kWeights, design::InputLimits{.lower = {kLow}, .upper = {kHigh}}, OperatingPoint{.x = {0.0, 0.0}, .u = {0.0}});
constexpr auto kLqrNone = design::state_feedback(kCart, kTs, kWeights, design::InputLimits{.lower = {kLow}, .upper = {kHigh}});

constexpr auto kLqi = design::state_feedback(kCart, kTs, kWeights, design::IntegralAction{.Q = 20.0, .tracking_time = 0.05}, design::InputLimits{.lower = {kLow}, .upper = {kHigh}}, kPoint);
constexpr auto kLqiHand = design::state_feedback(kCart, kTs, kWeights, design::IntegralAction{.Q = 20.0, .tracking_time = 0.05}, design::InputLimits{.lower = {kLow - 2.0}, .upper = {kHigh - 2.0}});

constexpr design::KalmanNoise kNoise{.Q = Matrix{{1e-4, 0.0}, {0.0, 1e-2}}, .R = 1e-4};
constexpr auto                kLqg = design::state_feedback(kCart, kTs, kWeights, kNoise, design::TrackedOutputs{{0}}, design::InputLimits{.lower = {kLow}, .upper = {kHigh}}, kPoint);
constexpr auto                kLqgHand = design::state_feedback(kCart, kTs, kWeights, kNoise, design::TrackedOutputs{{0}}, design::InputLimits{.lower = {kLow - 2.0}, .upper = {kHigh - 2.0}});
constexpr auto                kOflqg = design::state_feedback(kCart, kTs, kWeights, kNoise, design::InputDisturbance{.walk = 1e-2}, design::InputLimits{.lower = {kLow}, .upper = {kHigh}}, kPoint);
constexpr auto                kOflqgHand = design::state_feedback(kCart, kTs, kWeights, kNoise, design::InputDisturbance{.walk = 1e-2}, design::InputLimits{.lower = {kLow - 2.0}, .upper = {kHigh - 2.0}});

static_assert(kLqr.success && kLqrHand.success && kLqrZero.success && kLqi.success && kLqiHand.success && kLqg.success && kLqgHand.success && kOflqg.success && kOflqgHand.success);

// The model the loops below run on, in deviations from the point.
constexpr auto kModel = *discretize(kCart, kTs);

/** @brief The point's x, u and y in the scalar @p T. */
template<typename T>
struct Point {
    ColVec<2, T> x = kPoint.x.as<T>();
    ColVec<1, T> u = kPoint.u.as<T>();
    ColVec<1, T> y = kPoint.y.as<T>();
};

/** @brief The plant's next deviation from the point under the absolute input @p u. */
template<typename T>
ColVec<2, T> next(const ColVec<2, T>& dx, const ColVec<1, T>& u, const Point<T>& p) {
    return ColVec<2, T>((kModel.A.as<T>() * dx) + (kModel.B.as<T>() * ColVec<1, T>(u - p.u)));
}

/** @brief A measured-state law about the point against the hand-offset one, ticked through a step that saturates. */
template<typename T, typename Law, typename Hand>
void check_measured(Law& law, Hand& hand) {
    const Point<T> p{};
    ColVec<2, T>   dx{static_cast<T>(0.4), T{0}};
    for (int k = 0; k < 300; ++k) {
        const ColVec<2, T> x = dx + p.x;
        const ColVec<1, T> u = law.step(x);
        const ColVec<1, T> u_hand = hand.step(dx) + p.u;
        CHECK(within_ulps(u(0), u_hand(0), T{16}, damp::abs(p.u(0))));
        CHECK(u(0) >= static_cast<T>(kLow));
        CHECK(u(0) <= static_cast<T>(kHigh));
        dx = next(dx, u, p);
    }
}

/** @brief An LQI about the point against the hand-offset one: r in y's units, a clamp it winds against, and a clamp after the law reported with back_calculate. */
template<typename T, typename Law, typename Hand>
void check_integral(Law& law, Hand& hand) {
    const Point<T>     p{};
    ColVec<2, T>       dx{};
    const ColVec<1, T> r{static_cast<T>(2.2)}; // far: the command rides its limit
    const ColVec<1, T> rail{static_cast<T>(2.5)};
    for (int k = 0; k < 400; ++k) {
        const ColVec<2, T> x = dx + p.x;
        const ColVec<1, T> u = law.step(r, x);
        const ColVec<1, T> u_hand = hand.step(ColVec<1, T>(r - p.y), dx) + p.u;
        CHECK(within_ulps(u(0), u_hand(0), T{64}, damp::abs(p.u(0))));
        const ColVec<1, T> applied{damp::min(u(0), rail(0))}; // an actuator's own clamp, after the law
        law.back_calculate(applied);
        hand.back_calculate(ColVec<1, T>(applied - p.u));
        dx = next(dx, applied, p);
    }
    CHECK(within_ulps(law.integral.xi(0), hand.integral.xi(0), T{64}, T{1}));
}

/** @brief A law on a filter about the point against the hand-offset one: absolute readings and r. */
template<typename T, typename Law, typename Hand>
void check_filtered(Law& law, Hand& hand) {
    const Point<T>     p{};
    ColVec<2, T>       dx{static_cast<T>(-0.3), T{0}};
    const ColVec<1, T> r{static_cast<T>(1.0)};
    for (int k = 0; k < 300; ++k) {
        const ColVec<1, T> dy = kModel.C.as<T>() * dx;
        const ColVec<1, T> u = law.step(r, ColVec<1, T>(dy + p.y));
        const ColVec<1, T> u_hand = hand.step(ColVec<1, T>(r - p.y), dy) + p.u;
        CHECK(within_ulps(u(0), u_hand(0), T{64}, damp::abs(p.u(0))));
        dx = next(dx, u, p);
    }
    CHECK(within_ulps(law.state_estimate(), ColVec<2, T>(hand.state_estimate() + p.x), T{64}, T{1}));
}

/** @brief Whether @p L takes set_operating_point. */
template<typename L>
concept moves_point = requires(L law) { law.set_operating_point(kPoint); };

} // namespace

TEST_SUITE("Operating point designs") {
    TEST_CASE("An LQR about a point is the hand-offset LQR, its limits absolute: the Law, ::Tunable and ::Dense, float and double") {
        {
            Law<kLqr, float>     law;
            Law<kLqrHand, float> hand;
            check_measured<float>(law, hand);
        }
        {
            Law<kLqr, double>::Tunable     law;
            Law<kLqrHand, double>::Tunable hand;
            check_measured<double>(law, hand);
        }
        {
            Law<kLqr, float>::Dense     law{kLqr.as<float>()};
            Law<kLqrHand, float>::Dense hand{kLqrHand.as<float>()};
            check_measured<float>(law, hand);
            CHECK(law.limits().input.lower(0) == static_cast<float>(kLow)); // absolute, as the design gave them
            CHECK(law.limits().input.upper(0) == static_cast<float>(kHigh));
        }
    }

    TEST_CASE("An LQI about a point is the hand-offset LQI: r in y's units, anti-windup on the absolute clamp and on one reported") {
        {
            Law<kLqi, float>     law;
            Law<kLqiHand, float> hand;
            check_integral<float>(law, hand);
        }
        {
            Law<kLqi, double>::Dense     law{kLqi};
            Law<kLqiHand, double>::Dense hand{kLqiHand};
            check_integral<double>(law, hand);
        }
    }

    TEST_CASE("An LQG and an OFLQG about a point are the hand-offset laws: absolute readings, an absolute estimate") {
        {
            Law<kLqg, float>     law;
            Law<kLqgHand, float> hand;
            check_filtered<float>(law, hand);
        }
        {
            Law<kLqg, double>::Tunable     law;
            Law<kLqgHand, double>::Tunable hand;
            check_filtered<double>(law, hand);
        }
        {
            Law<kOflqg, float>     law;
            Law<kOflqgHand, float> hand;
            check_filtered<float>(law, hand);
        }
        {
            Law<kOflqg, double>::Dense     law{kOflqg};
            Law<kOflqgHand, double>::Dense hand{kOflqgHand};
            check_filtered<double>(law, hand);
        }
    }

    TEST_CASE("A zero point is no point: the same commands, and on a Law no RAM") {
        Law<kLqrZero, float> zero;
        Law<kLqrNone, float> none;
        for (int k = -20; k <= 20; ++k) {
            const ColVec<2, float> x{0.1f * static_cast<float>(k), -0.05f * static_cast<float>(k)};
            CHECK(within_ulps(zero.step(x)(0), none.step(x)(0), 4.0f));
        }
        static_assert(sizeof(Law<kLqrZero, float>) == sizeof(Law<kLqrNone, float>));
        static_assert(sizeof(Law<kLqr, float>) == sizeof(Law<kLqrNone, float>)); // a point on a Law: constants of the type
        static_assert(sizeof(Law<kLqg, float>) == sizeof(Law<kLqgHand, float>));
        static_assert(sizeof(Law<kLqr, float>::Dense) > sizeof(Law<kLqrNone, float>::Dense)); // ::Dense holds it as members
        static_assert(!moves_point<Law<kLqr, float>>);                                        // nothing moves a Law's constants
        static_assert(!moves_point<Law<kLqrNone, float>::Dense>);                             // no point, nothing to move
        static_assert(moves_point<Law<kLqr, float>::Tunable> && moves_point<Law<kLqr, float>::Dense>);
    }

    TEST_CASE("set_operating_point moves the point, the gains and the limits kept: the law designed at the new point") {
        static constexpr OperatingPoint kOther{.x = {-0.25, 0.0}, .u = {-0.5}, .y = {-0.1}};
        static constexpr auto           kThere = design::state_feedback(kCart, kTs, kWeights, design::IntegralAction{.Q = 20.0, .tracking_time = 0.05}, design::InputLimits{.lower = {kLow}, .upper = {kHigh}}, kOther);
        Law<kLqi, double>::Dense        moved{kLqi};
        Law<kThere, double>::Dense      there{kThere};
        Law<kLqi, double>::Tunable      tunable;
        const auto                      limits = moved.limits();
        CHECK(moved.set_operating_point(kOther));
        CHECK(tunable.set_operating_point(kOther));
        CHECK(moved.limits().input.lower(0) == limits.input.lower(0));
        CHECK(moved.limits().input.upper(0) == limits.input.upper(0));
        for (int k = 0; k < 50; ++k) {
            const ColVec<2> x{-0.25 + (0.01 * k), 0.02};
            const double    u = there.step(ColVec{0.3}, x)(0);
            CHECK(within_ulps(moved.step(ColVec{0.3}, x)(0), u, 16.0, 1.0));
            CHECK(within_ulps(tunable.step(ColVec{0.3}, x)(0), u, 16.0, 1.0));
        }

        Law<kLqg, float>::Dense filtered{kLqg.as<float>()};
        filtered.update(ColVec{0.7f});
        const auto estimate = filtered.state_estimate();
        CHECK(filtered.set_operating_point(kOther.as<float>()));
        CHECK(within_ulps(filtered.state_estimate(), estimate, 8.0f, 1.0f)); // the estimate stays where it is

        Law<kLqr, float>::Dense held{kLqr.as<float>()};
        CHECK(held.set_operating_point(OperatingPoint{.x = {0.5f, 0.0f}, .u = {2.0f}})); // no y: an LQR on its state reads none
    }

    TEST_CASE("A point that is not finite is refused: by the design, and by set_operating_point with nothing changed") {
        const double         nan = runtime_nan();
        const OperatingPoint bad{.x = {nan, 0.0}, .u = {2.0}};
        CHECK(design::state_feedback(kCart, kTs, kWeights, bad).status == design::DesignStatus::invalid_parameter);
        CHECK(design::observer(kCart, kTs, design::ObserverPoles{-20.0, -25.0}, bad).status == design::DesignStatus::invalid_parameter);
        CHECK(design::steady_state_target(kCart, kTs, design::TrackedOutputs{{0}}, bad).status == design::DesignStatus::invalid_parameter);

        Law<kLqr, float>::Dense law{kLqr.as<float>()};
        const float             before = law.step(ColVec{0.6f, 0.0f})(0);
        CHECK_FALSE(law.set_operating_point(OperatingPoint{.x = {runtime_nan<float>(), 0.0f}, .u = {2.0f}}));
        CHECK(law.step(ColVec{0.6f, 0.0f})(0) == before);
    }

    TEST_CASE("The linearization as the plant is the StateSpace with its point as an option; a failed one is refused") {
        static constexpr auto f = [](const ColVec<2>& x, const ColVec<1>& u) { return ColVec{x(1), u(0) - 2.0}; }; // the slope's pull of 2
        static constexpr auto lin = design::linearize(f, [](const ColVec<2>& x, const ColVec<1>& /*u*/) { return ColVec{x(0) + 0.2}; }, OperatingPoint{.x = {0.5, 0.0}, .u = {2.0}});
        static constexpr auto from_lin = design::state_feedback(lin, kTs, kWeights, design::IntegralAction{.Q = 20.0, .tracking_time = 0.05}, design::InputLimits{.lower = {kLow}, .upper = {kHigh}});
        static_assert(from_lin.success);
        CHECK(within_ulps(from_lin.K, kLqi.K, 1e9)); // the Jacobians are central differences
        CHECK(within_ulps(from_lin.operating_point.y, kPoint.y, 8.0));
        Law<from_lin, double> a;
        Law<kLqi, double>     b;
        for (int k = 0; k < 20; ++k) {
            const ColVec<2> x{0.5 + (0.02 * k), 0.0};
            CHECK(within_ulps(a.step(ColVec{0.8}, x)(0), b.step(ColVec{0.8}, x)(0), 1e9, 1.0));
        }

        const double nan = runtime_nan();
        const auto   failed = design::linearize(f, OperatingPoint{.x = {nan, 0.0}, .u = {2.0}});
        REQUIRE_FALSE(failed.success);
        const auto refused = design::state_feedback(failed, kTs, kWeights);
        CHECK_FALSE(refused.success);
        CHECK(refused.status == failed.status);
        CHECK(design::kalman(failed, kTs, design::KalmanNoise{.Q = Matrix{{1e-4, 0.0}, {0.0, 1e-2}}, .R = Matrix{{1e-4, 0.0}, {0.0, 1e-4}}}).status == failed.status);
        StateFeedback dense{refused};
        CHECK_FALSE(dense.valid());
    }

    TEST_CASE("An observer about a point takes absolute readings and inputs, and its estimate is absolute") {
        static constexpr auto kAbout = design::observer(kCart, kTs, design::ObserverPoles{-20.0, -25.0}, kPoint);
        static constexpr auto kPlain = design::observer(kCart, kTs, design::ObserverPoles{-20.0, -25.0});
        Law<kAbout, float>    about;
        Law<kPlain, float>    plain;
        const Point<float>    p{};
        for (int k = 0; k < 50; ++k) {
            const ColVec<1, float> du{0.1f * static_cast<float>(k % 7)};
            const ColVec<1, float> dy{0.01f * static_cast<float>(k)};
            about.predict(ColVec<1, float>(du + p.u));
            plain.predict(du);
            about.update(ColVec<1, float>(dy + p.y));
            plain.update(dy);
            CHECK(within_ulps(about.state_estimate(), ColVec<2, float>(plain.state_estimate() + p.x), 32.0f, 1.0f));
        }
        static_assert(sizeof(Law<kAbout, float>) == sizeof(Law<kPlain, float>));
    }

    TEST_CASE("steady_state_target about a point: r in y's units, the target absolute") {
        constexpr auto kAbout = design::steady_state_target(kCart, kTs, design::TrackedOutputs{{0}}, kPoint);
        constexpr auto kPlain = design::steady_state_target(kCart, kTs, design::TrackedOutputs{{0}});
        static_assert(kAbout.success);
        const SteadyStateTarget about{kAbout};
        const SteadyStateTarget plain{kPlain};
        const auto              p = about.equilibrium(ColVec{1.2});
        const auto              q = plain.equilibrium(ColVec{1.2 - 0.7});
        CHECK(within_ulps(p.x, ColVec<2>(q.x + kPoint.x), 8.0, 1.0));
        CHECK(within_ulps(p.u, ColVec<1>(q.u + kPoint.u), 8.0, 1.0));
    }
}
