// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_pid_point.cpp
 * @brief design::pid about an operating point (a linearization as the plant, or an OperatingPoint
 *        option) against the hand-offset design, and design::Handover on the PID laws (#475)
 *
 * The law about a point takes and returns absolute values, and its terms read r − y_op and
 * y − y_op, each formed once: at a far point (x_op = 4096) in float it agrees with the same design
 * without the point ticked on the deviations, to a few ulps of u_op. Every reading and reference
 * goes through handed_over(), as a sensor's would, so fast-math cannot cancel the point in the test.
 */

#include <cmath>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/concepts.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/handover.hpp"
#include "damp/design/linearization.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/design/status.hpp"
#include "damp/law.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/toolbox/bounds.hpp"
#include "doctest.h"
#include "fade_check.hpp"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::check_fade;
using damp::test::runtime_nan;
using damp::test::within_ulps;

namespace {

constexpr double kTs = 0.01;

// A heater: ẋ = −x/τ + u/τ, y = x. At 4096 degrees it holds with 4096 in, far against a float's resolution there (4.9e-4).
constexpr StateSpace              kHeat{.A = Matrix{{-0.5}}, .B = Matrix{{0.5}}, .C = Matrix{{1.0}}};
constexpr design::OperatingPoint  kFar{.x = {4096.0}, .u = {4096.0}, .y = {4096.0}};
constexpr double                  kLow = 4086.0;
constexpr double                  kHigh = 4100.0;
constexpr design::ActuatorLimits  kLimits{.lower = {kLow}, .upper = {kHigh}};
constexpr design::ActuatorLimits  kLimitsHand{.lower = {kLow - 4096.0}, .upper = {kHigh - 4096.0}};
constexpr design::SetpointWeights kWeights{.b = 0.5, .c = 0.0}; // b ≠ 1: the P term reads b·(r − y_op) − (y − y_op), which the absolute b·r − y is not

constexpr auto kPiFar = design::pid(kHeat, kTs, design::LoopShape{.crossover = 4.0, .mode = PIDMode::PI}, kWeights, kLimits, kFar);
constexpr auto kPiHand = design::pid(kHeat, kTs, design::LoopShape{.crossover = 4.0, .mode = PIDMode::PI}, kWeights, kLimitsHand);
constexpr auto kPidFar = design::pid(kHeat, kTs, design::LoopShape{.crossover = 4.0}, design::DerivativeFilter{.Tf = 0.02}, kWeights, kLimits, kFar);
constexpr auto kPidHand = design::pid(kHeat, kTs, design::LoopShape{.crossover = 4.0}, design::DerivativeFilter{.Tf = 0.02}, kWeights, kLimitsHand);
constexpr auto kPdFar = design::pid(kHeat, kTs, design::LoopShape{.crossover = 4.0, .phase_margin = 100.0, .mode = PIDMode::PD}, design::DerivativeFilter{.Tf = 0.02}, kLimits, kFar);
constexpr auto kPdHand = design::pid(kHeat, kTs, design::LoopShape{.crossover = 4.0, .phase_margin = 100.0, .mode = PIDMode::PD}, design::DerivativeFilter{.Tf = 0.02}, kLimitsHand);
static_assert(kPiFar.success && kPiHand.success && kPidFar.success && kPidHand.success && kPdFar.success && kPdHand.success);

// AntiWindup::limits about the point are absolute, the bounds of u_op + I: the hand-offset design's are those less u_op.
constexpr design::AntiWindup kIntegralFar{.limits = {.lower = {4090.0}, .upper = {4097.0}}};
constexpr design::AntiWindup kIntegralHand{.limits = {.lower = {4090.0 - 4096.0}, .upper = {4097.0 - 4096.0}}};
constexpr auto               kPiClampedFar = design::pid(kHeat, kTs, design::LoopShape{.crossover = 4.0, .mode = PIDMode::PI}, kWeights, kLimits, kIntegralFar, kFar);
constexpr auto               kPiClampedHand = design::pid(kHeat, kTs, design::LoopShape{.crossover = 4.0, .mode = PIDMode::PI}, kWeights, kLimitsHand, kIntegralHand);
static_assert(kPiClampedFar.success && kPiClampedHand.success);

// Pay for use: no point, no Handover, the type it had.
static_assert(std::is_same_v<std::remove_cvref_t<decltype(kPiHand)>, design::PIDResult<double>>);
static_assert(std::is_same_v<std::remove_cvref_t<decltype(kPiFar)>, design::PIDResult<double, Holds::point>>);
static_assert(sizeof(design::PIDResult<double>) == sizeof(design::PIDResult<double, Holds::none>));
static_assert(std::is_same_v<decltype(PIDController{kPiHand.as<float>()}), PIDController<float>>);
static_assert(sizeof(Law<kPiFar, float>) == sizeof(Law<kPiHand, float>)); // the point a constant of the type
static_assert(sizeof(Law<kPiFar, float>::Tunable) == sizeof(Law<kPiHand, float>::Tunable) + (2 * sizeof(float)));
static_assert(sizeof(PIDController<float, PIDMode::PID, void, Holds::point>) == sizeof(PIDController<float>) + (4 * sizeof(float))); // the point, and the integral's limits less u_op
static_assert(SisoLaw<PIDController<float, PIDMode::PID, void, Holds::point | Holds::handover>, float>);
static_assert(SisoLaw<PController<float, Holds::point | Holds::handover>, float>);

/** @brief Whether @p L can move its point at run time. */
template<typename L>
concept Movable = requires(L& l) { l.set_operating_point(kFar); };
static_assert(Movable<Law<kPiFar, float>::Tunable> && Movable<Law<kPiFar, float>::Dense> && !Movable<Law<kPiFar, float>> && !Movable<Law<kPiHand, float>::Dense>);

/** @brief @p v as a sensor or a setpoint hands it over: read back from memory the compiler cannot see through, so no arithmetic of the test's folds into the law's. */
inline float handed_over(float v) {
    volatile float held = v;
    return held;
}

/** @brief A PID law about the far point against the hand-offset one, through a reference step that drives the command into its limits. */
template<typename Law, typename Hand>
void check_far(Law& law, Hand& hand) {
    constexpr auto model = *discretize(kHeat, kTs);
    const float    a = static_cast<float>(model.A(0, 0));
    const float    b = static_cast<float>(model.B(0, 0));
    const float    op = 4096.0f;
    float          dx = -0.75f;
    for (int k = 0; k < 400; ++k) {
        const float r = handed_over(op + ((k < 200) ? 2.0f : -0.5f)); // the first step rides the upper limit
        const float y = handed_over(op + dx);
        const float u = law.step(r, y);
        const float u_hand = hand.step(handed_over(r - op), handed_over(y - op)) + op;
        CHECK(within_ulps(u, u_hand, 64.0f, op));
        CHECK(u <= static_cast<float>(kHigh));
        CHECK(u >= static_cast<float>(kLow));
        dx = (a * dx) + (b * (u - op));
    }
}

} // namespace

TEST_SUITE("PID about an operating point") {
    TEST_CASE("A far point in float: the law about it against the hand-offset design") {
        SUBCASE("PI, setpoint weight b = 0.5, its own Law") {
            Law<kPiFar, float>  law;
            Law<kPiHand, float> hand;
            check_far(law, hand);
        }
        SUBCASE("PID with a filter, its ::Tunable") {
            Law<kPidFar, float>::Tunable  law;
            Law<kPidHand, float>::Tunable hand;
            check_far(law, hand);
        }
        SUBCASE("PD, its ::Dense") {
            Law<kPdFar, float>::Dense  law{kPdFar};
            Law<kPdHand, float>::Dense hand{kPdHand};
            check_far(law, hand);
        }
        SUBCASE("PID, the runtime from the result") {
            PIDController law{kPidFar.as<float>()};
            PIDController hand{kPidHand.as<float>()};
            check_far(law, hand);
        }
    }

    TEST_CASE("AntiWindup::limits about the point bound u_op + I, as the hand-offset design's bound I") {
        SUBCASE("its own Law") {
            Law<kPiClampedFar, float>  law;
            Law<kPiClampedHand, float> hand;
            check_far(law, hand);
            CHECK(law.limits().integral.upper(0) == 4097.0f);
        }
        SUBCASE("its ::Tunable") {
            Law<kPiClampedFar, float>::Tunable  law;
            Law<kPiClampedHand, float>::Tunable hand;
            check_far(law, hand);
        }
        SUBCASE("the runtime from the result: limits() reads them absolute, and set_limits and set_operating_point keep them so") {
            PIDController law{kPiClampedFar.as<float>()};
            PIDController hand{kPiClampedHand.as<float>()};
            check_far(law, hand);
            CHECK(law.limits().integral.lower(0) == 4090.0f);
            CHECK(law.limits().integral.upper(0) == 4097.0f);
            auto lim = law.limits();
            lim.integral = Bounds<1, float>{.lower = {4091.0f}, .upper = {4099.0f}};
            REQUIRE(law.set_limits(lim));
            CHECK(law.limits().integral.lower(0) == 4091.0f);
            CHECK(law.i_term() <= 4099.0f - 4096.0f);
            REQUIRE(law.set_operating_point(design::OperatingPoint{.x = {4000.0f}, .u = {4000.0f}, .y = {4000.0f}}));
            CHECK(law.limits().integral.lower(0) == 4091.0f);
            CHECK(law.limits().integral.upper(0) == 4099.0f);
        }
        SUBCASE("limits that no point holds exactly stay as set, however often the point moves") {
            PIDController law{kPiClampedFar.as<float>()};
            auto          lim = law.limits();
            lim.integral = Bounds<1, float>{.lower = {handed_over(4090.3f)}, .upper = {handed_over(4097.7f)}};
            REQUIRE(law.set_limits(lim));
            CHECK(law.limits().integral.upper(0) == lim.integral.upper(0));
            for (int i = 0; i < 1000; ++i) {
                const float u_op = handed_over(static_cast<float>(i) * 7.3f); // formed from the box less the last point, the limits walked off by an ulp
                REQUIRE(law.set_operating_point(design::OperatingPoint{.x = {u_op}, .u = {u_op}, .y = {u_op}}));
            }
            CHECK(law.limits().integral.lower(0) == lim.integral.lower(0));
            CHECK(law.limits().integral.upper(0) == lim.integral.upper(0));
        }
    }

    TEST_CASE("At the point the law commands u_op, and track hands over in absolute units") {
        PIController law{kPiFar.as<float>()};
        CHECK(law.step(4096.0f, 4096.0f) == doctest::Approx(4096.0f));
        CHECK(law.limits().actuator.upper(0) == static_cast<float>(kHigh)); // absolute, as given
        law.track(4090.0f, 4096.0f, 4096.5f);
        CHECK(within_ulps(law.step(4096.0f, 4096.5f), 4090.0f, 16.0f, 4096.0f)); // bumpless
        PDController pd{kPdFar.as<float>()};
        CHECK(pd.step(4096.0f, 4096.0f) == doctest::Approx(4096.0f)); // no integral to find u_op: the point is it
    }

    TEST_CASE("A move limit about the point: the first move is from u_op, at construction and after reset()") {
        static constexpr design::ActuatorRateLimits kRate{.lower = {-50.0}, .upper = {50.0}}; // 0.5 a tick
        static constexpr auto                       kFarMove = design::pid(kHeat, kTs, design::LoopShape{.crossover = 4.0, .mode = PIDMode::PI}, kRate, kFar);
        static constexpr auto                       kHandMove = design::pid(kHeat, kTs, design::LoopShape{.crossover = 4.0, .mode = PIDMode::PI}, kRate);
        const auto                                  check = [](auto law) {
            Law<kHandMove, float> hand;
            for (int run = 0; run < 2; ++run) {
                CHECK(law.last_command() == 4096.0f);
                for (int k = 0; k < 20; ++k) { // a step of 4: the first commands ride the move limit
                    const float u = law.step(handed_over(4100.0f), handed_over(4096.0f));
                    CHECK(within_ulps(u, hand.step(handed_over(4.0f), handed_over(0.0f)) + 4096.0f, 16.0f, 4096.0f));
                }
                law.reset();
                hand.reset();
            }
        };
        check(Law<kFarMove, float>{});
        check(Law<kFarMove, float>::Tunable{});
        check(PIController{kFarMove.as<float>()});
    }

    TEST_CASE("set_operating_point moves the point, refuses one not finite, and operating_point reads it") {
        PIController law{kPiFar.as<float>()};
        CHECK(law.operating_point().u(0) == 4096.0f);
        CHECK(law.operating_point().y(0) == 4096.0f);
        law.track(4090.0f, 4096.0f, 4096.5f);
        const float held = law.i_term();
        CHECK(law.set_operating_point(design::OperatingPoint{.x = {1.0}, .u = {4095.0}, .y = {30.0}})); // the plant's point, x unread
        CHECK(law.operating_point().u(0) == 4095.0f);
        CHECK(law.operating_point().y(0) == 30.0f);
        CHECK(law.i_term() == held);                                                    // the integral stays where it is
        CHECK(law.step(30.0f, 30.0f) == doctest::Approx(4095.0f + held).epsilon(1e-6)); // inside the limits
        const float nan = runtime_nan<float>();
        CHECK_FALSE(law.set_operating_point(design::OperatingPoint<1, 1, 1, float>{.x = {0.0f}, .u = {nan}, .y = {30.0f}}));
        CHECK(law.operating_point().u(0) == 4095.0f);                                         // nothing changed
        CHECK(law.set_operating_point(design::OperatingPoint{.x = {}, .u = {}, .y = {7.0}})); // .u left out: 0
        CHECK(law.operating_point().u(0) == 0.0f);
        Law<kPiFar, float>::Tunable tunable;
        CHECK(tunable.operating_point().y(0) == 4096.0f);
        auto g = tunable.gains();
        g.Kp = g.Kp * 1.5f;
        CHECK(tunable.set_gains(g));
        CHECK(tunable.operating_point().y(0) == 4096.0f); // the gains, not the point
    }

    TEST_CASE_TEMPLATE("Moving the point or the setpoint weight c at rest is no step to the derivative", T, float, double) {
        const auto at = [](double y_op, double c) {
            return damp::as<T>(design::pid(
                kHeat, kTs, design::LoopShape{.crossover = 4.0}, design::DerivativeFilter{.Tf = 0.02}, design::SetpointWeights{.b = 1.0, .c = c},
                design::OperatingPoint{.x = {y_op}, .u = {2.0}, .y = {y_op}}
            ));
        };
        const T    r{3};
        const auto rested = [&] {
            PIDController law{at(3.0, 0.0)};
            REQUIRE(law.valid());
            REQUIRE(law.gains().Kd > T{0});
            for (int k = 0; k < 50; ++k) {
                static_cast<void>(law.step(r, r));
            }
            return law;
        };
        auto moved = rested();
        REQUIRE(moved.set_operating_point(design::OperatingPoint{.x = {}, .u = {2.0}, .y = {3.5}}));
        auto weighted = rested();
        auto g = weighted.gains();
        g.c = T{1};
        REQUIRE(weighted.set_gains(g));
        auto redesigned = rested();
        REQUIRE(redesigned.set_gains(at(3.5, 0.5)));
        for (auto* law : {&moved, &weighted, &redesigned}) {
            for (int k = 0; k < 3; ++k) {
                CHECK(static_cast<double>(law->step(r, r)) == doctest::Approx(2.0).epsilon(1e-5));
                CHECK(std::abs(static_cast<double>(law->d_term())) < 1e-4);
            }
        }
    }

    TEST_CASE_TEMPLATE("set_gains(res) of a redesign at another point keeps the integral's limits absolute, as set_operating_point does", T, float, double) {
        const auto at = [](double u_op) {
            return design::pid(
                kHeat, kTs, design::LoopShape{.crossover = 4.0, .mode = PIDMode::PI}, design::AntiWindup{.limits = {.lower = {-1.0}, .upper = {1.0}}},
                design::OperatingPoint{.x = {0.0}, .u = {u_op}, .y = {0.0}}
            );
        };
        const auto from = at(0.0);
        const auto to = at(10.0);
        REQUIRE(from.success);
        REQUIRE(to.success);
        PIDController redesigned{damp::as<T>(from)};
        PIDController moved{damp::as<T>(from)};
        PIDController fresh{damp::as<T>(to)};
        REQUIRE(redesigned.set_gains(to));
        REQUIRE(moved.set_operating_point(design::OperatingPoint{.x = {0.0}, .u = {10.0}, .y = {0.0}}));
        for (int k = 0; k < 200; ++k) { // a held error winds I up to its limit
            static_cast<void>(redesigned.step(T{1}, T{0}));
            static_cast<void>(moved.step(T{1}, T{0}));
            static_cast<void>(fresh.step(T{1}, T{0}));
        }
        CHECK(redesigned.limits().integral.lower(0) == T{-1});
        CHECK(redesigned.limits().integral.upper(0) == T{1});
        CHECK(T{10} + redesigned.i_term() <= T{1}); // u_op + I inside the absolute limits
        CHECK(within_ulps(redesigned.i_term(), moved.i_term(), T{16}, T{10}));
        CHECK(within_ulps(redesigned.last_command(), fresh.last_command(), T{16}, T{10}));
    }

    TEST_CASE("A linearization as the plant: about its point, refused where it is not at rest") {
        const auto f = [](const ColVec<1>& x, const ColVec<1>& u) { return ColVec{(-0.5 * x(0) * x(0) / 20.0) + (0.5 * u(0))}; };
        const auto h = [](const ColVec<1>& x, const ColVec<1>& /*u*/) { return ColVec{x(0)}; };
        const auto lin = design::linearize(f, h, design::OperatingPoint{.x = {20.0}, .u = {20.0}});
        REQUIRE(lin.success);
        const auto res = design::pid(lin, kTs, design::LoopShape{.crossover = 4.0, .mode = PIDMode::PI});
        static_assert(std::remove_cvref_t<decltype(res)>::kPoint);
        REQUIRE(res.success);
        CHECK(res.operating_point.u(0) == 20.0);
        CHECK(res.operating_point.y(0) == 20.0);
        PIController law{res};
        CHECK(law.step(20.0, 20.0) == doctest::Approx(20.0));
        const auto moving = design::linearize(f, h, design::OperatingPoint{.x = {20.0}, .u = {25.0}});
        CHECK(design::pid(moving, kTs, design::LoopShape{.crossover = 4.0, .mode = PIDMode::PI}).status == design::DesignStatus::not_at_rest);
        const double nan = runtime_nan<double>();
        CHECK(design::pid(kHeat, kTs, design::LoopShape{.crossover = 4.0}, design::OperatingPoint{.x = {nan}, .u = {1.0}}).status == design::DesignStatus::invalid_parameter);
    }
}

namespace {

constexpr double           kFade = 0.05;
constexpr design::Handover kHandover{.fade_time = kFade};
constexpr design::Parallel kP{.Kp = 2.0, .Ki = 0.0, .Kd = 0.0};
constexpr design::Parallel kPd{.Kp = 2.0, .Ki = 0.0, .Kd = 0.05};
constexpr design::Parallel kPiGains{.Kp = 2.0, .Ki = 5.0, .Kd = 0.0};
constexpr auto             kPFaded = design::pid(kP, kTs, kHandover, design::ActuatorLimits{.lower = {-10.0}, .upper = {10.0}});
constexpr auto             kPPlain = design::pid(kP, kTs, design::ActuatorLimits{.lower = {-10.0}, .upper = {10.0}});
constexpr auto             kPdFaded = design::pid(kPd, kTs, kHandover, design::DerivativeFilter{.Tf = 0.01});
constexpr auto             kPdPlain = design::pid(kPd, kTs, design::DerivativeFilter{.Tf = 0.01});
constexpr auto             kPiFaded = design::pid(kPiGains, kTs, kHandover, design::AntiWindup{.limits = {.lower = {-1.0}, .upper = {1.0}}});
constexpr auto             kPiPlain = design::pid(kPiGains, kTs, design::AntiWindup{.limits = {.lower = {-1.0}, .upper = {1.0}}});
static_assert(kPFaded.success && kPPlain.success && kPdFaded.success && kPdPlain.success && kPiFaded.success && kPiPlain.success);
static_assert(std::is_same_v<std::remove_cvref_t<decltype(kPFaded)>, design::PIDResult<double, Holds::handover>>);
static_assert(sizeof(Law<kPFaded, float>) > sizeof(Law<kPPlain, float>)); // the mismatch and its flag

} // namespace

TEST_SUITE("PID handover") {
    TEST_CASE_TEMPLATE("A P and a PD fade from the input tracked to their own command", T, float, double) {
        SUBCASE("P, its Law") {
            Law<kPFaded, T> faded;
            Law<kPPlain, T> plain;
            check_fade<T>(faded, plain, T{4}, T{4}, kTs, kFade);
        }
        SUBCASE("P, a tracked input past its limits: from the limit") {
            PController faded{kPFaded.as<T>()};
            PController plain{kPPlain.as<T>()};
            check_fade<T>(faded, plain, T{14}, T{10}, kTs, kFade);
        }
        SUBCASE("PD, its ::Dense") {
            typename Law<kPdFaded, T>::Dense faded{kPdFaded};
            typename Law<kPdPlain, T>::Dense plain{kPdPlain};
            check_fade<T>(faded, plain, T{-3}, T{-3}, kTs, kFade);
        }
        SUBCASE("PI, its integral held at its limit: the fade takes what the preload leaves") {
            typename Law<kPiFaded, T>::Tunable faded;
            typename Law<kPiPlain, T>::Tunable plain;
            check_fade<T>(faded, plain, T{6}, T{6}, kTs, kFade);
        }
    }

    TEST_CASE("Over a measured period the mismatch decays by exp(−dt/fade_time), and reset drops it") {
        PController faded{kPFaded.as<float>()};
        faded.track(4.0f, 1.0f, 0.25f, 0.02f);
        CHECK(faded.step(1.0f, 0.25f, 0.02f) == doctest::Approx(4.0f));
        const float own = 2.0f * 0.75f;
        CHECK(faded.step(1.0f, 0.25f, 0.02f) == doctest::Approx(own + ((4.0f - own) * std::exp(-0.02f / 0.05f))).epsilon(1e-5));
        faded.track(4.0f, 1.0f, 0.25f);
        faded.reset();
        CHECK(faded.step(1.0f, 0.25f) == doctest::Approx(own));
    }

    TEST_CASE("A fade time not finite and positive is refused") {
        CHECK(design::pid(kP, kTs, design::Handover{}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::pid(kP, kTs, design::Handover{.fade_time = runtime_nan<double>()}).status == design::DesignStatus::invalid_parameter);
    }
}
