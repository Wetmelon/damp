// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_pid_model_point.cpp
 * @brief design::pid on a step test's model (an FOPDT, an Ultimate, or a TransferFunction) about the
 *        loop's operating point (#524), and design::smith_predictor about one (#525), against the
 *        hand-offset designs
 *
 * At a far point (u_op = y_op = 4096) in float each law agrees with the same design without the
 * point ticked on the deviations, to a few ulps of the point. Every reading and reference goes
 * through handed_over(), as a sensor's would, so fast-math cannot cancel the point in the test.
 */

#include <cmath>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/concepts.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/controllers/smith_predictor.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/design/status.hpp"
#include "damp/law.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/systems/transfer_function.hpp"
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_nan;
using damp::test::within_ulps;

namespace {

constexpr double kTs = 0.01;

// A heater from a step test about 4096 degrees with 4096 in: K = 1, τ = 2 s, far against a float's resolution there (4.9e-4).
constexpr design::FOPDT            kStep{.K = 1.0, .L = 0.05, .tau = 2.0};
constexpr TransferFunction         kTf{.num = {1.0}, .den = {2.0, 1.0}};
constexpr design::Ultimate         kRelay{.Ku = 4.0, .Tu = 0.5, .K = 1.0};
constexpr design::OperatingPoint   kFar{.x = {}, .u = {4096.0}, .y = {4096.0}};
constexpr double                   kLow = 4086.0;
constexpr double                   kHigh = 4100.0;
constexpr design::ActuatorLimits   kLimits{.lower = {kLow}, .upper = {kHigh}};
constexpr design::ActuatorLimits   kLimitsHand{.lower = {kLow - 4096.0}, .upper = {kHigh - 4096.0}};
constexpr design::SetpointWeights  kWeights{.b = 0.5, .c = 0.0}; // b ≠ 1: the P term reads b·(r − y_op) − (y − y_op)
constexpr design::DerivativeFilter kFilter{.Tf = 0.02};

constexpr auto kSimcFar = design::pid(kStep, kTs, design::SIMC{.tau_c = 0.5, .mode = PIDMode::PID}, kFilter, kWeights, kLimits, kFar);
constexpr auto kSimcHand = design::pid(kStep, kTs, design::SIMC{.tau_c = 0.5, .mode = PIDMode::PID}, kFilter, kWeights, kLimitsHand);
constexpr auto kTfFar = design::pid(kTf, kTs, design::LoopShape{.crossover = 4.0, .mode = PIDMode::PI}, kWeights, kLimits, kFar);
constexpr auto kTfHand = design::pid(kTf, kTs, design::LoopShape{.crossover = 4.0, .mode = PIDMode::PI}, kWeights, kLimitsHand);
constexpr auto kRelayFar = design::pid(kRelay, kTs, design::AMIGO{}, kLimits, kFar);
constexpr auto kRelayHand = design::pid(kRelay, kTs, design::AMIGO{}, kLimitsHand);
static_assert(kSimcFar.success && kSimcHand.success && kTfFar.success && kTfHand.success && kRelayFar.success && kRelayHand.success);

// Pay for use: without a point, the type it had; with one, the PID about a point of #475.
static_assert(std::is_same_v<std::remove_cvref_t<decltype(kSimcHand)>, design::PIDResult<double>>);
static_assert(std::is_same_v<std::remove_cvref_t<decltype(kSimcFar)>, design::PIDResult<double, Holds::point>>);
static_assert(std::is_same_v<std::remove_cvref_t<decltype(kTfFar)>, design::PIDResult<double, Holds::point>>);
static_assert(sizeof(Law<kSimcFar, float>) == sizeof(Law<kSimcHand, float>)); // the point a constant of the type

/** @brief @p v as a sensor or a setpoint hands it over: read back from memory the compiler cannot see through. */
inline float handed_over(float v) {
    volatile float held = v;
    return held;
}

/** @brief The plant the step test fits, sampled at kTs in float deviations, with @p delay whole samples of input delay. */
template<size_t D>
struct Plant {
    float                     a = static_cast<float>(std::exp(-kTs / 2.0));
    float                     b = 1.0f - a;
    float                     dx = -0.75f;
    damp::array<float, D + 1> u{};

    /** @brief The plant's output, about the point. */
    [[nodiscard]] float y() const { return dx; }

    /** @brief Steps on the deviation @p du applied now. */
    void step(float du) {
        for (size_t i = D; i > 0; --i) {
            u[i] = u[i - 1];
        }
        u[0] = du;
        dx = (a * dx) + (b * u[D]);
    }
};

/** @brief A law about the far point against the hand-offset one, through a reference step that drives the command into its limits. */
template<size_t D, typename Law, typename Hand>
void check_far(Law& law, Hand& hand) {
    const float op = 4096.0f;
    Plant<D>    plant;
    for (int k = 0; k < 400; ++k) {
        const float r = handed_over(op + ((k < 200) ? 2.0f : -0.5f)); // the first step rides the upper limit
        const float y = handed_over(op + plant.y());
        const float u = law.step(r, y);
        const float u_hand = hand.step(handed_over(r - op), handed_over(y - op)) + op;
        CHECK(within_ulps(u, u_hand, 64.0f, op));
        CHECK(u <= static_cast<float>(kHigh));
        CHECK(u >= static_cast<float>(kLow));
        plant.step(u - op);
    }
}

} // namespace

TEST_SUITE("PID about a step test's operating point") {
    TEST_CASE("A far point in float: the law about it against the hand-offset design") {
        SUBCASE("FOPDT, SIMC's PID with a filter and b = 0.5, its own Law") {
            Law<kSimcFar, float>  law;
            Law<kSimcHand, float> hand;
            check_far<0>(law, hand);
        }
        SUBCASE("TransferFunction, LoopShape's PI, its ::Tunable") {
            Law<kTfFar, float>::Tunable  law;
            Law<kTfHand, float>::Tunable hand;
            check_far<0>(law, hand);
        }
        SUBCASE("Ultimate, AMIGO's PI, the runtime from the result") {
            PIController law{kRelayFar.as<float>()};
            PIController hand{kRelayHand.as<float>()};
            check_far<0>(law, hand);
        }
    }

    TEST_CASE("The point's fields: .u left out is 0, and one not finite is refused") {
        const auto res = design::pid(kStep, kTs, design::SIMC{.tau_c = 0.5}, design::OperatingPoint<0, 0, 1>{.y = {30.0}});
        REQUIRE(res.success);
        CHECK(res.operating_point.u(0) == 0.0);
        CHECK(res.operating_point.y(0) == 30.0);
        PIController law{res.as<float>()};
        CHECK(law.step(30.0f, 30.0f) == 0.0f); // at the point: u_op, its integral at 0
        const double nan = runtime_nan<double>();
        CHECK(design::pid(kStep, kTs, design::SIMC{.tau_c = 0.5}, design::OperatingPoint{.x = {}, .u = {nan}, .y = {1.0}}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::pid(kTf, kTs, design::LoopShape{.crossover = 4.0}, design::OperatingPoint{.x = {}, .u = {1.0}, .y = {nan}}).status == design::DesignStatus::invalid_parameter);
        CHECK(law.set_operating_point(design::OperatingPoint{.x = {}, .u = {4096.0}, .y = {4096.0}}));
        CHECK_FALSE(law.set_operating_point(design::OperatingPoint<0, 1, 1, float>{.u = {runtime_nan<float>()}, .y = {1.0f}}));
        CHECK(law.operating_point().u(0) == 4096.0f); // nothing changed
    }
}

namespace {

// The same heater behind 0.15 s of dead time, its model delay-free and the delay the predictor's.
constexpr design::FOPDT kFree{.K = 1.0, .tau = 2.0};
constexpr auto          kDelay = design::InputDelay<20>{0.15};
constexpr auto          kSmithFar = design::smith_predictor(kFree, kTs, kDelay, design::SIMC{.tau_c = 0.5}, kWeights, kLimits, kFar);
constexpr auto          kSmithHand = design::smith_predictor(kFree, kTs, kDelay, design::SIMC{.tau_c = 0.5}, kWeights, kLimitsHand);
constexpr auto          kSmithGainsFar = design::smith_predictor(kFree, kTs, kDelay, design::Parallel{.Kp = 2.0, .Ki = 1.0}, kLimits, kFar);
constexpr auto          kSmithGainsHand = design::smith_predictor(kFree, kTs, kDelay, design::Parallel{.Kp = 2.0, .Ki = 1.0}, kLimitsHand);
static_assert(kSmithFar.success && kSmithHand.success && kSmithGainsFar.success && kSmithGainsHand.success);

// Pay for use: without a point, the type it had and the runtime it had; with one, the point a constant of the Law's type.
static_assert(std::is_same_v<std::remove_cvref_t<decltype(kSmithHand)>, design::SmithPredictorResult<double, 20>>);
static_assert(std::is_same_v<std::remove_cvref_t<decltype(kSmithFar)>, design::SmithPredictorResult<double, 20, Holds::point>>);
static_assert(std::is_same_v<decltype(SmithPredictor{kSmithHand.as<float>()}), SmithPredictor<20, float>>);
static_assert(!SmithPredictor<20, float>::kPoint && SmithPredictor<20, float, PIController<float, Holds::point>>::kPoint);
static_assert(sizeof(Law<kSmithFar, float>) == sizeof(Law<kSmithHand, float>));
static_assert(SisoLaw<decltype(SmithPredictor{kSmithFar.as<float>()}), float>);

/** @brief Whether @p L can move its point at run time. */
template<typename L>
concept Movable = requires(L& l) { l.set_operating_point(kFar); };
static_assert(Movable<Law<kSmithFar, float>::Tunable> && Movable<Law<kSmithFar, float>::Dense> && !Movable<Law<kSmithFar, float>> && !Movable<Law<kSmithHand, float>::Dense>);

} // namespace

TEST_SUITE("Smith predictor about an operating point") {
    TEST_CASE("A far point in float: the predictor about it against the hand-offset design") {
        SUBCASE("SIMC's PI with b = 0.5, its own Law") {
            Law<kSmithFar, float>  law;
            Law<kSmithHand, float> hand;
            check_far<15>(law, hand);
        }
        SUBCASE("SIMC's PI, its ::Tunable") {
            Law<kSmithFar, float>::Tunable  law;
            Law<kSmithHand, float>::Tunable hand;
            check_far<15>(law, hand);
        }
        SUBCASE("Gains you have, its ::Dense") {
            Law<kSmithGainsFar, float>::Dense  law{kSmithGainsFar};
            Law<kSmithGainsHand, float>::Dense hand{kSmithGainsHand};
            check_far<15>(law, hand);
        }
        SUBCASE("The runtime from the result") {
            SmithPredictor law{kSmithFar.as<float>()};
            SmithPredictor hand{kSmithHand.as<float>()};
            check_far<15>(law, hand);
        }
    }

    TEST_CASE("At the point the command is u_op, and the accessors are absolute") {
        SmithPredictor law{kSmithFar.as<float>()};
        CHECK(law.last_command() == 4096.0f);
        CHECK(law.model_output() == 4096.0f);
        CHECK(law.delayed_model_output() == 4096.0f);
        CHECK(law.step(4096.0f, 4096.0f) == doctest::Approx(4096.0f));
        CHECK(law.model_output() == doctest::Approx(4096.0f)); // the models at rest at the point
        CHECK(law.actuator_limits().upper[0] == static_cast<float>(kHigh));
        CHECK(law.operating_point().u(0) == 4096.0f);
        law.track(4090.0f, 4096.0f, 4096.0f);
        CHECK(law.last_command() == 4090.0f);
        CHECK(law.model_output() < 4096.0f); // the model follows the input applied, below u_op
        law.back_calculate(4092.0f);
        law.reset();
        CHECK(law.last_command() == 4096.0f);
        CHECK(law.model_output() == 4096.0f);
        CHECK(law.step(4096.0f, 4096.0f) == doctest::Approx(4096.0f));
    }

    TEST_CASE("set_operating_point moves the point, and refuses one not finite") {
        SmithPredictor law{kSmithFar.as<float>()};
        for (int k = 0; k < 20; ++k) {
            static_cast<void>(law.step(4097.0f, 4096.0f));
        }
        const float held = law.model_output() - 4096.0f;
        CHECK_FALSE(law.set_operating_point(design::OperatingPoint<0, 1, 1, float>{.u = {runtime_nan<float>()}, .y = {30.0f}}));
        CHECK(law.operating_point().y(0) == 4096.0f); // nothing changed
        CHECK(law.set_operating_point(design::OperatingPoint{.x = {}, .u = {20.0}, .y = {30.0}}));
        CHECK(law.operating_point().u(0) == 20.0f);
        CHECK(law.model_output() == doctest::Approx(30.0f + held)); // the model stays where it is, from the point
        const double nan = runtime_nan<double>();
        CHECK(design::smith_predictor(kFree, kTs, kDelay, design::SIMC{.tau_c = 0.5}, design::OperatingPoint{.x = {}, .u = {nan}, .y = {1.0}}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::smith_predictor(kFree, kTs, kDelay, design::Parallel{.Kp = 2.0, .Ki = 1.0}, design::OperatingPoint{.x = {}, .u = {1.0}, .y = {nan}}).status == design::DesignStatus::invalid_parameter);
    }
}
