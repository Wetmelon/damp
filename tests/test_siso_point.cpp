// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_siso_point.cpp
 * @brief The lead-lag designs, design::adrc, pr, smc, and stsmc about an operating point (an
 *        OperatingPoint option, or a linearization as the plant) against the hand-offset design (#475)
 *
 * test_pid_point.cpp does the same for design::pid. Each law about a point takes and returns absolute
 * values: at a far point (y_op = u_op = 4096) in float it agrees, through a run that clamps, hands
 * over, reports a clamp, and misses a reading, with the same design without the point ticked on the
 * deviations, to a few ulps of u_op. Every reading and reference goes through handed_over(), as a
 * sensor's would, so fast-math cannot cancel the point in the test.
 */

#include <cmath>
#include <type_traits>

#include "damp/control.hpp"
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_nan;
using damp::test::within_ulps;

namespace {

constexpr double kTs = 0.01;
constexpr double kOp = 4096.0;

constexpr StateSpace             kHeat{.A = Matrix{{-0.5}}, .B = Matrix{{0.5}}, .C = Matrix{{1.0}}}; // ẋ = −x/2 + u/2: 4096 in holds 4096
constexpr TransferFunction       kHeatTf{.num = {0.5}, .den = {1.0, 0.5}};
constexpr design::OperatingPoint kFar{.x = {}, .u = {kOp}, .y = {kOp}};
constexpr design::OperatingPoint kFarState{.x = {kOp}, .u = {kOp}}; // y the model's own, C·x

constexpr design::ActuatorLimits     kLimits{.lower = {kOp - 8.0}, .upper = {kOp + 4.0}};
constexpr design::ActuatorLimits     kLimitsHand{.lower = {-8.0}, .upper = {4.0}};
constexpr design::ActuatorRateLimits kRate{.lower = {-400.0}, .upper = {400.0}}; // 4 a tick, on the move: no point in it
constexpr design::Handover           kFade{.fade_time = 0.05};

constexpr design::LeadLagSpec  kSpec{.phase_max = 0.5, .crossover = 4.0, .dc_gain_boost = 5.0};
constexpr design::LeadLagGains kDeadbeat{.K = 6.0, .z = 20.0, .p = 2.0 / kTs}; // no memory to preload: the Handover's case
constexpr design::ADRCGains    kAdrc{.bandwidth = 4.0, .observer_bandwidth = 20.0};
constexpr design::PRSpec       kPr{.Kp = 2.0, .Ki = 30.0, .frequency = 3.2, .bandwidth = 0.5};
constexpr design::SMCGains     kSmc{.lambda = 5.0, .k = 6.0, .b0 = 1.0, .phi = 4.0};
constexpr design::STSMCSpec    kSta{.disturbance_bound = 4.0, .b0 = 1.0, .lambda = 5.0, .k_lin = 0.5, .phi = 0.5};

constexpr auto kLeadLagFar = design::lead_lag(kHeat, kTs, kSpec, kLimits, kRate, kFarState);
constexpr auto kLeadLagHand = design::lead_lag(kHeat, kTs, kSpec, kLimitsHand, kRate);
constexpr auto kFadeFar = design::lead_lag(kDeadbeat, kTs, kLimits, kFade, kFar);
constexpr auto kFadeHand = design::lead_lag(kDeadbeat, kTs, kLimitsHand, kFade);
constexpr auto kAdrcFar = design::adrc(kHeat, kTs, kAdrc, kLimits, kRate, kFarState);
constexpr auto kAdrcHand = design::adrc(kHeat, kTs, kAdrc, kLimitsHand, kRate);
constexpr auto kAdrcLateFar = design::adrc<2>({.bandwidth = 4.0, .observer_bandwidth = 20.0, .b0 = 2.0}, kTs, kLimits, design::InputDelay<2>{0.015}, kFar);
constexpr auto kAdrcLateHand = design::adrc<2>({.bandwidth = 4.0, .observer_bandwidth = 20.0, .b0 = 2.0}, kTs, kLimitsHand, design::InputDelay<2>{0.015});
constexpr auto kPrFar = design::pr(kPr, kTs, kLimits, kRate, kFade, kFar);
constexpr auto kPrHand = design::pr(kPr, kTs, kLimitsHand, kRate, kFade);
constexpr auto kPrTtFar = design::pr(kPr, kTs, kLimits, design::AntiWindup{.tracking_time = 0.05}, kFar);
constexpr auto kPrTtHand = design::pr(kPr, kTs, kLimitsHand, design::AntiWindup{.tracking_time = 0.05});
constexpr auto kSmcFar = design::smc(kSmc, kTs, kLimits, kRate, kFar);
constexpr auto kSmcHand = design::smc(kSmc, kTs, kLimitsHand, kRate);
constexpr auto kStaFar = design::stsmc(kSta, kTs, kLimits, kRate, kFar);
constexpr auto kStaHand = design::stsmc(kSta, kTs, kLimitsHand, kRate);
static_assert(kLeadLagFar.success && kLeadLagHand.success && kFadeFar.success && kFadeHand.success && kAdrcFar.success && kAdrcHand.success);
static_assert(kAdrcLateFar.success && kAdrcLateHand.success && kPrFar.success && kPrHand.success && kPrTtFar.success && kPrTtHand.success);
static_assert(kSmcFar.success && kSmcHand.success && kStaFar.success && kStaHand.success);

constexpr auto kSlowFar = design::lag({.crossover = 2.0, .dc_gain_boost = 40.0}, kTs, kFar);
constexpr auto kSlowHand = design::lag({.crossover = 2.0, .dc_gain_boost = 40.0}, kTs);
constexpr auto kPrSlowFar = design::pr({.Kp = 0.1, .Ki = 5.0, .frequency = 0.16, .bandwidth = 0.02}, kTs, kFar);
constexpr auto kPrSlowHand = design::pr({.Kp = 0.1, .Ki = 5.0, .frequency = 0.16, .bandwidth = 0.02}, kTs);
static_assert(kSlowFar.success && kSlowHand.success && kPrSlowFar.success && kPrSlowHand.success);

// Pay for use: no point, the type it had.
static_assert(std::is_same_v<std::remove_cvref_t<decltype(kLeadLagHand)>, design::LeadLagResult<double, 2>>);
static_assert(std::is_same_v<std::remove_cvref_t<decltype(kSmcHand)>, design::SMCResult<double>>);
static_assert(std::is_same_v<std::remove_cvref_t<decltype(kStaHand)>, design::STSMCResult<double>>);
static_assert(std::is_same_v<std::remove_cvref_t<decltype(kPrHand)>, design::PRResult<double, 1, Holds::handover>>);
static_assert(std::is_same_v<std::remove_cvref_t<decltype(kPrFar)>, design::PRResult<double, 1, Holds::point | Holds::handover>>);
static_assert(sizeof(Law<kSmcFar, float>) == sizeof(Law<kSmcHand, float>)); // a constexpr design's point is a constant of the type
static_assert(sizeof(Law<kLeadLagFar, float>) == sizeof(Law<kLeadLagHand, float>));
static_assert(sizeof(Law<kPrFar, float>) == sizeof(Law<kPrHand, float>));
static_assert(sizeof(Law<kStaFar, float>) == sizeof(Law<kStaHand, float>));

// The whole SISO contract on every store, as without a point.
template<const auto& Res>
inline constexpr bool on_contract = SisoLaw<Law<Res, float>, float> && SisoLaw<typename Law<Res, float>::Tunable, float> && SisoLaw<typename Law<Res, float>::Dense, float>;
static_assert(on_contract<kLeadLagFar> && on_contract<kFadeFar> && on_contract<kAdrcFar> && on_contract<kPrFar> && on_contract<kSmcFar> && on_contract<kStaFar>);

/** @brief A value as a sensor hands it over: read from memory the compiler does not see into. */
float handed_over(float v) {
    volatile float held = v;
    return held;
}

constexpr float kOpF = 4096.0f;

/** @brief @p far's command is @p hand's about u_op, to @p ulps of u_op. */
bool agrees(float far, float hand, float ulps) { return within_ulps(far, kOpF + hand, ulps, kOpF); }

/** @brief The two laws through one run, the far one on absolute values: free and clamped ticks, a track, a clamp after the law, a refused tick, and a reset. */
template<typename Far, typename Hand>
void check_run(Far far, Hand hand, float ulps = 4.0f) {
    CHECK(far.last_command() == kOpF);
    const auto run = [&](int ticks, float r, float swing) {
        for (int i = 0; i < ticks; ++i) {
            const float dr = r;
            const float dy = std::round(swing * std::sin(0.4f * static_cast<float>(i)) * 256.0f) / 256.0f; // exact at 4096 too
            const float u = far.step(handed_over(kOpF + dr), handed_over(kOpF + dy));
            const float du = hand.step(handed_over(dr), handed_over(dy));
            REQUIRE(agrees(u, du, ulps));
            REQUIRE(far.last_command() == u);
            REQUIRE(u >= kOpF - 8.0f);
            REQUIRE(u <= kOpF + 4.0f);
        }
    };
    CHECK(far.step(handed_over(kOpF), handed_over(kOpF)) == doctest::Approx(kOpF));
    static_cast<void>(hand.step(0.0f, 0.0f));
    run(60, 0.5f, 0.25f);
    run(40, 8.0f, 0.5f); // into the limit, and out of it
    run(60, -0.25f, 0.25f);

    for (int i = 0; i < 5; ++i) { // another source drives the plant
        far.track(handed_over(kOpF + 1.5f), handed_over(kOpF + 0.5f), handed_over(kOpF + 0.25f));
        hand.track(handed_over(1.5f), handed_over(0.5f), handed_over(0.25f));
    }
    CHECK(far.last_command() == kOpF + 1.5f);
    run(60, 0.5f, 0.25f);

    for (int i = 0; i < 20; ++i) { // a stage after the law clamps at 0.25 past the point
        const float u = far.step(handed_over(kOpF + 1.0f), handed_over(kOpF));
        const float du = hand.step(handed_over(1.0f), handed_over(0.0f));
        REQUIRE(agrees(u, du, ulps));
        far.back_calculate(handed_over(std::fmin(u, kOpF + 0.25f)));
        hand.back_calculate(handed_over(std::fmin(du, 0.25f)));
    }
    run(30, 0.5f, 0.25f);

    const float held = far.last_command(); // a missed reading holds the last command, absolute
    CHECK(far.step(kOpF, runtime_nan<float>()) == held);
    CHECK(far.last_status() == UpdateStatus::refused);
    static_cast<void>(hand.step(0.0f, runtime_nan<float>()));
    run(30, 0.5f, 0.25f);

    far.reset();
    hand.reset();
    CHECK(far.last_command() == kOpF);
    run(30, 0.5f, 0.25f);
}

/** @brief check_run on each store of a design. */
template<const auto& Far, const auto& Hand>
void check_stores(float ulps = 4.0f) {
    check_run(Law<Far, float>{}, Law<Hand, float>{}, ulps);
    check_run(typename Law<Far, float>::Tunable{}, typename Law<Hand, float>::Tunable{}, ulps);
    check_run(typename Law<Far, float>::Dense{damp::as<float>(Far)}, typename Law<Hand, float>::Dense{damp::as<float>(Hand)}, ulps);
    if constexpr (requires { typename Law<Far, float>::Dense{Law<Far, float>{}}; }) { // copied from its Law, the point with it
        check_run(typename Law<Far, float>::Dense{Law<Far, float>{}}, typename Law<Hand, float>::Dense{Law<Hand, float>{}}, ulps);
    }
}

/** @brief A law's point moved, refused, and read back, and a redesign's installed, its limits and last command kept. */
template<typename LawType, typename Result>
void check_moved(LawType law, const Result& redesign) {
    const auto  limits = law.limits();
    const float at_rest = law.step(handed_over(kOpF), handed_over(kOpF));
    CHECK(at_rest == doctest::Approx(kOpF));
    CHECK(law.operating_point().u(0) == kOpF);

    CHECK_FALSE(law.set_operating_point(design::OperatingPoint{.x = {}, .u = {runtime_nan<float>()}, .y = {1.0f}}));
    CHECK_FALSE(law.set_operating_point(design::OperatingPoint{.x = {}, .u = {1.0f}, .y = {runtime_nan<float>()}}));
    CHECK(law.operating_point().u(0) == kOpF);

    CHECK(law.set_operating_point(design::OperatingPoint{.x = {9.0f}, .u = {kOpF - 2.0f}, .y = {kOpF + 16.0f}})); // the plant's: its x is not the law's
    CHECK(law.operating_point().u(0) == kOpF - 2.0f);
    CHECK(law.operating_point().y(0) == kOpF + 16.0f);
    CHECK(law.limits().actuator.lower(0) == limits.actuator.lower(0));
    CHECK(law.limits().actuator.upper(0) == limits.actuator.upper(0));
    CHECK(law.last_command() == at_rest);
    law.reset();
    CHECK(law.last_command() == kOpF - 2.0f);
    for (int i = 0; i < 5; ++i) {
        CHECK(law.step(handed_over(kOpF + 16.0f), handed_over(kOpF + 16.0f)) == doctest::Approx(kOpF - 2.0f));
    }

    REQUIRE(law.set_gains(redesign)); // the redesign is about kOp again
    CHECK(law.operating_point().u(0) == kOpF);
    CHECK(law.operating_point().y(0) == kOpF);
    law.reset();
    CHECK(law.step(handed_over(kOpF), handed_over(kOpF)) == doctest::Approx(kOpF));
}

/** @brief @p res is refused, its status @p status. */
template<typename Result>
bool refused_as(const Result& res, design::DesignStatus status) {
    return !res.success && res.status == status;
}

struct Cubic { // ẋ = −x³ + u: at rest at x where u = x³
    constexpr ColVec<1> operator()(const ColVec<1>& x, const ColVec<1>& u) const { return ColVec{(-x(0) * x(0) * x(0)) + u(0)}; }
};

} // namespace

TEST_SUITE("SISO laws about an operating point") {
    TEST_CASE("A far point in float: each law about it against the hand-offset design") {
        SUBCASE("lead-lag, on a StateSpace") { check_stores<kLeadLagFar, kLeadLagHand>(); }
        SUBCASE("lead-lag, from its gains with a Handover") { check_stores<kFadeFar, kFadeHand>(); }
        SUBCASE("ADRC, on a StateSpace") { check_stores<kAdrcFar, kAdrcHand>(); }
        SUBCASE("ADRC, by its order behind an input delay") { check_stores<kAdrcLateFar, kAdrcLateHand>(); }
        SUBCASE("PR, with a Handover") { check_stores<kPrFar, kPrHand>(); }
        SUBCASE("PR, with a tracking time") { check_stores<kPrTtFar, kPrTtHand>(); }
        SUBCASE("SMC") { check_stores<kSmcFar, kSmcHand>(); }
        SUBCASE("STSMC") { check_stores<kStaFar, kStaHand>(); }
    }

    TEST_CASE("set_operating_point moves the point, refuses one not finite, and set_gains(res) installs the redesign's") {
        SUBCASE("lead-lag") { check_moved(LeadLagController{kLeadLagFar.as<float>()}, kLeadLagFar); }
        SUBCASE("ADRC") { check_moved(ADRC{kAdrcFar.as<float>()}, kAdrcFar); }
        SUBCASE("ADRC, behind an input delay") { check_moved(ADRC{kAdrcLateFar.as<float>()}, kAdrcLateFar); }
        SUBCASE("PR") { check_moved(PRController{kPrFar.as<float>()}, kPrFar); }
        SUBCASE("SMC") { check_moved(SMCController{kSmcFar.as<float>()}, kSmcFar); }
        SUBCASE("STSMC") { check_moved(STSMCController{kStaFar.as<float>()}, kStaFar); }
    }

    TEST_CASE("A slow memory about a far point moves by less than the command resolves") {
        // Each tick moves the memory by a fraction of 4096's ulp: kept as its command less u_op, a lag would never
        // charge, and a PR's resonators would take each rounding of the sum with u_op as a clamp's excess.
        SUBCASE("a lag on a small constant error") {
            Law<kSlowFar, float>  far;
            Law<kSlowHand, float> hand;
            for (int i = 0; i < 20000; ++i) {
                const float u = far.step(handed_over(kOpF + 0.00390625f), handed_over(kOpF));
                const float du = hand.step(handed_over(0.00390625f), handed_over(0.0f));
                REQUIRE(agrees(u, du, 1.0f));
            }
            CHECK(hand.last_command() > 0.05f); // it charged
        }
        SUBCASE("a PR on a small sine") {
            Law<kPrSlowFar, float>  far;
            Law<kPrSlowHand, float> hand;
            for (int i = 0; i < 20000; ++i) {
                const float e = 0.00390625f * std::sin(0.01f * static_cast<float>(i)); // at the resonance, ω₀Tₛ
                REQUIRE(agrees(far.step(handed_over(e)), hand.step(handed_over(e)), 1.0f));
            }
        }
    }

    TEST_CASE("The error form adds u_op, as the (r, y) form does") {
        Law<kLeadLagFar, float> lead_lag;
        Law<kLeadLagFar, float> lead_lag_e;
        Law<kPrFar, float>      pr;
        Law<kPrFar, float>      pr_e;
        lead_lag.track(kOpF + 1.0f, kOpF + 0.5f, kOpF);
        lead_lag_e.track(kOpF + 1.0f, 0.5f);
        pr.track(kOpF + 1.0f, kOpF + 0.5f, kOpF);
        pr_e.track(kOpF + 1.0f, 0.5f);
        for (int i = 0; i < 10; ++i) {
            CHECK(within_ulps(lead_lag_e.step(handed_over(0.5f)), lead_lag.step(handed_over(kOpF + 0.5f), handed_over(kOpF)), 2.0f));
            CHECK(within_ulps(pr_e.step(handed_over(0.5f)), pr.step(handed_over(kOpF + 0.5f), handed_over(kOpF)), 2.0f));
        }
    }

    TEST_CASE("The point's fields: y from the model on a StateSpace, the loop's on a TransferFunction or a spec, refused where not finite") {
        CHECK(kLeadLagFar.operating_point.y(0) == kOp);
        CHECK(kAdrcFar.operating_point.y(0) == kOp);
        CHECK(kAdrcLateFar.operating_point.x(0) == kOp); // the chain's own states: the output, then its rate
        CHECK(kAdrcLateFar.operating_point.x(1) == 0.0);

        const auto on_tf = design::lead(kHeatTf, kTs, design::LeadSpec{.phase_max = 0.5, .crossover = 4.0}, kFar);
        const auto adrc_tf = design::adrc(kHeatTf, kTs, kAdrc, kFar);
        const auto lag = design::lag({.crossover = 4.0, .dc_gain_boost = 5.0}, kTs, kFar);
        const auto required = design::lead_lag(kHeat, kTs, kSpec, design::Require{.phase_margin = 10.0}, kFarState);
        REQUIRE(on_tf.success);
        REQUIRE(adrc_tf.success);
        REQUIRE(lag.success);
        REQUIRE(required.success);
        CHECK(on_tf.operating_point.u(0) == kOp);
        CHECK(adrc_tf.operating_point.u(0) == kOp);
        CHECK(lag.operating_point.y(0) == kOp);
        CHECK(required.operating_point.y(0) == kOp);

        const design::OperatingPoint bad{.x = {}, .u = {runtime_nan<double>()}, .y = {0.0}};
        CHECK(refused_as(design::lead_lag(kSpec, kTs, bad), design::DesignStatus::invalid_parameter));
        CHECK(refused_as(design::lead_lag(kHeat, kTs, kSpec, bad), design::DesignStatus::invalid_parameter));
        CHECK(refused_as(design::adrc(kHeat, kTs, kAdrc, bad), design::DesignStatus::invalid_parameter));
        CHECK(refused_as(design::pr(kPr, kTs, bad), design::DesignStatus::invalid_parameter));
        CHECK(refused_as(design::smc(kSmc, kTs, bad), design::DesignStatus::invalid_parameter));
        CHECK(refused_as(design::stsmc(kSta, kTs, bad), design::DesignStatus::invalid_parameter));
    }

    TEST_CASE("A linearization as the plant: about its point, refused where it is not at rest") {
        const auto at_rest = design::linearize(Cubic{}, design::OperatingPoint{.x = {2.0}, .u = {8.0}});
        const auto moving = design::linearize(Cubic{}, design::OperatingPoint{.x = {2.0}, .u = {7.0}});
        REQUIRE(at_rest.success);

        const auto lead = design::lead(at_rest, kTs, design::LeadSpec{.phase_max = 0.5, .crossover = 20.0});
        const auto adrc = design::adrc(at_rest, kTs, kAdrc);
        const auto adrc_margins = design::adrc(at_rest, kTs, kAdrc, design::Require{.phase_margin = 10.0});
        REQUIRE(lead.success);
        REQUIRE(adrc.success);
        REQUIRE(adrc_margins.success);
        LeadLagController lead_law{lead.as<float>()};
        ADRC              adrc_law{adrc.as<float>()};
        CHECK(lead_law.operating_point().u(0) == 8.0f);
        CHECK(lead_law.operating_point().y(0) == 2.0f);
        CHECK(lead_law.step(2.0f, 2.0f) == doctest::Approx(8.0f));
        CHECK(adrc_law.step(2.0f, 2.0f) == doctest::Approx(8.0f));

        CHECK(refused_as(design::lead(moving, kTs, design::LeadSpec{.phase_max = 0.5, .crossover = 20.0}), design::DesignStatus::not_at_rest));
        CHECK(refused_as(design::adrc(moving, kTs, kAdrc), design::DesignStatus::not_at_rest));
        CHECK(refused_as(design::adrc(moving, kTs, kAdrc, design::Require{.phase_margin = 10.0}), design::DesignStatus::not_at_rest));
    }

    TEST_CASE("A Smith predictor on an ADRC and a lead-lag about the point") {
        constexpr design::FOPDT kModel{.K = 1.0, .tau = 2.0};
        const auto              model = design::smith_predictor(kModel, kTs, design::InputDelay<8>{0.05}, design::SIMC{.tau_c = 0.2}, kFar).as<float>();
        REQUIRE(model.success);
        SmithPredictor on_adrc{ADRC{kAdrcFar.as<float>()}, model};
        SmithPredictor on_lead_lag{LeadLagController{kLeadLagFar.as<float>()}, model};
        for (int i = 0; i < 10; ++i) {
            CHECK(on_adrc.step(handed_over(kOpF), handed_over(kOpF)) == doctest::Approx(kOpF));
            CHECK(on_lead_lag.step(handed_over(kOpF), handed_over(kOpF)) == doctest::Approx(kOpF));
        }
    }
}
