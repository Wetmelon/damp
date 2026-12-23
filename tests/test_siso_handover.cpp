// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_siso_handover.cpp
 * @brief design::Handover on the PR law (#522) and on a lead-lag law whose last section's pole is at
 *        z = 0 (#523): after a track the first command is the input tracked, clamped into the
 *        actuator limits, the mismatch decays by exp(−Ts/fade_time) a tick, and the law ends on its
 *        own command, on every store; without one, the type it had
 */

#include <cmath>
#include <type_traits>

#include "damp/controllers/lead_lag.hpp"
#include "damp/controllers/pr.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/handover.hpp"
#include "damp/design/status.hpp"
#include "damp/law.hpp"
#include "doctest.h"
#include "fade_check.hpp"
#include "nonfinite.hpp"

using namespace damp;
using damp::test::check_fade;
using damp::test::runtime_nan;

namespace {

constexpr double                 kTwoPi = 6.283185307179586;
constexpr double                 kFade = 0.05;
constexpr design::Handover       kHandover{.fade_time = kFade};
constexpr design::ActuatorLimits kLimits{.lower = {-10.0}, .upper = {10.0}};

// A PR at 5 Hz, ticked at 1 kHz: a constant tracked u comes back short by about (ω₀·Ts)²·u = 1e-3·u without a Handover.
constexpr double               kTsPr = 1e-3;
constexpr design::PRSpec       kPrSpec{.Kp = 1.0, .Ki = 20.0, .frequency = 5.0, .bandwidth = 5.0};
constexpr auto                 kPrFaded = design::pr(kPrSpec, kTsPr, kHandover, kLimits);
constexpr auto                 kPrPlain = design::pr(kPrSpec, kTsPr, kLimits);
constexpr design::Harmonics<2> kOrders{{1, 3}};
constexpr auto                 kBankFaded = design::pr(kPrSpec, kTsPr, kHandover, kLimits, kOrders);
constexpr auto                 kBankPlain = design::pr(kPrSpec, kTsPr, kLimits, kOrders);
static_assert(kPrFaded.success && kPrPlain.success && kBankFaded.success && kBankPlain.success);

// A lead-lag section whose pole is at z = 0: p = 2/Ts.
constexpr double                 kTsLl = 0.01;
constexpr design::LeadLagGains<> kAtOrigin{.K = 2.0, .z = 50.0, .p = 2.0 / kTsLl};
constexpr auto                   kLlFaded = design::lead_lag(kAtOrigin, kTsLl, kHandover, kLimits);
constexpr auto                   kLlPlain = design::lead_lag(kAtOrigin, kTsLl, kLimits);
static_assert(kLlFaded.success && kLlPlain.success);

// Pay for use: without a Handover, the type it had, and the law holds nothing for it.
static_assert(std::is_same_v<std::remove_cvref_t<decltype(kPrPlain)>, design::PRResult<double>>);
static_assert(std::is_same_v<std::remove_cvref_t<decltype(kPrFaded)>, design::PRResult<double, 1, Holds::handover>>);
static_assert(std::is_same_v<std::remove_cvref_t<decltype(kLlPlain)>, design::LeadLagResult<double>>);
static_assert(std::is_same_v<std::remove_cvref_t<decltype(kLlFaded)>, design::LeadLagResult<double, 1, Holds::handover>>);
static_assert(std::is_same_v<decltype(PRController{kPrPlain}), PRController<double>>);
static_assert(std::is_same_v<decltype(LeadLagController{kLlPlain}), LeadLagController<double>>);
static_assert(sizeof(Law<kPrFaded, float>) > sizeof(Law<kPrPlain, float>)); // the mismatch and its flag
static_assert(sizeof(Law<kLlFaded, float>) > sizeof(Law<kLlPlain, float>));
static_assert(sizeof(PRController<float>) == sizeof(PRController<float, 1, void, Holds::none>));

} // namespace

TEST_SUITE("PR handover") {
    TEST_CASE_TEMPLATE("A PR fades from the input tracked to its own command", T, float, double) {
        SUBCASE("its Law") {
            Law<kPrFaded, T> faded;
            Law<kPrPlain, T> plain;
            check_fade<T>(faded, plain, T{4}, T{4}, kTsPr, kFade);
        }
        SUBCASE("the runtime, a tracked input past its limits: from the limit") {
            PRController faded{kPrFaded.as<T>()};
            PRController plain{kPrPlain.as<T>()};
            check_fade<T>(faded, plain, T{14}, T{10}, kTsPr, kFade);
        }
        SUBCASE("its ::Tunable") {
            typename Law<kPrFaded, T>::Tunable faded;
            typename Law<kPrPlain, T>::Tunable plain;
            check_fade<T>(faded, plain, T{-3}, T{-3}, kTsPr, kFade);
        }
        SUBCASE("a bank, its ::Dense") {
            typename Law<kBankFaded, T>::Dense faded{kBankFaded};
            typename Law<kBankPlain, T>::Dense plain{kBankPlain};
            check_fade<T>(faded, plain, T{6}, T{6}, kTsPr, kFade);
        }
    }

    TEST_CASE("Without a Handover a constant comes back short; reset drops the mismatch; a retune keeps the fade") {
        PRController faded{kPrFaded.as<float>()};
        PRController plain{kPrPlain.as<float>()};
        faded.track(4.0f, 1.0f, 0.25f);
        plain.track(4.0f, 1.0f, 0.25f);
        CHECK(std::abs(plain.step(1.0f, 0.25f) - 4.0f) > 1e-3f); // κ·u
        CHECK(faded.step(1.0f, 0.25f) == doctest::Approx(4.0f));
        auto g = faded.gains();
        g.frequency = 6.0f;
        CHECK(faded.set_gains(g));
        faded.track(4.0f, 1.0f, 0.25f);
        CHECK(faded.step(1.0f, 0.25f) == doctest::Approx(4.0f));
        faded.track(4.0f, 1.0f, 0.25f);
        faded.reset();
        PRController fresh{kPrPlain.as<float>()};
        CHECK(fresh.set_gains(g));
        CHECK(faded.step(1.0f, 0.25f) == doctest::Approx(fresh.step(1.0f, 0.25f)));
    }

    TEST_CASE("A fade time not finite and positive is refused") {
        CHECK(design::pr(kPrSpec, kTsPr, design::Handover{}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::pr(kPrSpec, kTsPr, design::Handover{.fade_time = runtime_nan<double>()}).status == design::DesignStatus::invalid_parameter);
        CHECK_FALSE(PRController{design::pr(kPrSpec, kTsPr, design::Handover{})}.valid());
    }
}

TEST_SUITE("Lead-lag handover") {
    TEST_CASE_TEMPLATE("A last section with its pole at z = 0 fades from the input tracked to its own output", T, float, double) {
        SUBCASE("its Law") {
            Law<kLlFaded, T> faded;
            Law<kLlPlain, T> plain;
            check_fade<T>(faded, plain, T{4}, T{4}, kTsLl, kFade);
        }
        SUBCASE("the runtime, a tracked input past its limits: from the limit") {
            LeadLagController faded{kLlFaded.as<T>()};
            LeadLagController plain{kLlPlain.as<T>()};
            check_fade<T>(faded, plain, T{14}, T{10}, kTsLl, kFade);
        }
        SUBCASE("its ::Tunable") {
            typename Law<kLlFaded, T>::Tunable faded;
            typename Law<kLlPlain, T>::Tunable plain;
            check_fade<T>(faded, plain, T{-3}, T{-3}, kTsLl, kFade);
        }
        SUBCASE("its ::Dense") {
            typename Law<kLlFaded, T>::Dense faded{kLlFaded};
            typename Law<kLlPlain, T>::Dense plain{kLlPlain};
            check_fade<T>(faded, plain, T{6}, T{6}, kTsLl, kFade);
        }
    }

    TEST_CASE("Without a Handover the first output is the law's own; reset drops the mismatch") {
        LeadLagController faded{kLlFaded.as<float>()};
        LeadLagController plain{kLlPlain.as<float>()};
        faded.track(4.0f, 0.75f);
        plain.track(4.0f, 0.75f);
        const float own = plain.step(0.75f);
        CHECK(own == doctest::Approx(2.0f * 100.0f / 400.0f * 0.75f)); // K·2z/(2/Ts + p)·e: nothing preloaded
        CHECK(faded.step(0.75f) == doctest::Approx(4.0f));
        faded.track(4.0f, 0.75f);
        faded.reset();
        CHECK(faded.step(0.75f) == doctest::Approx(2.0f * (200.0f + 50.0f) / 400.0f * 0.75f)); // from rest: b₀·e
    }

    TEST_CASE("Refused where the last section's pole is not at z = 0, or for a fade time not finite and positive") {
        constexpr auto kRefused = design::DesignStatus::invalid_parameter;
        CHECK(design::lead({.phase_boost = 35.0, .crossover = 20.0}, kTsLl, kHandover).status == kRefused);
        CHECK(design::lag({.crossover = 20.0, .dc_gain_boost = 10.0}, kTsLl, kHandover).status == kRefused);
        CHECK(design::lead_lag({.phase_boost = 35.0, .crossover = 20.0, .dc_gain_boost = 10.0}, kTsLl, kHandover).status == kRefused);
        CHECK(design::lead_lag({.K = 2.0, .z = 50.0, .p = 150.0}, kTsLl, kHandover).status == kRefused);
        CHECK(design::lead_lag(kAtOrigin, kTsLl, design::Handover{}).status == kRefused);
        CHECK(design::lead_lag(kAtOrigin, kTsLl, design::Handover{.fade_time = runtime_nan<double>()}).status == kRefused);
        CHECK_FALSE(LeadLagController{design::lead({.phase_boost = 35.0, .crossover = 20.0}, kTsLl, kHandover)}.valid());
    }
}
