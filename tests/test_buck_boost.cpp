// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_buck_boost.cpp
 * @brief Unit tests for damp::power::BuckBoostMap + CurrentStage
 */

#include "damp/backend.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/power/buck_boost.hpp"
#include "damp/power/concepts.hpp"
#include "damp/power/cuk.hpp"
#include "damp/power/current_stage.hpp"
#include "damp/power/sepic.hpp"
#include "damp/power/zeta.hpp"
#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"

using namespace damp;
using namespace damp::power;

TEST_SUITE("Buck-Boost ACM") {

    TEST_CASE("duty_ff is |Vo|/(|Vo|+Vin)") {
        CHECK(BuckBoostMap<double>::duty_ff(12.0, 12.0, 0.0) == doctest::Approx(0.5));
        CHECK(BuckBoostMap<double>::duty_ff(12.0, -12.0, 0.0) == doctest::Approx(0.5));
        CHECK(BuckBoostMap<double>::duty_ff(12.0, 24.0, 0.0) == doctest::Approx(2.0 / 3.0));
        // With v trim: d = (v + |Vo|)/(Vin + |Vo|)
        CHECK(BuckBoostMap<double>::duty_ff(12.0, 12.0, 6.0) == doctest::Approx(18.0 / 24.0));
        CHECK(BuckBoostMap<double>::duty_ff(0.0, 12.0, 0.0) == doctest::Approx(0.0));
    }

    TEST_CASE("zero current error → duty near d_ff") {
        const auto des = design::inductor_current_pi(100e-6, 0.0, 2e4, 1e-5);
        REQUIRE(des.success);
        CurrentStage<BuckBoostMap<double>> bb{
            des, BuckBoostMap<double>{.duty_limits = {.lower = 0.0, .upper = 0.99}}
        };
        const CurrentStage<BuckBoostMap<double>>::Feedback y0{.i = 0.0, .v_in = 12.0, .v_out = -12.0};
        for (int k = 0; k < 2000; ++k) {
            (void)bb.step(0.0, y0);
        }
        const auto out = bb.step(0.0, y0);
        CHECK(out.duties[0] == doctest::Approx(0.5).epsilon(0.05));
    }

    TEST_CASE("step emits duties and concept holds") {
        const auto des = design::inductor_current_pi(100e-6, 0.0, 2.0 * numbers::pi_v<double> * 5e3, 1e-5);
        REQUIRE(des.success);
        CurrentStage<BuckBoostMap<double>>                 bb{des, {}};
        const CurrentStage<BuckBoostMap<double>>::Feedback y{.i = 2.0, .v_in = 12.0, .v_out = -12.0};
        const auto                                         out = bb.step(2.5, y);
        CHECK(out.duties[0] >= 0.0);
        CHECK(out.duties[0] <= 0.98);
        static_assert(CurrentRegulatedStage<CurrentStage<BuckBoostMap<double>>>);
    }

    TEST_CASE("|Vo| and signed Vo yield same duty") {
        const auto des = design::inductor_current_pi(80e-6, 0.0, 1e4, 1e-5);
        REQUIRE(des.success);
        CurrentStage<BuckBoostMap<double>> bb_pos{des, {}};
        CurrentStage<BuckBoostMap<double>> bb_neg{des, {}};
        const auto                         out_pos = bb_pos.step(1.0, {.i = 0.5, .v_in = 10.0, .v_out = 15.0});
        const auto                         out_neg = bb_neg.step(1.0, {.i = 0.5, .v_in = 10.0, .v_out = -15.0});
        CHECK(out_pos.duties[0] == doctest::Approx(out_neg.duties[0]));
    }

    TEST_CASE("float deploy via as()") {
        constexpr auto des = design::inductor_current_pi(50e-6, 0.0, 1e4, 1e-5);
        static_assert(des.success);
        CurrentStage<BuckBoostMap<float>> bb{des.as<float>(), {}};
        const auto                        out = bb.step(1.f, {.i = 0.5f, .v_in = 12.f, .v_out = -8.f});
        CHECK(out.duties[0] >= 0.f);
        CHECK(out.duties[0] <= 0.98f);
    }

    TEST_CASE("duty saturates and sets clipped") {
        auto des = design::inductor_current_pi(100e-6, 0.0, 5e4, 1e-5);
        REQUIRE(des.success);
        CurrentStage<BuckBoostMap<double>> bb{
            des, BuckBoostMap<double>{.duty_limits = {.lower = 0.1, .upper = 0.4}}
        };
        const auto out = bb.step(10.0, {.i = 0.0, .v_in = 12.0, .v_out = -12.0});
        CHECK(out.duties[0] == doctest::Approx(0.4));
        CHECK(out.clipped);
    }

    TEST_CASE("Indirect maps with no input voltage report the command as clipped") {
        const auto check = [](const auto& m) {
            const auto out = m.modulate({.v = 3.0}, {.i = 0.0, .v_in = 0.0, .v_out = 5.0});
            CHECK(out.clipped);
            CHECK(out.v_sat == doctest::Approx(-5.0));
        };
        check(BuckBoostMap<double>{});
        check(SepicMap<double>{});
        check(CukMap<double>{});
        check(ZetaMap<double>{});
    }
}
