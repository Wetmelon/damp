// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_cuk.cpp
 * @brief Unit tests for damp::power::CukMap + CurrentStage
 */

#include "damp/backend.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/power/concepts.hpp"
#include "damp/power/cuk.hpp"
#include "damp/power/current_stage.hpp"
#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"

using namespace damp;
using namespace damp::power;

TEST_SUITE("Cuk ACM") {

    TEST_CASE("|Vo| and signed Vo yield same duty") {
        const auto des = design::inductor_current_pi(80e-6, 0.0, 1e4, 1e-5);
        REQUIRE(des.success);
        CurrentStage<CukMap<double>> a{des, {}};
        CurrentStage<CukMap<double>> b{des, {}};
        const auto                   op = a.step(1.0, {.i = 0.5, .v_in = 10.0, .v_out = 15.0});
        const auto                   on = b.step(1.0, {.i = 0.5, .v_in = 10.0, .v_out = -15.0});
        CHECK(op.duties[0] == doctest::Approx(on.duties[0]));
    }

    TEST_CASE("float deploy via as()") {
        constexpr auto des = design::inductor_current_pi(50e-6, 0.0, 1e4, 1e-5);
        static_assert(des.success);
        CurrentStage<CukMap<float>> st{des.as<float>(), {}};
        const auto                  out = st.step(1.f, {.i = 0.5f, .v_in = 12.f, .v_out = -8.f});
        CHECK(out.duties[0] >= 0.f);
        CHECK(out.duties[0] <= 0.98f);
        static_assert(CurrentRegulatedStage<CurrentStage<CukMap<float>>>);
    }

    TEST_CASE("duty_ff is (v+|Vo|)/(Vin+|Vo|); modulate clips and sets v_sat") {
        // Vin=10, Vo=-15 → d_ff = 15/25 = 0.6
        CHECK(CukMap<double>::duty_ff(10.0, -15.0, 0.0) == doctest::Approx(0.6));
        CHECK(CukMap<double>::duty_ff(10.0, 15.0, 0.0) == doctest::Approx(0.6));
        // With v trim
        CHECK(CukMap<double>::duty_ff(10.0, 15.0, 5.0) == doctest::Approx(20.0 / 25.0));

        CukMap<double> map{.duty_limits = {.lower = 0.0, .upper = 0.5}};
        // raw d = (30+15)/(10+15) = 45/25 = 1.8 → clamp 0.5
        const auto out = map.modulate({.v = 30.0}, {.i = 1.0, .v_in = 10.0, .v_out = -15.0});
        CHECK(out.clipped);
        CHECK(out.duties[0] == doctest::Approx(0.5));
        // v_sat = d*(Vin+|Vo|) - |Vo|
        CHECK(out.v_sat == doctest::Approx(0.5 * (10.0 + 15.0) - 15.0));
    }
}
