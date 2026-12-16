// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_zeta.cpp
 * @brief Unit tests for damp::power::ZetaMap + CurrentStage
 */

#include "damp/backend.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/power/concepts.hpp"
#include "damp/power/current_stage.hpp"
#include "damp/power/zeta.hpp"
#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"

using namespace damp;
using namespace damp::power;

TEST_SUITE("Zeta ACM") {

    TEST_CASE("zero current error → duty near d_ff") {
        const auto des = design::inductor_current_pi(100e-6, 0.0, 2e4, 1e-5);
        REQUIRE(des.success);
        CurrentStage<ZetaMap<double>> st{
            des, ZetaMap<double>{.duty_limits = {.lower = 0.0, .upper = 0.99}}
        };
        const CurrentStage<ZetaMap<double>>::Feedback y0{.i = 0.0, .v_in = 12.0, .v_out = 12.0};
        for (int k = 0; k < 2000; ++k) {
            (void)st.step(0.0, y0);
        }
        const auto out = st.step(0.0, y0);
        CHECK(out.duties[0] == doctest::Approx(0.5).epsilon(0.05));
    }

    TEST_CASE("float deploy via as()") {
        constexpr auto des = design::inductor_current_pi(50e-6, 0.0, 1e4, 1e-5);
        static_assert(des.success);
        CurrentStage<ZetaMap<float>> st{des.as<float>(), {}};
        const auto                   out = st.step(1.f, {.i = 0.5f, .v_in = 12.f, .v_out = 8.f});
        CHECK(out.duties[0] >= 0.f);
        CHECK(out.duties[0] <= 0.98f);
        static_assert(CurrentRegulatedStage<CurrentStage<ZetaMap<float>>>);
    }

    TEST_CASE("duty_ff is (v+Vo)/(Vin+Vo); modulate clips and sets v_sat") {
        // Vin=12, Vo=12 → d_ff = 0.5
        CHECK(ZetaMap<double>::duty_ff(12.0, 12.0, 0.0) == doctest::Approx(0.5));
        CHECK(ZetaMap<double>::duty_ff(12.0, 24.0, 0.0) == doctest::Approx(24.0 / 36.0));

        ZetaMap<double> map{.duty_limits = {.lower = 0.0, .upper = 0.4}};
        // raw d = (20+12)/(12+12) = 32/24 ≈ 1.333 → clamp 0.4
        const auto out = map.modulate({.v = 20.0}, {.i = 1.0, .v_in = 12.0, .v_out = 12.0});
        CHECK(out.clipped);
        CHECK(out.duties[0] == doctest::Approx(0.4));
        CHECK(out.v_sat == doctest::Approx(0.4 * (12.0 + 12.0) - 12.0));
    }
}
