// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_sepic.cpp
 * @brief Unit tests for damp::power::SepicMap + CurrentStage
 */

#include "damp/backend.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/power/concepts.hpp"
#include "damp/power/current_stage.hpp"
#include "damp/power/sepic.hpp"
#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"

using namespace damp;
using namespace damp::power;

TEST_SUITE("SEPIC ACM") {

    TEST_CASE("duty_ff is Vo/(Vo+Vin) (Erickson SEPIC CCM)") {
        CHECK(SepicMap<double>::duty_ff(12.0, 12.0, 0.0) == doctest::Approx(0.5));
        CHECK(SepicMap<double>::duty_ff(12.0, 24.0, 0.0) == doctest::Approx(2.0 / 3.0));
        CHECK(SepicMap<double>::duty_ff(12.0, 12.0, 6.0) == doctest::Approx(18.0 / 24.0));
        CHECK(SepicMap<double>::duty_ff(0.0, 12.0, 0.0) == doctest::Approx(0.0));
    }

    TEST_CASE("zero current error → duty near d_ff") {
        const auto des = design::inductor_current_pi(100e-6, 0.0, 2e4, 1e-5);
        REQUIRE(des.success);
        CurrentStage<SepicMap<double>> st{
            des, SepicMap<double>{.duty_limits = {.lower = 0.0, .upper = 0.99}}
        };
        const CurrentStage<SepicMap<double>>::Feedback y0{.i = 0.0, .v_in = 12.0, .v_out = 12.0};
        for (int k = 0; k < 2000; ++k) {
            (void)st.step(0.0, y0);
        }
        const auto out = st.step(0.0, y0);
        CHECK(out.duties[0] == doctest::Approx(0.5).epsilon(0.05));
    }

    TEST_CASE("step emits duties and concept holds") {
        const auto des = design::inductor_current_pi(100e-6, 0.0, 2.0 * numbers::pi_v<double> * 5e3, 1e-5);
        REQUIRE(des.success);
        CurrentStage<SepicMap<double>> st{des, {}};
        const auto                     out = st.step(3.0, {.i = 2.0, .v_in = 12.0, .v_out = 12.0});
        CHECK(out.duties[0] >= 0.0);
        CHECK(out.duties[0] <= 0.98);
        static_assert(CurrentRegulatedStage<CurrentStage<SepicMap<double>>>);
    }

    TEST_CASE("float deploy via as()") {
        constexpr auto des = design::inductor_current_pi(50e-6, 0.0, 1e4, 1e-5);
        static_assert(des.success);
        CurrentStage<SepicMap<float>> st{des.as<float>(), {}};
        const auto                    out = st.step(1.f, {.i = 0.5f, .v_in = 12.f, .v_out = 8.f});
        CHECK(out.duties[0] >= 0.f);
        CHECK(out.duties[0] <= 0.98f);
    }
}
