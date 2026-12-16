// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_boost.cpp
 * @brief Unit tests for damp::power::BoostMap + CurrentStage (DC–DC, not PFC)
 */

#include "damp/backend.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/design/status.hpp"
#include "damp/math/math.hpp"
#include "damp/power/boost.hpp"
#include "damp/power/concepts.hpp"
#include "damp/power/current_stage.hpp"
#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"

using namespace damp;
using namespace damp::power;

TEST_SUITE("Boost DC-DC") {

    TEST_CASE("duty_ff is 1 - Vin/Vo (Van de Sype / CCM boost)") {
        CHECK(BoostMap<double>::duty_ff(24.0, 48.0, 0.0) == doctest::Approx(0.5));
        CHECK(BoostMap<double>::duty_ff(12.0, 48.0, 0.0) == doctest::Approx(0.75));
        // With v trim: d = 1 - (Vin - v)/Vo
        CHECK(BoostMap<double>::duty_ff(24.0, 48.0, 4.8) == doctest::Approx(0.6));
    }

    TEST_CASE("zero current error → duty near d_ff (PI + DFF)") {
        const auto des = design::inductor_current_pi(250e-6, 0.0, 2e4, 1e-5);
        REQUIRE(des.success);
        CurrentStage<BoostMap<double>> stage{
            des, BoostMap<double>{.duty_limits = {.lower = 0.0, .upper = 0.99}}
        };
        const CurrentStage<BoostMap<double>>::Feedback y0{.i = 0.0, .v_in = 24.0, .v_out = 48.0};
        for (int k = 0; k < 2000; ++k) {
            (void)stage.step(0.0, y0);
        }
        const auto out = stage.step(0.0, y0);
        CHECK(out.duties[0] == doctest::Approx(0.5).epsilon(0.05));
    }

    TEST_CASE("step(r, y) tracks external i_ref into duties") {
        const auto des = design::inductor_current_pi(250e-6, 0.0, 2.0 * numbers::pi_v<double> * 5e3, 1e-5);
        REQUIRE(des.success);

        CurrentStage<BoostMap<double>>                 stage{des, {}};
        const CurrentStage<BoostMap<double>>::Feedback y{.i = 1.5, .v_in = 24.0, .v_out = 48.0};
        const auto                                     out = stage.step(2.0, y);
        CHECK(out.duties[0] >= 0.0);
        CHECK(out.duties[0] <= 0.98);
        CHECK(isfinite(out.duties[0]));
        static_assert(CurrentRegulatedStage<CurrentStage<BoostMap<double>>>);
    }

    TEST_CASE("float deploy via result.as()") {
        constexpr auto des = design::inductor_current_pi(200e-6, 0.0, 1e4, 1e-5);
        static_assert(des.success);
        CurrentStage<BoostMap<float>> stage{des.as<float>(), {}};
        const auto                    out = stage.step(2.f, {.i = 1.5f, .v_in = 24.f, .v_out = 48.f});
        CHECK(out.duties[0] >= 0.f);
        CHECK(out.duties[0] <= 0.98f);
    }

    TEST_CASE("duty saturates and sets clipped") {
        const auto des = design::inductor_current_pi(250e-6, 0.0, 5e4, 1e-5);
        REQUIRE(des.success);
        CurrentStage<BoostMap<double>> stage{
            des, BoostMap<double>{.duty_limits = {.lower = 0.05, .upper = 0.90}}
        };
        // Large positive current error → high duty; force saturate at the upper limit
        const auto out = stage.step(50.0, {.i = 0.0, .v_in = 24.0, .v_out = 48.0});
        CHECK(out.duties[0] == doctest::Approx(0.90));
        CHECK(out.clipped);
        // Invert CCM map for anti-windup: v_sat = Vin - (1-d)*Vout
        CHECK(out.v_sat == doctest::Approx(24.0 - (1.0 - 0.90) * 48.0));
    }

    TEST_CASE("modulate clip sets v_sat for CurrentStage anti-windup") {
        BoostMap<double> map{.duty_limits = {.lower = 0.0, .upper = 0.5}};
        // raw d = 1 - (24 - 30)/48 = 1 - (-6/48) = 1.125 → clamp 0.5
        const auto out = map.modulate({.v = 30.0}, {.i = 1.0, .v_in = 24.0, .v_out = 48.0});
        CHECK(out.clipped);
        CHECK(out.duties[0] == doctest::Approx(0.5));
        CHECK(out.v_sat == doctest::Approx(24.0 - (1.0 - 0.5) * 48.0));
    }

    TEST_CASE("composed i_damp into r shifts current command") {
        const auto des = design::inductor_current_pi(250e-6, 0.0, 2.0 * numbers::pi_v<double> * 5e3, 1e-5);
        REQUIRE(des.success);

        CurrentStage<BoostMap<double>>                 base{des, {}};
        CurrentStage<BoostMap<double>>                 damp{des, {}};
        const CurrentStage<BoostMap<double>>::Feedback y{.i = 1.0, .v_in = 24.0, .v_out = 48.0};

        const auto out0 = base.step(1.0, y);
        const auto out1 = damp.step(1.0 + 0.5, y);
        CHECK(out1.duties[0] != doctest::Approx(out0.duties[0]));
        // Positive damping increases i_ref above measured i → higher duty on boost
        CHECK(out1.duties[0] > out0.duties[0]);
    }

    TEST_CASE("BoostMap<T, 2> equal HF duties (interleaved)") {
        static_assert(HardSwitchingConverter<BoostMap<float, 2>>);
        static_assert(BoostMap<float, 2>::num_duties == 2);
        static_assert(CurrentRegulatedStage<CurrentStage<BoostMap<float, 2>>>);

        BoostMap<double, 2> map{};
        const auto          out = map.modulate({.v = 0.0}, {.i = 1.0, .v_in = 200.0, .v_out = 400.0});
        CHECK(out.duties[0] == doctest::Approx(0.5));
        CHECK(out.duties[1] == doctest::Approx(0.5));
        CHECK_FALSE(out.clipped);
    }

    TEST_CASE("CurrentStage BoostMap<T, 2> equal duties") {
        constexpr auto                    des = design::inductor_current_pi(300e-6, 0.0, 2e3 * 2.0 * 3.141592653589793, 1e-5);
        CurrentStage<BoostMap<double, 2>> st{des, {}};
        CHECK(st.num_duties == 2);
        const auto out = st.step(2.0, {.i = 1.0, .v_in = 200.0, .v_out = 400.0});
        CHECK(out.duties[0] == doctest::Approx(out.duties[1]));
    }

    TEST_CASE("step with v_ff shifts command; reset clears integrator") {
        const auto des = design::inductor_current_pi(250e-6, 0.0, 2e4, 1e-5);
        REQUIRE(des.success);
        CurrentStage<BoostMap<double>>                 stage{des, {}};
        const CurrentStage<BoostMap<double>>::Feedback y{.i = 1.0, .v_in = 24.0, .v_out = 48.0};

        const auto out0 = stage.step(1.0, y, 0.0);
        stage.reset();
        const auto out_ff = stage.step(1.0, y, 5.0); // +5 V feedforward
        // Same PI error after reset; v_ff raises the voltage command → higher duty
        CHECK(out_ff.duties[0] > out0.duties[0]);

        (void)stage.step(1.2, y); // build integral (an error the duty does not clip)
        REQUIRE(stage.pi_control().i_term() != 0.0);
        stage.reset();
        CHECK(stage.pi_control().i_term() == doctest::Approx(0.0));
    }


    TEST_CASE("Boost with a discharged output reports the command as clipped") {
        const BoostMap<double> m{};
        const auto             out = m.modulate({.v = 1.0}, {.i = 0.0, .v_in = 12.0, .v_out = 0.0});
        CHECK(out.clipped);
        CHECK(out.v_sat == doctest::Approx(12.0));
    }
} // TEST_SUITE
