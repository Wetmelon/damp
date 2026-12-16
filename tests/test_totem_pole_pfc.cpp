// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_totem_pole_pfc.cpp
 * @brief Unit tests for damp::power::TotemPoleMap + CurrentStage
 */

#include "damp/backend.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/math/math.hpp"
#include "damp/power/concepts.hpp"
#include "damp/power/current_stage.hpp"
#include "damp/power/totem_pole.hpp"
#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"

using namespace damp;
using namespace damp::power;

TEST_SUITE("Totem-pole PFC") {

    TEST_CASE("TotemPoleMap has two duties and satisfies concepts") {
        static_assert(HardSwitchingConverter<TotemPoleMap<float>>);
        static_assert(CurrentStage<TotemPoleMap<float>>::num_duties == 2);
        static_assert(CurrentRegulatedStage<CurrentStage<TotemPoleMap<float>>>);
        static_assert(HasSwitchDuties<TotemPoleMap<float>::Output>);
        TotemPoleMap<float>::Output out{};
        out.duties[0] = 0.42f;
        out.duties[1] = 1.0f;
        out.clipped = true;
        CHECK(out.duties[0] == doctest::Approx(0.42f));
        CHECK(out.duties[1] == doctest::Approx(1.0f));
        CHECK(out.clipped);
    }

    TEST_CASE("duty_ff is 1 - v_rect/v_bus (Van de Sype / boost-equivalent)") {
        CHECK(TotemPoleMap<double>::duty_ff(200.0, 400.0, 0.0) == doctest::Approx(0.5));
        CHECK(TotemPoleMap<double>::duty_ff(100.0, 400.0, 0.0) == doctest::Approx(0.75));
        CHECK(TotemPoleMap<double>::duty_ff(200.0, 400.0, 40.0) == doctest::Approx(0.6));
    }

    TEST_CASE("slow_high_duty maps polarity to LF high-side") {
        CHECK(TotemPoleMap<double>::slow_high_duty(AcPolarity::Positive) == doctest::Approx(0.0));
        CHECK(TotemPoleMap<double>::slow_high_duty(AcPolarity::Negative) == doctest::Approx(1.0));
    }

    TEST_CASE("zero current error → duty near d_ff (PI + DFF)") {
        const auto des = design::inductor_current_pi(500e-6, 0.0, 2e4, 1e-5);
        REQUIRE(des.success);
        CurrentStage<TotemPoleMap<double>> pfc{
            des, TotemPoleMap<double>{.duty_limits = {.lower = 0.0, .upper = 0.99}}
        };
        const CurrentStage<TotemPoleMap<double>>::Feedback y0{
            .i = 0.0,
            .v_in = 200.0,
            .v_out = 400.0,
            .polarity = AcPolarity::Positive
        };
        for (int k = 0; k < 2000; ++k) {
            (void)pfc.step(0.0, y0);
        }
        const auto out = pfc.step(0.0, y0);
        CHECK(out.duties[0] == doctest::Approx(0.5).epsilon(0.05));
        CHECK(out.duties[1] == doctest::Approx(0.0)); // positive → slow high OFF
    }

    TEST_CASE("negative polarity sets slow high-side ON") {
        const auto des = design::inductor_current_pi(400e-6, 0.0, 1e4, 1e-5);
        REQUIRE(des.success);
        CurrentStage<TotemPoleMap<double>> pfc{des, {}};
        const auto                         out = pfc.step(
            2.0, {.i = 2.0, .v_in = 150.0, .v_out = 400.0, .polarity = AcPolarity::Negative}
        );
        CHECK(out.duties[1] == doctest::Approx(1.0));
        CHECK(out.duties[0] >= 0.0);
        CHECK(out.duties[0] <= 0.98);
    }

    TEST_CASE("step(r, y) tracks external i_ref into duties") {
        const auto des = design::inductor_current_pi(400e-6, 0.0, 2.0 * numbers::pi_v<double> * 5e3, 1e-5);
        REQUIRE(des.success);

        CurrentStage<TotemPoleMap<double>>                 pfc{des, {}};
        const CurrentStage<TotemPoleMap<double>>::Feedback y{
            .i = 4.0,
            .v_in = 200.0,
            .v_out = 400.0,
            .polarity = AcPolarity::Positive
        };
        const auto out = pfc.step(5.0, y);
        CHECK(out.duties[0] >= 0.0);
        CHECK(out.duties[0] <= 0.98);
        CHECK(isfinite(out.duties[0]));
        CHECK(TotemPoleMap<double>::duty_ff(200.0, 400.0) == doctest::Approx(0.5));
    }

    TEST_CASE("float deploy via result.as()") {
        constexpr auto des = design::inductor_current_pi(300e-6, 0.0, 1e4, 1e-5);
        static_assert(des.success);
        CurrentStage<TotemPoleMap<float>> pfc{des.as<float>(), {}};
        const auto                        out = pfc.step(
            2.f, {.i = 1.5f, .v_in = 100.f, .v_out = 400.f, .polarity = AcPolarity::Positive}
        );
        CHECK(out.duties[0] >= 0.f);
        CHECK(out.duties[0] <= 0.98f);
        CHECK(out.duties[1] == doctest::Approx(0.f));
    }

    TEST_CASE("polarity flip does not reset current loop state") {
        auto                               des = design::inductor_current_pi(400e-6, 0.0, 1e4, 1e-5);
        CurrentStage<TotemPoleMap<double>> pfc{des, {}};
        for (int k = 0; k < 50; ++k) {
            (void)pfc.step(
                3.0, {.i = 1.0, .v_in = 100.0, .v_out = 400.0, .polarity = AcPolarity::Positive}
            );
        }
        const double i_pos = pfc.pi_control().i_term();
        (void)pfc.step(
            3.0, {.i = 1.0, .v_in = 100.0, .v_out = 400.0, .polarity = AcPolarity::Negative}
        );
        // Integral continues (only one tick of update after flip)
        CHECK(pfc.pi_control().i_term() != doctest::Approx(0.0));
        CHECK(i_pos != 0.0);
    }

    TEST_CASE("TotemPoleMap<T, 2> HF + slow leg (interleaved)") {
        static_assert(TotemPoleMap<float, 2>::num_duties == 3);
        TotemPoleMap<double, 2> map{};
        const auto              out = map.modulate(
            {.v = 0.0},
            {.i = 1.0, .v_in = 200.0, .v_out = 400.0, .polarity = AcPolarity::Positive}
        );
        CHECK(out.duties[0] == doctest::Approx(0.5));
        CHECK(out.duties[1] == doctest::Approx(0.5));
        CHECK(out.duties[2] == doctest::Approx(0.0));

        const auto out_n = map.modulate(
            {.v = 0.0},
            {.i = 1.0, .v_in = 200.0, .v_out = 400.0, .polarity = AcPolarity::Negative}
        );
        CHECK(out_n.duties[2] == doctest::Approx(1.0));
    }


    TEST_CASE("Totem-pole slow leg follows line polarity") {
        const TotemPoleMap<double> map{};
        const auto                 pos = map.modulate({.v = 0.0}, {.i = 1.0, .v_in = 100.0, .v_out = 400.0, .polarity = AcPolarity::Positive});
        const auto                 neg = map.modulate({.v = 0.0}, {.i = 1.0, .v_in = 100.0, .v_out = 400.0, .polarity = AcPolarity::Negative});
        CHECK(pos.duties[0] == doctest::Approx(0.75));
        CHECK(pos.duties[1] == doctest::Approx(0.0));
        CHECK(neg.duties[0] == doctest::Approx(0.75));
        CHECK(neg.duties[1] == doctest::Approx(1.0));
    }
} // TEST_SUITE
