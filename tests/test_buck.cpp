// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_buck.cpp
 * @brief Unit tests for damp::power::BuckMap + CurrentStage
 */


#include "damp/backend.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/math/math.hpp"
#include "damp/power/boost.hpp"
#include "damp/power/buck.hpp"
#include "damp/power/buck_boost.hpp"
#include "damp/power/concepts.hpp"
#include "damp/power/cuk.hpp"
#include "damp/power/current_stage.hpp"
#include "damp/power/four_switch_buck_boost.hpp"
#include "damp/power/sepic.hpp"
#include "damp/power/zeta.hpp"
#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;
using namespace damp::power;

TEST_SUITE("Buck ACM") {

    TEST_CASE("inductor_current_pi places loop at bandwidth") {
        constexpr double L = 200e-6;
        constexpr double wi = 2.0 * numbers::pi_v<double> * 10e3;
        constexpr double Ts = 1e-5;

        constexpr auto des = design::inductor_current_pi(L, 0.0, wi, Ts);
        static_assert(des.success);
        static_assert(des.gains.Kp > 0.0);
        static_assert(des.gains.Ki > 0.0);

        CHECK(des.success);
    }

    TEST_CASE("inductor_current_pi rejects bad parameters") {
        CHECK_FALSE(design::inductor_current_pi(0.0, 0.0, 1e3, 1e-5).success);
        CHECK_FALSE(design::inductor_current_pi(200e-6, 0.0, 1e3, 0.0).success);
        CHECK_FALSE(design::inductor_current_pi(200e-6, 0.0, 0.0, 1e-5).success);
    }

    TEST_CASE("duty_ff is Vo/Vin (Erickson CCM buck)") {
        CHECK(BuckMap<double>::duty_ff(24.0, 12.0, 0.0) == doctest::Approx(0.5));
        CHECK(BuckMap<double>::duty_ff(48.0, 12.0, 0.0) == doctest::Approx(0.25));
        // With v trim: d = (v_out + v)/v_in
        CHECK(BuckMap<double>::duty_ff(24.0, 12.0, 2.4) == doctest::Approx(0.6));
    }

    TEST_CASE("zero current error → duty near d_ff (PI + DFF)") {
        const auto des = design::inductor_current_pi(200e-6, 0.0, 2e4, 1e-5);
        REQUIRE(des.success);
        CurrentStage<BuckMap<double>> buck{
            des, BuckMap<double>{.duty_limits = {.lower = 0.0, .upper = 0.99}}
        };
        const CurrentStage<BuckMap<double>>::Feedback y0{.i = 0.0, .v_in = 24.0, .v_out = 12.0};
        for (int k = 0; k < 2000; ++k) {
            (void)buck.step(0.0, y0);
        }
        const auto out = buck.step(0.0, y0);
        CHECK(out.duties[0] == doctest::Approx(0.5).epsilon(0.05));
    }

    TEST_CASE("step(r, y) tracks external i_ref into duties") {
        const auto des = design::inductor_current_pi(200e-6, 0.0, 2.0 * numbers::pi_v<double> * 5e3, 1e-5);
        REQUIRE(des.success);

        CurrentStage<BuckMap<double>>                 buck{des, {}};
        const CurrentStage<BuckMap<double>>::Feedback y{.i = 2.0, .v_in = 24.0, .v_out = 12.0};
        const auto                                    out = buck.step(2.5, y);
        CHECK(out.duties[0] >= 0.0);
        CHECK(out.duties[0] <= 0.98);
        CHECK(isfinite(out.duties[0]));
        static_assert(CurrentRegulatedStage<CurrentStage<BuckMap<double>>>);
    }

    TEST_CASE("float deploy via result.as()") {
        constexpr auto des = design::inductor_current_pi(200e-6, 0.0, 1e4, 1e-5);
        static_assert(des.success);
        CurrentStage<BuckMap<float>> buck{des.as<float>(), {}};
        const auto                   out = buck.step(2.f, {.i = 1.5f, .v_in = 24.f, .v_out = 12.f});
        CHECK(out.duties[0] >= 0.f);
        CHECK(out.duties[0] <= 0.98f);
    }

    TEST_CASE("reconfigure retunes gains and keeps integrator") {
        auto                          des1 = design::inductor_current_pi(200e-6, 0.0, 1e4, 1e-5);
        CurrentStage<BuckMap<double>> buck{des1, {}};
        (void)buck.step(3.0, {.i = 1.0, .v_in = 24.0, .v_out = 12.0});
        const double i_before = buck.pi_control().i_term();
        REQUIRE(i_before != 0.0);

        auto des2 = design::inductor_current_pi(100e-6, 0.0, 1e4, 1e-5);
        REQUIRE(des2.success);
        REQUIRE(buck.set_gains(des2));
        CHECK(buck.pi_control().i_term() == doctest::Approx(i_before));
        CHECK(buck.pi_control().gains().Kp == doctest::Approx(des2.gains.Kp));
    }

    TEST_CASE("modulate clip sets v_sat for CurrentStage anti-windup") {
        BuckMap<double> map{.duty_limits = {.lower = 0.0, .upper = 0.6}};
        // raw d = (12 + 20)/24 = 1.333 → clamp 0.6; v_sat = d*Vin - Vout
        const auto out = map.modulate({.v = 20.0}, {.i = 1.0, .v_in = 24.0, .v_out = 12.0});
        CHECK(out.clipped);
        CHECK(out.duties[0] == doctest::Approx(0.6));
        CHECK(out.v_sat == doctest::Approx(0.6 * 24.0 - 12.0));
    }


    TEST_CASE("Buck with no input voltage reports the command as clipped") {
        const BuckMap<double> m{};
        const auto            out = m.modulate({.v = 3.0}, {.i = 0.0, .v_in = 0.0, .v_out = 5.0});
        CHECK(out.clipped);
        CHECK(out.v_sat == doctest::Approx(-5.0));
    }

    TEST_CASE("duty limits are valid when finite, both given, and 0 ≤ lower < upper ≤ 1") {
        const auto valid = [](double lower, double upper) {
            return BuckMap<double>{.duty_limits = {.lower = lower, .upper = upper}}.valid();
        };
        static_assert(valid(0.0, 0.98));
        static_assert(valid(0.0, 1.0));
        static_assert(!valid(0.5, 0.5)); // empty range
        static_assert(!valid(0.9, 0.1)); // swapped
        static_assert(!valid(-0.1, 0.9));
        static_assert(!valid(0.1, 1.2));
        CHECK_FALSE(valid(test::runtime_nan(), 0.9));
        CHECK_FALSE(valid(0.0, test::runtime_inf()));
        static_assert(!BuckMap<double>{.duty_limits = {.lower = 0.05}}.valid()); // no upper limit stands in for the one left out
    }

    TEST_CASE("DC-DC maps with invalid duty limits hold the switch off and report clipped") {
        const auto check = [](const auto& m, double v_off) {
            CHECK_FALSE(m.valid());
            const auto out = m.modulate({.v = 3.0}, {.i = 1.0, .v_in = 12.0, .v_out = 5.0});
            CHECK(out.clipped);
            CHECK(out.duties[0] == 0.0);
            CHECK(out.v_sat == doctest::Approx(v_off));
        };
        // Buck-type: d = 0 → v_L = −Vₒ; boost: d = 0 → v_L = V_in − Vₒ
        check(BuckMap<double>{.duty_limits = {.lower = 0.9, .upper = 0.1}}, -5.0);
        check(BoostMap<double>{.duty_limits = {.lower = 0.0, .upper = 1.5}}, 7.0);
        check(BuckBoostMap<double>{.duty_limits = {.lower = -0.2, .upper = 0.9}}, -5.0);
        check(SepicMap<double>{.duty_limits = {.lower = 0.5, .upper = 0.5}}, -5.0);
        check(CukMap<double>{.duty_limits = {.lower = 0.0, .upper = test::runtime_nan()}}, -5.0);
        check(ZetaMap<double>{.duty_limits = {.lower = 0.3, .upper = 0.2}}, -5.0);
        // Valid defaults stay valid
        static_assert(BuckMap<float>{}.valid() && BoostMap<float>{}.valid() && BuckBoostMap<float>{}.valid());
        static_assert(SepicMap<float>{}.valid() && CukMap<float>{}.valid() && ZetaMap<float>{}.valid());

        const FourSwitchBuckBoostMap<double> fsbb{.duty_limits = {.lower = 0.9, .upper = 0.1}};
        CHECK_FALSE(fsbb.valid());
        const auto fo = fsbb.modulate({.v = 3.0}, {.i = 1.0, .v_in = 12.0, .v_out = 5.0});
        CHECK(fo.clipped);
        CHECK(fo.duties[0] == 0.0); // Q1 off, Q2 on
        CHECK(fo.duties[1] == 0.0); // Q3 off, Q4 on: both inductor ends grounded, no transfer
        CHECK(fo.v_sat == 0.0);
        CHECK(FourSwitchBuckBoostMap<double>::inductor_voltage(12.0, 5.0, fo.duties[0], fo.duties[1]) == 0.0);
        // A band the pure modes cannot reach is invalid too
        CHECK_FALSE(FourSwitchBuckBoostMap<double>{.duty_limits = {.lower = 0.0, .upper = 0.9}, .transition_band = 0.05}.valid());
    }
} // TEST_SUITE

TEST_SUITE("Buck ACM") {

    TEST_CASE("a NaN measurement gives the safe duty and clipped, not a NaN duty") {
        const double          nan = test::runtime_nan(); // NOLINT
        const BuckMap<double> buck{};
        for (const auto& fb : {BuckMap<double>::Feedback{.i = 0.0, .v_in = nan, .v_out = 5.0}, BuckMap<double>::Feedback{.i = 0.0, .v_in = 12.0, .v_out = nan}}) {
            const auto out = buck.modulate({.v = 1.0}, fb);
            CHECK(out.duties[0] == 0.0);
            CHECK(out.clipped);
        }
        const auto sepic_nan = SepicMap<double>{}.modulate({.v = 3.0}, {.i = 0.0, .v_in = 12.0, .v_out = nan}); // not the duty of Vₒ = 0
        CHECK(sepic_nan.duties[0] == 0.0);
        CHECK(sepic_nan.clipped);
        const auto cmd_nan = buck.modulate({.v = nan}, {.i = 0.0, .v_in = 12.0, .v_out = 5.0});
        CHECK(cmd_nan.duties[0] == 0.0);
        CHECK(cmd_nan.clipped);
        const auto fo = FourSwitchBuckBoostMap<double>{}.modulate({.v = 1.0}, {.i = 0.0, .v_in = nan, .v_out = 5.0});
        CHECK(fo.clipped);
        CHECK(fo.duties[0] == 0.0);
        CHECK(fo.duties[1] == 0.0);
    }
}
