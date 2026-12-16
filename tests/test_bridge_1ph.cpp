// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_bridge_1ph.cpp
 * @brief Unit tests for HalfBridgeMap and FullBridgeMap
 */

#include <limits>

#include "damp/design/pid_design.hpp"
#include "damp/power/concepts.hpp"
#include "damp/power/current_stage.hpp"
#include "damp/power/full_bridge.hpp"
#include "damp/power/half_bridge.hpp"
#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;
using namespace damp::power;

TEST_SUITE("1ph half / full bridge maps") {

    TEST_CASE("HalfBridgeMap mid duty and clip") {
        static_assert(HardSwitchingConverter<HalfBridgeMap<float>>);
        static_assert(CurrentRegulatedStage<CurrentStage<HalfBridgeMap<float>>>);

        constexpr HalfBridgeMap<double> map{};
        CHECK(HalfBridgeMap<double>::duty_ff(400.0, 0.0) == doctest::Approx(0.5));
        CHECK(HalfBridgeMap<double>::duty_ff(400.0, 100.0) == doctest::Approx(0.75));
        CHECK(HalfBridgeMap<double>::duty_ff(400.0, -100.0) == doctest::Approx(0.25));

        const auto out = map.modulate({.v = 0.0}, {.i = 1.0, .v_dc = 400.0});
        CHECK(out.duties[0] == doctest::Approx(0.5));
        CHECK_FALSE(out.clipped);

        HalfBridgeMap<double> tight{.duty_limits = {.lower = 0.2, .upper = 0.8}};
        const auto            clip = tight.modulate({.v = 200.0}, {.i = 0.0, .v_dc = 400.0});
        CHECK(clip.duties[0] == doctest::Approx(0.8));
        CHECK(clip.clipped);
        CHECK(clip.v_sat == doctest::Approx((0.8 - 0.5) * 400.0));
    }

    TEST_CASE("FullBridgeMap complementary duties") {
        static_assert(HardSwitchingConverter<FullBridgeMap<double>>);
        FullBridgeMap<double> map{};
        const auto            out = map.modulate({.v = 100.0}, {.i = 2.0, .v_dc = 400.0});
        // v_ab = (d_a − d_b)·V_dc = 100 V: each leg carries ±50 V about the midpoint
        CHECK(out.duties[0] == doctest::Approx(0.625));
        CHECK(out.duties[1] == doctest::Approx(0.375));
        CHECK_FALSE(out.clipped);
        CHECK(out.duties[0] + out.duties[1] == doctest::Approx(1.0));
        CHECK((out.duties[0] - out.duties[1]) * 400.0 == doctest::Approx(100.0));
    }

    TEST_CASE("FullBridgeMap clamps each leg on its own under asymmetric limits") {
        // A bootstrap floor of 0.05: v = −376 V asks d_a = 0.03 (clips to 0.05), d_b = 0.97.
        // Re-clamping 1 − d_a would give d_b = 0.95 and v_sat = −360 V, farther from the command.
        const FullBridgeMap<double> map{.duty_limits = {.lower = 0.05, .upper = 1.0}};
        const auto                  out = map.modulate({.v = -376.0}, {.i = 0.0, .v_dc = 400.0});
        CHECK(out.clipped);
        CHECK(out.duties[0] == doctest::Approx(0.05));
        CHECK(out.duties[1] == doctest::Approx(0.97));
        CHECK(out.v_sat == doctest::Approx(-368.0));
        // A non-finite command parks both legs at ½ (no voltage) and reports clipped. The NaN
        // arrives at run time: under -ffast-math GCC may fold arithmetic on a NaN constant.
        const double nan_v = test::runtime_nan<double>();
        const auto   nan = map.modulate({.v = nan_v}, {.i = 0.0, .v_dc = 400.0});
        CHECK(nan.clipped);
        CHECK(nan.duties[0] == 0.5);
        CHECK(nan.duties[1] == 0.5);
    }

    TEST_CASE("FullBridgeMap realizes the command up to ±V_dc and reports the clipped voltage") {
        {
            const FullBridgeMap<double> map{};
            for (const double v : {-400.0, -250.0, 0.0, 37.5, 400.0}) {
                const auto out = map.modulate({.v = v}, {.i = 0.0, .v_dc = 400.0});
                CHECK_FALSE(out.clipped);
                CHECK((out.duties[0] - out.duties[1]) * 400.0 == doctest::Approx(v));
            }

            // Duty limits [0.1, 0.9] cap |v_ab| at 0.8·V_dc = 320 V; v_sat is that voltage, not 2·v
            const FullBridgeMap<double> tight{.duty_limits = {.lower = 0.1, .upper = 0.9}};
            const auto                  clip = tight.modulate({.v = 350.0}, {.i = 0.0, .v_dc = 400.0});
            CHECK(clip.clipped);
            CHECK(clip.duties[0] == doctest::Approx(0.9));
            CHECK(clip.duties[1] == doctest::Approx(0.1));
            CHECK(clip.v_sat == doctest::Approx(320.0));

            const auto inside = tight.modulate({.v = 300.0}, {.i = 0.0, .v_dc = 400.0});
            CHECK_FALSE(inside.clipped);
            CHECK((inside.duties[0] - inside.duties[1]) * 400.0 == doctest::Approx(300.0));
        }
    }

    TEST_CASE("CurrentStage half-bridge smoke") {
        constexpr auto des = design::inductor_current_pi(200e-6, 0.0, 2e3 * 2.0 * 3.141592653589793, 1e-5);
        static_assert(des.success);
        CurrentStage<HalfBridgeMap<double>> st{des, {}};
        const auto                          out = st.step(1.0, {.i = 0.5, .v_dc = 400.0});
        CHECK(out.duties[0] >= 0.0);
        CHECK(out.duties[0] <= 1.0);
    }

    TEST_CASE("CurrentStage full-bridge smoke") {
        constexpr auto                     des = design::inductor_current_pi(200e-6, 0.0, 2e3 * 2.0 * 3.141592653589793, 1e-5);
        CurrentStage<FullBridgeMap<float>> st{des.as<float>(), {}};
        CHECK(st.num_duties == 2);
        const auto out = st.step(1.f, {.i = 0.5f, .v_dc = 400.f});
        CHECK(out.duties[0] >= 0.f);
        CHECK(out.duties[1] >= 0.f);
    }

    TEST_CASE("AC bridge maps with invalid duty limits park at zero voltage") {
        const HalfBridgeMap<double> hb{.duty_limits = {.lower = 0.8, .upper = 0.2}};
        CHECK_FALSE(hb.valid());
        const auto ho = hb.modulate({.v = 50.0}, {.i = 1.0, .v_dc = 400.0});
        CHECK(ho.clipped);
        CHECK(ho.duties[0] == 0.5);
        CHECK(ho.v_sat == 0.0);

        const FullBridgeMap<double> fb{.duty_limits = {.lower = 0.0, .upper = 1.1}};
        CHECK_FALSE(fb.valid());
        const auto fo = fb.modulate({.v = 50.0}, {.i = 1.0, .v_dc = 400.0});
        CHECK(fo.clipped);
        CHECK(fo.duties[0] == 0.5);
        CHECK(fo.duties[1] == 0.5);
        CHECK(fo.v_sat == 0.0);
    }

    TEST_CASE_TEMPLATE("the bridges reach their rails without reporting a clip", T, float, double) {
        for (const T v_dc : {T{48}, T{400}, static_cast<T>(333.3)}) {
            for (const T sign : {T{1}, T{-1}}) {
                const auto half = HalfBridgeMap<T>{}.modulate({.v = sign * v_dc / T{2}}, {.i = T{0}, .v_dc = v_dc});
                CHECK_FALSE(half.clipped);
                CHECK(half.duties[0] == doctest::Approx(sign > T{0} ? 1.0 : 0.0));
                CHECK_FALSE(FullBridgeMap<T>{}.modulate({.v = sign * v_dc}, {.i = T{0}, .v_dc = v_dc}).clipped);
            }
        }
    }

    TEST_CASE("half bridge with no bus reports clipped (no silent success)") {
        const HalfBridgeMap<float> map{};
        const auto                 out = map.modulate({.v = 10.0f}, {.i = 0.0f, .v_dc = 0.0f});
        CHECK(out.clipped);
        CHECK(out.v_sat == 0.0f);
    }

    TEST_CASE("full bridge with no bus reports clipped (no silent success)") {
        const FullBridgeMap<float> map{};
        const auto                 out = map.modulate({.v = 10.0f}, {.i = 0.0f, .v_dc = -1.0f});
        CHECK(out.clipped);
        CHECK(out.v_sat == 0.0f);
    }
}
