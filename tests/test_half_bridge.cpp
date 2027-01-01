// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_half_bridge.cpp
 * @brief Tests of power::HalfBridgeMap against the circuit of a leg.
 */

#include <cmath>
#include <cstddef>

#include "damp/backend.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/power/half_bridge.hpp"
#include "damp/power/modulation.hpp"
#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "leg_circuit.hpp"
#include "nonfinite.hpp"

using namespace damp;
using namespace damp::power;
using namespace damp::test;

namespace {

/// The average voltage of a leg from the middle of its bus over one period, over V_dc, from its circuit and its gate driver.
double leg_average(double duty, double i, double blanking, bool& shorted) {
    constexpr int     n = 4000;
    const int         wait = static_cast<int>(std::lround(blanking * n));
    ComplementaryPair leg{duty >= 1.0};
    double            sum = 0.0;
    for (int k = 0; k < 2 * n; ++k) { // the first period settles the gate driver
        leg.step(duty > carrier((static_cast<double>(k % n) + 0.5) / n), wait);
        const LegState s = solve(kTwoLevelLeg, Gates{leg.high, leg.low});
        shorted = shorted || s.shorted;
        sum += (k >= n) ? (i >= 0.0 ? s.out : s.in) : 0;
    }
    return ((sum / n) - 1.0) / 2.0;
}

} // namespace

TEST_SUITE("Half bridge") {

    TEST_CASE("a leg's two switches give the two rails, and short the bus together") {
        const auto high = solve(kTwoLevelLeg, Gates{true, false});
        const auto low = solve(kTwoLevelLeg, Gates{false, true});
        CHECK(high == LegState{.shorted = false, .out = 2, .in = 2, .worst = 2.0});
        CHECK(low == LegState{.shorted = false, .out = 0, .in = 0, .worst = 2.0});
        CHECK(solve(kTwoLevelLeg, Gates{true, true}).shorted);
    }

    TEST_CASE_TEMPLATE("the average over a period is the voltage asked for, from rail to rail", T, float, double) {
        const HalfBridgeMap<T> map{};
        for (const T v_dc : {T{48}, T{400}, static_cast<T>(333.3)}) {
            for (int step = -10; step <= 10; ++step) {
                const T    v = v_dc * static_cast<T>(step) / T{20};
                const auto out = map.modulate({.v = v}, {.i = T{1}, .v_dc = v_dc});
                bool       shorted = false;
                CHECK(leg_average(static_cast<double>(out.duties[0]), 1.0, 0.0, shorted) == doctest::Approx(step / 20.0).epsilon(1e-3).scale(1.0));
                CHECK_FALSE(shorted);
                CHECK_FALSE(out.clipped);
                CHECK(out.v_sat == v);
            }
        }
    }

    TEST_CASE("the dead time's correction gives the commanded voltage back, for either current") {
        constexpr double            r = 0.02; // 1 µs at 20 kHz
        const HalfBridgeMap<double> plain{};
        const HalfBridgeMap<double> corrected{.dead_time = {.duration = 1e-6, .pwm_frequency = 20e3}};
        for (const double v : {-150.0, 0.0, 80.0}) {
            for (const double i : {5.0, -5.0}) {
                CAPTURE(v);
                CAPTURE(i);
                bool       shorted = false;
                const auto average = [&](const HalfBridgeMap<double>& map) {
                    const auto out = map.modulate({.v = v}, {.i = i, .v_dc = 400.0});
                    CHECK(out.v_sat == v);
                    return leg_average(out.duties[0], i, r, shorted);
                };
                CHECK(average(plain) - (v / 400.0) == doctest::Approx(i > 0.0 ? -r : r).epsilon(0.05));
                CHECK(average(corrected) == doctest::Approx(v / 400.0).epsilon(1e-3).scale(1.0));
                CHECK_FALSE(shorted);
            }
        }
    }

    TEST_CASE("the duty stays inside its limits, the correction included, and v_sat is the voltage at the limit") {
        const HalfBridgeMap<double> map{.duty_limits = {.lower = 0.2, .upper = 0.8}, .dead_time = {.duration = 1e-6, .pwm_frequency = 20e3}};
        const auto                  high = map.modulate({.v = 200.0}, {.i = 5.0, .v_dc = 400.0});
        CHECK(high.duties[0] == doctest::Approx(0.8));
        CHECK(high.clipped);
        CHECK(high.v_sat == doctest::Approx((0.8 - 0.5) * 400.0));
        const auto low = map.modulate({.v = -200.0}, {.i = -5.0, .v_dc = 400.0});
        CHECK(low.duties[0] == doctest::Approx(0.2));
        CHECK(low.v_sat == doctest::Approx((0.2 - 0.5) * 400.0));
        // At 0.79 the correction of 0.02 ends at the limit, and the command is not clipped
        const auto near_limit = map.modulate({.v = 116.0}, {.i = 5.0, .v_dc = 400.0});
        CHECK(near_limit.duties[0] == doctest::Approx(0.8));
        CHECK_FALSE(near_limit.clipped);
        CHECK(near_limit.v_sat == 116.0);
    }

    TEST_CASE("two legs at half the voltage each are BipolarHBridges' full bridge") {
        const HalfBridgeMap<double>      leg{};
        const BipolarHBridges<1, double> bridge{};
        for (const double v : {-400.0, -130.0, 0.0, 37.5, 400.0}) {
            const auto a = leg.modulate({.v = 0.5 * v}, {.i = 1.0, .v_dc = 400.0});
            const auto b = leg.modulate({.v = -0.5 * v}, {.i = -1.0, .v_dc = 400.0});
            const auto h = bridge.modulate({v}, {.i = {1.0}, .v_dc = 400.0});
            CHECK(a.duties[0] == doctest::Approx(h.duties[0]));
            CHECK(b.duties[0] == doctest::Approx(1.0 - h.duties[0]));
            CHECK((a.duties[0] - b.duties[0]) * 400.0 == doctest::Approx(v));
            CHECK(a.v_sat - b.v_sat == doctest::Approx(v));
        }
    }

    TEST_CASE_TEMPLATE("without a bus, limits, or a command it applies 0 V and says so", T, float, double) {
        const HalfBridgeMap<T> map{.dead_time = {.duration = T(1e-6), .pwm_frequency = T{20000}}};
        const auto             parked = [](const auto& out) { return out.clipped && out.duties[0] == T(0.5) && out.v_sat == T{0}; };
        for (const T v_dc : {T{0}, T{-1}, runtime_nan<T>(), runtime_inf<T>()}) {
            CHECK(parked(map.modulate({.v = T{10}}, {.i = T{0}, .v_dc = v_dc})));
        }
        for (const T v : {runtime_nan<T>(), runtime_inf<T>()}) {
            CHECK(parked(map.modulate({.v = v}, {.i = T{0}, .v_dc = T{400}})));
        }
        HalfBridgeMap<T> swapped = map;
        swapped.duty_limits = {.lower = T(0.8), .upper = T(0.2)};
        CHECK_FALSE(swapped.valid());
        CHECK(parked(swapped.modulate({.v = T{50}}, {.i = T{1}, .v_dc = T{400}})));
        CHECK_FALSE(HalfBridgeMap<T>{.duty_limits = {.lower = T{0}, .upper = T(1.1)}}.valid());
        CHECK_FALSE(HalfBridgeMap<T>{.dead_time = {.duration = T{-1}}}.valid());
        // A current that is not finite turns the correction off
        const auto lost = map.modulate({.v = T{100}}, {.i = runtime_nan<T>(), .v_dc = T{400}});
        CHECK(lost.duties[0] == doctest::Approx(0.75));
    }

    TEST_CASE("the map runs at compile time, in double and in float") {
        constexpr HalfBridgeMap<double> design{.duty_limits = {.lower = 0.02, .upper = 0.98}, .dead_time = {.duration = 1e-6, .pwm_frequency = 20e3}};
        constexpr auto                  map = design.as<float>();
        static_assert(map.valid() && map.duty_limits.lower[0] == 0.02F && map.dead_time.duration == 1e-6F);
        constexpr auto out = map.modulate({.v = 100.0F}, {.i = 0.0F, .v_dc = 400.0F});
        static_assert(out.duties[0] == 0.75F && !out.clipped && out.v_sat == 100.0F);
        CHECK(out.duties[0] == 0.75F);
    }
}
