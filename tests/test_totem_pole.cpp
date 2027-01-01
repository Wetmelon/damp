// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_totem_pole.cpp
 * @brief Tests of power::TotemPoleMap against the circuit of the converter, over the line's two half-cycles and the crossing.
 */

#include <cmath>
#include <cstddef>

#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/power/totem_pole.hpp"
#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "leg_circuit.hpp"
#include "nonfinite.hpp"

using namespace damp;
using namespace damp::power;
using namespace damp::test;

namespace {

constexpr double kPi = numbers::pi_v<double>;
constexpr double kBus = 400.0;

/**
 * The voltage across the inductor at one instant, by Kirchhoff around line, inductor, fast leg, slow leg: the current
 * @p i flows into the fast leg's middle and out of the slow leg's, whose switches are ideal.
 */
double inductor_voltage(double v_ac, double i, bool fast_high, bool slow_high, bool& shorted) {
    const LegState fast = solve(kTwoLevelLeg, Gates{fast_high, !fast_high});
    const LegState slow = solve(kTwoLevelLeg, Gates{slow_high, !slow_high});
    shorted = shorted || fast.shorted || slow.shorted;
    const double v_fast = kBus * (i >= 0.0 ? fast.in : fast.out) / 2.0;
    const double v_slow = kBus * (i >= 0.0 ? slow.out : slow.in) / 2.0;
    return v_ac - (v_fast - v_slow);
}

/// Its average over one period.
double average_voltage(double v_ac, double i, const ColVec<2>& duties, bool& shorted) {
    constexpr int n = 4000;
    double        sum = 0.0;
    for (int k = 0; k < n; ++k) {
        sum += inductor_voltage(v_ac, i, duties[0] > carrier((k + 0.5) / n), duties[1] > 0.5, shorted) / n;
    }
    return sum;
}

/// What a corrector does over a line cycle.
struct LineCycle {
    double worst{};          ///< The largest error of the current, away from the crossings [A]
    double worst_crossing{}; ///< The same within 200 µs of a crossing [A]
    double power_in{};       ///< Average power from the line [W]
    double power_out{};      ///< Average power into the bus [W]
    bool   shorted{};        ///< A leg shorted the bus
};

/// Runs the switched circuit for two line cycles behind a proportional current loop on signed quantities, and reports the second.
LineCycle run_line(const TotemPoleMap<double>& map, double amps) {
    constexpr double L = 500e-6;
    constexpr double Ts = 1.0 / 65e3;
    constexpr int    cycle = 1300; // 50 Hz
    constexpr int    n = 200;
    const double     Kp = 0.4 * L / Ts;
    double           i = 0.0;
    LineCycle        out{};
    for (int k = 0; k < 2 * cycle; ++k) {
        const double phase = static_cast<double>(k % cycle) / cycle;
        const double s = std::sin(2.0 * kPi * (phase + (0.5 / cycle)));
        const double v_ac = 325.0 * s;
        const double reference = amps * s;
        const auto   pwm = map.modulate({.v = Kp * (reference - i)}, {.i = i, .v_ac = v_ac, .v_dc = kBus, .positive = phase < 0.5});
        double       average = 0.0;
        for (int step = 0; step < n; ++step) {
            const bool fast_high = pwm.duties[0] > carrier((step + 0.5) / n);
            i += inductor_voltage(v_ac, i, fast_high, pwm.duties[1] > 0.5, out.shorted) * Ts / (L * n);
            average += i / n;
            if (k >= cycle) {
                out.power_in += v_ac * i / (cycle * n);
                // The bus takes the inductor's current where the fast leg's high side is on, and gives it back where the slow leg's is
                out.power_out += kBus * i * ((fast_high ? 1.0 : 0.0) - (pwm.duties[1] > 0.5 ? 1.0 : 0.0)) / (cycle * n);
            }
        }
        if (k >= cycle) {
            const double from_crossing = std::abs(std::remainder(phase, 0.5)) * 20e-3;
            double&      worst = from_crossing < 200e-6 ? out.worst_crossing : out.worst;
            worst = damp::max(worst, std::abs(average - reference));
        }
    }
    return out;
}

} // namespace

TEST_SUITE("Totem-pole corrector") {

    TEST_CASE_TEMPLATE("the average across the inductor is the voltage asked for, in both half-cycles", T, float, double) {
        const TotemPoleMap<T> map{};
        for (const double v_ac : {-325.0, -200.0, -40.0, 40.0, 200.0, 325.0}) {
            for (const double v : {-30.0, 0.0, 30.0}) {
                CAPTURE(v_ac);
                CAPTURE(v);
                const double i = v_ac > 0.0 ? 8.0 : -8.0;
                const auto   out = map.modulate({.v = static_cast<T>(v)}, {.i = static_cast<T>(i), .v_ac = static_cast<T>(v_ac), .v_dc = static_cast<T>(kBus), .positive = v_ac > 0.0});
                bool         shorted = false;
                CHECK(average_voltage(v_ac, i, ColVec{static_cast<double>(out.duties[0]), static_cast<double>(out.duties[1])}, shorted) == doctest::Approx(v).epsilon(1e-3).scale(kBus));
                CHECK_FALSE(shorted);
                CHECK_FALSE(out.clipped);
                CHECK(out.v_sat == static_cast<T>(v));
            }
        }
    }

    TEST_CASE("the slow leg follows the line, and the fast leg's switches trade places") {
        // At 100 V of line the boost switch is on for 1 − 100/400 of the period: the low side, then the high side
        const TotemPoleMap<double> map{};
        const auto                 positive = map.modulate({.v = 0.0}, {.v_ac = 100.0, .v_dc = kBus, .positive = true});
        CHECK(positive.duties[0] == doctest::Approx(0.25));
        CHECK(positive.duties[1] == 0.0);
        const auto negative = map.modulate({.v = 0.0}, {.v_ac = -100.0, .v_dc = kBus, .positive = false});
        CHECK(negative.duties[0] == doctest::Approx(0.75));
        CHECK(negative.duties[1] == 1.0);
    }

    TEST_CASE("at the crossing each half-cycle can push the current one way alone, and v_sat says so") {
        // With no line voltage the bus is all there is, and the slow leg decides which way round it is
        const TotemPoleMap<double> full{.duty_limits = {.lower = 0.0, .upper = 1.0}};
        bool                       shorted = false;
        for (const bool positive : {true, false}) {
            CAPTURE(positive);
            const double back = positive ? -20.0 : 20.0;
            const double i = positive ? 1.0 : -1.0;
            const auto   given = full.modulate({.v = back}, {.i = i, .v_ac = 0.0, .v_dc = kBus, .positive = positive});
            CHECK_FALSE(given.clipped);
            CHECK(average_voltage(0.0, i, given.duties, shorted) == doctest::Approx(back).epsilon(1e-2));
            const auto held = full.modulate({.v = -back}, {.i = i, .v_ac = 0.0, .v_dc = kBus, .positive = positive});
            CHECK(held.clipped);
            CHECK(held.v_sat == doctest::Approx(0.0));
            CHECK(average_voltage(0.0, i, held.duties, shorted) == doctest::Approx(0.0));
        }
        CHECK_FALSE(shorted);
    }

    TEST_CASE("v_sat is the voltage that a clipped duty applies, with its sign") {
        const TotemPoleMap<double> map{.duty_limits = {.lower = 0.1, .upper = 0.9}};
        bool                       shorted = false;
        for (const bool positive : {true, false}) {
            for (const double v : {300.0, -300.0}) {
                CAPTURE(positive);
                CAPTURE(v);
                const double v_ac = positive ? 150.0 : -150.0;
                const auto   out = map.modulate({.v = v}, {.i = 1.0, .v_ac = v_ac, .v_dc = kBus, .positive = positive});
                CHECK(out.clipped);
                CHECK(out.v_sat == doctest::Approx(average_voltage(v_ac, v_ac, out.duties, shorted)).epsilon(1e-3));
            }
        }
        CHECK_FALSE(shorted);
    }

    TEST_CASE("switch by switch over the line cycle, one current loop holds the current through both half-cycles and the crossing") {
        const auto run = run_line(TotemPoleMap<double>{}, 15.0);
        MESSAGE("current error " << run.worst << " A, near the crossing " << run.worst_crossing << " A, of 15 A");
        CHECK_FALSE(run.shorted);
        CHECK(run.worst < 0.5);
        CHECK(run.worst_crossing < 1.0);
        CHECK(run.power_in == doctest::Approx(325.0 * 15.0 / 2.0).epsilon(0.02));
        CHECK(run.power_out == doctest::Approx(run.power_in).epsilon(0.01)); // ideal switches lose nothing
        // The same legs send power back to the line
        const auto back = run_line(TotemPoleMap<double>{}, -15.0);
        CHECK(back.worst < 0.5);
        CHECK(back.power_out == doctest::Approx(-325.0 * 15.0 / 2.0).epsilon(0.02));
    }

    TEST_CASE_TEMPLATE("without a bus, limits, or a reading the boost switch is off and the output says so", T, float, double) {
        const TotemPoleMap<T>                    map{};
        const typename TotemPoleMap<T>::Feedback good{.i = T{3}, .v_ac = T{-150}, .v_dc = T{400}, .positive = false};
        const auto                               off = [](const auto& out) { return out.clipped && damp::isfinite(out.v_sat) && out.duties[0] == T{0} && out.duties[1] == T{1}; };
        for (const T bad : {runtime_nan<T>(), runtime_inf<T>()}) {
            auto lost_bus = good;
            lost_bus.v_dc = bad;
            CHECK(off(map.modulate({.v = T{1}}, lost_bus)));
            auto lost_line = good;
            lost_line.v_ac = bad;
            CHECK(off(map.modulate({.v = T{1}}, lost_line)));
            CHECK(off(map.modulate({.v = bad}, good)));
        }
        auto no_bus = good;
        no_bus.v_dc = T{0};
        CHECK(off(map.modulate({.v = T{1}}, no_bus)));
        const TotemPoleMap<T> swapped{.duty_limits = {.lower = T(0.8), .upper = T(0.2)}};
        CHECK_FALSE(swapped.valid());
        CHECK(off(swapped.modulate({.v = T{1}}, good)));
        // On the positive half-cycle the boost switch is the low side: off is a high-side duty of 1
        CHECK(map.modulate({.v = T{1}}, {.v_ac = T{150}, .v_dc = T{0}, .positive = true}).duties[0] == T{1});
    }

    TEST_CASE("the map runs at compile time, in double and in float") {
        constexpr auto map = TotemPoleMap<double>{.duty_limits = {.lower = 0.0, .upper = 0.95}}.as<float>();
        static_assert(map.valid() && map.duty_limits.upper[0] == 0.95F);
        constexpr auto out = map.modulate({.v = 0.0F}, {.v_ac = -100.0F, .v_dc = 400.0F, .positive = false});
        static_assert(out.duties[0] == 0.75F && out.duties[1] == 1.0F && !out.clipped);
        CHECK(out.duties[0] == 0.75F);
    }
}
