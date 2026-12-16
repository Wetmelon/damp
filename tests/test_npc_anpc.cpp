// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_npc_anpc.cpp
 * @brief Unit tests for 1φ power::NpcMap / power::AnpcMap / power::TTypeMap
 */

#include <array>
#include <cmath>
#include <cstddef>

#include "damp/backend.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/math/math.hpp"
#include "damp/power/anpc.hpp"
#include "damp/power/concepts.hpp"
#include "damp/power/current_stage.hpp"
#include "damp/power/multilevel.hpp"
#include "damp/power/npc.hpp"
#include "damp/power/ttype.hpp"
#include "damp/systems/transfer_function.hpp"
#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;
using namespace damp::power;

namespace {
constexpr double Vdc = 800.0;
constexpr double pi = 3.14159265358979323846;

/**
 * Cycle-average current drawn out of the midpoint node by one NPC leg with
 * m_ref = M sin θ and i = I sin(θ − φ). The capacitor midpoint rises when this is
 * negative. The O dwell is S2 + S3 − 1 (complements S1↔S3, S2↔S4).
 */
double mean_mid_draw(double v_mid, double M, double I, double phi) {
    const NpcMap<double> leg{.np_balance = {.k_np = 0.5, .m0_max = 0.15}};
    constexpr int        n = 720;
    double               acc = 0.0;
    for (int k = 0; k < n; ++k) {
        const double th = 2.0 * pi * (k + 0.5) / n;
        const double i = I * std::sin(th - phi);
        const auto   out = leg.modulate({.v = M * 0.5 * Vdc * std::sin(th)}, {.i = i, .v_dc = Vdc, .v_mid = v_mid});
        const double d_o = out.duties[1] + out.duties[2] - 1.0;
        acc += d_o * i;
    }
    return acc / n;
}

enum : size_t { P = 0,
                O = 1,
                N = 2 };

/** Switch on in a state, from its duty: two states per period (active + O). */
bool on_in(double duty, double d_state) {
    return duty > 1.0 - 1e-12 || (d_state > 1e-12 && std::abs(duty - d_state) < 1e-12);
}

} // namespace

TEST_SUITE("1ph NPC / ANPC / T-type") {

    TEST_CASE("map tunables are plain members (no design::)") {
        constexpr NpcMap<double>   n{.np_balance = {.k_np = 0.5, .m0_max = 0.15}};
        constexpr TTypeMap<double> t{.np_balance = {.k_np = 0.5, .m0_max = 0.15}};
        constexpr AnpcMap<double>  a{.np_balance = {.k_np = 0.8, .m0_max = 0.15}, .auto_o_path = true};
        static_assert(n.np_balance.k_np == 0.5);
        static_assert(t.np_balance.m0_max == 0.15);
        static_assert(a.np_balance.k_np == 0.8);
        CHECK(n.np_balance.k_np == doctest::Approx(0.5));
        CHECK(t.np_balance.m0_max == doctest::Approx(0.15));
        CHECK(a.np_balance.k_np == doctest::Approx(0.8));
    }

    TEST_CASE("PD dwells and NPC complements via map") {
        const auto d = three_level_pd_dwells(0.4);
        CHECK(d.d_p == doctest::Approx(0.4));
        // m=0.4, k_np=0 → v* = 0.4 * Vdc/2 = 160 at Vdc=800
        NpcMap<double> leg{.np_balance = {.k_np = 0.0, .m0_max = 0.15}};
        const auto     out = leg.modulate({.v = 160.0}, {.i = 0.0, .v_dc = 800.0, .v_mid = 400.0});
        CHECK(out.duties[0] + out.duties[2] == doctest::Approx(1.0));
        CHECK(out.duties[1] + out.duties[3] == doctest::Approx(1.0));
    }

    TEST_CASE("NpcMap modulate: zero command → O-state duties") {
        NpcMap<double> leg{.np_balance = {.k_np = 0.0, .m0_max = 0.15}};
        const auto     out = leg.modulate({.v = 0.0}, {.i = 0.0, .v_dc = 800.0, .v_mid = 400.0});
        CHECK(out.duties[0] == doctest::Approx(0.0));
        CHECK(out.duties[1] == doctest::Approx(1.0));
        CHECK(out.duties[2] == doctest::Approx(1.0));
        CHECK(out.duties[3] == doctest::Approx(0.0));
        static_assert(HardSwitchingConverter<NpcMap<float>>);
    }

    TEST_CASE("NpcMap positive command → P bias") {
        NpcMap<double> leg{.np_balance = {.k_np = 0.0, .m0_max = 0.15}};
        // half-bus 400; v_cmd=300 → m=0.75
        const auto out = leg.modulate({.v = 300.0}, {.i = 0.0, .v_dc = 800.0, .v_mid = 400.0});
        CHECK(out.m == doctest::Approx(0.75));
        CHECK(out.duties[0] == doctest::Approx(0.75));
    }

    TEST_CASE("AnpcMap 6 duties and O-path from current") {
        AnpcMap<double> leg{.np_balance = {.k_np = 0.0, .m0_max = 0.15}, .auto_o_path = true};
        const auto      up = leg.modulate({.v = 0.0}, {.i = 1.0, .v_dc = 800.0, .v_mid = 400.0});
        CHECK(up.o_upper);
        CHECK(up.duties[4] == doctest::Approx(1.0)); // T5
        CHECK(up.duties[5] == doctest::Approx(0.0));
        const auto lo = leg.modulate({.v = 0.0}, {.i = -1.0, .v_dc = 800.0, .v_mid = 400.0});
        CHECK_FALSE(lo.o_upper);
        CHECK(lo.duties[5] == doctest::Approx(1.0));
        static_assert(HardSwitchingConverter<AnpcMap<float>>);
    }

    TEST_CASE("AnpcMap float as()") {
        constexpr AnpcMap<double> d{.np_balance = {.k_np = 0.25, .m0_max = 0.1}, .auto_o_path = false};
        constexpr auto            a = d.as<float>();
        CHECK(a.np_balance.k_np == doctest::Approx(0.25f));
        CHECK_FALSE(a.auto_o_path);
    }

    TEST_CASE("T-type duties: outers + complementary mid pair via map") {
        // m=0.4 → v* = 160 at Vdc=800
        TTypeMap<double> leg{.np_balance = {.k_np = 0.0, .m0_max = 0.15}};
        const auto       out = leg.modulate({.v = 160.0}, {.i = 0.0, .v_dc = 800.0, .v_mid = 400.0});
        CHECK(out.duties[0] == doctest::Approx(0.4)); // S1 +rail
        CHECK(out.duties[1] == doctest::Approx(1.0)); // S2 mid out (on in P and O)
        CHECK(out.duties[2] == doctest::Approx(0.6)); // S3 mid in (complement of S1)
        CHECK(out.duties[3] == doctest::Approx(0.0)); // S4 −rail
        CHECK(out.duties[0] + out.duties[2] == doctest::Approx(1.0));
        CHECK(out.duties[1] + out.duties[3] == doctest::Approx(1.0));
    }

    TEST_CASE("TTypeMap modulate: zero command → full mid") {
        TTypeMap<double> leg{.np_balance = {.k_np = 0.0, .m0_max = 0.15}};
        const auto       out = leg.modulate({.v = 0.0}, {.i = 0.0, .v_dc = 800.0, .v_mid = 400.0});
        CHECK(out.duties[0] == doctest::Approx(0.0));
        CHECK(out.duties[1] == doctest::Approx(1.0));
        CHECK(out.duties[2] == doctest::Approx(1.0));
        CHECK(out.duties[3] == doctest::Approx(0.0));
        static_assert(HardSwitchingConverter<TTypeMap<float>>);
    }

    TEST_CASE("CurrentStage<AnpcMap> control with i_ref produces duties") {
        static_assert(CurrentRegulatedStage<CurrentStage<AnpcMap<double>>>);

        constexpr double L = 1e-3;
        constexpr double wi = 2.0 * numbers::pi_v<double> * 2e3;
        constexpr double Ts = 1e-4;
        const auto       pid = design::pid(
            TransferFunction<1, 2>{.num = {1.0}, .den = {L, 0.0}}, Ts, design::PolePlacement{.omega = wi}, design::ActuatorLimits{.lower = {-400.0}, .upper = {400.0}}
        );
        REQUIRE(pid.gains.Kp > 0.0);

        CurrentStage<AnpcMap<double>> stage{
            pid,
            AnpcMap<double>{.np_balance = {.k_np = 0.0, .m0_max = 0.15}, .auto_o_path = true}
        };
        const CurrentStage<AnpcMap<double>>::Feedback y{.i = 0.0, .v_dc = 800.0, .v_mid = 400.0};
        const auto                                    out = stage.step(5.0, y);
        CHECK(out.duties.size() == 6);
        for (size_t k = 0; k < 6; ++k) {
            CHECK(out.duties[k] >= 0.0);
            CHECK(out.duties[k] <= 1.0);
            CHECK(isfinite(out.duties[k]));
        }
        // Positive i_ref with i=0 → positive pole voltage → P-side duty rises
        CHECK(out.duties[0] > 0.0);
    }

    TEST_CASE("CurrentStage<AnpcMap> composed i_damp shifts current command") {
        constexpr double L = 1e-3;
        constexpr double wi = 2.0 * numbers::pi_v<double> * 2e3;
        constexpr double Ts = 1e-4;
        const auto       pid = design::pid(
            TransferFunction<1, 2>{.num = {1.0}, .den = {L, 0.0}}, Ts, design::PolePlacement{.omega = wi}, design::ActuatorLimits{.lower = {-400.0}, .upper = {400.0}}
        );

        CurrentStage<AnpcMap<double>>                 a{pid, AnpcMap<double>{.np_balance = {.k_np = 0.0, .m0_max = 0.15}, .auto_o_path = true}};
        CurrentStage<AnpcMap<double>>                 b{pid, AnpcMap<double>{.np_balance = {.k_np = 0.0, .m0_max = 0.15}, .auto_o_path = true}};
        const CurrentStage<AnpcMap<double>>::Feedback y{.i = 1.0, .v_dc = 800.0, .v_mid = 400.0};

        const auto out0 = a.step(1.0, y);
        const auto out1 = b.step(1.0 + 2.0, y);
        // Composed damping raises i* → different modulator / duties
        CHECK(out1.duties[0] != doctest::Approx(out0.duties[0]));
    }

    TEST_CASE("NP offset charges a low midpoint over a fundamental cycle") {
        // Sign of the NP correction must follow sign(i)·sign(m): with sign(i)
        // alone the correction averages to zero over a cycle.
        constexpr double I = 10.0;
        for (const double phi : {0.0, pi, 0.3}) {
            CAPTURE(phi);
            CHECK(mean_mid_draw(0.45 * Vdc, 0.8, I, phi) < -0.01 * I); // low mid → net charge in
            CHECK(mean_mid_draw(0.55 * Vdc, 0.8, I, phi) > 0.01 * I);  // high mid → net draw
        }
    }

    TEST_CASE("NP offset is common-mode across the two legs of an H-bridge") {
        // Leg b sees −v and −i; the balancing offset must match leg a's.
        const NpcMap<double> leg{.np_balance = {.k_np = 0.5, .m0_max = 0.15}};
        const auto           a = leg.modulate({.v = 200.0}, {.i = 5.0, .v_dc = Vdc, .v_mid = 380.0});
        const auto           b = leg.modulate({.v = -200.0}, {.i = -5.0, .v_dc = Vdc, .v_mid = 380.0});
        CHECK(a.m + b.m == doctest::Approx(2.0 * 0.5 * 20.0 / 400.0));
    }

    TEST_CASE("NP offset never pushes m past zero (O dwell can only grow)") {
        // m_ref = 0.05; balance wants a −0.15 offset. Past m = 0 the O dwell shrinks again.
        const NpcMap<double> leg{.np_balance = {.k_np = 1.0, .m0_max = 0.15}};
        const auto           out = leg.modulate({.v = 20.0}, {.i = 5.0, .v_dc = Vdc, .v_mid = 480.0});
        CHECK(out.m == doctest::Approx(0.0));
    }

    TEST_CASE("v_sat excludes the NP offset (anti-windup sees the realised command)") {
        // v_cmd = 380 V (m_ref 0.95) + NP offset +0.15 → clipped at m = 1.
        const NpcMap<double> leg{.np_balance = {.k_np = 1.0, .m0_max = 0.15}};
        const auto           out = leg.modulate({.v = 380.0}, {.i = 5.0, .v_dc = Vdc, .v_mid = 320.0});
        REQUIRE(out.clipped);
        CHECK(out.v_sat <= 380.0);
        CHECK(out.v_sat == doctest::Approx((1.0 - 0.15) * 400.0));
    }

    TEST_CASE("ANPC switch states follow the allowed table (no capacitor short)") {
        // P: T1 T2 T6 · O_upper: T2 T3 T5 · O_lower: T2 T3 T6 · N: T3 T4 T5
        using S = std::array<bool, 6>;
        constexpr S           st_p{true, true, false, false, false, true};
        constexpr S           st_ou{false, true, true, false, true, false};
        constexpr S           st_ol{false, true, true, false, false, true};
        constexpr S           st_n{false, false, true, true, true, false};
        const AnpcMap<double> leg{.np_balance = {.k_np = 0.0, .m0_max = 0.15}, .auto_o_path = true};
        for (const double m : {0.6, -0.6}) {
            for (const double i : {1.0, -1.0}) {
                CAPTURE(m);
                CAPTURE(i);
                const auto   out = leg.modulate({.v = m * 400.0}, {.i = i, .v_dc = Vdc, .v_mid = 400.0});
                const double d_a = std::abs(m);
                const double d_o = 1.0 - d_a;
                S            active{};
                S            zero{};
                for (size_t k = 0; k < 6; ++k) {
                    active[k] = on_in(out.duties[k], d_a);
                    zero[k] = on_in(out.duties[k], d_o);
                }
                CHECK(active == (m > 0.0 ? st_p : st_n));
                CHECK(zero == (out.o_upper ? st_ou : st_ol));
            }
        }
    }

    TEST_CASE_TEMPLATE("a command or a reading that is not finite gives finite duties and v_sat", T, float, double) {
        const auto check = [](const auto& leg) {
            using Map = damp::remove_cvref_t<decltype(leg)>;
            static_assert(CurrentRegulatedStage<CurrentStage<Map>>);
            const typename Map::Feedback good{.i = T{5}, .v_dc = T{800}, .v_mid = T{380}};
            for (const T bad : {test::runtime_nan<T>(), test::runtime_inf<T>()}) {
                auto no_bus = good;
                no_bus.v_dc = bad;
                for (const auto& out : {leg.modulate({.v = bad}, good), leg.modulate({.v = T{100}}, no_bus)}) {
                    CHECK(out.clipped);
                    CHECK(out.v_sat == T{0});
                    CHECK(out.dwells.d_o == T{1}); // parked at O
                }
                auto no_mid = good;
                no_mid.v_mid = bad;
                auto no_current = good;
                no_current.i = bad;
                for (const auto& y : {no_mid, no_current}) { // no balancing, the command still realized
                    const auto out = leg.modulate({.v = T{100}}, y);
                    CHECK_FALSE(out.clipped);
                    CHECK(out.m == doctest::Approx(0.25));
                }
            }
            Map lost = leg;
            lost.np_balance.m0_max = test::runtime_nan<T>();
            CHECK_FALSE(lost.valid());
            CHECK(lost.modulate({.v = T{100}}, good).m == doctest::Approx(0.25));
        };
        check(NpcMap<T>{});
        check(AnpcMap<T>{});
        check(TTypeMap<T>{});
    }

    TEST_CASE("the NP offset is reported, 0 with balancing off, and v_sat only when clipped") {
        const ThreeLevelFeedback<double> y{.i = 5.0, .v_dc = Vdc, .v_mid = 380.0};
        const auto                       on = NpcMap<double>{}.modulate({.v = 100.0}, y);
        CHECK(on.m0 == doctest::Approx(0.5 * 20.0 / 400.0));
        CHECK(on.m == doctest::Approx(0.25 + on.m0));
        CHECK_FALSE(on.clipped);
        CHECK(on.v_sat == 0.0);
        for (const NpBalance<double> off : {NpBalance<double>{.k_np = 0.0}, NpBalance<double>{.k_np = -1.0}, NpBalance<double>{.m0_max = 0.0}}) {
            CHECK(off.valid());
            CHECK(NpcMap<double>{.np_balance = off}.modulate({.v = 100.0}, y).m0 == 0.0);
            CHECK(AnpcMap<double>{.np_balance = off}.modulate({.v = 100.0}, y).m0 == 0.0);
        }
        CHECK_FALSE(NpcMap<double>{.np_balance = {.m0_max = -0.1}}.valid());
        CHECK_FALSE(AnpcMap<double>{.np_balance = {.k_np = test::runtime_nan()}}.valid());
    }

    TEST_CASE("T-type inner switches stay on through the adjacent outer state") {
        // Positive current leaving S1 must commutate to the mid path (S2), not
        // through the lower outer diode: S2 on in P and O, S3 on in O and N.
        const TTypeMap<double> leg{.np_balance = {.k_np = 0.0, .m0_max = 0.15}};
        const auto             p = leg.modulate({.v = 160.0}, {.i = 1.0, .v_dc = Vdc, .v_mid = 400.0});
        CHECK(p.duties[0] == doctest::Approx(0.4));
        CHECK(p.duties[1] == doctest::Approx(1.0));
        CHECK(p.duties[2] == doctest::Approx(0.6));
        CHECK(p.duties[3] == doctest::Approx(0.0));
        const auto n = leg.modulate({.v = -160.0}, {.i = -1.0, .v_dc = Vdc, .v_mid = 400.0});
        CHECK(n.duties[1] == doctest::Approx(0.6));
        CHECK(n.duties[2] == doctest::Approx(1.0));
        CHECK(n.duties[3] == doctest::Approx(0.4));
    }
}
