// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_four_switch_buck_boost.cpp
 * @brief Unit tests for FourSwitchBuckBoostMap + CurrentStage
 */

#include <algorithm>
#include <cmath>

#include "damp/backend.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/power/concepts.hpp"
#include "damp/power/current_stage.hpp"
#include "damp/power/four_switch_buck_boost.hpp"
#include "damp/systems/transfer_function.hpp"
#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"

using namespace damp;
using namespace damp::power;

namespace {
// Averaged synchronous four-switch buck–boost: d1 = buck-leg high side,
// d3 = boost-leg high side. L di/dt = d1·Vin − d3·Vo, C dVo/dt = d3·i − Vo/R.
struct FsbbPlant {
    double L = 100e-6;
    double C = 100e-6;
    double R = 20.0;
    double Vin = 12.0;
    double i = 0.0;
    double vo = 0.0;

    void step(double d1, double d3, double Ts) {
        constexpr int n = 20;
        const double  h = Ts / n;
        for (int k = 0; k < n; ++k) {
            const double di = ((d1 * Vin) - (d3 * vo)) / L;
            const double dv = ((d3 * i) - (vo / R)) / C;
            i += h * di;
            vo += h * dv;
        }
    }
};

struct FsbbRun {
    double i = 0.0;
    double vo = 0.0;
    bool   boost = false;
};

FsbbRun run_fsbb(double vo0, double i_ref, int ticks) {
    constexpr double Ts = 1e-5;
    constexpr double L = 100e-6;
    const auto       des = design::inductor_current_pi(L, 0.0, 2.0 * numbers::pi_v<double> * 5e3, Ts);
    REQUIRE(des.success);
    CurrentStage<FourSwitchBuckBoostMap<double>> st{
        des,
        FourSwitchBuckBoostMap<double>{.duty_limits = {.lower = 0.02, .upper = 0.95}}
    };
    FsbbPlant p{};
    p.vo = vo0;
    p.i = vo0 / p.R;
    bool boost = false;
    for (int k = 0; k < ticks; ++k) {
        const auto out = st.step(i_ref, {.i = p.i, .v_in = p.Vin, .v_out = p.vo});
        boost = out.boost_weight == 1.0;
        p.step(out.duties[0], out.duties[1], Ts);
    }
    return {p.i, p.vo, boost};
}

} // namespace

TEST_SUITE("Four-switch buck-boost ACM") {

    TEST_CASE("on_fraction buck (w = 0): Q1 ON fraction Vo/Vin") {
        CHECK(FourSwitchBuckBoostMap<double>::on_fraction(24.0, 12.0, 0.0, 0.0) == doctest::Approx(0.5));
    }

    TEST_CASE("on_fraction boost (w = 1): Q4 ON fraction 1 − Vin/Vo") {
        CHECK(FourSwitchBuckBoostMap<double>::on_fraction(12.0, 18.0, 0.0, 1.0) == doctest::Approx(1.0 / 3.0));
        const auto d = FourSwitchBuckBoostMap<double>::leg_duties(1.0, 1.0 / 3.0);
        CHECK(d[0] == doctest::Approx(1.0));
        CHECK(d[1] == doctest::Approx(12.0 / 18.0)); // Q3 = Vin/Vo
    }

    TEST_CASE("buck mode: Q1 PWM, Q3 = 1") {
        const auto des = design::inductor_current_pi(100e-6, 0.0, 2e4, 1e-5);
        REQUIRE(des.success);
        CurrentStage<FourSwitchBuckBoostMap<double>> st{
            des,
            FourSwitchBuckBoostMap<double>{.duty_limits = {.lower = 0.0, .upper = 0.99}}
        };
        const CurrentStage<FourSwitchBuckBoostMap<double>>::Feedback y{.i = 1.0, .v_in = 24.0, .v_out = 12.0};
        for (int k = 0; k < 2000; ++k) {
            (void)st.step(1.0, y);
        }
        const auto out = st.step(1.0, y);
        CHECK(out.boost_weight == 0.0);
        CHECK(out.duties[1] == doctest::Approx(1.0));
        CHECK(out.duties[0] == doctest::Approx(0.5).epsilon(0.08));
    }

    TEST_CASE("boost mode: Q1 = 1, Q3 PWM") {
        const auto des = design::inductor_current_pi(100e-6, 0.0, 2e4, 1e-5);
        REQUIRE(des.success);
        CurrentStage<FourSwitchBuckBoostMap<double>> st{
            des,
            FourSwitchBuckBoostMap<double>{.duty_limits = {.lower = 0.0, .upper = 0.99}}
        };
        const CurrentStage<FourSwitchBuckBoostMap<double>>::Feedback y{.i = 1.0, .v_in = 12.0, .v_out = 24.0};
        for (int k = 0; k < 2000; ++k) {
            (void)st.step(1.0, y);
        }
        const auto out = st.step(1.0, y);
        CHECK(out.boost_weight == 1.0);
        CHECK(out.duties[0] == doctest::Approx(1.0));
        CHECK(out.duties[1] == doctest::Approx(0.5).epsilon(0.08));
    }

    TEST_CASE("concept and float deploy") {
        constexpr auto des = design::inductor_current_pi(50e-6, 0.0, 1e4, 1e-5);
        static_assert(des.success);
        static_assert(CurrentRegulatedStage<CurrentStage<FourSwitchBuckBoostMap<float>>>);
        CurrentStage<FourSwitchBuckBoostMap<float>> st{des.as<float>(), {}};
        CHECK(st.num_duties == 2);
        const auto out = st.step(1.f, {.i = 0.5f, .v_in = 12.f, .v_out = 18.f});
        CHECK(out.duties[0] >= 0.f);
        CHECK(out.duties[1] >= 0.f);
    }

    TEST_CASE("transition: at Vin = Vout both legs switch at ¾") {
        const FourSwitchBuckBoostMap<double> m{};
        const auto                           out = m.modulate({.v = 0.0}, {.i = 1.0, .v_in = 12.0, .v_out = 12.0});
        CHECK(out.boost_weight == doctest::Approx(0.5));
        CHECK(out.duties[0] == doctest::Approx(0.75));
        CHECK(out.duties[1] == doctest::Approx(0.75));
        CHECK_FALSE(out.clipped);
        CHECK(FourSwitchBuckBoostMap<double>::inductor_voltage(12.0, 12.0, out.duties[0], out.duties[1]) == doctest::Approx(0.0).epsilon(1e-12));
    }

    TEST_CASE("map: duties continuous and v_L exact across the band") {
        const FourSwitchBuckBoostMap<double> m{.duty_limits = {.lower = 0.02, .upper = 0.95}};
        constexpr double                     Vin = 12.0;
        double                               d1_prev = -1.0;
        double                               d3_prev = -1.0;
        double                               step_max = 0.0;
        for (int k = 0; k <= 4000; ++k) {
            const double Vo = 8.0 + 8.0 * k / 4000.0; // ratio 0.67 … 1.33, 2 mV steps
            const double v = 0.3;
            const auto   out = m.modulate({.v = v}, {.i = 1.0, .v_in = Vin, .v_out = Vo});
            REQUIRE_FALSE(out.clipped);
            CHECK(FourSwitchBuckBoostMap<double>::inductor_voltage(Vin, Vo, out.duties[0], out.duties[1]) == doctest::Approx(v));
            if (k > 0) {
                step_max = std::max({step_max, std::abs(out.duties[0] - d1_prev), std::abs(out.duties[1] - d3_prev)});
            }
            d1_prev = out.duties[0];
            d3_prev = out.duties[1];
        }
        MESSAGE("largest duty step per 2 mV of Vo: " << step_max);
        CHECK(step_max < 2e-3);
    }

    TEST_CASE("closed loop: sweeping Vin through Vout keeps Vo regulated with continuous duties") {
        // Averaged synchronous FSBB: L di/dt = d1·Vin − d3·Vo, C dVo/dt = d3·i − Vo/R.
        constexpr double L = 100e-6;
        constexpr double C = 100e-6;
        constexpr double R = 20.0;
        constexpr double Ts = 1e-5;
        constexpr double Vo_ref = 12.0;
        const auto       des = design::inductor_current_pi(L, 0.0, 2.0 * numbers::pi_v<double> * 5e3, Ts);
        REQUIRE(des.success);
        CurrentStage<FourSwitchBuckBoostMap<double>> st{des, {.duty_limits = {.lower = 0.02, .upper = 0.95}}};
        PIController<double>                         vloop = design::pid(
            TransferFunction<1, 2>{.num = {1.0}, .den = {C, 1.0 / R}}, Ts, design::PolePlacement{.omega = 2.0 * numbers::pi_v<double> * 300.0},
            design::ActuatorLimits{.lower = {0.0}, .upper = {6.0}}
        );

        double    i = Vo_ref / R;
        double    vo = Vo_ref;
        double    d1_prev = 0.0;
        double    d3_prev = 0.0;
        double    err_max = 0.0;
        double    step_max = 0.0;
        double    w_min = 1.0;
        double    w_max = 0.0;
        const int n_settle = 3000; // 30 ms at Vin = 9 V
        const int n_sweep = 20000; // 200 ms: Vin 9 → 15 → 9 V
        for (int k = 0; k < n_settle + n_sweep; ++k) {
            const double s = (k < n_settle) ? 0.0 : static_cast<double>(k - n_settle) / n_sweep;
            const double Vin = 9.0 + 6.0 * (1.0 - std::abs(2.0 * s - 1.0)); // triangle 9 → 15 → 9
            const double i_ref = vloop.step(Vo_ref, vo);
            const auto   out = st.step(i_ref, {.i = i, .v_in = Vin, .v_out = vo});
            const double d1 = out.duties[0];
            const double d3 = out.duties[1];
            for (int j = 0; j < 20; ++j) { // plant sub-steps
                const double h = Ts / 20.0;
                const double di = ((d1 * Vin) - (d3 * vo)) / L;
                const double dv = ((d3 * i) - (vo / R)) / C;
                i += h * di;
                vo += h * dv;
            }
            if (k >= n_settle) {
                err_max = std::max(err_max, std::abs(vo - Vo_ref));
                step_max = std::max({step_max, std::abs(d1 - d1_prev), std::abs(d3 - d3_prev)});
                w_min = std::min(w_min, out.boost_weight);
                w_max = std::max(w_max, out.boost_weight);
            }
            d1_prev = d1;
            d3_prev = d3;
        }
        MESSAGE("sweep: max |Vo − Vo*| = " << err_max << " V, max duty step/tick = " << step_max);
        CHECK(w_min == 0.0); // the sweep covers buck …
        CHECK(w_max == 1.0); // … and boost
        CHECK(err_max < 0.05 * Vo_ref);
        CHECK(step_max < 0.01);
    }

    TEST_CASE_TEMPLATE("an input that is not positive isolates a charged output", T, float, double) {
        for (const T duty_min : {T{0}, static_cast<T>(0.05)}) {
            const FourSwitchBuckBoostMap<T> m{.duty_limits = {.lower = duty_min, .upper = static_cast<T>(0.98)}};
            for (const T Vin : {T{0}, T{-0.0}, T{-1}, T{-100}}) {
                for (const T v : {T{-5}, T{0}, T{5}}) {
                    const auto out = m.modulate({.v = v}, {.i = T{0}, .v_in = Vin, .v_out = T{48}});
                    CHECK(out.clipped);
                    CHECK(out.duties[0] == T{0}); // Q1 off
                    CHECK(out.duties[1] == T{0}); // Q3 off: on, with Q2 on, it puts the output across L
                    CHECK(out.v_sat == T{0});
                }
            }
            // An input falling to 0 gets there without a jump: Q1 on, Q3 at its floor
            const auto low = m.modulate({.v = T{0}}, {.i = T{0}, .v_in = static_cast<T>(1e-3), .v_out = T{48}});
            CHECK(low.duties[0] == T{1});
            CHECK(low.duties[1] <= duty_min + static_cast<T>(1e-4));
        }
    }

    TEST_CASE_TEMPLATE("a command exactly on the duty limit is not clipped by rounding", T, float, double) {
        const FourSwitchBuckBoostMap<T> m{.duty_limits = {.lower = static_cast<T>(0.05), .upper = static_cast<T>(0.95)}};
        int                             cut = 0;
        for (int k = 0; k < 200; ++k) {
            const T    Vout = T{12} + (static_cast<T>(k) * static_cast<T>(0.0137));
            const T    Vbuck = T{24}; // Vo/Vin < 0.9
            const auto buck = m.modulate({.v = (m.duty_limits.upper[0] * Vbuck) - Vout}, {.i = T{0}, .v_in = Vbuck, .v_out = Vout});
            const T    Vboost = T{8}; // Vo/Vin > 1.1
            const auto boost = m.modulate({.v = Vboost - (m.duty_limits.lower[0] * Vout)}, {.i = T{0}, .v_in = Vboost, .v_out = Vout});
            cut += (buck.clipped ? 1 : 0) + (boost.clipped ? 1 : 0);
        }
        CHECK(cut == 0);
        CHECK(m.modulate({.v = T{12}}, {.i = T{0}, .v_in = T{24}, .v_out = T{12}}).clipped); // d = 1
    }

    TEST_CASE("FSBB crosses Vin upward: buck start, boost steady state") {
        // i_ref = 1.2 A into 20 Ω needs Vo = √(Vin·i·R) ≈ 17 V in boost. (At a fixed
        // inductor current the blend draws only d₁·i from the input, so a smaller i_ref
        // can balance inside the transition band; the outer voltage loop sets i_ref.)
        const auto r = run_fsbb(5.0, 1.2, 8000);
        CHECK(r.boost);
        CHECK(r.vo == doctest::Approx(std::sqrt(12.0 * 1.2 * 20.0)).epsilon(0.03));
    }

    TEST_CASE("FSBB crosses Vin downward: boost start, buck steady state") {
        // i_ref = 0.3 A into 20 Ω → Vo = 6 V (buck region).
        const auto r = run_fsbb(24.0, 0.3, 8000);
        CHECK_FALSE(r.boost);
        CHECK(r.vo == doctest::Approx(6.0).epsilon(0.03));
        CHECK(r.i == doctest::Approx(0.3).epsilon(0.03));
    }

    TEST_CASE("FSBB buck region drives current from a discharged output") {
        FourSwitchBuckBoostMap<double> m{.duty_limits = {.lower = 0.0, .upper = 0.95}};
        const auto                     out = m.modulate({.v = 3.0}, {.i = 0.0, .v_in = 12.0, .v_out = 0.0});
        CHECK(out.boost_weight == 0.0);
        CHECK(out.duties[0] == doctest::Approx(0.25));
        CHECK(out.duties[1] == doctest::Approx(1.0));
        CHECK_FALSE(out.clipped);
    }
}
