// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_multilevel.cpp
 * @brief Unit tests for damp::power multilevel free functions
 */

#include <cmath>

#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/math/transforms.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/power/modulation.hpp"
#include "damp/power/multilevel.hpp"
#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;
using namespace damp::power;

namespace {

/// Averaged 3φ three-level converter on a split bus with a balanced load:
/// ideal sinusoidal pole currents, SPWM references, 2C·dv_mid/dt = −Σ d_O,x·i_x.
/// Returns |mean NP error| / (V_dc/2) over the last line cycle (the ripple at 3f averages out).
double np_error_after(double k_np, double t_end) {
    constexpr double Vdc = 700.0;
    constexpr double C = 470e-6; // each half of the split bus
    constexpr double M = 0.8;    // modulation index (pole-to-mid / (V_dc/2))
    constexpr double I = 20.0;   // [A] phase current amplitude
    constexpr double phi = 0.3;  // [rad] current lag (balanced RL-like load)
    constexpr double f = 50.0;
    constexpr double Ts = 50e-6;
    const double     w = 2.0 * numbers::pi_v<double> * f;
    const double     p120 = 2.0 * numbers::pi_v<double> / 3.0;
    const int        n = static_cast<int>(t_end / Ts);
    const int        n_cycle = static_cast<int>(1.0 / (f * Ts));
    double           v_mid = 0.45 * Vdc; // 10 % initial imbalance
    double           err_sum = 0.0;
    for (int k = 0; k < n; ++k) {
        const double th = w * Ts * k;
        ColVec<3>    v{};
        ColVec<3>    i{};
        for (size_t x = 0; x < 3; ++x) {
            const double ph = th - (p120 * static_cast<double>(x));
            v[x] = M * 0.5 * Vdc * std::cos(ph);
            i[x] = I * std::cos(ph - phi);
        }
        const auto mod = three_level_modulator(v, {.i_abc = i, .v_dc = Vdc, .v_mid = v_mid}, {.k_np = k_np, .m0_max = 0.15});
        double     i_o = 0.0; // current drawn out of the midpoint
        for (size_t x = 0; x < 3; ++x) {
            i_o += three_level_pd_dwells(mod.m[x]).d_o * i[x];
        }
        v_mid += Ts * (-i_o / (2.0 * C));
        if (k >= n - n_cycle) {
            err_sum += (v_mid - 0.5 * Vdc) / (0.5 * Vdc);
        }
    }
    return std::abs(err_sum / n_cycle);
}

} // namespace

TEST_SUITE("power multilevel maps") {

    TEST_CASE("PD extremes") {
        const auto z = three_level_pd_dwells(0.0);
        CHECK(z.d_o == doctest::Approx(1.0));
        const auto p = three_level_pd_dwells(1.0);
        CHECK(p.d_p == doctest::Approx(1.0));
        const auto n = three_level_pd_dwells(-1.0);
        CHECK(n.d_n == doctest::Approx(1.0));
    }

    TEST_CASE("one pole's NP offset follows sign(m)·sign(i)") {
        // mid low, m > 0, i > 0 (drawing): grow |m| → less O-dwell draw
        const auto pp = three_level_modulator(VoltageCommand{200.0}, {.i = 5.0, .v_dc = 800.0, .v_mid = 320.0}, {.k_np = 1.0, .m0_max = 0.5});
        CHECK_FALSE(pp.clipped);
        CHECK(pp.m0 > 0.0);
        const auto np = three_level_modulator(VoltageCommand{-200.0}, {.i = 5.0, .v_dc = 800.0, .v_mid = 320.0}, {.k_np = 1.0, .m0_max = 0.5});
        CHECK(np.m0 < 0.0); // m < 0, i > 0: grow |m| → less O-dwell draw
        const auto nn = three_level_modulator(VoltageCommand{-200.0}, {.i = -5.0, .v_dc = 800.0, .v_mid = 320.0}, {.k_np = 1.0, .m0_max = 0.5});
        CHECK(nn.m0 > 0.0); // i < 0 injects into mid: shrink |m| → more O-dwell injection
        const auto z = three_level_modulator(VoltageCommand{0.0}, {.i = 5.0, .v_dc = 800.0, .v_mid = 320.0}, {.k_np = 1.0, .m0_max = 0.5});
        CHECK(z.m0 == doctest::Approx(0.0)); // m_ref = 0 → no lever
        const auto zi = three_level_modulator(VoltageCommand{200.0}, {.i = 0.0, .v_dc = 800.0, .v_mid = 320.0}, {.k_np = 1.0, .m0_max = 0.5});
        CHECK(zi.m0 == doctest::Approx(0.0)); // no current → no lever
    }

    TEST_CASE("pole_to_mid balanced") {
        const auto d = three_level_pd_dwells(1.0);
        CHECK(three_level_pole_to_mid(d, 800.0, 400.0) == doctest::Approx(400.0));
        const auto dn = three_level_pd_dwells(-1.0);
        CHECK(three_level_pole_to_mid(dn, 800.0, 400.0) == doctest::Approx(-400.0));
    }

    TEST_CASE("three-phase NP offset: one shared zero-sequence moving the midpoint toward V_dc/2") {
        // Mid low (e > 0); a > 0 sources, b, c < 0 sink: lever S = Σ sign(m)·i > 0 → m₀ > 0
        const ColVec<3> m{0.6, -0.3, -0.3};
        const ColVec<3> i{10.0, -5.0, -5.0};
        const double    m0 = three_level_np_offset(m, {.i_abc = i, .v_dc = 800.0, .v_mid = 360.0}, {.k_np = 1.0, .m0_max = 0.2});
        CHECK(m0 > 0.0);
        // The midpoint draw Σ(1−|m_x+m₀|)·i_x drops (raises v_mid)
        double i_o0 = 0.0;
        double i_o1 = 0.0;
        for (size_t x = 0; x < 3; ++x) {
            i_o0 += (1.0 - std::abs(m[x])) * i[x];
            i_o1 += (1.0 - std::abs(m[x] + m0)) * i[x];
        }
        CHECK(i_o1 < i_o0);
        // Mid high flips the sign; balanced mid, no gain or no current → 0
        CHECK(three_level_np_offset(m, {.i_abc = i, .v_dc = 800.0, .v_mid = 440.0}, {.k_np = 1.0, .m0_max = 0.2}) < 0.0);
        CHECK(three_level_np_offset(m, {.i_abc = i, .v_dc = 800.0, .v_mid = 400.0}, {.k_np = 1.0, .m0_max = 0.2}) == 0.0);
        CHECK(three_level_np_offset(m, {.i_abc = i, .v_dc = 800.0, .v_mid = 360.0}, {.k_np = 0.0, .m0_max = 0.2}) == 0.0);
        CHECK(three_level_np_offset(m, {.i_abc = ColVec<3>{}, .v_dc = 800.0, .v_mid = 360.0}, {.k_np = 1.0, .m0_max = 0.2}) == 0.0);
        // Clamped to ±m0_max and to the headroom of the highest pole
        CHECK(three_level_np_offset(m, {.i_abc = i, .v_dc = 800.0, .v_mid = 0.0}, {.k_np = 100.0, .m0_max = 0.2}) == doctest::Approx(0.2));
        const ColVec<3> m_hi{0.95, -0.5, -0.45};
        CHECK(three_level_np_offset(m_hi, {.i_abc = i, .v_dc = 800.0, .v_mid = 0.0}, {.k_np = 100.0, .m0_max = 0.2}) == doctest::Approx(0.05));
    }

    TEST_CASE("three-phase modulator: shared offset, clip flag and guards") {
        const ColVec<3> v{240.0, -120.0, -120.0};
        const ColVec<3> i{10.0, -5.0, -5.0};
        const auto      mod = three_level_modulator(v, {.i_abc = i, .v_dc = 800.0, .v_mid = 360.0}, {.k_np = 1.0, .m0_max = 0.2});
        CHECK_FALSE(mod.clipped);
        for (size_t x = 0; x < 3; ++x) {
            CHECK(mod.m[x] == doctest::Approx(v[x] / 400.0 + mod.m0)); // same m₀ on every pole
        }
        const auto none = three_level_modulator(v, {.i_abc = i, .v_dc = 0.0, .v_mid = 0.0}, {.k_np = 1.0, .m0_max = 0.2});
        CHECK(none.clipped);
        CHECK(none.m0 == 0.0);
        const double nan = test::runtime_nan<double>();
        const auto   bad = three_level_modulator(v, {.i_abc = i, .v_dc = 800.0, .v_mid = nan}, {.k_np = 1.0, .m0_max = 0.2});
        CHECK(bad.m0 == 0.0); // a non-finite midpoint reading never reaches the offset
    }

    TEST_CASE("three-phase NP balance: midpoint error converges with a balanced load") {
        const double e_off = np_error_after(0.0, 0.3);
        const double e_on = np_error_after(2.0, 0.3);
        MESSAGE("NP error after 0.3 s: off " << e_off << ", on " << e_on << " (of V_dc/2)");
        CHECK(e_off > 0.08);                     // nothing restores the midpoint by itself
        CHECK(e_on < 1e-3);                      // shared offset drives it to V_dc/2 …
        CHECK(np_error_after(2.0, 0.06) < 1e-3); // … within a few line cycles
    }

    TEST_CASE("the three-level poles take modulation.hpp's command: SVPWM's zero-sequence is linear to V_dc/√3") {
        constexpr double Vdc = 700.0;
        const auto       clips = [](double mag, PwmScheme scheme) {
            bool any = false;
            for (int k = 0; k < 360; ++k) {
                const double    th = numbers::pi_v<double> * k / 180.0;
                const AlphaBeta v_ab{.alpha = mag * damp::cos(th), .beta = mag * damp::sin(th)};
                const ColVec<3> v = inverse_clarke_transform(v_ab);
                const double    v0 = modulation_zero_sequence(v, v_ab, Vdc, scheme);
                const auto      mod = three_level_modulator(ColVec{v[0] + v0, v[1] + v0, v[2] + v0}, {.i_abc = ColVec<3>{}, .v_dc = Vdc, .v_mid = 0.5 * Vdc}, {.k_np = 0.0, .m0_max = 0.0});
                any = any || mod.clipped;
                if (!mod.clipped) { // the line voltages are the command's
                    const double va = three_level_pole_to_mid(three_level_pd_dwells(mod.m[0]), Vdc, 0.5 * Vdc);
                    const double vb = three_level_pole_to_mid(three_level_pd_dwells(mod.m[1]), Vdc, 0.5 * Vdc);
                    CHECK(va - vb == doctest::Approx(v[0] - v[1]).epsilon(1e-9));
                }
            }
            return any;
        };
        const double edge = linear_voltage_limit(Vdc, PwmScheme::Svpwm);
        CHECK_FALSE(clips(0.999 * edge, PwmScheme::Svpwm));
        CHECK(clips(1.01 * edge, PwmScheme::Svpwm));
        CHECK(clips(0.999 * edge, PwmScheme::Spwm)); // no zero-sequence: V_dc/2
    }

    TEST_CASE("three-phase modulator parks at O on a command that is not finite") {
        for (const double bad : {test::runtime_nan<double>(), test::runtime_inf<double>()}) {
            const auto out = three_level_modulator(ColVec<3>{100.0, bad, -50.0}, {.i_abc = ColVec<3>{1.0, 0.0, -1.0}, .v_dc = 700.0, .v_mid = 350.0}, {.k_np = 0.5, .m0_max = 0.15});
            CHECK(out.clipped);
            CHECK(out.m[0] == 0.0);
            CHECK(out.m[1] == 0.0);
        }
    }
}
