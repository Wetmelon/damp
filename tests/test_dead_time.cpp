// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_dead_time.cpp
 * @brief Dead-time compensator: analytic model + average identity vs switched pole oracle.
 */

#include <cmath>
#include <cstddef>

#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/math/transforms.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/power/dead_time.hpp"
#include "damp/power/modulation.hpp"
#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using namespace damp::power;

namespace {

/// Switched pole voltage oracle for centre-aligned PWM with blanking.
double vsi_pole_voltage(
    double           t_mod,
    double           duty,
    double           i_phase,
    double           Td,
    double           Ts,
    double           Vdc,
    DeadTimeBlanking blanking
) {
    const double d = damp::clamp(duty, 0.0, 1.0);
    const double t_on = (1.0 - d) * (Ts * 0.5);
    const double t_off = Ts - t_on;
    if (blanking == DeadTimeBlanking::Complementary) {
        if (!(d > 0.0)) {
            return 0.0;
        }
        if (!(d < 1.0)) {
            return Vdc;
        }
        const bool high_on = (t_mod >= t_on + Td) && (t_mod < t_off);
        const bool low_on = (t_mod < t_on) || (t_mod >= t_off + Td);
        if (high_on) {
            return Vdc;
        }
        if (low_on) {
            return 0.0;
        }
        return (i_phase < 0.0) ? Vdc : 0.0;
    }
    const double t_high_start = t_on + Td;
    const bool   ideal_high = (t_mod >= t_on) && (t_mod < t_off);
    if (t_high_start < t_off && t_mod >= t_high_start && t_mod < t_off) {
        return Vdc;
    }
    if (ideal_high && t_mod < t_high_start) {
        return (i_phase < 0.0) ? Vdc : 0.0;
    }
    return 0.0;
}

ColVec<3, double> vsi_phase_voltages(double va0, double vb0, double vc0) {
    const double vcm = (va0 + vb0 + vc0) / 3.0;
    return ColVec<3, double>{va0 - vcm, vb0 - vcm, vc0 - vcm};
}

/// Riemann average of pole voltage over one PWM period
double avg_pole(
    double           duty,
    double           i_phase,
    double           Td,
    double           Ts,
    double           Vdc,
    DeadTimeBlanking blanking,
    int              N = 4000
) {
    double sum = 0.0;
    for (int k = 0; k < N; ++k) {
        const double t = (static_cast<double>(k) + 0.5) / static_cast<double>(N) * Ts;
        sum += vsi_pole_voltage(t, duty, i_phase, Td, Ts, Vdc, blanking);
    }
    return sum / static_cast<double>(N);
}

/// Period-average star phase voltages of the switched 3φ plant (complementary blanking)
ColVec<3, double> avg_phase(const ColVec<3, double>& d, const ColVec<3, double>& i, double Td, double Ts, double Vdc) {
    constexpr int     N = 2000;
    ColVec<3, double> sum{};
    for (int k = 0; k < N; ++k) {
        const double t = (static_cast<double>(k) + 0.5) / static_cast<double>(N) * Ts;
        const double va = vsi_pole_voltage(t, d[0], i[0], Td, Ts, Vdc, DeadTimeBlanking::Complementary);
        const double vb = vsi_pole_voltage(t, d[1], i[1], Td, Ts, Vdc, DeadTimeBlanking::Complementary);
        const double vc = vsi_pole_voltage(t, d[2], i[2], Td, Ts, Vdc, DeadTimeBlanking::Complementary);
        sum += vsi_phase_voltages(va, vb, vc);
    }
    return sum / static_cast<double>(N);
}

/// Mean |v_avg − v*| over one electrical turn for a 3φ stage on the dead-time plant
double vsi_mean_error(const ThreePhaseVSI<double>& vsi, double Td, double Ts) {
    constexpr double Vdc = 48.0;
    constexpr double V = 15.0;  // [V] phase amplitude
    constexpr double I = 8.0;   // [A] phase current amplitude
    constexpr double phi = 0.5; // [rad] current lag
    constexpr int    n_angles = 72;
    const double     p120 = 2.0 * numbers::pi_v<double> / 3.0;
    double           err = 0.0;
    for (int n = 0; n < n_angles; ++n) {
        const double            th = 2.0 * numbers::pi_v<double> * n / n_angles;
        const AlphaBeta<double> v_ab{V * std::cos(th), V * std::sin(th)};
        const ColVec<3, double> i_abc{
            I * std::cos(th - phi), I * std::cos(th - phi - p120), I * std::cos(th - phi + p120)
        };
        const auto out = vsi.modulate(v_ab, {.i_abc = i_abc, .v_dc = Vdc});
        const auto v = avg_phase(out.duties, i_abc, Td, Ts, Vdc);
        const auto v_ref = inverse_clarke_transform(v_ab);
        for (size_t k = 0; k < 3; ++k) {
            err += std::abs(v[k] - v_ref[k]);
        }
    }
    return err / (3.0 * n_angles);
}

} // namespace

TEST_SUITE("Dead-time compensation") {

    // Td = 2 µs at 20 kHz (Ts = 50 µs): r = 0.04.
    constexpr DeadTime<double> delayed{.duration = 2e-6, .pwm_frequency = 20e3, .blanking = DeadTimeBlanking::DelayedTurnOn};
    constexpr DeadTime<double> complementary{.duration = 2e-6, .pwm_frequency = 20e3};

    TEST_CASE("DelayedTurnOn correction is one-sided (i>0 only)") {
        CHECK(delayed.leg_duties(ColVec{1.0})[0] == doctest::Approx(0.04));
        CHECK(delayed.leg_duties(ColVec{-1.0})[0] == doctest::Approx(0.0));
    }

    TEST_CASE("Complementary correction is bipolar sign(i)") {
        CHECK(complementary.leg_duties(ColVec{2.0})[0] == doctest::Approx(0.04));
        CHECK(complementary.leg_duties(ColVec{-2.0})[0] == doctest::Approx(-0.04));
    }

    TEST_CASE("DelayedTurnOn compensation restores average pole voltage vs plant") {
        constexpr double Vdc = 48.0;
        constexpr double Td = 2e-6;
        constexpr double Ts = 50e-6;
        constexpr double d_cmd = 0.55;
        constexpr double r = Td / Ts;

        // i > 0: uncompensated average loses ~ r * Vdc
        const double avg_raw = avg_pole(d_cmd, +5.0, Td, Ts, Vdc, DeadTimeBlanking::DelayedTurnOn);
        CHECK(avg_raw == doctest::Approx((d_cmd - r) * Vdc).epsilon(0.02));

        const double d_comp = d_cmd + delayed.leg_duties(ColVec{+5.0})[0];
        const double avg_comp = avg_pole(d_comp, +5.0, Td, Ts, Vdc, DeadTimeBlanking::DelayedTurnOn);
        CHECK(avg_comp == doctest::Approx(d_cmd * Vdc).epsilon(0.02));

        // i < 0: DelayedTurnOn model has ~0 average error — compensation is 0
        const double avg_neg = avg_pole(d_cmd, -5.0, Td, Ts, Vdc, DeadTimeBlanking::DelayedTurnOn);
        CHECK(avg_neg == doctest::Approx(d_cmd * Vdc).epsilon(0.02));
        CHECK(delayed.leg_duties(ColVec{-5.0})[0] == doctest::Approx(0.0));
    }

    TEST_CASE("Complementary plant loses Td for i>0 and gains Td for i<0") {
        constexpr double Vdc = 48.0;
        constexpr double Td = 2e-6;
        constexpr double Ts = 50e-6;
        constexpr double d = 0.4;
        constexpr double r = Td / Ts;
        const auto       blk = DeadTimeBlanking::Complementary;
        CHECK(avg_pole(d, +3.0, Td, Ts, Vdc, blk) == doctest::Approx((d - r) * Vdc).epsilon(0.01));
        CHECK(avg_pole(d, -3.0, Td, Ts, Vdc, blk) == doctest::Approx((d + r) * Vdc).epsilon(0.01));
        // The default compensation (Complementary) cancels both signs
        for (const double i : {3.0, -3.0}) {
            const double dc = d + complementary.leg_duties(ColVec{i})[0];
            CHECK(avg_pole(dc, i, Td, Ts, Vdc, blk) == doctest::Approx(d * Vdc).epsilon(0.01));
        }
        // A leg parked on a rail does not switch: no blanking error
        CHECK(avg_pole(1.0, 3.0, Td, Ts, Vdc, blk) == doctest::Approx(Vdc));
        CHECK(avg_pole(0.0, -3.0, Td, Ts, Vdc, blk) == doctest::Approx(0.0));
    }

    TEST_CASE("DeadTime: ratio, smooth sign, as<U>(), and guards") {
        const DeadTime<double> off{};
        CHECK_FALSE(off.enabled());
        CHECK(off.leg_duties(ColVec{5.0})[0] == 0.0);

        const DeadTime<double> dt{.duration = 1e-6, .pwm_frequency = 20e3, .current_band = 0.5};
        CHECK(dt.ratio() == doctest::Approx(0.02));
        CHECK(dt.leg_duties(ColVec{2.0})[0] == doctest::Approx(0.02));   // outside the band: exact sign
        CHECK(dt.leg_duties(ColVec{-2.0})[0] == doctest::Approx(-0.02)); // Complementary is the default
        CHECK(dt.leg_duties(ColVec{0.0})[0] == 0.0);
        CHECK(std::abs(dt.leg_duties(ColVec{0.1})[0]) < 0.02); // inside the band: smooth ramp
        CHECK(dt.leg_duties(ColVec{0.1})[0] > 0.0);
        CHECK(dt.bridge_duties(ColVec{2.0})[0] == doctest::Approx(0.02));

        const DeadTime<float> dtf = dt.as<float>();
        CHECK(dtf.duration == doctest::Approx(1e-6f));
        CHECK(dtf.pwm_frequency == doctest::Approx(20e3f));
        CHECK(dtf.current_band == doctest::Approx(0.5f));
        CHECK(dtf.blanking == DeadTimeBlanking::Complementary);

        DeadTime<double> dto = dt;
        dto.blanking = DeadTimeBlanking::DelayedTurnOn;
        CHECK(dto.leg_duties(ColVec{2.0})[0] == doctest::Approx(0.02));
        CHECK(dto.leg_duties(ColVec{-2.0})[0] == doctest::Approx(0.0));
        CHECK(dto.bridge_duties(ColVec{-2.0})[0] == doctest::Approx(-0.01));

        static_assert(DeadTime<double>{}.valid());
        CHECK(dt.valid());
        CHECK_FALSE(DeadTime<double>{.duration = 1e-3, .pwm_frequency = 20e3}.valid()); // longer than the period
        CHECK_FALSE(DeadTime<double>{.current_band = test::runtime_nan()}.valid());
        CHECK_FALSE(ThreePhaseVSI<double>{.max_modulation = test::runtime_nan()}.valid());
        CHECK_FALSE(ThreePhaseVSI<double>{.dead_time = {.duration = -1e-6}}.valid());
        CHECK_FALSE(BipolarHBridges<2, double>{.max_modulation = 0.0}.valid());
        CHECK(BipolarHBridges<2, double>{.dead_time = dt}.valid());

        // Non-finite current or settings → no correction (never NaN out)
        CHECK(dt.leg_duties(ColVec{test::runtime_nan()})[0] == 0.0);
        const DeadTime<double> bad{.duration = test::runtime_inf(), .pwm_frequency = 20e3};
        CHECK_FALSE(bad.enabled());
        const DeadTime<double> neg{.duration = -1e-6, .pwm_frequency = 20e3};
        CHECK_FALSE(neg.enabled());
        const DeadTime<double> big{.duration = 1e-3, .pwm_frequency = 20e3};
        CHECK(big.ratio() == doctest::Approx(1.0));
    }

    TEST_CASE("ThreePhaseVSI: dead-time compensation is off by default") {
        const ThreePhaseVSI<double> vsi{};
        const AlphaBeta<double>     v_ab{10.0, -4.0};
        const ColVec<3, double>     i_abc{5.0, -2.0, -3.0};
        const auto                  a = vsi.modulate(v_ab, {.i_abc = i_abc, .v_dc = 48.0});
        const auto                  b = modulation_duty_cycles(v_ab, 48.0, PWMScheme::SVPWM);
        for (size_t k = 0; k < 3; ++k) {
            CHECK(damp::test::within_ulps(a.duties[k], b.duties[k], 8, 1.0)); // two inlined copies of one formula
        }
    }

    TEST_CASE("ThreePhaseVSI: dead-time compensation shrinks the average phase-voltage error") {
        constexpr double            Td = 1e-6;
        constexpr double            fs = 20e3;
        constexpr double            Ts = 1.0 / fs; // r = 2 %: about 1 V per leg on a 48 V bus
        const ThreePhaseVSI<double> plain{};
        const ThreePhaseVSI<double> comp{.dead_time = {.duration = Td, .pwm_frequency = fs, .current_band = 0.5}};
        const double                e_plain = vsi_mean_error(plain, Td, Ts);
        const double                e_comp = vsi_mean_error(comp, Td, Ts);
        MESSAGE("mean |v - v*|: plain " << e_plain << " V, compensated " << e_comp << " V");
        CHECK(e_plain > 0.4);
        CHECK(e_comp < 0.1 * e_plain);
    }

    TEST_CASE("ThreePhaseVSI: a DPWM-clamped leg is left on its rail") {
        const ThreePhaseVSI<double> vsi{
            .scheme = PWMScheme::DPWM1,
            .dead_time = {.duration = 1e-6, .pwm_frequency = 20e3},
        };
        const AlphaBeta<double> v_ab{20.0, 0.0}; // phase a at its peak → clamped high
        const auto              out = vsi.modulate(v_ab, {.i_abc = {-6.0, 3.0, 3.0}, .v_dc = 48.0});
        CHECK(out.duties[0] == 1.0);
        const auto nan_out = vsi.modulate(
            v_ab, {.i_abc = {test::runtime_nan(), 3.0, -3.0}, .v_dc = 48.0}
        );
        for (size_t k = 0; k < 3; ++k) {
            CHECK(damp::isfinite(nan_out.duties[k]));
        }
    }

    TEST_CASE("BipolarHBridges: dead-time compensation restores the bridge voltage") {
        constexpr double                 Vdc = 24.0;
        constexpr double                 Td = 1e-6;
        constexpr double                 fs = 20e3;
        constexpr double                 Ts = 1.0 / fs;
        const BipolarHBridges<1, double> plain{};
        const BipolarHBridges<1, double> comp{.dead_time = {.duration = Td, .pwm_frequency = fs, .current_band = 0.2}};
        const auto                       bridge = [&](const BipolarHBridges<1, double>& hb, double v, double i) {
            const double d = hb.modulate(ColVec<1, double>{v}, {.i = ColVec<1, double>{i}, .v_dc = Vdc}).duties[0];
            const auto   blk = DeadTimeBlanking::Complementary;
            return avg_pole(d, i, Td, Ts, Vdc, blk) - avg_pole(1.0 - d, -i, Td, Ts, Vdc, blk);
        };
        for (const double v : {-8.0, 3.0, 12.0}) {
            for (const double i : {-2.0, 2.0}) {
                const double e_plain = std::abs(bridge(plain, v, i) - v);
                const double e_comp = std::abs(bridge(comp, v, i) - v);
                CHECK(e_plain == doctest::Approx(2.0 * Vdc * Td * fs).epsilon(0.02));
                CHECK(e_comp < 0.05 * e_plain);
            }
        }
    }

    TEST_CASE("constexpr surface") {
        constexpr DeadTime<double> dt{.duration = 1e-6, .pwm_frequency = 20e3};
        static_assert(dt.ratio() > 0.0);
        static_assert(dt.leg_duties(ColVec{1.0})[0] > 0.0);
        constexpr auto dtf = dt.as<float>();
        static_assert(dtf.duration > 0.0f);
    }

    TEST_CASE("BipolarHBridges: duty map, budget, clip flag, and the voltage applied") {
        const power::BipolarHBridges<2, double> hb{.max_modulation = 0.9};
        CHECK(hb.vmax(24.0) == doctest::Approx(21.6));
        CHECK(hb.vmax(-1.0) == 0.0);

        const auto in = hb.modulate(ColVec<2, double>{12.0, -24.0}, {.v_dc = 24.0});
        CHECK(in.duties[0] == doctest::Approx(0.75)); // (2d − 1)·Vdc = 12
        CHECK(in.duties[1] == doctest::Approx(0.0));
        CHECK_FALSE(in.clipped); // ±Vdc is still realizable
        CHECK(in.v_sat == ColVec{12.0, -24.0});

        const auto over = hb.modulate(ColVec<2, double>{30.0, 0.0}, {.v_dc = 24.0});
        CHECK(over.duties[0] == 1.0);
        CHECK(over.clipped);
        CHECK(over.v_sat == ColVec{24.0, 0.0}); // each bridge on its own
        CHECK(hb.modulate(ColVec{-30.0, 5.0}, {.v_dc = 24.0}).v_sat == ColVec{-24.0, 5.0});

        // No bus, or a command that is not finite: no voltage, and the other bridge runs on
        CHECK(hb.modulate(ColVec{12.0, 5.0}, {.v_dc = 0.0}).v_sat == ColVec<2>{});
        CHECK(hb.modulate(ColVec{12.0, 5.0}, {.v_dc = test::runtime_nan<double>()}).v_sat == ColVec<2>{});
        CHECK(hb.modulate(ColVec{test::runtime_nan<double>(), 5.0}, {.v_dc = 24.0}).v_sat == ColVec{0.0, 5.0});
    }
}
