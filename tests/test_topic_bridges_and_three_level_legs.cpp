// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The example on the site's page of the topic "Bridges and three-level legs": tools/gen_site.py shows the
// lines between the markers, and the checks after them hold what its comments say.

#include <cstdint>

#include "damp/control.hpp"
#include "damp/power/modulation.hpp"
#include "damp/power/pwm_compare.hpp"
#include "damp/power/three_level.hpp"
#include "doctest.h"

using namespace damp;

namespace {

// [example]
// A three-phase T-type inverter at 20 kHz on a split 800 V bus, into a grid through 2 mH a phase. Its gate driver
// waits 500 ns between two switches
constexpr double                          kTs = 50e-6;
constexpr power::ThreeLevelLegs<3, float> kInverter{
    .balance = {.gain = 2.0f}, // holds the midpoint at half the bus
    .dead_time = {.duration = 500e-9f, .pwm_frequency = 20e3f, .current_band = 0.5f},
};
static_assert(kInverter.valid());
constexpr uint16_t kPeak = 4250; // the timers' peak count: 170 MHz / (2·20 kHz)

// The current loop of each axis, on the inductor and with the period that the timer waits to load a duty
constexpr auto kCurrent = design::pid(
    TransferFunction{.num = {1.0}, .den = {2e-3, 0.05}}, kTs,
    design::LoopShape{.crossover = 7e3, .phase_margin = 50.0, .mode = PIDMode::PI}, design::InputDelay{kTs}
);
static_assert(kCurrent.success);
static constinit Law<kCurrent, float> d_loop;
static constinit Law<kCurrent, float> q_loop;

// Each tick: six compare levels, S1 of each phase and then S2 of each. The timers drive S3 and S4 with the complements.
// From a PLL: the grid's phase at the sample, and in the middle of the period the duties run in, phase_after(1.5·Ts)
array<uint16_t, 6> current_tick(
    const DirectQuadrature<float>& i_ref, const ColVec<3, float>& i_abc, const ColVec<3, float>& v_abc, float v_dc, float v_mid,
    TurnPhase<float> sampled, TurnPhase<float> applied
) {
    const auto i = clarke_park_transform(i_abc, sampled);
    const auto v_grid = clarke_park_transform(v_abc, sampled);
    const auto v_loops = DirectQuadrature<float>{.d = d_loop.step(i_ref.d, i.d), .q = q_loop.step(i_ref.q, i.q)};
    const auto v = inverse_park_transform(v_grid + v_loops, applied);

    const float v0 = power::modulation_zero_sequence(inverse_clarke_transform(v), v, v_dc, power::PWMScheme::SVPWM); // reaches V_dc/√3
    const auto  pwm = kInverter.modulate(inverse_clarke_transform(v, v0), {.i = i_abc, .v_dc = v_dc, .v_mid = v_mid});

    // The voltage the legs apply, in each loop's own axis, so that neither winds up where the bus is too low
    const auto v_sat = park_transform(clarke_transform(pwm.v_sat), applied);
    d_loop.back_calculate(v_sat.d, v_grid.d);
    q_loop.back_calculate(v_sat.q, v_grid.q);
    return power::pwm_center_aligned_ccrs(pwm.duties, kPeak);
}
// [end]

/// A phase's average voltage from the midpoint: S1 ties it to the positive rail, and S2's complement to the negative one.
double leg_voltage(const array<uint16_t, 6>& ccr, size_t phase) {
    return 400.0 * (static_cast<double>(ccr[phase]) + ccr[3 + phase] - kPeak) / kPeak;
}

} // namespace

TEST_CASE("Topic example: Bridges and three-level legs") {
    // At the reference the loops add nothing, and the legs make the grid's voltage, whose phase a is at @p phase
    const auto at_rest = [](double volts, double phase, const ColVec<3, float>& i, float v_mid) {
        const auto theta = TurnPhase<float>::from_radians(static_cast<float>(phase));
        const auto v = inverse_park_clarke_transform(DirectQuadrature<float>{.d = static_cast<float>(volts), .q = 0.0f}, theta);
        return current_tick(clarke_park_transform(i, theta), i, v, 800.0f, v_mid, theta, theta);
    };
    // 300 V on phase a: 300 − (−150) V from a to b, to the timer's resolution, whatever the midpoint does
    for (const float v_mid : {400.0f, 380.0f, 420.0f}) {
        const auto ccr = at_rest(300.0, 0.0, {}, v_mid);
        CHECK(leg_voltage(ccr, 0) - leg_voltage(ccr, 1) == doctest::Approx(450.0).epsilon(1e-3));
    }
    // A low midpoint is charged: each leg that draws from it spends less time there
    const ColVec<3, float> i{20.0f, -10.0f, -10.0f};
    const auto             drawn = [&](float v_mid) {
        const auto ccr = at_rest(300.0, 0.0, i, v_mid);
        double     sum = 0.0;
        for (size_t k = 0; k < 3; ++k) {
            sum += static_cast<double>(i[k]) * (ccr[3 + k] - ccr[k]) / kPeak;
        }
        return sum;
    };
    CHECK(drawn(380.0f) < drawn(400.0f) - 1.0);
    CHECK(drawn(420.0f) > drawn(400.0f) + 1.0);
    // V_dc/√3 fits
    const auto edge = at_rest(461.0, 0.5 * numbers::pi_v<double>, {}, 400.0f);
    CHECK(leg_voltage(edge, 1) - leg_voltage(edge, 2) == doctest::Approx(461.0 * 1.7320508).epsilon(1e-3));
    // A grid too high for the bus: the loops' integrals stay where they were, for seconds
    for (int k = 0; k < 40000; ++k) {
        static_cast<void>(current_tick({.d = 30.0f, .q = 0.0f}, {}, inverse_park_clarke_transform(DirectQuadrature<float>{.d = 600.0f, .q = 0.0f}, 0.0f), 800.0f, 400.0f, {}, {}));
    }
    CHECK(abs(d_loop.i_term()) < 1.0f);
    CHECK(abs(q_loop.i_term()) < 1.0f);
}
