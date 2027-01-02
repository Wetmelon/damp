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
// A three-phase T-type inverter at 20 kHz on a split 800 V bus, whose gate driver waits 500 ns between two switches
constexpr power::ThreeLevelLegs<3, float> kInverter{
    .balance = {.gain = 2.0f}, // holds the midpoint at half the bus
    .dead_time = {.duration = 500e-9f, .pwm_frequency = 20e3f, .current_band = 0.5f},
};
static_assert(kInverter.valid());

constexpr uint16_t kPeak = 4250; // the timers' peak count: 170 MHz / (2·20 kHz)

// Each tick: the voltage a current loop asks for to six compare levels, S1 of each phase and then S2 of each.
// The timers drive S3 and S4 with the complements.
array<uint16_t, 6> pwm_tick(const AlphaBeta<float>& v_ref, const ColVec<3, float>& i_abc, float v_dc, float v_mid) {
    const ColVec<3, float> v = inverse_clarke_transform(v_ref);
    const float            v0 = power::modulation_zero_sequence(v, v_ref, v_dc, power::PWMScheme::SVPWM); // reaches V_dc/√3

    const auto pwm = kInverter.modulate({v[0] + v0, v[1] + v0, v[2] + v0}, {.i = i_abc, .v_dc = v_dc, .v_mid = v_mid});
    return power::pwm_center_aligned_ccrs(pwm.duties, kPeak);
}
// [end]

/// A phase's average voltage from the midpoint: S1 ties it to the positive rail, and S2's complement to the negative one.
double leg_voltage(const array<uint16_t, 6>& ccr, size_t phase) {
    return 400.0 * (static_cast<double>(ccr[phase]) + ccr[3 + phase] - kPeak) / kPeak;
}

} // namespace

TEST_CASE("Topic example: Bridges and three-level legs") {
    // 300 V on phase a: 300 − (−150) V from a to b, to the timer's resolution, whatever the midpoint does
    for (const float v_mid : {400.0f, 380.0f, 420.0f}) {
        const auto ccr = pwm_tick({.alpha = 300.0f, .beta = 0.0f}, {}, 800.0f, v_mid);
        CHECK(leg_voltage(ccr, 0) - leg_voltage(ccr, 1) == doctest::Approx(450.0).epsilon(1e-3));
    }
    // A low midpoint is charged: each leg that draws from it spends less time there
    const ColVec<3, float> i{20.0f, -10.0f, -10.0f};
    const auto             drawn = [&](float v_mid) {
        const auto ccr = pwm_tick({.alpha = 300.0f, .beta = 0.0f}, i, 800.0f, v_mid);
        double     sum = 0.0;
        for (size_t k = 0; k < 3; ++k) {
            sum += static_cast<double>(i[k]) * (ccr[3 + k] - ccr[k]) / kPeak;
        }
        return sum;
    };
    CHECK(drawn(380.0f) < drawn(400.0f) - 1.0);
    CHECK(drawn(420.0f) > drawn(400.0f) + 1.0);
    // V_dc/√3 fits
    const auto edge = pwm_tick({.alpha = 0.0f, .beta = 461.0f}, {}, 800.0f, 400.0f);
    CHECK(leg_voltage(edge, 1) - leg_voltage(edge, 2) == doctest::Approx(461.0 * 1.7320508).epsilon(1e-3));
}
