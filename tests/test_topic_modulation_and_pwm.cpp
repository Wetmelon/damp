// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The example on the site's page of the topic "Modulation and PWM": tools/gen_site.py shows the lines
// between the markers, and the checks after them hold what its comments say.

#include <cmath>
#include <cstdint>

#include "damp/control.hpp"
#include "damp/power/modulation.hpp"
#include "damp/power/pwm_compare.hpp"
#include "doctest.h"

using namespace damp;

namespace {

// [example]
// A three-phase inverter at 20 kHz on a 48 V bus, whose gate driver holds both switches of a leg off for 500 ns
constexpr power::ThreePhaseVSI<float> kInverter{
    .scheme = power::PWMScheme::SVPWM,
    .max_modulation = 0.95f, // keep 5 % of the linear range in hand
    .dead_time = {.duration = 500e-9f, .pwm_frequency = 20e3f, .current_band = 0.5f},
};
static_assert(kInverter.valid());

constexpr uint16_t kPeak = 4250; // the timer's peak count: 170 MHz / (2·20 kHz)

// Each tick: the voltage a current loop asks for, in the stator's frame, to three compare levels
array<uint16_t, 3> pwm_tick(AlphaBeta<float> v_ref, const ColVec<3, float>& i_abc, float v_dc) {
    const float vmax = kInverter.vmax(v_dc); // the circle the command must stay in, which the current loop's anti-windup reads too
    if (v_ref.abs() > vmax) {
        v_ref = v_ref * (vmax / v_ref.abs());
    }
    const auto pwm = kInverter.modulate(v_ref, {.i_abc = i_abc, .v_dc = v_dc}); // dead time compensated
    return power::pwm_center_aligned_ccrs(pwm.duties, kPeak);
}
// [end]

} // namespace

TEST_CASE("Topic example: Modulation and PWM") {
    const auto line_voltage = [](const array<uint16_t, 3>& ccr, float v_dc) {
        return static_cast<double>(v_dc) * (ccr[0] - ccr[1]) / kPeak;
    };
    // 10 V on phase a at no current: v_ab = 10 − (−5) V, to the timer's resolution
    CHECK(line_voltage(pwm_tick({.alpha = 10.0f, .beta = 0.0f}, {}, 48.0f), 48.0f) == doctest::Approx(15.0).epsilon(1e-2));
    // With a's current out and b's in, each edge pair loses 1 % of the period: the duties move by 1 % apart each way
    const auto loaded = pwm_tick({.alpha = 10.0f, .beta = 0.0f}, {5.0f, -2.5f, -2.5f}, 48.0f);
    CHECK(line_voltage(loaded, 48.0f) == doctest::Approx(15.0 + (2.0 * 0.01 * 48.0)).epsilon(1e-2));
    // A command past the circle is scaled onto 95 % of V_dc/√3
    CHECK(line_voltage(pwm_tick({.alpha = 100.0f, .beta = 0.0f}, {}, 48.0f), 48.0f) == doctest::Approx(1.5 * 0.95 * 48.0 / std::sqrt(3.0)).epsilon(1e-2));
}
