// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The example on the site's page of the topic "Embedded toolbox": tools/gen_site.py shows the lines
// between the markers, and the checks after them hold what its comments say.

#include <cmath>
#include <cstdint>

#include "damp/control.hpp"
#include "doctest.h"

using namespace damp;

namespace {

// [example]
// A heater's tick at 1 kHz: a setpoint knob on a 4-20 mA loop, a run switch, and a PI law on
// the measured temperature, whose command is a duty cycle
constexpr double kTs = 1e-3;                    // [s]
constexpr float  kDt = static_cast<float>(kTs); // the same period, for the blocks' ticks

// Read and validate: 4-20 mA on a 150 Ω shunt into a 12-bit ADC at 3.3 V reads 0 to 100 °C,
// and below 3.6 mA or above 21 mA is a broken wire (NAMUR NE43)
constexpr float        kCountsPerMilliamp = 150.0f * 4095.0f / 3300.0f;
constexpr float        kLo = 4.0f * kCountsPerMilliamp;
constexpr float        kHi = 20.0f * kCountsPerMilliamp;
io::AnalogInput<float> knob{
    two_point_cal(kLo, 0.0f, kHi, 100.0f),
    RangeMonitor<float>{{
        .valid = {.lower = kLo, .upper = kHi},
        .fault = {.lower = 3.6f * kCountsPerMilliamp, .upper = 21.0f * kCountsPerMilliamp},
    }}
};

// Decide: the switch counts once it has held for 50 ms, and a broken wire once it has for 0.1 s
Debounce<float>     run_switch{0.05f};
OnDelayTimer<float> wire_fault_for{0.1f};

// Shape: the setpoint moves at 2 °C/s at most, so a turn of the knob does not kick the law
SlewLimiter<float> setpoint_ramp{2.0f};

// The law: a PI on the temperature, its duty cycle within [0, 1]
constinit PIDController pid{
    design::pid(design::Parallel{.Kp = 0.08, .Ki = 0.02}, kTs, design::ActuatorLimits{.lower = {0.0}, .upper = {1.0}})
        .as<float>()
};

float heater_duty(uint16_t adc_counts, bool switch_pin, float temp_c) { // each tick
    const float knob_c = knob.step(static_cast<float>(adc_counts));
    const bool  switch_on = run_switch(switch_pin, kDt);
    const bool  wire_broken = wire_fault_for(knob.faulted(), kDt);
    const bool  run = switch_on && !wire_broken;
    const float setpoint = setpoint_ramp(run ? knob_c : temp_c, kDt); // off, it follows the plant
    if (!run) {
        pid.track(0.0f, setpoint, temp_c); // off, the law follows too: it starts without a bump
        return 0.0f;
    }
    return pid.step(setpoint, temp_c);
}
// [end]

uint16_t counts_at(float milliamps) {
    return static_cast<uint16_t>(std::lround(milliamps * kCountsPerMilliamp));
}

} // namespace

TEST_CASE("Topic example: embedded toolbox") {
    constexpr float kRoom = 20.0f;           // [°C], the plant held still: the checks are on the blocks
    const uint16_t  half = counts_at(12.0f); // 12 mA, half the span: 50 °C

    // The switch is on from the first tick, and counts after 50 ms
    for (int k = 0; k < 49; ++k) {
        CHECK(heater_duty(half, true, kRoom) == 0.0f);
    }
    CHECK(knob.value() == doctest::Approx(50.0f).epsilon(1e-3));
    CHECK(knob.valid());

    // Running: the setpoint starts at the plant's 20 °C and ramps at 2 °C/s toward 50 °C
    float duty = 0.0f;
    int   ticks_on = 0;
    for (int k = 0; k < 1100 && ticks_on < 1000; ++k) {
        duty = heater_duty(half, true, kRoom);
        if (run_switch.value()) {
            ++ticks_on;
        }
    }
    CHECK(ticks_on == 1000);
    CHECK(setpoint_ramp.value() == doctest::Approx(kRoom + 2.0f).epsilon(1e-3)); // after 1 s
    CHECK(duty > 0.0f);
    CHECK(duty <= 1.0f);

    // A broken wire, 0 mA: the law runs on for 0.1 s, then stops with the duty at 0
    for (int k = 0; k < 99; ++k) {
        CHECK(heater_duty(0, true, kRoom) > 0.0f);
        CHECK(knob.faulted());
    }
    CHECK(heater_duty(0, true, kRoom) == 0.0f);
    CHECK(heater_duty(0, true, kRoom) == 0.0f);

    // Stopped, the setpoint follows the plant down at the ramp's rate, 2 ms at 2 °C/s
    const float stopped_at = setpoint_ramp.value();
    CHECK(stopped_at < kRoom + 2.0f);
    CHECK(stopped_at > kRoom);

    // The wire mended, the law resumes at once, and the setpoint ramps on from where it was
    CHECK(heater_duty(half, true, kRoom) > 0.0f);
    CHECK(knob.valid());
    CHECK(setpoint_ramp.value() == doctest::Approx(stopped_at + 2.0f * kDt).epsilon(1e-5));
}
