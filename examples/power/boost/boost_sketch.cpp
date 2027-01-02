// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file boost_sketch.cpp
 * @brief Boost converter — flashable sketch
 *
 * Target: copy this file + boost_controller.hpp; call pwm_isr() from the timer's interrupt, 200 kHz, and replace
 * read_converter / write_compare. Start the ADC where the counter turns, in the middle of the rectifier's interval:
 * the current there is the period's average.
 * SIL: boost_sil.cpp (same law, same tick).
 */

#include <cstdint>

#include "boost_controller.hpp"
#include "damp/control.hpp"
#include "damp/power/pwm_compare.hpp"

using namespace damp;
using namespace damp::examples_boost;

#if defined(ARDUINO)
#include <Arduino.h>
#else
#include "../../arduino_host.hpp"
#endif

// The two loops in float, their gains and limits constants of the type
static constinit Law<kLoops, float> loops;

static constexpr uint16_t kTimerPeak = 425; // an up-down counter at 170 MHz: 170e6 / (2 · 200e3)

// Mock sensors: the inductor's current [A], and the input's and the output's voltage [V]
static power::DCDCFeedback<float> read_converter() {
    return {.i = 10.0f, .v_in = 12.0f, .v_out = 24.0f};
}

static void write_compare(uint16_t /*level*/) {} // preloaded: the timer takes it at the start of the next period

static void pwm_isr() {
    const auto pwm = boost_tick(loops, static_cast<float>(kVout), read_converter());
    write_compare(power::pwm_center_aligned_ccr(pwm.duties[0], kTimerPeak));
}

void setup() {}

void loop() {
    pwm_isr(); // on the target, the timer interrupt calls it; loop() stays free
    delayMicroseconds(static_cast<int>(kTs * 1e6));
}
