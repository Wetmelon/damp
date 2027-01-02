// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file grid_inverter_sketch.cpp
 * @brief Three-level grid inverter — flashable sketch
 *
 * Target: copy this file + grid_inverter_controller.hpp; call pwm_isr() from the timer's interrupt, 20 kHz, and replace
 * read_inverter / write_compares. Start the ADC where the counter turns, in the middle of S1's off time.
 * SIL: grid_inverter_sil.cpp (same laws, same tick).
 */

#include <cstdint>

#include "damp/control.hpp"
#include "damp/power/pwm_compare.hpp"
#include "grid_inverter_controller.hpp"

using namespace damp;
using namespace damp::examples_grid_inverter;

#if defined(ARDUINO)
#include <Arduino.h>
#else
#include "../../arduino_host.hpp"
#endif

// The designs in float, their gains constants of the types
static constinit GridInverter inverter;

static constexpr uint16_t kTimerPeak = 4250; // an up-down counter at 170 MHz: 170e6 / (2 · 20e3)

// The current to put into the grid [A], peak of a phase: 20 A of active current, and no reactive current
static constexpr DirectQuadrature<float> current_target{.d = 20.0f, .q = 0.0f};

// Mock sensors: the grid's phases, the legs' currents, the bus and its midpoint, and the case's thermistor
static GridInverter::Readings read_inverter() {
    return {.v_grid = {325.0f, -162.5f, -162.5f}, .i = {0.0f, 0.0f, 0.0f}, .v_dc = 800.0f, .v_mid = 400.0f, .t_case = 60.0f};
}

// S1 of each leg, then S2 of each. The timers make S3 and S4, their complements, and the dead time
static void write_compares(const array<uint16_t, 6>& /*compares*/) {}

static void pwm_isr() {
    write_compares(power::pwm_center_aligned_ccrs(inverter.step(current_target, read_inverter()).duties, kTimerPeak));
}

void setup() {}

void loop() {
    pwm_isr(); // on the target, the timer interrupt calls it; loop() stays free
    delayMicroseconds(static_cast<int>(kTs * 1e6));
}
