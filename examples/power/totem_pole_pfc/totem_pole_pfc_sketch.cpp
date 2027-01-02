// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file totem_pole_pfc_sketch.cpp
 * @brief Totem-pole power-factor corrector — flashable sketch
 *
 * Target: copy this file + totem_pole_pfc_controller.hpp; call pwm_isr() from the timer's interrupt, 100 kHz, and replace
 * read_converter / write_gates / write_relay. Start the ADC where the counter is at the middle of the low side's pulse:
 * the current there is the period's average.
 * SIL: totem_pole_pfc_sil.cpp (same laws, same tick).
 */

#include <cstdint>

#include "damp/control.hpp"
#include "damp/power/pwm_compare.hpp"
#include "totem_pole_pfc_controller.hpp"

using namespace damp;
using namespace damp::examples_totem_pole_pfc;

#if defined(ARDUINO)
#include <Arduino.h>
#else
#include "../../arduino_host.hpp"
#endif

// The designs in float, their gains constants of the types
static constinit Corrector corrector;

static constexpr uint16_t kTimerPeak = 850; // an up-down counter at 170 MHz: 170e6 / (2 · 100e3)

// Mock sensors: the inductor's current [A], and the line's and the bus's voltage [V]
static Corrector::Readings read_converter() {
    return {.i = 0.0f, .v_ac = 0.0f, .v_dc = 0.0f};
}

// The compares of the two high sides, and the timer's main output enable. The timer makes the low sides and the dead time
static void write_gates(const array<uint16_t, 2>& /*compares*/, bool /*enable*/) {}
static void write_relay(bool /*closed*/) {}

static void pwm_isr() {
    const auto drive = corrector.step(read_converter());
    write_gates(power::pwm_center_aligned_ccrs(drive.duties, kTimerPeak), drive.switching);
    write_relay(drive.relay);
}

void setup() {}

void loop() {
    pwm_isr(); // on the target, the timer interrupt calls it; loop() stays free
    delayMicroseconds(static_cast<int>(kTs * 1e6));
}
