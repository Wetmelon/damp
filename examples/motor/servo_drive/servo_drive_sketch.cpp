// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file servo_drive_sketch.cpp
 * @brief Servo drive — flashable sketch: the PWM's interrupt, and a host that sends targets
 *
 * Target: copy this file + servo_drive_controller.hpp; replace the sensors' reads, the timer's write, and the host's messages.
 * SIL: servo_drive_sil.cpp (the same drive, the same tick).
 */

#include <cstdint>

#include "damp/control.hpp"
#include "damp/power_pack.hpp"
#include "servo_drive_controller.hpp"

using namespace damp;
using namespace damp::examples_servo_drive;

#if defined(ARDUINO)
#include <Arduino.h>
#else
#include "../../arduino_host.hpp"
#endif

// The drive in float, the gains of its designs constants of the types
static constinit ServoDrive drive;

static constexpr uint16_t kTimerPeak = 4250; // an up-down counter at 170 MHz: 170e6 / (2 · 20e3)

// Mock sensors: the absolute encoder's 14 bits, the phases' currents, and the bus
static uint16_t read_encoder() {
    return 0;
}
static ServoDrive::Readings read_drive() {
    return {.encoder = TurnPhase<float>::from_count(static_cast<uint32_t>(read_encoder()) << 18U), .i = {0.0f, 0.0f, 0.0f}, .v_dc = 48.0f};
}

// The compare registers of the three legs. The timer makes the complements and the dead time
static void write_compares(const array<uint16_t, 3>& /*compares*/) {}

// A target from the host [turns], if one has come: 2.5 turns, and back
static bool next_target(float& turns) {
    static uint32_t ticks = 0;
    turns = ((ticks / 20000U) % 2U) == 0U ? 2.5f : 0.0f;
    return (ticks++ % 20000U) == 0U;
}

static void pwm_isr() {
    write_compares(power::pwm_center_aligned_ccrs(drive.step(read_drive()), kTimerPeak));
}

void setup() {
    drive.begin(read_drive().encoder);
}

void loop() {
    // On the target the timer's interrupt calls pwm_isr(). move_to() changes the plan that it reads, so it runs with that interrupt off
    float turns = 0.0f;
    if (next_target(turns)) {
        static_cast<void>(drive.move_to(MultiTurn<float>{turns}));
    }
    pwm_isr();
    delayMicroseconds(static_cast<int>(kTs * 1e6));
}
