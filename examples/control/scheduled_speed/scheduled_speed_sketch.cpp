// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file scheduled_speed_sketch.cpp
 * @brief Spindle speed PI scheduled on the measured speed — flashable sketch (Design Is Deploy)
 *
 * Host: examples toolchain. Target: copy this file + scheduled_speed_controller.hpp; replace the speed
 * read and the current write.
 *
 * Closed-loop SIL: scheduled_speed_sil.cpp (same controller header, same tick).
 */

#include "damp/control.hpp"
#include "scheduled_speed_controller.hpp"

using namespace damp;
using namespace damp::examples_scheduled_speed;

#if defined(ARDUINO)
#include <Arduino.h>
#else
#include "../../arduino_host.hpp"
#endif

// The table of four PIs in float: the grid and its gains constants of the type, in flash, and the gains
// in force at the measured speed in RAM
static constinit Law<speed_table, float> law;

// The speed to hold [rad/s] (a command from a host, a spindle override, a trajectory)
static constexpr float speed_target = 600.0f;

// Mock encoder speed [rad/s] (replace with the encoder's speed estimate on hardware)
static float read_speed() {
    return 0.0f;
}

static void write_current(float /*amps*/) {
    // Hand the current command to the drive's current loop on target
}

void setup() {}

void loop() {
    write_current(speed_tick(law, speed_target, read_speed()));
    delay(static_cast<int>(Ts * 1000.0));
}
