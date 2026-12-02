// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file adrc_sketch.cpp
 * @brief Position ADRC — flashable sketch (Design Is Deploy)
 *
 * Host: examples toolchain. Target: copy this file + adrc_controller.hpp;
 * replace mock sensors/actuators.
 *
 * Closed-loop SIL: adrc_sil.cpp (same ADRC object; PI-D is SIL-only compare).
 */

#include "adrc_controller.hpp"
#include "damp/control.hpp"

using namespace damp;
using namespace damp::examples_adrc;

#if defined(ARDUINO)
#include <Arduino.h>
#else
static void pinMode(int, int) {}
static void delay(int) {}

static constexpr int OUTPUT = 1;
#define setup setup_
#define loop loop_
#endif

// The design's ADRC in float: its gains and torque limit constants of the type, folded into the
// tick (::Tunable holds them as members, which set_gains and set_limits retune)
static constinit Law<position_adrc, float> law;

// The angle to hold [rad]
static constexpr float angle_target = 1.0f;

static float read_angle() {
    return 0.0f; // mock encoder
}

static void write_torque(float /*u_nm*/) {}

void setup() {
    pinMode(5, OUTPUT);
}

void loop() {
    write_torque(law.step(angle_target, read_angle()));
    delay(static_cast<int>(Ts * 1000.0));
}

#if !defined(ARDUINO)
int main() {
    setup();
    for (int i = 0; i < 10; ++i) {
        loop();
    }
    return 0;
}
#endif
