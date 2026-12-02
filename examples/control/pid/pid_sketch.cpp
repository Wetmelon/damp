// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file pid_sketch.cpp
 * @brief Motor speed PI — flashable sketch (Design Is Deploy)
 *
 * Host: examples toolchain or `make target-smoke` (ETL profile under targets/).
 * Target: copy this file + pid_controller.hpp; replace the speed read and the voltage write.
 * Board smoke: targets/platformio.ini builds this sketch by default (see targets/README).
 *
 * Closed-loop SIL: pid_sil.cpp (same controller header, same law).
 */

#include "damp/control.hpp"
#include "pid_controller.hpp"

using namespace damp;
using namespace damp::examples_pid;

#if defined(ARDUINO)
#include <Arduino.h>
#else
static void pinMode(int, int) {}
static void delay(int) {}

static constexpr int OUTPUT = 1;
#define setup setup_
#define loop loop_
#endif

// The design's PI in float: its gains and voltage limit constants of the type, folded into the
// tick (::Tunable holds them as members, which set_gains and set_limits retune)
static constinit Law<speed_pi, float> law;

// The speed to hold [rad/s] (a command from a host, a knob, a trajectory)
static constexpr float speed_target = 50.0f;

// Mock encoder speed [rad/s] (replace with the encoder's speed estimate on hardware)
static float read_speed() {
    return 0.0f;
}

static void write_voltage(float /*volts*/) {
    // Map ±v_max to the H-bridge's PWM duty and direction on target
}

void setup() {
    pinMode(5, OUTPUT);
}

void loop() {
    write_voltage(law.step(speed_target, read_speed()));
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
