// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file pendulum_sketch.cpp
 * @brief Pendulum LQR — flashable sketch (Design Is Deploy): the law redesigned at start-up for the angle it holds
 *
 * Host: examples toolchain. Target: copy this file + pendulum_controller.hpp; replace the angle
 * to hold, the state read and the torque write.
 *
 * Closed-loop SIL: pendulum_sil.cpp (same controller header, same law, same redesign).
 */

#include "damp/control.hpp"
#include "pendulum_controller.hpp"

using namespace damp;
using namespace damp::examples_pendulum;

#if defined(ARDUINO)
#include <Arduino.h>
#else
static void pinMode(int, int) {}
static void delay(int) {}

static constexpr int OUTPUT = 1;
#define setup setup_
#define loop loop_
#endif

// The law the firmware ticks, on dense members, which a redesign of the same shape assigns: the
// upright design, made by the compiler, until setup() redesigns it for the angle to hold
static constinit Law<lqr, float>::Dense law{lqr.as<float>()};
static constinit OperatingPoint         held{}; // where law holds the pendulum: upright until setup()

// Mock configuration and I/O (replace on hardware)
static double read_angle_to_hold() {
    return 0.5; // [rad] from a host or EEPROM, known only at start-up
}

static ColVec<2, float> read_state() {
    return ColVec{0.0f, 0.0f}; // [rad, rad/s] the pivot's encoder and its rate
}

static void write_torque(float /*newton_metres*/) {
    // Map the torque to the motor's current on target
}

void setup() {
    pinMode(5, OUTPUT);

    // On the MCU, once: the model linearized at that angle and the LQR designed there. A failed
    // design leaves the law upright.
    const OperatingPoint at = held_at(read_angle_to_hold());
    const auto           redesign = lqr_at(at);
    if (redesign.success) {
        law = redesign.as<float>();
        held = at;
    }
}

void loop() {
    write_torque(torque_command(law, held, read_state()));
    delay(static_cast<int>(kTs * 1000.0));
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
