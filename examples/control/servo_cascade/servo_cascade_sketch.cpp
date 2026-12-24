// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file servo_cascade_sketch.cpp
 * @brief Motor position cascade — flashable sketch
 *
 * Target: copy this file + servo_cascade_controller.hpp; call pwm_isr() from the 10 kHz PWM
 * interrupt and replace read_current / read_angle / write_voltage.
 * SIL: servo_cascade_sil.cpp (same law).
 */

#include "damp/control.hpp"
#include "servo_cascade_controller.hpp"

using namespace damp;
using namespace damp::examples_servo_cascade;

#if defined(ARDUINO)
#include <Arduino.h>
#else
#include "../../arduino_host.hpp"
#endif

// The two designs in float, their gains and limits constants of the type
static constinit Law<drive, float> law; // the position loop on one tick in 10, and the current loop on each

// Where the shaft should be [rad]
static constexpr float angle_target = 0.1f;

// Mock sensors: the phase current [A] and the encoder's angle [rad]
static float read_current() {
    return 0.0f;
}
static float read_angle() {
    return 0.0f;
}

static void write_voltage(float /*volts*/) {}

// The PWM interrupt, every kTsCurrent: the position loop on every kInnerTicks-th tick first, then the current loop
static void pwm_isr() {
    write_voltage(law.step(angle_target, read_angle(), read_current()));
}

void setup() {}

void loop() {
    pwm_isr(); // on the target, the timer interrupt calls it; loop() stays free
    delayMicroseconds(static_cast<int>(kTsCurrent * 1e6));
}
