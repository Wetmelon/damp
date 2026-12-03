// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file reaction_wheel_sketch.cpp
 * @brief Reaction-wheel cascade PI — flashable sketch (Design Is Deploy)
 *
 * Host: examples toolchain. Target: copy + reaction_wheel_controller.hpp;
 * replace the roll and gyro reads and the wheel driver.
 *
 * Closed-loop SIL: reaction_wheel_sil.cpp (the same Cascade, and every other law of the gallery).
 */

#include "damp/control.hpp"
#include "reaction_wheel_controller.hpp"

using namespace damp;
using namespace damp::examples_reaction_wheel;

#if defined(ARDUINO)
#include <Arduino.h>
#else
static void pinMode(int, int) {}
static void delay(int) {}

static constexpr int OUTPUT = 1;
#define setup setup_
#define loop loop_
#endif

// The angle PI's rate command into the rate PI's torque, each the design's Law in float. While the
// rate loop's torque is clamped, the Cascade holds the angle PI's integral.
static constinit Cascade<Law<angle_pi, float>, Law<rate_pi, float>> cascade;

static constexpr float theta_ref = 0.0f; // [rad] upright

// Mock sensors (replace with the fused roll estimate and the gyro's roll rate)
static float read_theta() {
    return 0.0f;
}

static float read_omega() {
    return 0.0f;
}

static void write_wheel_torque(float /*u_nm*/) {
    // Map the torque to the wheel driver's current command on target
}

void setup() {
    pinMode(5, OUTPUT);
}

void loop() {
    write_wheel_torque(cascade.step(theta_ref, read_theta(), read_omega()));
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
