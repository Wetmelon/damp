// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file current_loop_sketch.cpp
 * @brief Current loop at 20 kHz — explicit MPC, flashable sketch (Design Is Deploy)
 *
 * Target: copy this file + current_loop_controller.hpp; replace the shunt read and the bridge's
 * PWM write, and run loop() from the PWM interrupt. Closed-loop SIL: current_loop_sil.cpp (same
 * law, same tick).
 */

#include "current_loop_controller.hpp"
#include "damp/control.hpp"

using namespace damp;
using namespace damp::examples_current_loop;

#if defined(ARDUINO)
#include <Arduino.h>
#else
#include "../../arduino_host.hpp"
#endif

static constexpr int kBridgePin = 9;

// The explicit MPC in float: its regions, scales, and limits constants of the type, in flash; its
// filter on the design's nonzeros
static constinit Law<kExplicit, float> law;
static constexpr float                 kCurrentA = 5.0f;

// Mock shunt (replace with the ADC read, sampled at the PWM's centre).
static float read_current_a() {
    return 0.0f;
}

void setup() {
    pinMode(kBridgePin, OUTPUT);
}

void loop() {
    const float volts = current_period(law, kCurrentA, read_current_a());
    analogWrite(kBridgePin, static_cast<int>((0.5f + (0.5f * volts / static_cast<float>(kVbus))) * 255.0f)); // duty = ½ + v / 2Vbus
    delayMicroseconds(static_cast<int>(kTs * 1e6));
}
