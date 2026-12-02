// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file heater_lqg_sketch.cpp
 * @brief Heater with dead time — offset-free LQG, the dead time in one sample, flashable sketch
 *
 * Target: copy this file + heater_lqg_controller.hpp; replace the thermistor read and
 * the heater PWM write. Closed-loop SIL: heater_lqg_sil.cpp (same law, same tick).
 */

#include "damp/control.hpp"
#include "heater_lqg_controller.hpp"

using namespace damp;
using namespace damp::examples_heater_lqg;

#if defined(ARDUINO)
#include <Arduino.h>
#else
static void pinMode(int, int) {}
static void analogWrite(int, int) {}
static void delay(int) {}

static constexpr int OUTPUT = 1;
#define setup setup_
#define loop loop_
#endif

static constexpr int kHeaterPin = 5;

// The design's offset-free LQG in float: its gains, filter, delay state and power limit constants
// of the type, folded into the tick (::Tunable holds them as members, which set_gains and
// set_limits retune)
static constinit Law<kLaw, float> law;
static constexpr float            kSetpointC = 210.0f;

static float read_temperature_c() {
    return 25.0f; // mock thermistor: replace with the ADC read and the thermistor curve
}

void setup() {
    pinMode(kHeaterPin, OUTPUT);
}

void loop() {
    const float power_w = heater_period(law, kSetpointC, read_temperature_c());
    analogWrite(kHeaterPin, static_cast<int>((power_w / static_cast<float>(kPmax)) * 255.0f)); // duty = P / Pmax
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
