// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file heater_mpc_sketch.cpp
 * @brief Heater with dead time — MPC with a disturbance model, flashable sketch (Design Is Deploy)
 *
 * Target: copy this file + heater_mpc_controller.hpp; replace the thermistor read and the
 * heater PWM write. Closed-loop SIL: heater_mpc_sil.cpp (same law, same tick).
 */

#include "damp/control.hpp"
#include "heater_mpc_controller.hpp"

using namespace damp;
using namespace damp::examples_heater_mpc;

#if defined(ARDUINO)
#include <Arduino.h>
#else
#include "../../arduino_host.hpp"
#endif

static constexpr int kHeaterPin = 5;

// The design's MPC in float: its QP, filter, delay state, and target constants of the type, in
// flash; the limits in force and its memory in RAM
static constinit Law<kLaw, float> law;
static constexpr float            kSetpointC = 210.0f;

// Mock thermistor (replace with the ADC read and the thermistor curve).
static float read_temperature_c() {
    return 25.0f;
}

void setup() {
    pinMode(kHeaterPin, OUTPUT);
}

void loop() {
    const float power_w = heater_period(law, kSetpointC, read_temperature_c());
    analogWrite(kHeaterPin, static_cast<int>((power_w / static_cast<float>(kPmax)) * 255.0f)); // duty = P / Pmax
    delay(static_cast<int>(kTs * 1000.0));
}
