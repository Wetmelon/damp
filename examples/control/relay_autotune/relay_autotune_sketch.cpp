// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file relay_autotune_sketch.cpp
 * @brief Relay autotune into a PI — flashable sketch (Design Is Deploy)
 *
 * Host: examples toolchain. Target: copy this file + relay_autotune_controller.hpp; replace the
 * temperature read and the heater write. SIL: relay_autotune_sil.cpp (same header, same loop).
 */

#include "damp/control.hpp"
#include "relay_autotune_controller.hpp"

using namespace damp;
using namespace damp::examples_relay_autotune;

#if defined(ARDUINO)
#include <Arduino.h>
#else
#include "../../arduino_host.hpp"
#endif

// The datasheet's PI, and the relay test that retunes it
static constinit HeaterLoop heater;

static bool commission = true; // set by the commissioning tool, with the process at rest at the setpoint

// Mock sensor and actuator (replace with the temperature read and the heater write)
static float read_temperature() {
    return static_cast<float>(kSetpoint); // [°C]
}

static void write_heater(float /*percent*/) {}

void setup() {}

void loop() {
    if (commission) {
        commission = false;
        heater.start_test();
    }
    write_heater(heater.step(static_cast<float>(kSetpoint), read_temperature()));
    delay(static_cast<int>(kTs * 1000.0));
}
