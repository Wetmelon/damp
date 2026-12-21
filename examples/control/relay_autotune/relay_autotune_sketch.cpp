// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file relay_autotune_sketch.cpp
 * @brief Relay autotune into a PID — flashable sketch (Design Is Deploy)
 *
 * Host: examples toolchain. Target: copy this file + relay_autotune_controller.hpp; replace the
 * temperature read and the heater write. SIL: relay_autotune_sil.cpp (same header, same test, same
 * PID design).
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

// The relay test in float, and the PID it tunes: no gains until the test gives them
static constinit RelayAutotuner tuner{kTest.as<float>()};
static constinit TunedPid       pid{};

static float setpoint = static_cast<float>(kSetpoint); // [°C]

// Mock sensor and actuator (replace with the temperature read and the heater write)
static float read_temperature() {
    return static_cast<float>(kSetpoint); // [°C]
}

static void write_heater(float /*percent*/) {}

void setup() {}

void loop() {
    const float y = read_temperature();
    if (!pid.valid()) {
        // The relay test, in place of the loop's controller
        const auto out = tuner.step(y);
        write_heater(out.u);
        if (out.status == RelayAutotuneStatus::Done && !pid.set_gains(tuned_pid(out))) {
            tuner.reset(); // a design refused: test again
        }
        if (out.status == RelayAutotuneStatus::Failed) {
            tuner.reset();
        }
    } else {
        write_heater(pid.step(setpoint, y));
    }
    delay(static_cast<int>(kTs * 1000.0));
}
