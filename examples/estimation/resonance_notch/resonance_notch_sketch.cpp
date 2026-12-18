// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file resonance_notch_sketch.cpp
 * @brief A notch from a measured resonance — flashable sketch (Design Is Deploy)
 *
 * Host: examples toolchain. Target: copy this file + resonance_notch_filter.hpp; replace the speed
 * read, the torque write, and the command. SIL: resonance_notch_sil.cpp (same header, same sweep,
 * same estimator, same notch).
 */

#include "damp/control.hpp"
#include "resonance_notch_filter.hpp"

using namespace damp;
using namespace damp::examples_resonance_notch;

#if defined(ARDUINO)
#include <Arduino.h>
#else
#include "../../arduino_host.hpp"
#endif

// The sweep and its estimator in float, and the notch, which has no design until the sweep is done
static constinit SteppedSine                excitation{kSweep.as<float>()};
static constinit FrequencyResponseEstimator response{kResponse.as<float>()};
static constinit Biquad<float>              notch{};

// Mock sensor, actuator, and command (replace with the speed estimate, the torque write, and the speed loop's command)
static float read_speed() {
    return 0.0f; // [rad/s]
}

static void write_torque(float /*newton_metres*/) {}

static float read_command() {
    return 0.0f; // [N·m]
}

void setup() {}

void loop() {
    const float speed = read_speed();
    if (!response.done()) {
        // The sweep, open loop: the torque applied this tick, and the speed read with it
        const float torque = excitation.step();
        (void)response.push(torque, speed);
        write_torque(torque);
    } else if (notch.valid() || notch.set_gains(notch_for(response.table()))) {
        write_torque(notch.step(read_command())); // every command through the notch
    } else {
        write_torque(0.0f); // no resonance in the table: sweep again
        response.reset();
        excitation.reset();
    }
    delayMicroseconds(static_cast<int>(kTs * 1e6)); // a timer interrupt at kTs on a target
}
