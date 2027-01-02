// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file flight_simulator_sketch.cpp
 * @brief Flight simulator on a Stewart platform — flashable sketch (Design Is Deploy)
 *
 * Target: copy this file + flight_simulator_controller.hpp; replace the link to the flight model, the encoders, the legs' force loops,
 * and the brakes.
 * SIL: flight_simulator_sil.cpp (same header, same tick).
 */

#include "flight_simulator_controller.hpp"

using namespace damp;
using namespace damp::examples_flight_simulator;

#if defined(ARDUINO)
#include <Arduino.h>
#else
#include "../../arduino_host.hpp"
#endif

static constinit Simulator rig{}; // its law is designed in setup()

static bool ready{false};

static constexpr int kBrakePin = 8; // high lets the legs go

// Mock switch, link, and drives (replace with the door's and the belt's contacts, the flight model's packets, and the bus frames)
static bool   pilot_is_in() { return false; }
static Flight read_flight() { return {}; }
static void   command_force(size_t /*leg*/, float /*force*/) {} // [N]

static ColVec<6, float> read_encoders() { // [m], the parked cabin's
    static constexpr auto parked = kRig<float>.inverse(Pose<float>{.translation = {0.0F, 0.0F, static_cast<float>(kLinks.geometry.home_height + kSettled)}});
    return ColVec<6, float>{parked.values};
}

void setup() {
    pinMode(kBrakePin, OUTPUT);
    ready = rig.begin();
}

void loop() {
    if (!ready) {
        return; // on the brakes
    }
    if (pilot_is_in()) {
        rig.start();
    } else {
        rig.stop();
    }
    const auto force = rig.step(read_flight(), read_encoders());
    for (size_t i = 0; i < 6; ++i) {
        command_force(i, force(i));
    }
    analogWrite(kBrakePin, 255); // now that the legs hold the cabin
    delay(static_cast<int>(1000.0 * kTs));
}
