// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file gantry_crane_sketch.cpp
 * @brief Gantry crane under an MPC that takes only the load's target — flashable sketch (Design Is Deploy)
 *
 * Target: copy this file + gantry_crane_controller.hpp; replace the operator's target, the encoders, the
 * cable's angle sensor, and the drive.
 * SIL: gantry_crane_sil.cpp (same header, same Law).
 */

#include "damp/control.hpp"
#include "gantry_crane_controller.hpp"

using namespace damp;
using namespace damp::examples_gantry_crane;

#if defined(ARDUINO)
#include <Arduino.h>
#else
#include "../../arduino_host.hpp"
#endif

// The designs in float: their QPs in flash, and the one in force in RAM
static constinit Law<kTargetTable, float> law;

static constexpr int kSpeedPin = 9;

// Mock operator and sensors (replace with the panel's, the encoders', and the angle sensor's reads)
static float read_target() { return static_cast<float>(kDistance); } // [m]
static float read_trolley() { return 0.0F; }                         // [m]
static float read_cable() { return 7.0F; }                           // [m]
static float read_angle() { return 0.0F; }                           // [rad]

// The drive's speed input: ± full speed about half scale
static int duty(float speed) { return static_cast<int>(127.5F * (1.0F + (speed / static_cast<float>(kSpeedMax)))); }

void setup() { pinMode(kSpeedPin, OUTPUT); }

void loop() {
    const float cable = read_cable();
    static_cast<void>(law.set_schedule(cable)); // refused for a length that is not finite: the design in force stays
    const float speed = law.step(read_target(), crane_reading(read_trolley(), read_angle(), cable));
    analogWrite(kSpeedPin, duty(speed));
    delay(static_cast<int>(1000.0 * kTs));
}
