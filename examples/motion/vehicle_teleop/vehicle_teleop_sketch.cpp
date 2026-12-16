// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file vehicle_teleop_sketch.cpp
 * @brief Vehicle teleop — flashable sketch (Design Is Deploy)
 *
 * Target: copy this file + vehicle_teleop_controller.hpp; replace the radio and the motor drives.
 * SIL: vehicle_teleop_sil.cpp (same header, same axes).
 */

#include "vehicle_teleop_controller.hpp"

using namespace damp;
using namespace damp::examples_vehicle_teleop;

#if defined(ARDUINO)
#include <Arduino.h>
#else
#include "../../arduino_host.hpp"
#endif

static constinit Rover rover{};

static constexpr int kLeftPin = 9;
static constexpr int kRightPin = 10;

// Mock radio (replace with the receiver's read): each stick in [-1, 1], 0 where the link is lost
static float read_travel_stick() { return 0.0F; }
static float read_yaw_stick() { return 0.0F; }

// A track's speed in [-1, 1] as a duty about half scale
static int duty(float speed) { return static_cast<int>(127.5F * (1.0F + speed)); }

void setup() {
    pinMode(kLeftPin, OUTPUT);
    pinMode(kRightPin, OUTPUT);
}

void loop() {
    const auto tracks = rover.step(read_travel_stick(), read_yaw_stick());
    analogWrite(kLeftPin, duty(tracks.left));
    analogWrite(kRightPin, duty(tracks.right));
    delay(static_cast<int>(1000.0F * kTs));
}
