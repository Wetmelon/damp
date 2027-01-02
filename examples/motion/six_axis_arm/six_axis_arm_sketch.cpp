// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file six_axis_arm_sketch.cpp
 * @brief Six-axis welding arm — flashable sketch (Design Is Deploy)
 *
 * Target: copy this file + six_axis_arm_controller.hpp; replace the encoders, the motors' torque loops, the brakes, and the arc.
 * SIL: six_axis_arm_sil.cpp (same header, same tick).
 */

#include "six_axis_arm_controller.hpp"

using namespace damp;
using namespace damp::examples_six_axis_arm;

#if defined(ARDUINO)
#include <Arduino.h>
#else
#include "../../arduino_host.hpp"
#endif

static constinit Welder machine{}; // planned and designed in setup()

static Plan to{};         // what the joints should do now
static bool ready{false}; // the job is planned

static constexpr int kArcPin = 7;
static constexpr int kBrakePin = 8; // high lets the joints go

// Mock encoders and drives (replace with the bus frames)
static ColVec<6, float> read_encoders() { return damp::as<float>(ColVec<6>{kHome}); } // [rad]
static void             command_torque(size_t /*joint*/, float /*torque*/) {}         // [N·m], through the gear

void setup() {
    pinMode(kArcPin, OUTPUT);
    pinMode(kBrakePin, OUTPUT);
    ready = machine.begin();
    for (size_t j = 0; j < 6; ++j) {
        to[j].position = static_cast<float>(kHome[j]);
    }
}

void loop() {
    if (!ready) {
        return; // on the brakes
    }
    const auto torque = machine.step(to, read_encoders());
    for (size_t j = 0; j < 6; ++j) {
        command_torque(j, torque(j));
    }
    analogWrite(kBrakePin, 255); // now that the motors hold the arm
    analogWrite(kArcPin, (machine.stage() == Stage::weld) ? 255 : 0);
    to = machine.next();
    delay(static_cast<int>(1000.0 * kTs));
}
