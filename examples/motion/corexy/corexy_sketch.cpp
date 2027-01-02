// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file corexy_sketch.cpp
 * @brief CoreXY printer — flashable sketch (Design Is Deploy)
 *
 * Target: copy this file + corexy_controller.hpp; replace the encoders, the motors' torque loops, the height drive, and the extruder.
 * SIL: corexy_sil.cpp (same header, same laws).
 */

#include "corexy_controller.hpp"

using namespace damp;
using namespace damp::examples_corexy;

#if defined(ARDUINO)
#include <Arduino.h>
#else
#include "../../arduino_host.hpp"
#endif

// The lap and both laws are in flash, and their clock and estimates in RAM
static constinit Printer printer{};

static constexpr int kFaultPin = 13;

// Mock encoders and drives (replace with the bus frames), the travel and the force at the belt
static damp::array<float, 2> read_travel() { // [m], from home
    const auto start = printer.now().position;
    return {start(0) + start(1), start(0) - start(1)};
}
static void command_torque(size_t /*motor*/, float /*torque*/) {} // [N·m]
static void command_height(float /*height*/) {}                   // [m]
static void command_extruder(float /*speed*/) {}                  // [m/s], the nozzle's along the wall

void setup() {
    pinMode(kFaultPin, OUTPUT);
    analogWrite(kFaultPin, printer.begin(read_travel()) ? 0 : 255);
}

void loop() {
    const Nozzle to = printer.now();
    const auto   force = printer.step(to, read_travel());
    for (size_t k = 0; k < 2; ++k) {
        command_torque(k, force(k) * static_cast<float>(kPulley));
    }
    command_height(to.height);
    command_extruder(to.velocity.norm());
    printer.advance();
    delay(static_cast<int>(1000.0 * kTs));
}
