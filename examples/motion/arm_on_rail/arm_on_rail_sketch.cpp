// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file arm_on_rail_sketch.cpp
 * @brief Six-axis arm on a rail — flashable sketch (Design Is Deploy)
 *
 * Target: copy this file + arm_on_rail_controller.hpp; replace the drives' bus frames and the glue's valve.
 * SIL: arm_on_rail_sil.cpp (same header, same tick).
 */

#include "arm_on_rail_controller.hpp"

using namespace damp;
using namespace damp::examples_arm_on_rail;

#if defined(ARDUINO)
#include <Arduino.h>
#else
#include "../../arduino_host.hpp"
#endif

static constinit Gluer machine{}; // planned in setup()

static bool ready{false}; // the job is planned

static constexpr int kValvePin = 7;

// Mock drives (replace with the bus frames): each closes its own position loop
static void command_drive(size_t /*joint*/, float /*position*/, float /*speed*/) {} // [m] and [m/s] for the rail, [rad] and [rad/s] for the arm

void setup() {
    pinMode(kValvePin, OUTPUT);
    ready = machine.begin();
}

void loop() {
    if (!ready) {
        return; // no plan: the drives hold where they are
    }
    const bool gluing = machine.stage() == Stage::glue;
    const Plan to = machine.step();
    for (size_t j = 0; j < 7; ++j) {
        command_drive(j, to[j].position, to[j].velocity);
    }
    analogWrite(kValvePin, gluing ? 255 : 0);
    delay(static_cast<int>(1000.0 * kTs));
}
