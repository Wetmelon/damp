// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file coordinated_joints_sketch.cpp
 * @brief Five-bar dispenser — flashable sketch (Design Is Deploy)
 *
 * Target: copy this file + coordinated_joints_controller.hpp; replace the drives and the valve.
 * SIL: coordinated_joints_sil.cpp (same header, same tick).
 */

#include "coordinated_joints_controller.hpp"

using namespace damp;
using namespace damp::examples_coordinated_joints;

#if defined(ARDUINO)
#include <Arduino.h>
#else
#include "../../arduino_host.hpp"
#endif

static constinit Dispenser machine{};

static constexpr int kValvePin = 7;

// Mock drive (replace with the bus frame): a position loop with a velocity and an acceleration feedforward
static void command_motor(size_t /*motor*/, const TrajectoryState<float>& /*command*/) {}

void setup() { pinMode(kValvePin, OUTPUT); }

void loop() {
    const auto motors = machine.step();
    for (size_t j = 0; j < 2; ++j) {
        command_motor(j, motors[j]);
    }
    analogWrite(kValvePin, (machine.approach.done() && !machine.done()) ? 255 : 0); // glue on the line only
    delay(static_cast<int>(1000.0 * kTs));
}
