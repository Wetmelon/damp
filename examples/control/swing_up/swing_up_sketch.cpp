// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file swing_up_sketch.cpp
 * @brief A cart swings its pendulum up and balances it — flashable sketch
 *
 * Target: copy this file + swing_up_controller.hpp; replace the encoders' reads and the motor's write.
 * SIL: swing_up_sil.cpp (the same tick).
 */

#include "damp/control.hpp"
#include "swing_up_controller.hpp"

using namespace damp;
using namespace damp::examples_swing_up;

#if defined(ARDUINO)
#include <Arduino.h>
#else
#include "../../arduino_host.hpp"
#endif

// The filter and the law in float, the law's design a constant of the type: about 20 KB of RAM, most of it the law's plan
static constinit SwingUp machine;

// Mock sensors: the cart's encoder [m], and the pivot's [rad] from upright. It starts hanging, half a turn away
static ColVec<2, float> read_encoders() {
    return {0.0f, numbers::pi_v<float>};
}

static void write_force(float /*newtons*/) {}

void setup() {
    machine.begin(read_encoders());
}

void loop() {
    write_force(machine.step(0.0f, read_encoders()));
    delayMicroseconds(static_cast<int>(kTs * 1e6));
}
