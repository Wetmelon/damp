// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file proportional_valve_sketch.cpp
 * @brief Hydraulic cylinder on a proportional valve — flashable sketch
 *
 * Target: copy this file + proportional_valve_controller.hpp; replace read_position / write_current.
 * SIL: proportional_valve_sil.cpp (same law).
 */

#include "damp/control.hpp"
#include "proportional_valve_controller.hpp"

using namespace damp;
using namespace damp::examples_proportional_valve;

#if defined(ARDUINO)
#include <Arduino.h>
#else
#include "../../arduino_host.hpp"
#endif

// The LQGI and the valve's inverse in float: the gains, the filter, the table, and the coil's limit are
// constants of the type (::Tunable holds them as members, which set_gains and set_limits retune)
static constinit Law<kValve, float> law;

// Where the cylinder should be [mm]
static constexpr float position_target = 100.0f;

// Mock position transducer [mm]
static float read_position() {
    return 0.0f;
}

static void write_current(float /*amperes*/) {}

void setup() {}

void loop() {
    write_current(law.step(position_target, read_position()));
    delay(static_cast<int>(kTs * 1000.0));
}
