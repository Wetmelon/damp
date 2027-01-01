// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file scheduled_mpc_sketch.cpp
 * @brief Level of a conical tank by an MPC scheduled on the level — flashable sketch (Design Is Deploy)
 *
 * Host: examples toolchain. Target: copy this file + scheduled_mpc_controller.hpp; replace the level read
 * and the valve write.
 *
 * Closed-loop SIL: scheduled_mpc_sil.cpp (same controller header, same tick).
 */

#include "damp/control.hpp"
#include "scheduled_mpc_controller.hpp"

using namespace damp;
using namespace damp::examples_scheduled_mpc;

#if defined(ARDUINO)
#include <Arduino.h>
#else
#include "../../arduino_host.hpp"
#endif

// The four designs in float: their QPs constants of the type, in flash, and the one in force in RAM
static constinit Law<level_table, float> law;

// The level to hold [m]
static constexpr float level_target = 1.5f;

// Mock level read [m] (replace with the transmitter's)
static float read_level() {
    return 1.0f;
}

static void write_inflow(float /*q*/) {
    // Command the valve that passes this flow on target
}

void setup() {}

void loop() {
    write_inflow(level_tick(law, level_target, read_level()));
    delay(static_cast<int>(Ts * 1000.0));
}
