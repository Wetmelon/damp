// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file workflow_end_to_end_sketch.cpp
 * @brief Linearize → LQGI → deploy — flashable sketch (Design Is Deploy)
 *
 * Host: examples toolchain. Target: copy this file + workflow_end_to_end_controller.hpp; replace
 * the angle read and the command write.
 *
 * Closed-loop SIL: workflow_end_to_end_sil.cpp (same controller header, same law).
 */

#include "damp/control.hpp"
#include "workflow_end_to_end_controller.hpp"

using namespace damp;
using namespace damp::examples_workflow_e2e;

#if defined(ARDUINO)
#include <Arduino.h>
#else
static void pinMode(int, int) {}
static void delay(int) {}

static constexpr int OUTPUT = 1;
#define setup setup_
#define loop loop_
#endif

// The design's LQGI in float: its gains, filter, integrator and limit constants of the type,
// folded into the tick (::Tunable holds them as members, which set_gains and set_limits retune)
static constinit Law<kLqgi, float> law;

// Where the angle should be [rad] (a command from a host, a trajectory)
static constexpr float reference = 0.5f;

// Mock I/O (replace on hardware)
static float read_angle() {
    return 0.0f;
}

static void write_command(float /*u*/) {
    // Map the command to the actuator on target
}

void setup() {
    pinMode(5, OUTPUT);
}

void loop() {
    write_command(law.step(ColVec{reference}, ColVec{read_angle()})(0));
    delay(static_cast<int>(kTs * 1000.0));
}

#if !defined(ARDUINO)
int main() {
    setup();
    for (int i = 0; i < 20; ++i) {
        loop();
    }
    return 0;
}
#endif
