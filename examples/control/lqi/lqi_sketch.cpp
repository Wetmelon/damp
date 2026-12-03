// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file lqi_sketch.cpp
 * @brief Position LQI with a force limit — flashable sketch
 *
 * Target: copy this file + lqi_controller.hpp; replace read_state / write_force.
 * SIL: lqi_sil.cpp (same law).
 */

#include "damp/control.hpp"
#include "lqi_controller.hpp"

using namespace damp;
using namespace damp::examples_lqi;

#ifdef ARDUINO
#include <Arduino.h>
#else

// Stand-ins for Arduino functions
static void pinMode(int, int) {}
static void delay(int) {}

static constexpr int OUTPUT = 1;

#define setup setup_
#define loop loop_
#endif

// The design's LQI in float: its gains and force limit constants of the type, folded into the
// tick (::Tunable holds them as members, which set_gains and set_limits retune)
static constinit Law<lqi, float> law;

// Where the mass should be [m]
static constexpr float position_target = 1.0f;

// Mock sensors: position [m] and speed [m/s]
static ColVec<2, float> read_state() {
    return ColVec{0.0f, 0.0f};
}

static void write_force(float /*newtons*/) {}

void setup() {
    pinMode(5, OUTPUT);
}

void loop() {
    write_force(law.step(ColVec{position_target}, read_state())(0));
    delay(static_cast<int>(Ts * 1000.0));
}

#ifndef ARDUINO
int main() {
    setup();
    for (int i = 0; i < 10; ++i) {
        loop();
    }
    return 0;
}
#endif
