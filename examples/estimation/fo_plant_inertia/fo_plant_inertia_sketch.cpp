// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file fo_plant_inertia_sketch.cpp
 * @brief Online J and b — flashable sketch (Design Is Deploy)
 *
 * Host: examples toolchain. Target: copy this file + fo_plant_inertia_estimator.hpp; replace the
 * speed read and the torque write. SIL: fo_plant_inertia_sil.cpp (same estimator header, same
 * estimator and excitation).
 */

#include "damp/control.hpp"
#include "fo_plant_inertia_estimator.hpp"

using namespace damp;
using namespace damp::examples_fo_plant_inertia;

#if defined(ARDUINO)
#include <Arduino.h>
#else
static void delay(int) {}
#define setup setup_
#define loop loop_
#endif

// The design's estimator and excitation in float
static constinit FirstOrderPlantEstimator est{kEst.as<float>()};
static constinit PRBS                     excitation{kPrbs.as<float>()};

static MechanicalParams mechanics{}; // J and b, once the excitation has run

// Mock sensor and actuator (replace with the speed estimate and the torque command)
static float read_speed() {
    return 0.0f; // [rad/s]
}

static void write_torque(float /*newton_metres*/) {}

void setup() {}

void loop() {
    if (!excitation.done()) {
        // The torque for the next period, and the speed it answers, paired with the last one
        const float torque = excitation.step();
        (void)est.update(read_speed(), torque);
        write_torque(torque);
    } else {
        write_torque(0.0f);
        mechanics = map_mechanical(est);
    }
    delay(static_cast<int>(kTs * 1000.0));
}

#if !defined(ARDUINO)
int main() {
    setup();
    for (int i = 0; i < 100; ++i) {
        loop();
    }
    return 0;
}
#endif
