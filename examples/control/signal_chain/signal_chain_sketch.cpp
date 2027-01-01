// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file signal_chain_sketch.cpp
 * @brief Pressure loop from ADC counts to a valve command — flashable sketch
 *
 * Host: examples toolchain. Target: copy + signal_chain_controller.hpp; replace the ADC read and
 * the valve write. SIL: signal_chain_sil.cpp (same tick).
 */

#include "damp/control.hpp"
#include "signal_chain_controller.hpp"

using namespace damp;
using namespace damp::examples_signal_chain;

#if defined(ARDUINO)
#include <Arduino.h>
#else
#include "../../arduino_host.hpp"
#endif

static constinit PressureLoop loop_tick;

static constexpr float pressure_target = 5.0f; // [bar]

// Mock 12-bit reading, 0.5 V: 0 bar (replace with the ADC on hardware)
static float read_counts() {
    return 410.0f;
}

static void write_valve(float /*percent*/) {
    // Map ±100 % to the valve driver's current on target
}

void setup() {}

void loop() {
    write_valve(loop_tick.step(pressure_target, read_counts()));
    delay(static_cast<int>(kTs * 1000.0));
}
