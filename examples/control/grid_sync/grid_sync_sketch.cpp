// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file grid_sync_sketch.cpp
 * @brief Grid-tied converter — flashable sketch (Design Is Deploy)
 *
 * Host: examples toolchain. Target: copy this file + grid_sync_controller.hpp; replace the voltage
 * and current reads and the PWM write, and run loop() from the PWM period's interrupt.
 *
 * Closed-loop SIL: grid_sync_sil.cpp (same header, same tick).
 */

#include "damp/control.hpp"
#include "grid_sync_controller.hpp"

using namespace damp;
using namespace damp::examples_grid_sync;

#if defined(ARDUINO)
#include <Arduino.h>
#else
#include "../../arduino_host.hpp"
#endif

// The designs' PLL and current PIs in float, on the designs' constants
static constinit GridCurrentLoop converter;

// The current to put into the grid [A]: 10 A in phase with the voltage, no reactive current (on a
// converter, the DC bus's voltage loop or a power command sets it)
static constexpr DirectQuadrature<float> current_target{.d = 10.0f, .q = 0.0f};

// Mock sensors (replace with the ADC's phase voltages and phase currents, sampled together)
static ColVec<3, float> read_phase_voltages() {
    return ColVec{0.0f, 0.0f, 0.0f}; // [V]
}

static ColVec<3, float> read_phase_currents() {
    return ColVec{0.0f, 0.0f, 0.0f}; // [A]
}

static void write_phase_voltages(const ColVec<3, float>& /*v_abc*/) {
    // The bridge's duties for the next period on target: 0.5 + v/V_dc for each phase, inside the bus
}

void setup() {}

void loop() {
    write_phase_voltages(converter.step(read_phase_voltages(), read_phase_currents(), current_target));
    delayMicroseconds(static_cast<int>(kTs * 1e6));
}
