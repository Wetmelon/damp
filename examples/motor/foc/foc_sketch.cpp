// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file foc_sketch.cpp
 * @brief PMSM FOC current loop — flashable sketch (Design Is Deploy)
 *
 * Host: examples toolchain. Target: copy this file + foc_controller.hpp; replace the current and
 * speed reads and the voltage write.
 *
 * Closed-loop SIL: foc_sil.cpp (same controller header, same regulator, same tick).
 */

#include "damp/control.hpp"
#include "damp/motor/foc.hpp"
#include "foc_controller.hpp"

using namespace damp;
using namespace damp::examples_foc;
using namespace damp::motor;

#if defined(ARDUINO)
#include <Arduino.h>
#else
#include "../../arduino_host.hpp"
#endif

// The design's current regulator in float: the decoupling feedforward and each axis's PI
static constinit FOController<float> foc = current_regulator(kLoopD, kLoopQ);

// The currents to hold [A]: no d current on a surface PMSM, the torque's q current (on a drive,
// the speed loop's command)
static constexpr DirectQuadrature<float> current_target{0.0f, 8.0f};

// Mock sensors (replace with the phase currents through Clarke and Park at the rotor's electrical
// angle, and the encoder's speed times the pole pairs)
static DirectQuadrature<float> read_currents() {
    return DirectQuadrature<float>{0.0f, 0.0f}; // [A]
}

static float read_electrical_speed() {
    return 0.0f; // [rad/s]
}

static void write_voltage(const DirectQuadrature<float>& /*Vdq*/) {
    // Inverse Park at the rotor's electrical angle into the SVPWM's duties on target
}

void setup() {}

void loop() {
    write_voltage(foc.current_controller(current_target, read_currents(), read_electrical_speed(), static_cast<float>(Ts), static_cast<float>(Vmax)).Vdq);
    delayMicroseconds(static_cast<int>(Ts * 1e6));
}
