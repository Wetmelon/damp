// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file cart_pole_sketch.cpp
 * @brief Cart-pole LQG — flashable sketch (Design Is Deploy)
 *
 * Host: examples toolchain or `make target-smoke` (ETL profile under targets/).
 * Target: copy this file + cart_pole_controller.hpp; replace the encoder reads and the force write.
 * Board smoke: point targets/platformio.ini src_dir at this folder (see targets/README).
 *
 * Closed-loop SIL: cart_pole_sil.cpp (same controller header, same law).
 */

#include "cart_pole_controller.hpp"
#include "damp/control.hpp"

using namespace damp;
using namespace damp::examples_cart_pole;

#if defined(ARDUINO)
#include <Arduino.h>
#else
#include "../../arduino_host.hpp"
#endif

// The design's LQG in float: its gains, filter and force limit constants of the type, folded into
// the tick (::Tunable holds them as members, which set_gains and set_limits retune)
static constinit Law<lqg, float> law;

// The checksum of the law's values in float, one constant of the build: the value
// cart_pole_report.txt shows, so the board names at boot the design a review signed off
static constexpr uint32_t law_checksum = law_crc<float>(lqg);

// Where the cart should be [m] (a command from a host, a joystick, a trajectory)
static constexpr float cart_target = 0.0f;

// Mock encoders (replace with the counts on hardware, scaled by cart_lsb and pole_lsb)
static float read_cart_position() {
    return 0.0f;
}

static float read_pole_angle() {
    return 0.0f;
}

static void write_force(float /*newtons*/) {
    // Map the force to the motor's PWM on target
}

static void log_checksum(uint32_t /*crc*/) {
    // Print it on the board's console or log on target
}

void setup() {
    log_checksum(law_checksum);
}

void loop() {
    write_force(law.step(cart_target, ColVec{read_cart_position(), read_pole_angle()}));
    delay(static_cast<int>(Ts * 1000.0));
}
