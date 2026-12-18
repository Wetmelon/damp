// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file joint_inertia_sketch.cpp
 * @brief A joint's inertia and load, online — flashable sketch (Design Is Deploy)
 *
 * Host: examples toolchain. Target: copy this file + joint_inertia_estimator.hpp; replace the
 * encoder, temperature, and current reads. SIL: joint_inertia_sil.cpp (same estimator header,
 * same filter, same tick).
 */

#include "damp/control.hpp"
#include "joint_inertia_estimator.hpp"

using namespace damp;
using namespace damp::examples_joint_inertia;

#if defined(ARDUINO)
#include <Arduino.h>
#else
#include "../../arduino_host.hpp"
#endif

// The filter in float: the joint's model, its sample time, its process noise, and the start
static constinit ExtendedKalmanFilter ekf{JointModel<float>{}, static_cast<float>(kTs), {.Q = kQc.as<float>()}, kX0.as<float>(), kP0.as<float>()};

// Mock sensors (replace with the drivers' reads)
static float read_encoder() {
    return 0.0f; // the multi-turn angle [rad]
}

static float read_winding_temperature() {
    return 25.0f; // [°C]
}

static float current_command() {
    return 0.0f; // the i_q the current loop holds over the next period [A]
}

static float joint_inertia = static_cast<float>(kJNameplate); // [kg·m²], for the tuning or the log
static float joint_load = 0.0f;                               // [N·m], the load and the friction

void setup() {}

void loop() {
    // The reading, then the bound on γ before the next prediction uses it
    ekf.update(Encoder<float>{}, ColVec{read_encoder()}, static_cast<float>(kAngleVariance));
    hold_gamma_bounds(ekf);
    joint_inertia = inertia(ekf);
    joint_load = load_torque(ekf);

    // To the next sample, with the current the drive applies now and K_t at the winding's temperature
    ekf.predict(ColVec{current_command(), kt_scale(read_winding_temperature())});
    delay(static_cast<int>(kTs * 1000.0));
}
