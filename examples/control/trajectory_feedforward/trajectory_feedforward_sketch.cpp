// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file trajectory_feedforward_sketch.cpp
 * @brief Linear axis following a planned move — flashable sketch
 *
 * Target: copy this file + trajectory_feedforward_controller.hpp; replace read_state / write_force.
 * SIL: trajectory_feedforward_sil.cpp (same laws).
 */

#include <cstdint>

#include "damp/control.hpp"
#include "trajectory_feedforward_controller.hpp"

using namespace damp;
using namespace damp::examples_trajectory_feedforward;

#if defined(ARDUINO)
#include <Arduino.h>
#else
#include "../../arduino_host.hpp"
#endif

// The two designs in float: the feedforward's maps and the LQR's gain constants of the type
static constinit Law<feedforward, float> ff;
static constinit Law<lqr, float>         law;

static uint32_t tick = 0; // ticks since the move started: the plan's clock, never a sum of Ts

// Mock sensors: position [m] and speed [m/s]
static ColVec<2, float> read_state() {
    return ColVec{0.0f, 0.0f};
}

static void write_force(float /*newtons*/) {}

void setup() {}

void loop() {
    const auto t = static_cast<float>(tick) * static_cast<float>(Ts);
    const auto x_ref = planned(t);
    const auto x_ref_next = planned(t + static_cast<float>(Ts));
    write_force(law.step(x_ref, ff.control(x_ref, x_ref_next), read_state()));
    ++tick;
    delay(1);
}
