// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file adaptive_cart_sketch.cpp
 * @brief Cart that picks up a payload — flashable sketch
 *
 * Target: copy this file + adaptive_cart_controller.hpp; replace read_position / write_force.
 * SIL: adaptive_cart_sil.cpp (same AdaptiveCart).
 */

#include "adaptive_cart_controller.hpp"
#include "damp/control.hpp"

using namespace damp;
using namespace damp::examples_adaptive_cart;

#if defined(ARDUINO)
#include <Arduino.h>
#else
#include "../../arduino_host.hpp"
#endif

// The law and the estimator in float, both on members: another payload's design has other numbers
static constinit AdaptiveCart<float> axis;

// Where the cart should be [m]
static constexpr float position_target = 0.1f;

// Mock encoder [m]
static float read_position() {
    return 0.0f;
}

static void write_force(float /*newtons*/) {}

void setup() {}

void loop() {
    write_force(axis.step(position_target, read_position()));
    static_cast<void>(axis.adapt()); // after the force is out: the design takes many ticks' work
    delay(static_cast<int>(kTs * 1000.0));
}
