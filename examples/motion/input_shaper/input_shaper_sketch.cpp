// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file input_shaper_sketch.cpp
 * @brief Overhead crane with an input shaper — flashable sketch (Design Is Deploy)
 *
 * Target: copy this file + input_shaper_controller.hpp; replace the operator's target and the drive.
 * SIL: input_shaper_sil.cpp (same header, same tick).
 */

#include "input_shaper_controller.hpp"

using namespace damp;
using namespace damp::examples_input_shaper;

#if defined(ARDUINO)
#include <Arduino.h>
#else
#include "../../arduino_host.hpp"
#endif

static constinit TrolleyCommand trolley{};

static constexpr int kSpeedPin = 9;

// Mock operator (replace with the panel's read): where the load should go [m]
static float read_target() { return 8.0F; }

// The drive's speed input: ± full speed about half scale
static int duty(float speed) { return static_cast<int>(127.5F * (1.0F + (speed / static_cast<float>(kTrolley.max_velocity)))); }

void setup() { pinMode(kSpeedPin, OUTPUT); }

void loop() {
    static float target = 0.0F;
    const float  wanted = read_target();
    if (wanted != target && trolley.go_to(wanted)) {
        target = wanted;
    }
    analogWrite(kSpeedPin, duty(trolley.step()));
    delay(static_cast<int>(1000.0 * kTs));
}
