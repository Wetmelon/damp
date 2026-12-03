// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file encoder_velocity_sketch.cpp
 * @brief Encoder velocity — flashable sketch (Design Is Deploy)
 *
 * Host: examples toolchain. Target: copy this file + encoder_velocity_estimator.hpp; replace the
 * encoder read. SIL: encoder_velocity_sil.cpp (same estimator header, same tracker).
 */

#include <cstdint>

#include "damp/control.hpp"
#include "encoder_velocity_estimator.hpp"

using namespace damp;
using namespace damp::examples_encoder_velocity;

#if defined(ARDUINO)
#include <Arduino.h>
#else
static void delayMicroseconds(int) {}
#define setup setup_
#define loop loop_
#endif

// The design's tracker in float, on the 14-bit absolute encoder
static constinit EncoderTracker tracker{kTracker.as<float>()};

static constexpr float Ts = static_cast<float>(kTs);
static constexpr float rad_per_count = 2.0f * numbers::pi_v<float> / static_cast<float>(kCountsPerTurn);

// Mock encoder (replace with the driver's read): the shaft's angle in counts, unwrapped across
// turns (a PhaseUnwrapper on the 14-bit reading), so a multi-turn axis keeps every count
static int32_t read_encoder_counts() {
    return 0;
}

static float shaft_angle = 0.0f; // [rad], the loop's sub-count estimate, for the position loop
static float shaft_speed = 0.0f; // [rad/s], for the speed loop

void setup() {}

void loop() {
    tracker.predict(Ts);
    (void)tracker.update(SplitReal<float>{read_encoder_counts(), 0.0f}, Ts);
    shaft_angle = tracker.position().value() * rad_per_count;
    shaft_speed = tracker.omega() * rad_per_count;
    delayMicroseconds(static_cast<int>(kTs * 1.0e6));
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
