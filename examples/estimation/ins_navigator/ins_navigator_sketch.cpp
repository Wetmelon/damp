// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file ins_navigator_sketch.cpp
 * @brief 15-state INS navigator — flashable sketch (Design Is Deploy)
 *
 * Host: examples toolchain. Target: copy this file + ins_navigator_estimator.hpp; replace the
 * IMU, GPS and heading reads. Closed-loop SIL: ins_navigator_sil.cpp (same estimator header,
 * same navigator).
 */

#include "damp/control.hpp"
#include "ins_navigator_estimator.hpp"

using namespace damp;
using namespace damp::examples_ins_navigator;

#if defined(ARDUINO)
#include <Arduino.h>
#else
static void delay(int) {}
#define setup setup_
#define loop loop_
#endif

// The design's navigator in float, in the ENU frame
static constinit InsNavigator nav{kIns.as<float>(), kFrame};

// A heading fix's variance [rad²]: update_heading's R
static constexpr float heading_variance = static_cast<float>(kHeadingStd * kHeadingStd);

// Mock sensors at rest, level, body x east (replace with the drivers' reads). The GPS and the
// heading report true when a fix arrived since the last tick, here every 50 ticks (2 Hz).
static unsigned ticks = 0;

static ImuSample<float> read_imu() {
    return ImuSample<float>{
        .gyro = Vec3{0.0f, 0.0f, 0.0f},      // [rad/s], body
        .accel = Vec3{0.0f, 0.0f, 9.80665f}, // specific force [m/s²], body: +g on z at rest
    };
}

static bool read_gps(Vec3<float>& fix) {
    fix = Vec3{0.0f, 0.0f, 0.0f}; // [m] in ENU about the start point (convert the fix's latitude, longitude and height)
    return (ticks % 50) == 0;
}

static bool read_heading(float& heading) {
    heading = numbers::pi_v<float> / 2.0f; // [rad] of body x, from north toward east: π/2 faces east
    return (ticks % 50) == 0;
}

static Vec3<float> position{}; // [m], for the guidance or the log

void setup() {}

void loop() {
    nav.predict(read_imu(), static_cast<float>(kTs));
    Vec3<float> fix{};
    if (read_gps(fix)) {
        (void)nav.update_position(fix);
    }
    float heading = 0.0f;
    if (read_heading(heading)) {
        (void)nav.update_heading(heading, heading_variance);
    }
    position = nav.state().p;
    ++ticks;
    delay(static_cast<int>(kTs * 1000.0));
}

#if !defined(ARDUINO)
int main() {
    setup();
    for (int i = 0; i < 200; ++i) {
        loop();
    }
    return 0;
}
#endif
