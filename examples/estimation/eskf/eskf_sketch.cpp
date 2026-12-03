// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file eskf_sketch.cpp
 * @brief MARG attitude ESKF — flashable sketch (Design Is Deploy)
 *
 * Host: examples toolchain. Target: copy this file + eskf_estimator.hpp; replace the sensor
 * reads. Closed-loop SIL: eskf_sil.cpp (same estimator header, same filter).
 */

#include "damp/control.hpp"
#include "eskf_estimator.hpp"

using namespace damp;
using namespace damp::examples_eskf;

#if defined(ARDUINO)
#include <Arduino.h>
#else
static void delay(int) {}
#define setup setup_
#define loop loop_
#endif

// The design's filter in float, its size (accelerometer and magnetometer) deduced from the design
static constinit ESKFOrientationFilter filt{kDesign.as<float>()};

// Gravity and the local field in ENU, in the units the accelerometer and the magnetometer read
static constexpr Vec3<float> gravity = gravity_nav<float>(NavFrame::ENU);
static constexpr Vec3<float> field = kField.as<float>();

// Mock sensors at rest, level, at the identity (body x east, y north, z up); replace with the
// drivers' reads, in the body frame
static Vec3<float> read_accelerometer() {
    return Vec3{0.0f, 0.0f, 9.80665f}; // specific force [m/s²]: +g on body z at rest
}

static Vec3<float> read_gyroscope() {
    return Vec3{0.0f, 0.0f, 0.0f}; // [rad/s]
}

static Vec3<float> read_magnetometer() {
    return field; // [µT]
}

static EulerZYX<float> attitude{}; // yaw, pitch, roll of body → ENU [rad], for the guidance or the log

void setup() {}

void loop() {
    filt.step(read_accelerometer(), read_gyroscope(), read_magnetometer(), static_cast<float>(kTs), gravity, field);
    attitude = filt.orientation().to_euler<EulerOrder::ZYX>();
    delay(static_cast<int>(kTs * 1000.0));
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
