// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file lpf_sketch.cpp
 * @brief Low-pass filter — flashable sketch
 *
 * Host: examples toolchain. Target: copy + lpf_filter.hpp; replace mock ADC.
 * SIL: lpf_sil.cpp (same designs, same float filter).
 */

#include "damp/control.hpp"
#include "lpf_filter.hpp"

using namespace damp;
using namespace damp::examples_lpf;

#if defined(ARDUINO)
#include <Arduino.h>
#else
#include "../../arduino_host.hpp"
#endif

// The first-order design in float (a LowPass has no Law: its taps are members)
static constinit LowPass lpf{coeffs1.as<float>()};

static float read_sample() {
    return 0.0f;
}

static void write_filtered(float /*y*/) {}

void setup() {}

void loop() {
    write_filtered(lpf.step(read_sample()));
    delay(static_cast<int>(Ts * 1000.0));
}
