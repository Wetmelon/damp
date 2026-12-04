// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file examples/arduino_host.hpp
 * @brief Host-only stand-in for the Arduino core: a sketch's setup() and loop() built and run on the PC
 *
 * A sketch includes it where a board includes <Arduino.h>, so the same file builds unchanged in the
 * Arduino IDE:
 *
 * @code
 * #if defined(ARDUINO)
 * #include <Arduino.h>
 * #else
 * #include "../../arduino_host.hpp"
 * #endif
 * @endcode
 *
 * The Arduino calls the sketches make do nothing here, and main() runs setup() once and loop() 200
 * times, back to back. It defines main(), so a program includes it once, from its sketch.
 */

// The Arduino calls the sketches make: no pins and no waiting on the host
inline constexpr int OUTPUT = 1;
inline void          pinMode(int /*pin*/, int /*mode*/) {}
inline void          analogWrite(int /*pin*/, int /*duty*/) {}
inline void          delay(int /*ms*/) {}
inline void          delayMicroseconds(int /*us*/) {}

// The sketch's setup() and loop(), renamed on the host
#define setup setup_
#define loop loop_

void setup();
void loop();

int main() {
    setup();
    for (int i = 0; i < 200; ++i) {
        loop();
    }
    return 0;
}
