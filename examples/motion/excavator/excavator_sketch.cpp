// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file excavator_sketch.cpp
 * @brief Mini excavator — flashable sketch (Design Is Deploy)
 *
 * Target: copy this file + excavator_controller.hpp; replace the sticks, the IMUs, the encoder, and the valves.
 * SIL: excavator_sil.cpp (same header, same tick), which a gamepad can drive with --live.
 */

#include "excavator_controller.hpp"

using namespace damp;
using namespace damp::examples_excavator;

#if defined(ARDUINO)
#include <Arduino.h>
#else
#include "../../arduino_host.hpp"
#endif

static constinit Excavator machine{};

static constexpr StickPattern kPattern = StickPattern::iso; // a switch in the cab

// Mock readings (replace with the sticks' and the bus's): the sticks at rest, and the arm standing still
static Sticks read_sticks() { return {}; }
static float  read_swing_encoder() { return 0.0F; } // [rad]
static Imus   read_imus() {
    static constexpr kinematics::SerialArm<4, float> kArm{design::serial_arm(kChain).as<float>()};
    static constexpr Joints<>                        kStanding{0.0F, 0.75F, -1.9F, -1.2F};
    return kinematics::synthetic_arm_imus(kArm, kStanding, kStanding, kStanding, kTs);
}

// The valve block's amplifier takes the speeds over the bus
static void command_speeds(const Speeds& /*speeds*/) {}

void setup() {}

void loop() {
    command_speeds(machine.step(read_sticks(), kPattern, read_imus(), read_swing_encoder()));
    delay(static_cast<int>(1000.0F * kTs));
}
