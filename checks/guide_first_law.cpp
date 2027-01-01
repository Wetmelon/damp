// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Keep in sync with the snippet under "A first law" in docs/getting_started.md.

#include "damp/control.hpp"
using namespace damp;

static float read_speed() { return 0.0f; } // your encoder [rad/s]
static void  write_volts(float /*u*/) {}   // your PWM [V]

// A motor's speed from its voltage, as a step test fits it: 20 rad/s per volt, 20 ms of dead time, and a 0.2 s time constant
constexpr double        kTs = 0.01; // [s] the time between two ticks
constexpr design::FOPDT motor{.K = 20.0, .L = 0.02, .tau = 0.2};

// A PI by the SIMC rule, its command clamped to the 12 V supply
static constexpr auto            kPi = design::pid(motor, kTs, design::SIMC{}, design::ActuatorLimits{.lower = {-12.0}, .upper = {12.0}});
static constinit Law<kPi, float> pi;

// Call it every kTs, from a timer interrupt, with the speed you want
void speed_tick(float speed_ref) { write_volts(pi.step(speed_ref, read_speed())); }

int main() {
    speed_tick(100.0f);
}
