// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The example on the site's page of the topic "Laws and limits": tools/gen_site.py shows the lines between the
// markers, and the checks after them hold what its comments say.

#include "damp/control.hpp"
#include "doctest.h"

using namespace damp;

namespace {

// [example]
// A motor's speed loop at 1 kHz: the current command u [A] in, the speed y [rad/s] out. The PI's gains come
// from a bench test, and the current is clamped to ±10 A, an option of the design. Designed constexpr, the
// law is checked where it is declared: a design that fails does not compile.
constexpr float kTs = 1e-3f; // [s]
constexpr auto  kSpeed = design::pid(
    design::Parallel{.Kp = 0.05f, .Ki = 2.0f}, kTs, design::ActuatorLimits{.lower = {-10.0f}, .upper = {10.0f}}
);

// The gains and the limits are constants of the type, in flash: the law's RAM is its integral and its last
// command.
constinit Law<kSpeed, float> speed;

// The same law with the gains and the limits as members, for a tuning menu: set_gains takes a redesign of
// the same structure, and set_limits a box.
constinit Law<kSpeed, float>::Tunable tuned;

// A design made at start-up, from a gain read at boot, runs on the family's runtime on dense members.
Law<kSpeed, float>::Dense from_boot(float kp) {
    return design::pid(
        design::Parallel{.Kp = kp, .Ki = 40.0f * kp}, kTs, design::ActuatorLimits{.lower = {-10.0f}, .upper = {10.0f}}
    );
}

// The bench's step test fits the speed's response to a step of current: 20 rad/s per A, a time constant of
// 50 ms, and 1.5 ms of dead time. The loop's margins on it are checked where the law is built, the dead time
// exact: a retune that erodes them fails the build.
constexpr auto kMotor = design::FOPDT{.K = 20.0f, .L = 1.5e-3f, .tau = 0.05f};
constexpr auto kMargins = design::loop_margins(kMotor, kSpeed);
static_assert(kMargins.phase_margin > 45.0f && kMargins.gain_margin_db > 6.0f);

// Each tick returns a command inside the limits, and the integral holds against the clamp.
float tick(float speed_ref, float speed_meas) { return speed.step(speed_ref, speed_meas); }

// A limit is a Bounds, one interval per channel. limits() reads a law's limits on every law (a PID's are on its
// command, the command's rate, and its integral), and set_limits sets them on a law that holds them as
// members. A box whose ends cross or are not finite is refused: false, and nothing changed.
bool derate(float i_max) {
    auto lim = tuned.limits();
    lim.actuator = {.lower = -i_max, .upper = i_max};
    return tuned.set_limits(lim);
}

// Every single-loop law meets one contract, which code written once for any law can ask for.
static_assert(SisoLaw<Law<kSpeed, float>, float> && HoldsLimits<Law<kSpeed, float>::Tunable>);
// [end]

} // namespace

TEST_CASE("Topic example: laws and limits") {
    static_assert(kSpeed.success);

    // Far from the reference the command is the clamp, and stays there for a second
    float u = 0.0f;
    for (int n = 0; n < 1000; ++n) {
        u = tick(300.0f, 0.0f);
    }
    CHECK(u == 10.0f);
    // The integral held against the clamp: past the reference the command leaves it at once, where an
    // integral that wound up (2 A/s per rad/s over a second at 300 rad/s, 600 A) would hold it there
    CHECK(tick(300.0f, 400.0f) < 10.0f);

    // A derating inside the design's box is taken; one whose ends cross is refused, and the box stays
    CHECK(tuned.limits().actuator.upper[0] == 10.0f);
    CHECK(derate(5.0f));
    CHECK(tuned.limits().actuator.upper[0] == 5.0f);
    CHECK(tuned.step(300.0f, 0.0f) == 5.0f);
    CHECK_FALSE(derate(-1.0f));
    CHECK(tuned.limits().actuator.lower[0] == -5.0f);
    CHECK(tuned.limits().actuator.upper[0] == 5.0f);

    // The margins on the bench's model: a crossover near 28 rad/s with about 65° of phase, and the dead time
    // and the hold the only lag past it
    CHECK(kMargins.stable);
    CHECK(kMargins.gain_crossover == doctest::Approx(28.0f).epsilon(0.1));
    CHECK(kMargins.phase_margin == doctest::Approx(66.0f).epsilon(0.05));

    // The law of a design made at start-up runs the same tick
    auto booted = from_boot(0.1f);
    CHECK(booted.valid());
    CHECK(booted.step(10.0f, 0.0f) == doctest::Approx(1.0).epsilon(0.05)); // Kp·e, and one step of the integral
    CHECK(booted.step(300.0f, 0.0f) == 10.0f);
}
