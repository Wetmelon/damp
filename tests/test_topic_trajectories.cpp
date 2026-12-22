// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The example on the site's page of the topic "Trajectories": tools/gen_site.py shows the lines between the
// markers, and the checks after them hold what its comments say.

#include "damp/control.hpp"
#include "damp/motion_pack.hpp"
#include "doctest.h"

using namespace damp;
using namespace damp::trajectory;

namespace {

// [example]
// #include "damp/motion_pack.hpp" beside control.hpp
constexpr double kTs = 1e-3; // [s]

// A linear stage: its limits in m and s
constexpr TrajectoryLimits kStage{.max_velocity = 0.5, .max_acceleration = 2.0, .max_deceleration = 2.0, .max_jerk = 40.0};

// From rest at 0 to rest at 0.2 m, in the least time those limits allow
constexpr auto kMove = design::scurve(0.0, 0.2, kStage);

// The position loop that follows it, and the stage's mass for the feedforward
constexpr double kMass = 3.0; // [kg]
constexpr auto   kPid = design::pid(design::Parallel{.Kp = 4000.0, .Ki = 20000.0, .Kd = 200.0}, kTs, design::DerivativeFilter{.Tf = 2e-3});

// On the target, in float: a move that failed to plan does not compile. In RAM, for go_to to replace it
constinit Trajectory       profile{kMove.as<float>()};
constinit Law<kPid, float> pid;

float force(float position) { // each tick
    const TrajectoryState<float> ref = profile.step(static_cast<float>(kTs));
    return pid.step(ref.position, position) + (static_cast<float>(kMass) * ref.acceleration);
}

// A new target on any tick, planned from the state the setpoint has, so its acceleration does not step.
// False, the old move playing on, if the axis cannot reach the target inside its limits
bool go_to(const TrajectoryBoundary<float>& target) {
    const auto now = profile.eval(profile.time());
    return profile.set_profile(design::scurve({now.position, now.velocity, now.acceleration}, target, kStage.as<float>()));
}

// A move that stays as planned, back to 0, is its Law: the plan in flash, and only its clock in RAM
constexpr auto              kPark = design::scurve(0.2, 0.0, kStage);
constinit Law<kPark, float> park; // each tick: ref = park.step(dt)

// A target that moves as you go, such as a joystick's speed: one tick at a time, under the same limits
constinit JerkLimitedAxis jog{kStage.as<float>(), static_cast<float>(kTs), {.wc = 20.0f}};

// A payload that swings at 2 Hz: the shaped command leaves it at rest
constexpr auto                kShaper = design::input_shaper({.frequency = 2.0, .damping_ratio = 0.05}, kTs, design::ZVD{});
constinit Law<kShaper, float> shaper;
// [end]

} // namespace

TEST_CASE("Topic example: trajectories") {
    static_assert(kMove.success && kPid.success && kShaper.success);

    // The loop holds a 3 kg stage on the move, which stays within the limits and stops on the target
    double x = 0.0;
    double v = 0.0;
    double worst = 0.0;
    float  fastest = 0.0f;
    while (!profile.done()) {
        const double f = force(static_cast<float>(x));
        v += kTs * f / kMass;
        x += kTs * v;
        const auto ref = profile.eval(profile.time());
        worst = damp::max(worst, damp::abs(x - static_cast<double>(ref.position)));
        fastest = damp::max(fastest, damp::abs(ref.velocity));
    }
    CHECK(worst < 2e-3);
    CHECK(fastest <= 0.5f * 1.0001f);
    CHECK(profile.eval(profile.time()).position == doctest::Approx(0.2).epsilon(1e-5));

    // A new target lands too, one that comes mid-move with no step, and one past the limits is refused with the old move kept
    REQUIRE(go_to({.position = 0.05f}));
    CHECK(profile.eval(profile.duration()).position == doctest::Approx(0.05).epsilon(1e-4));
    for (int n = 0; n < 40; ++n) {
        (void)profile.step(static_cast<float>(kTs));
    }
    const auto before = profile.eval(profile.time());
    CHECK(damp::abs(before.acceleration) > 1.0f);
    REQUIRE(go_to({.position = 0.3f, .velocity = 0.2f, .acceleration = 1.0f}));
    const auto after = profile.step(static_cast<float>(kTs));
    CHECK(damp::abs(after.acceleration - before.acceleration) <= 40.0f * static_cast<float>(kTs) * 1.001f);
    CHECK_FALSE(go_to({.position = 0.3f, .velocity = 0.6f}));
    CHECK(profile.eval(profile.duration()).velocity == 0.2f);
    CHECK(profile.eval(profile.duration()).acceleration == 1.0f);

    // The parking move ends at 0, and its Law is smaller than the plan it plays
    while (!park.done()) {
        CHECK(damp::abs(park.step(static_cast<float>(kTs)).velocity) <= 0.5f * 1.0001f);
    }
    CHECK(park.eval(park.duration()).position == 0.0f);
    static_assert(sizeof(park) < sizeof(kPark.as<float>()));

    // The axis reaches the speed asked for and no more than its limit
    for (int n = 0; n < 2000; ++n) {
        (void)jog.step(0.3f);
    }
    CHECK(jog.state().velocity == doctest::Approx(0.3));
    for (int n = 0; n < 2000; ++n) {
        (void)jog.step(5.0f);
    }
    CHECK(jog.state().velocity <= 0.5f * 1.0001f);

    // A step through the shaper leaves the 2 Hz mode with under 1% of the swing it has without
    const auto swing = [](auto&& command) {
        const double wn = 2.0 * damp::numbers::pi_v<double> * 2.0;
        const double h = kTs / 10.0;
        double       y = 0.0;
        double       dy = 0.0;
        double       peak = 0.0;
        for (int n = 0; n < 2000; ++n) {
            const double u = command();
            for (int k = 0; k < 10; ++k) {
                dy += h * ((wn * wn * (u - y)) - (2.0 * 0.05 * wn * dy));
                y += h * dy;
            }
            peak = (n >= 600) ? damp::max(peak, damp::abs(y - 1.0)) : 0.0;
        }
        return peak;
    };
    const double raw = swing([] { return 1.0; });
    const double shaped = swing([] { return static_cast<double>(shaper.step(1.0f)); });
    CHECK(shaped < 0.01 * raw);
}
