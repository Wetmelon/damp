// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file vehicle_teleop_sil.cpp
 * @brief Vehicle teleop — host SIL: the sketch's rover released, reversed and spun, and a mecanum base strafing
 *
 * The sticks jump from end to end, the roughest a driver can do. On every tick each axis's
 * acceleration and jerk are checked against its limits, braking and speeding up apart.
 * Host only. Flashable path: vehicle_teleop_sketch.cpp + vehicle_teleop_controller.hpp.
 */

#include "fmt/core.h"
#include "vehicle_teleop_controller.hpp"

using namespace damp;
using namespace damp::examples_vehicle_teleop;

namespace {

bool all_ok = true;

void check(bool ok, const char* claim) {
    if (!ok) {
        fmt::print("FAIL: {}\n", claim);
        all_ok = false;
    }
}

/** The greatest acceleration, deceleration and jerk an axis took, 1 at its limits. */
struct Use {
    float acceleration = 0.0F;
    float deceleration = 0.0F;
    float jerk = 0.0F;

    void add(float velocity_before, const trajectory::JerkLimitedAxis<float>& axis) {
        const auto  lim = axis.limits();
        const float a = axis.state().acceleration;
        if (velocity_before * a < 0.0F) {
            deceleration = damp::max(deceleration, damp::abs(a) / lim.max_deceleration);
        } else {
            acceleration = damp::max(acceleration, damp::abs(a) / lim.max_acceleration);
        }
        jerk = damp::max(jerk, damp::abs(axis.last_jerk()) / lim.max_jerk);
    }

    [[nodiscard]] bool within() const { return damp::max(damp::max(acceleration, deceleration), jerk) <= 1.0F + 1e-4F; }
};

/** Holds the sticks until the travel axis reaches what they ask for, and returns how long it took [s]. */
float hold(Rover& rover, Use& travel, Use& yaw, float travel_stick, float yaw_stick) {
    int ticks = 0;
    while (rover.travel.state().velocity != shape_stick(travel_stick) && ticks < 1000) {
        const float v = rover.travel.state().velocity;
        const float w = rover.yaw.state().velocity;
        (void)rover.step(travel_stick, yaw_stick);
        travel.add(v, rover.travel);
        yaw.add(w, rover.yaw);
        ++ticks;
    }
    return static_cast<float>(ticks) * kTs;
}

} // namespace

int main() {
    Rover       rover{};
    Use         travel{};
    Use         yaw{};
    const float start = hold(rover, travel, yaw, 1.0F, 0.0F);
    const float stop = hold(rover, travel, yaw, 0.0F, 0.0F);
    (void)hold(rover, travel, yaw, 1.0F, 0.3F);
    const float reverse = hold(rover, travel, yaw, -1.0F, -1.0F);
    fmt::print("Rover: full speed in {:.2f} s, a stop in {:.2f} s, full speed to full reverse in {:.2f} s\n", start, stop, reverse);
    fmt::print("  travel used {:.4f} of its acceleration, {:.4f} of its deceleration and {:.4f} of its jerk\n", travel.acceleration, travel.deceleration, travel.jerk);
    check(travel.within() && yaw.within(), "both axes stay within their limits on every tick");
    check(travel.acceleration > 0.999F && travel.deceleration > 0.999F, "the travel axis uses all of its acceleration and of its deceleration");
    check(start > 1.0F && start < 1.8F, "full speed takes a little over the 1 s of max_acceleration");
    check(stop > 0.4F && stop < 0.9F, "a stop takes a little over the 0.4 s of max_deceleration");
    check(reverse < start + stop, "a reversal takes less than a stop and a start");

    const auto spin = rover.step(-1.0F, -1.0F);
    check(damp::abs(spin.left) <= 1.0F && damp::abs(spin.right) <= 1.0F, "the tracks stay in [-1, 1] with both sticks at their ends");

    MecanumBase base{};
    auto        wheels = base.step(0.0F, 0.0F, 0.0F);
    for (int k = 0; k < 400; ++k) {
        wheels = base.step(0.02F, 0.7F, 0.0F); // the forward stick rests off its center, inside the dead zone
    }
    const float side = shape_stick(0.7F);
    fmt::print("Mecanum base: a strafe stick at 0.7 gives {:.3f} of full speed to the side\n", base.strafe.state().velocity);
    check(base.forward.state().velocity == 0.0F, "a stick inside its dead zone moves nothing");
    check(wheels.front_left == side && wheels.rear_right == side && wheels.front_right == -side && wheels.rear_left == -side, "a strafe turns the diagonal pairs against each other");
    return all_ok ? 0 : 1;
}
