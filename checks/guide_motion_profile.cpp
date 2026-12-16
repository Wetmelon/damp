// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Keep in sync with the "Motion profiles" snippet in docs/guide.md.

#include "damp/control.hpp"
#include "damp/trajectory/scurve.hpp"
using namespace damp;
using namespace damp::trajectory;

// Fake functions representing an encoder and a drive
static float read_position() {
    return 0.0f;
}
static void write_force(float /*u*/) {}

constexpr double kTs = 1e-3; // [s] Controller sample time

// From rest at 0 to rest at 0.2 m
constexpr auto kMove = design::scurve(0.0, 0.2, TrajectoryLimits<double>{.max_velocity = 0.5, .max_acceleration = 2.0, .max_deceleration = 2.0, .max_jerk = 40.0});
constexpr auto kPid = design::pid(design::Parallel{.Kp = 400.0, .Ki = 2000.0, .Kd = 40.0}, kTs, design::DerivativeFilter{.Tf = 2e-3});

// A move or a design that failed does not compile
static constinit Trajectory       profile{kMove.as<float>()};
static constinit Law<kPid, float> pid;

int main() {
    // One tick: the setpoint moves along the profile, and holds its end once it is done()
    const TrajectoryState<float> ref = profile.step(static_cast<float>(kTs));
    write_force(pid.step(ref.position, read_position()));
}
