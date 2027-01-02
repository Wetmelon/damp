// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The example on the site's page of the topic "Motor models": tools/gen_site.py shows the lines
// between the markers, and the checks after them hold what its comments say, on the motor's own equations.

#include <array>

#include "damp/control.hpp"
#include "damp/motor/dc_motor.hpp"
#include "damp/motor/mechanical_load.hpp"
#include "doctest.h"
#include "phase_motor.hpp"

using namespace damp;

namespace {

// [example]
// A brushed motor of 24 V and 100 W, from its datasheet
constexpr double              kTs = 1e-4; // [s]
constexpr motor::DCMotorModel kMotor{.R = 0.6, .L = 0.4e-3, .Kt = 0.05, .J = 3e-5, .B = 1e-5};

// The plant: the winding's current [A] and the shaft's speed [turns/s] from its voltage, and the speed as what to track
constexpr auto kPlant = design::linearize(kMotor, kMotor.rest_point(0.0));

// One law for both loops: state feedback on the current and the speed, with an integral on the speed
static constexpr auto kLqi = design::state_feedback(
    kPlant, kTs,
    design::BrysonWeights{.x_max = {5.0, 1.0}, .u_max = {3.0}},
    design::IntegralAction{.integral_max = 0.01},
    design::TrackedOutputs{1},
    design::ActuatorLimits{.lower = -24.0, .upper = 24.0}
);
static_assert(kLqi.success);
static constinit Law<kLqi, float> speed_law;

float speed_tick(float speed_ref, float i, float speed) {
    return speed_law.step(speed_ref, ColVec{i, speed}); // [V]
}

// The shaft alone, from the motor's torque to an encoder's angle: a filter on it estimates the speed and the load torque
constexpr motor::RigidLoad kShaft{.J = 3e-5, .B = 1e-5};
static constexpr auto      kFilter = design::kalman(
    kShaft.to_state_space(), kTs, design::KalmanNoise{.Q = diag(0.0, 1e-2), .R = 1e-9}, design::InputDisturbance{.walk = 0.1}
);
static_assert(kFilter.success);
static constinit Law<kFilter, float> shaft;

float load_torque(float torque, float position) { // [N·m] of the motor, and [turns]
    shaft.predict(ColVec{torque});
    shaft.update(ColVec{position});
    return -shaft.disturbance_estimate();
}
// [end]

} // namespace

TEST_CASE("Topic example: Motor models") {
    // To 40 turns/s, and a load of 0.1 N·m from 0.25 s on
    auto                  plant = kMotor;
    std::array<double, 3> x{}; // and the position
    float                 load = 0.0F;
    double                lowest = 1e9;
    for (int k = 0; k < 5000; ++k) {
        plant.load_torque = (k < 2500) ? 0.0 : 0.1;
        const auto v = static_cast<double>(speed_tick(40.0F, static_cast<float>(x[0]), static_cast<float>(x[1])));
        CHECK(damp::abs(v) <= 24.0);
        load = load_torque(static_cast<float>(kMotor.Kt * x[0]), static_cast<float>(x[2]));
        x = test::rk4([&](double /*t*/, const std::array<double, 3>& z) {
            const auto dx = plant(ColVec{z[0], z[1]}, ColVec{v});
            return std::array<double, 3>{dx[0], dx[1], z[1]};
        }, 0.0, x, kTs);
        if (k == 2499) {
            CHECK(x[1] == doctest::Approx(40.0).epsilon(1e-3));
        }
        lowest = (k > 2500) ? min(lowest, x[1]) : lowest;
    }
    CHECK(x[1] == doctest::Approx(40.0).epsilon(1e-3));
    CHECK(lowest > 36.0);
    CHECK(load == doctest::Approx(0.1).epsilon(0.05));
}
