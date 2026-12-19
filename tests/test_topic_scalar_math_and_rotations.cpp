// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The example on the site's page of the topic "Scalar math and rotations": tools/gen_site.py shows the
// lines between the markers, and the checks after them hold what its comments say.

#include <cmath>
#include <numbers>

#include "damp/control.hpp"
#include "doctest.h"

using namespace damp;

namespace {

// [example]
// At compile time, in double: the constants of a 10 kHz current loop
constexpr double   kTs = 1e-4;         // [s]
constexpr TurnStep kStep{120.0 * kTs}; // a rotor at 120 turns/s: the turns one tick adds
// A 500 Hz smoothing pole, its exponential evaluated by the compiler
constexpr float kAlpha = static_cast<float>(1.0 - damp::exp(-2.0 * numbers::pi_v<double> * 500.0 * kTs));

// On the target, in float, each tick
TurnPhase<float> rotor{};    // the rotor's angle in turns, exact however long it runs
float            i_q = 0.0f; // the torque current, smoothed [A]

void tick(const ColVec<3, float>& i_abc) {
    rotor += kStep;                                                               // one integer addition
    const TurnPhase<float> theta = rotor.electrical(4);                           // 4 pole pairs, still in turns
    const auto             i_dq = park_transform(clarke_transform(i_abc), theta); // abc → αβ → dq, its sine exact
    i_q += kAlpha * (i_dq.q - i_q);
}

// An angle for a call that takes radians
float rotor_radians() { return rotor.to_radians(); } // in [−π, π]

// An attitude: the body's x axis in the world frame after 30° of yaw
const auto q_yaw = Quaternion<float>::from_axis_angle(Vec3<float>{0.0f, 0.0f, 1.0f}, damp::deg2rad(30.0f));
const auto x_world = q_yaw->rotate(Vec3<float>{1.0f, 0.0f, 0.0f}); // [cos 30°, sin 30°, 0]
// [end]

} // namespace

TEST_CASE("Topic example: scalar math and rotations") {
    CHECK(kAlpha == doctest::Approx(1.0 - std::exp(-2.0 * std::numbers::pi * 500.0 * kTs)).epsilon(1e-6));

    tick(ColVec{0.0f, 0.0f, 0.0f});
    CHECK(rotor.turns() == doctest::Approx(120.0 * kTs).epsilon(1e-6));
    CHECK(rotor_radians() == doctest::Approx(2.0 * std::numbers::pi * 120.0 * kTs).epsilon(1e-6));
    CHECK(i_q == 0.0f);

    REQUIRE(q_yaw.has_value());
    CHECK(x_world[0] == doctest::Approx(std::cos(std::numbers::pi / 6.0)).epsilon(1e-6));
    CHECK(x_world[1] == doctest::Approx(0.5).epsilon(1e-6));
    CHECK(x_world[2] == doctest::Approx(0.0));
}
