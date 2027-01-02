// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The example on the site's page of the topic "Overactuated systems": tools/gen_site.py shows the lines between the
// markers, and the checks after them hold what its comments and the page say.

#include "damp/control.hpp"
#include "damp/motion_pack.hpp"
#include "doctest.h"

using namespace damp;
using namespace damp::kinematics;
using namespace damp::trajectory;

namespace {

// [example]
// #include "damp/motion_pack.hpp" beside control.hpp, for the arm

// A stage on four linear motors: a column holds what 1 N from that motor does, along x, along y, and as a moment
constexpr Matrix kB{{1.0, 1.0, 0.0, 0.0}, {0.0, 0.0, 1.0, 1.0}, {-0.2, 0.2, -0.2, 0.2}};

constexpr auto kShare = design::control_allocation(kB, design::ActuatorLimits{.lower = {-20.0, -20.0, -20.0, -20.0}, .upper = {20.0, 20.0, 20.0, 20.0}});

static constinit Law<kShare, float>::Tunable share; // ::Tunable holds the limits as members, for a motor that fails

// Each tick, w from the law of the stage's three axes: the motors' forces. Then law.back_calculate(share.achieved())
ColVec<4, float> motors(const ColVec<3, float>& w) { return share.step(w); }

// A motor that is lost is one with no room: the three others take over
bool lose_motor(size_t i) {
    auto limits = share.actuator_limits();
    limits.lower[i] = 0.0f;
    limits.upper[i] = 0.0f;
    return share.set_limits(limits);
}

// A six-axis arm on a 4 m rail: seven joints, for a tool with six coordinates. The base frame's z axis is along the rail
constexpr auto    kSixAxis = design::arm_spherical_wrist(SphericalWristGeometry{.base_height = 0.5, .upper_arm = 0.6, .forearm = 0.55, .tool = 0.2});
constexpr DHJoint kRail{.alpha = -damp::numbers::pi_v<double> / 2, .lower = -2.0, .upper = 2.0, .type = JointType::prismatic};
const SerialArm   arm{design::serial_arm(mount(kRail, kSixAxis.chain))};

// Where the spare joint belongs: near this posture, with 0.3 m of the rail as bad as 1 rad of a joint
constexpr Posture kAtWork{.joints = {0.0, 0.0, 2.33, -0.03, 0.0, -0.72, 0.0}, .weights = {11.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0}};

constexpr design::JointLimits kJoints{.velocity = {1.5, 2.5, 2.5, 3.0, 5.0, 5.0, 6.0}, .acceleration = {2.0, 12.0, 12.0, 15.0, 40.0, 40.0, 60.0}};

// The tool along 2.4 m of the rail in the least time, pointing down
auto plan_line() {
    const ToolPath line{[](double u) { return Vec3<double>{0.8, 0.3, (2.4 * u) - 1.2}; }, Vec3<double>{0.0, 1.0, 0.0}};
    return Trajectory{design::topp<64>(line, arm.follow(kAtWork.joints, kAtWork), line.length(), kJoints)};
}
// [end]

} // namespace

TEST_CASE("Topic example: overactuated systems") {
    constexpr Matrix       B = kB.as<float>();
    const ColVec<3, float> w{12.0f, -6.0f, 1.0f};
    const auto             u = motors(w);
    const ColVec<3, float> got = B * u;
    for (size_t i = 0; i < 3; ++i) {
        CHECK(damp::abs(got(i) - w(i)) < 1e-5f);
    }
    // The least effort: no command along the one combination that moves nothing, [1, −1, −1, 1]
    CHECK(damp::abs(u(0) - u(1) - u(2) + u(3)) < 1e-5f);

    CHECK(lose_motor(2));
    const auto without = motors(w);
    CHECK(without(2) == 0.0f);
    const ColVec<3, float> still = B * without;
    for (size_t i = 0; i < 3; ++i) {
        CHECK(damp::abs(still(i) - w(i)) < 1e-3f);
    }
    CHECK(share.achieved() == w);

    // More than the motors have: every one stays inside its limits, and the law hears what they gave
    const auto most = motors({60.0f, 0.0f, 0.0f});
    for (size_t i = 0; i < 4; ++i) {
        CHECK(damp::abs(most(i)) <= 20.0f);
    }
    CHECK(share.achieved()(0) < 41.0f);
    CHECK(share.achieved()(0) > 30.0f);

    auto move = plan_line();
    REQUIRE(move.valid());
    const auto start = move.eval(0.0);
    const auto end = move.eval(move.duration());
    CHECK(start[0].position > -1.2); // the arm reaches the rest of the line
    CHECK(end[0].position < 1.2);
    CHECK(end[0].position == doctest::Approx(-start[0].position).epsilon(1e-3)); // the same way to either side
    damp::array<double, 7> q{};
    for (size_t j = 0; j < 7; ++j) {
        q[j] = end[j].position;
    }
    CHECK(arm.forward(q).translation.distance({0.8, 0.3, 1.2}) < 1e-9);
}
