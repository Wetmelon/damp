// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The example on the site's page of the topic "Robot kinematics": tools/gen_site.py shows the lines between the
// markers, and the checks after them hold what its comments say.

#include "damp/control.hpp"
#include "damp/motion_pack.hpp"
#include "doctest.h"

using namespace damp;
using namespace damp::kinematics;
using namespace damp::trajectory;

namespace {

// [example]
// #include "damp/motion_pack.hpp" beside control.hpp
// A SCARA from its link lengths [m]: a checked chain of four joints
constexpr auto kScara = design::scara_arm(ScaraGeometry{.link1 = 0.4, .link2 = 0.3, .base_height = 0.2, .z_stroke = 0.15});
static_assert(kScara.success);

const SerialArm<4, float> arm{kScara.as<float>()};

// The joints that put the tool at a point with a fixed yaw, from a seed that picks the elbow's side
const damp::array<float, 4> kSeed{0.3f, 1.2f, 0.07f, -1.5f};

auto joints_at(const Vec3<float>& p) {
    return arm.inverse({.orientation = Quaternion<float>::identity(), .translation = Translation3<float>(p)}, kSeed, TaskAxes::position_yaw());
}

// A straight line of the tool in the least time the joints allow: the inverse runs here, and never on the tick
constexpr design::JointLimits kJoints{.velocity = {2.0f, 2.0f, 0.3f, 4.0f}, .acceleration = {10.0f, 10.0f, 2.0f, 20.0f}};

auto plan_line(const Vec3<float>& from, const Vec3<float>& to) {
    const LinearPath<float> path{from, to};
    return Trajectory{design::topp<64>(path, joints_at, path.length(), kJoints)};
}

// The same arm without encoders: its joints from an IMU on each link, corrected by a length sensor and a marker
constexpr auto kPose = design::serial_arm_pose(
    kScara.chain, design::ArmPoseNoise{.angle_walk = 0.02, .length_walk = 0.05, .initial_length_std = 0.1, .length_std = 0.001, .position_std = 0.005}
);
constinit SerialArmPoseFilter pose{kPose.as<float>()};

void tick(const damp::array<ImuSample<float>, 5>& imus, float stroke, float dt) {
    pose.step(imus, dt);
    pose.update_joint(2, stroke);
}
// [end]

} // namespace

TEST_CASE("Topic example: robot kinematics") {
    // The inverse's joints put the tool back at the point, and a point past the 0.7 m reach is refused
    const Vec3<float> p{0.5f, -0.2f, 0.25f};
    const auto        q = joints_at(p);
    REQUIRE(q);
    CHECK(arm.forward(q.values).translation.distance(Translation3<float>(p)) < 1e-4f);
    CHECK_FALSE(joints_at({0.9f, 0.0f, 0.25f}));

    // The planned move ends with the tool on the line's end, every joint within its limits on the way
    const Vec3<float> to{0.3f, 0.35f, 0.3f};
    const auto        move = plan_line(p, to);
    REQUIRE(move.valid());
    float used = 0.0f; // of a joint's own velocity limit
    for (int k = 0; k <= 200; ++k) {
        const auto joints = move.eval(move.duration() * static_cast<float>(k) / 200.0f);
        for (size_t j = 0; j < 4; ++j) {
            used = damp::max(used, damp::abs(joints[j].velocity) / kJoints.velocity[j]);
        }
    }
    CHECK(used <= 1.001f);
    damp::array<float, 4> end{};
    const auto            last = move.eval(move.duration());
    for (size_t j = 0; j < 4; ++j) {
        end[j] = last[j].position;
    }
    CHECK(arm.forward(end).translation.distance(Translation3<float>(to)) < 1e-4f);

    // At rest, the length sensor brings the stroke in, and the marker the arm
    const damp::array<float, 4> q0{0.1f, 0.2f, 0.05f, 0.0f};
    const auto                  imus = synthetic_arm_imus(arm, q0, q0, q0, 0.01f);
    const Pose<float>           tool = arm.forward(q0);
    for (int n = 0; n < 500; ++n) {
        tick(imus, q0[2], 0.01f);
        pose.update_position(4, tool.translation);
    }
    CHECK(pose.last_status() == UpdateStatus::ok);
    CHECK(pose.state()[2] == doctest::Approx(q0[2]).epsilon(1e-2));
    CHECK(pose.tip().translation.distance(tool.translation) < 2e-3f);
}
