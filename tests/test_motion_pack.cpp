// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The motion pack's parts together: a SCARA's numerical inverse under the two path planners, and
// the arm-pose filter on the move they plan.

#include "damp/control.hpp"
#include "damp/motion_pack.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "joint_limits.hpp"

using namespace damp;
using namespace damp::kinematics;
using namespace damp::trajectory;

namespace {

constexpr auto kScara = design::scara_arm(ScaraGeometry{.link1 = 0.4, .link2 = 0.3, .base_height = 0.2, .z_stroke = 0.15});

/// Joint values that put the SCARA's tool at a position, the tool turned to one fixed yaw.
template<typename T>
struct ScaraIk {
    SerialArm<4, T>   arm{kScara.as<T>()};
    damp::array<T, 4> seed{T(0.3), T(1.2), T(0.07), T(-1.0)}; ///< one elbow side
    Quaternion<T>     tool{Quaternion<T>::from_axis_angle(Vec3<T>{T(0), T(0), T(1)}, T(0.5)).value()};

    JointSolution<4, T> operator()(const Vec3<T>& p) const {
        return arm.inverse({.orientation = tool, .translation = Translation3<T>(p)}, seed, TaskAxes::position_yaw(), {.iterations = 100, .damping = T(0.01)});
    }
};

template<typename T>
constexpr auto scara_limits() {
    return damp::test::joint_limits<T>({T(2), T(2.5), T(0.3), T(4)}, {T(8), T(10), T(2), T(20)});
}

/// Plays a move and checks the tool against the line p0 + s·dir and the joints against their limits.
template<typename T, typename Move>
void check_move(const Move& move, const LinearPath<T>& path, T tol) {
    const ScaraIk<T> ik{};
    const auto       lim = scara_limits<T>();
    const Vec3<T>    start = path(T(0));
    const Vec3<T>    dir = (path(path.length()) - start) / path.length();
    T                off_line{};
    T                off_yaw{};
    T                velocity_use{};
    T                acceleration_use{};
    T                last_s{};
    bool             forward = true;
    for (int k = 0; k <= 400; ++k) {
        const auto        state = move.eval(move.duration() * static_cast<T>(k) / T(400));
        damp::array<T, 4> q{};
        for (size_t j = 0; j < 4; ++j) {
            q[j] = state[j].position;
            velocity_use = damp::max(velocity_use, damp::abs(state[j].velocity) / lim[j].max_velocity);
            acceleration_use = damp::max(acceleration_use, damp::abs(state[j].acceleration) / lim[j].max_acceleration);
        }
        const Pose<T> tool = ik.arm.forward(q);
        const Vec3<T> d = static_cast<const Vec3<T>&>(tool.translation) - start;
        const T       s = dot(d, dir);
        off_line = damp::max(off_line, Vec3<T>(d - (dir * s)).norm());
        off_yaw = damp::max(off_yaw, (ik.tool.conjugate() * tool.orientation).log().norm());
        forward = forward && s >= last_s - tol;
        last_s = s;
    }
    CHECK(off_line < tol);
    CHECK(off_yaw < T(4) * tol);
    CHECK(forward);
    CHECK(damp::abs(last_s - path.length()) < tol);
    CHECK(velocity_use <= T(1) + (T(1e4) * eps<T>()));
    CHECK(acceleration_use <= T(1) + (T(1e4) * eps<T>()));
    CHECK(damp::max(velocity_use, acceleration_use) > T(0.9)); // the joints are what limits it
}

} // namespace

TEST_SUITE("motion_pack") {

    TEST_CASE_TEMPLATE("a SCARA's tool runs a straight line through its numerical inverse", T, float, double) {
        const T                   tol = damp::is_same_v<T, float> ? T(2e-5) : T(5e-9); // in double, the joints' interpolation between 128 grid points
        const LinearPath<T>       path({T(0.5), T(-0.2), T(0.25)}, {T(0.3), T(0.35), T(0.3)});
        const TrajectoryLimits<T> tool{.max_velocity = T(3), .max_acceleration = T(20), .max_deceleration = T(20), .max_jerk = T(400)};

        const auto cartesian = Trajectory{design::cartesian_move<128>(path, ScaraIk<T>{}, path.length(), tool, scara_limits<T>())};
        REQUIRE(cartesian.valid());
        CHECK(cartesian.profile().scale > T(1));
        check_move(cartesian, path, tol);

        const auto topp = Trajectory{design::topp<128>(path, ScaraIk<T>{}, path.length(), scara_limits<T>())};
        REQUIRE(topp.valid());
        check_move(topp, path, tol);
        CHECK(topp.duration() < cartesian.duration());
    }

    TEST_CASE("a line that leaves the arm's reach is refused by both planners") {
        const LinearPath<double> path({0.5, -0.2, 0.25}, {0.9, 0.0, 0.25}); // the links reach 0.7 m
        const auto               lim = scara_limits<double>();
        CHECK_FALSE(Trajectory{design::cartesian_move<128>(path, ScaraIk<double>{}, path.length(), TrajectoryLimits<double>{1.0, 5.0, 5.0, 100.0}, lim)}.valid());
        CHECK_FALSE(Trajectory{design::topp<64>(path, ScaraIk<double>{}, path.length(), lim)}.valid());
    }

    TEST_CASE("the arm-pose filter follows a planned move from link IMUs, a length sensor and one late encoder") {
        const ScaraIk<double>    ik{};
        const LinearPath<double> path({0.5, -0.2, 0.25}, {0.3, 0.35, 0.3});
        const auto               move = Trajectory{design::topp<128>(path, ik, path.length(), scara_limits<double>())};
        REQUIRE(move.valid());

        constexpr double dt = 0.002;
        const auto       joints_at = [&move](double t) {
            const auto             state = move.eval(t);
            damp::array<double, 4> q{};
            for (size_t j = 0; j < 4; ++j) {
                q[j] = state[j].position;
            }
            return q;
        };
        auto q0 = joints_at(0.0);
        q0[0] += 0.05; // the filter starts wrong, and the base encoder reads only later
        SerialArmPoseFilter filt{design::serial_arm_pose(kScara.chain, design::ArmPoseNoise{.angle_walk = 0.02, .length_walk = 0.05, .initial_length_std = 0.2}), q0};

        const int steps = static_cast<int>(move.duration() / dt);
        for (int k = 1; k <= steps; ++k) {
            const double t = k * dt;
            const auto   q = joints_at(t);
            filt.step(synthetic_arm_imus(ik.arm, joints_at(damp::max(t - (2.0 * dt), 0.0)), joints_at(t - dt), q, dt), dt);
            filt.update_joint(2, q[2], 1e-8); // the stroke: no gyro sees it
            if (k == steps / 2) {
                filt.update_joint(0, q[0], 1e-8);
            }
            REQUIRE(filt.last_status() == UpdateStatus::ok);
        }
        const auto reached = filt.tip().translation;
        CHECK(reached.distance(Translation3<double>(path(path.length()))) < 2e-3);
    }
}
