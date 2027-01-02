// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <cmath>
#include <cstddef>
#include <random>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/estimation/eskf.hpp"
#include "damp/estimation/innovation_gate.hpp"
#include "damp/estimation/ins_mechanization.hpp"
#include "damp/estimation/sensor_fusion.hpp"
#include "damp/kinematics/pose.hpp"
#include "damp/kinematics/serial_arm.hpp"
#include "damp/kinematics/serial_arm_pose.hpp"
#include "damp/math/geometry.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using namespace damp::kinematics;
using design::ArmPoseNoise;
using design::DesignStatus;
using design::IMUMounts;
using design::LinkAttitude;
using design::LinkLevels;

namespace {

constexpr design::AttitudeNoise<double> kImu{.gyro_density = 0.003, .gyro_bias_walk = 1e-4, .accel_std = 0.3};

[[nodiscard]] constexpr DHChain<4, double> digger_chain() {
    DHChain<4, double> chain{};
    const double       h = damp::numbers::pi_v<double> / 2.0;
    chain.joints[0] = DHJoint<double>{.a = 0.0, .alpha = h, .d = 1.2, .lower = -3.2, .upper = 3.2};
    chain.joints[1] = DHJoint<double>{.a = 5.5, .alpha = 0.0, .d = 0.0, .lower = -0.4, .upper = 1.4};
    chain.joints[2] = DHJoint<double>{.a = 2.8, .alpha = 0.0, .d = 0.0, .lower = -2.8, .upper = -0.2};
    chain.joints[3] = DHJoint<double>{.a = 1.4, .alpha = 0.0, .d = 0.0, .lower = -2.5, .upper = 0.8};
    return chain;
}

[[nodiscard]] damp::array<double, 4> dig(double t) {
    return {
        0.35 * damp::sin(0.25 * t),
        0.55 + 0.35 * damp::sin(0.40 * t + 0.3),
        -1.35 + 0.45 * damp::sin(0.55 * t + 1.0),
        -0.55 + 0.40 * damp::sin(0.70 * t + 0.5),
    };
}

[[nodiscard]] double tip_err(
    const SerialArm<4, double>& arm, const damp::array<double, 4>& q_est, const damp::array<double, 4>& q_true
) {
    const auto a = arm.forward(q_est).translation;
    const auto b = arm.forward(q_true).translation;
    return (static_cast<const Vec3<double>&>(a) - static_cast<const Vec3<double>&>(b)).norm();
}

/// Whether two filters hold the same joints and covariance, bit for bit.
template<typename Filter>
[[nodiscard]] bool same_joints(const Filter& a, const Filter& b) {
    return a.state() == b.state() && a.covariance() == b.covariance();
}

/// Three strokes, along the world's z, −y, and x: the tool's position is linear in the joints.
[[nodiscard]] constexpr DHChain<3, double> gantry_chain() {
    const double       h = damp::numbers::pi_v<double> / 2.0;
    DHChain<3, double> chain{};
    chain.joints[0] = DHJoint<double>{.a = 0.0, .alpha = h, .d = 0.0, .lower = -9.0, .upper = 9.0, .type = JointType::prismatic};
    chain.joints[1] = DHJoint<double>{.a = 0.0, .alpha = h, .d = 0.0, .theta_offset = h, .lower = -9.0, .upper = 9.0, .type = JointType::prismatic};
    chain.joints[2] = DHJoint<double>{.a = 0.0, .alpha = 0.0, .d = 0.0, .lower = -9.0, .upper = 9.0, .type = JointType::prismatic};
    return chain;
}

} // namespace

TEST_SUITE("SerialArmPoseFilter") {

    TEST_CASE("synthetic_link_imu at rest matches specific_force_at_rest") {
        const auto         R = Quaternion<double>::identity();
        const Pose<double> rest{};
        const auto         imu = synthetic_link_imu(rest, rest, rest, 0.01, NavFrame::ENU);
        const auto         a0 = specific_force_at_rest(R, NavFrame::ENU);
        CHECK(imu.gyro.norm() == doctest::Approx(0.0).epsilon(1e-9));
        CHECK((imu.accel - a0).norm() < 1e-6);
    }

    TEST_CASE("raw gyro peel tracks dig with clean IMUs") {
        const auto                     chain = digger_chain();
        const SerialArm<4, double>     arm(design::serial_arm(chain));
        constexpr double               dt = 0.01;
        auto                           design = design::serial_arm_pose(chain, ArmPoseNoise{.angle_walk = 0.02, .initial_angle_std = 0.1, .angle_std = 0.00316});
        SerialArmPoseFilter<4, double> filt(design, dig(0.0));

        damp::array<double, 4> q_km2 = dig(0.0);
        damp::array<double, 4> q_km1 = dig(0.0);
        double                 max_e = 0.0;
        for (int k = 1; k <= 300; ++k) {
            const double t = static_cast<double>(k) * dt;
            const auto   q_true = dig(t);
            const auto   imus = synthetic_arm_imus(arm, q_km2, q_km1, q_true, dt, NavFrame::ENU);
            filt.step(imus, dt);
            max_e = damp::max(max_e, tip_err(arm, filt.state(), q_true));
            q_km2 = q_km1;
            q_km1 = q_true;
        }
        CHECK(max_e < 0.05);
    }

    TEST_CASE("full encoders pin tip after dig segment") {
        const auto                     chain = digger_chain();
        const SerialArm<4, double>     arm(design::serial_arm(chain));
        constexpr double               dt = 0.01;
        auto                           design = design::serial_arm_pose(chain, ArmPoseNoise{.angle_walk = 0.02, .initial_angle_std = 0.1, .angle_std = 1e-3});
        SerialArmPoseFilter<4, double> filt(design, dig(0.0));

        damp::array<double, 4> q_km2 = dig(0.0);
        damp::array<double, 4> q_km1 = dig(0.0);
        for (int k = 1; k <= 200; ++k) {
            const double t = static_cast<double>(k) * dt;
            const auto   q_true = dig(t);
            const auto   imus = synthetic_arm_imus(arm, q_km2, q_km1, q_true, dt, NavFrame::ENU);
            filt.step(imus, dt);
            for (size_t j = 0; j < 4; ++j) {
                filt.update_joint(j, q_true[j], 1e-9);
                CHECK(filt.last_status() == UpdateStatus::ok);
            }
            q_km2 = q_km1;
            q_km1 = q_true;
        }
        CHECK(tip_err(arm, filt.state(), q_km1) < 0.05);
    }

    TEST_CASE("filter peel beats free gyro integrate under outer bias") {
        const auto                 chain = digger_chain();
        const SerialArm<4, double> arm(design::serial_arm(chain));
        constexpr double           dt = 0.01;
        constexpr double           t_end = 8.0;
        const int                  n = static_cast<int>(t_end / dt);

        auto                           design = design::serial_arm_pose(chain, ArmPoseNoise{.angle_walk = 0.02, .initial_angle_std = 0.15, .angle_std = 0.00316});
        SerialArmPoseFilter<4, double> filt(design, dig(0.0));

        damp::array<Quaternion<double>, 5> free_q{};
        {
            const auto f0 = arm.frames(dig(0.0));
            for (size_t i = 0; i < 5; ++i) {
                free_q[i] = f0[i].orientation;
            }
        }

        damp::array<double, 4> q_km2 = dig(0.0);
        damp::array<double, 4> q_km1 = dig(0.0);
        const Vec3<double>     bg{0.0, 0.03, 0.0};

        double max_free = 0.0;
        double max_filt = 0.0;

        for (int k = 1; k <= n; ++k) {
            const double t = static_cast<double>(k) * dt;
            const auto   q_true = dig(t);

            auto imus = synthetic_arm_imus(arm, q_km2, q_km1, q_true, dt, NavFrame::ENU);
            for (size_t i = 2; i < 5; ++i) {
                imus[i].gyro = imus[i].gyro + bg;
            }

            for (size_t i = 0; i < 5; ++i) {
                free_q[i] = free_q[i].integrate_body_rates(imus[i].gyro, dt);
            }
            auto q_free = joint_angles_from_frame_orientations(chain, free_q);
            q_free[0] = q_true[0];

            filt.step(imus, dt);
            filt.update_joint(0, q_true[0]);
            CHECK(filt.last_status() == UpdateStatus::ok);

            max_free = damp::max(max_free, tip_err(arm, q_free, q_true));
            max_filt = damp::max(max_filt, tip_err(arm, filt.state(), q_true));

            q_km2 = q_km1;
            q_km1 = q_true;
        }

        CHECK(max_free > 0.05);
        CHECK(max_filt < 0.15);
        CHECK(max_filt < max_free);
    }

    TEST_CASE("attitude ESKF gated accel levels a static tilt") {
        Matrix<6, 6, double>             P0 = Matrix<6, 6, double>::identity() * 0.1;
        Matrix<6, 6, double>             Q = Matrix<6, 6, double>::identity() * 1e-6;
        Matrix<3, 3, double>             R = Matrix<3, 3, double>::identity() * 0.25;
        ESKFOrientationFilter<double, 3> att(design::ESKFResult<6, 3, double>{Q, R, P0, true});
        REQUIRE(att.set_accel_gate(0.25));

        const double tilt = 8.0 * damp::numbers::pi_v<double> / 180.0;
        REQUIRE(att.set_orientation(Quaternion<double>::from_axis_angle(Vec3<double>{0, 1, 0}, tilt).value()));

        const auto         R_true = Quaternion<double>::identity();
        const auto         a = specific_force_at_rest(R_true, NavFrame::ENU);
        const Vec3<double> gyro{};

        for (int k = 0; k < 400; ++k) {
            att.step(a, gyro, 0.01, gravity_nav<double>(NavFrame::ENU));
        }

        const auto err = (att.orientation().conjugate() * R_true).normalized().log().norm();
        CHECK(err < 0.05);
    }

    TEST_CASE("with_attitude seeds frames_world from base ESKF") {
        const auto                 chain = digger_chain();
        const SerialArm<4, double> arm(design::serial_arm(chain));
        auto                       design = design::serial_arm_pose(chain, ArmPoseNoise{}, LinkAttitude{.frame = 0, .noise = kImu});
        CHECK(design.attitude.frame == 0);

        const auto          q0 = dig(0.0);
        SerialArmPoseFilter filt(design, q0);

        const double roll = 0.12;
        const auto   R0 = Quaternion<double>::from_axis_angle(Vec3<double>{1, 0, 0}, roll).value();
        REQUIRE(filt.attitude().set_orientation(R0));

        const auto fw = filt.frames_world();
        const auto err0 = (fw[0].orientation.conjugate() * R0).normalized().log().norm();
        CHECK(err0 < 1e-12);

        // Tip translation rotates with R0 relative to chain FK
        const auto         tip_chain = arm.forward(q0).translation;
        const auto         tip_w = filt.tip().translation;
        const Vec3<double> tip_expect = R0.rotate(static_cast<const Vec3<double>&>(tip_chain));
        CHECK((static_cast<const Vec3<double>&>(tip_w) - tip_expect).norm() < 1e-9);
    }

    TEST_CASE("attitude on house frame (index 1) matches ESKF orientation") {
        const auto          chain = digger_chain();
        auto                design = design::serial_arm_pose(chain, ArmPoseNoise{}, LinkAttitude{.frame = 1, .noise = kImu});
        const auto          q0 = dig(0.5);
        SerialArmPoseFilter filt(design, q0);

        const auto R_house = Quaternion<double>::from_axis_angle(Vec3<double>{0, 0, 1}, 0.4).value()
                           * Quaternion<double>::from_axis_angle(Vec3<double>{0, 1, 0}, 0.05).value();
        REQUIRE(filt.attitude().set_orientation(R_house));

        const auto fw = filt.frames_world();
        const auto err = (fw[1].orientation.conjugate() * R_house).normalized().log().norm();
        CHECK(err < 1e-9);
    }

    TEST_CASE("tilted base SIL: attitude + peel tracks world tip") {
        const auto                 chain = digger_chain();
        const SerialArm<4, double> arm(design::serial_arm(chain));
        const auto                 R0 = Quaternion<double>::from_axis_angle(Vec3<double>{1, 0, 0}, 0.10).value()
                                      * Quaternion<double>::from_axis_angle(Vec3<double>{0, 1, 0}, 0.07).value();

        constexpr double    dt = 0.01;
        auto                design = design::serial_arm_pose(chain, ArmPoseNoise{.angle_walk = 0.02, .initial_angle_std = 0.1, .angle_std = 0.00316}, LinkAttitude{.frame = 0, .noise = kImu});
        SerialArmPoseFilter filt(design, dig(0.0));
        REQUIRE(filt.attitude().set_orientation(Quaternion<double>::identity()));

        damp::array<double, 4> q_km2 = dig(0.0);
        damp::array<double, 4> q_km1 = dig(0.0);
        double                 max_e = 0.0;
        for (int k = 1; k <= 400; ++k) {
            const double t = static_cast<double>(k) * dt;
            const auto   q_true = dig(t);
            const auto   imus = synthetic_arm_imus(
                arm, q_km2, q_km1, q_true, dt, NavFrame::ENU, {}, R0
            );
            filt.step(imus, dt);
            filt.update_joint(0, q_true[0]);
            CHECK(filt.last_status() == UpdateStatus::ok);
            const auto tip_t = arm_frames_world(arm, q_true, R0)[4].translation;
            const auto tip_e = filt.tip().translation;
            max_e = damp::max(
                max_e,
                (static_cast<const Vec3<double>&>(tip_e) - static_cast<const Vec3<double>&>(tip_t)).norm()
            );
            q_km2 = q_km1;
            q_km1 = q_true;
        }
        const auto att_err = (filt.attitude().orientation().conjugate() * R0).normalized().log().norm();
        CHECK(att_err < 0.08);
        CHECK(max_e < 0.25);
    }

    TEST_CASE("non-identity mount peel tracks dig tip") {
        const auto                   chain = digger_chain();
        const SerialArm<4, double>   arm(design::serial_arm(chain));
        damp::array<Pose<double>, 5> mounts{};
        // 90° about link z on boom (frame 2): body rates map correctly for peel.
        mounts[2].orientation = Quaternion<double>::from_axis_angle(Vec3<double>{0, 0, 1}, damp::numbers::pi_v<double> / 2.0)
                                    .value();
        mounts[2].translation = {0.15, 0.0, 0.0};

        constexpr double dt = 0.01;
        IMUMounts<5>     turned{};
        turned.orientation[2] = mounts[2].orientation;
        SerialArmPoseFilter filt(design::serial_arm_pose(chain, ArmPoseNoise{.angle_walk = 0.02, .initial_angle_std = 0.1}, turned), dig(0.0));

        damp::array<double, 4> q_km2 = dig(0.0);
        damp::array<double, 4> q_km1 = dig(0.0);
        double                 max_e = 0.0;
        for (int k = 1; k <= 300; ++k) {
            const double t = static_cast<double>(k) * dt;
            const auto   q_true = dig(t);
            const auto   imus = synthetic_arm_imus(arm, q_km2, q_km1, q_true, dt, NavFrame::ENU, mounts);
            filt.step(imus, dt);
            max_e = damp::max(max_e, tip_err(arm, filt.state(), q_true));
            q_km2 = q_km1;
            q_km1 = q_true;
        }
        CHECK(max_e < 0.08);
    }

    TEST_CASE("update_position / update_height pull tip toward absolute aid") {
        const auto                 chain = digger_chain();
        const SerialArm<4, double> arm(design::serial_arm(chain));
        auto                       design = design::serial_arm_pose(chain, ArmPoseNoise{.angle_walk = 0.05, .initial_angle_std = 0.5, .angle_std = 0.01, .position_std = 0.01});
        damp::array<double, 4>     q0 = dig(0.0);
        q0[1] += 0.25;
        q0[2] += 0.20;
        SerialArmPoseFilter<4, double> filt(design, q0);

        const auto   q_true = dig(0.0);
        const auto   p_true = static_cast<const Vec3<double>&>(arm.forward(q_true).translation);
        const double z0 = filt.tip().translation[2];
        CHECK(damp::abs(z0 - p_true[2]) > 0.05);

        for (int k = 0; k < 40; ++k) {
            filt.update_height(4, p_true[2], 1e-5);
            CHECK(filt.last_status() == UpdateStatus::ok);
        }
        const double z1 = filt.tip().translation[2];
        CHECK(damp::abs(z1 - p_true[2]) < damp::abs(z0 - p_true[2]));
        CHECK(damp::abs(z1 - p_true[2]) < 0.08);

        // Full R³ marker (mocap-style) with mild error + swing encoder.
        damp::array<double, 4> q_mild = dig(0.0);
        q_mild[1] += 0.08;
        q_mild[2] -= 0.06;
        SerialArmPoseFilter<4, double> filt2(design, q_mild);
        const double                   e0 = (static_cast<const Vec3<double>&>(filt2.tip().translation) - p_true).norm();
        for (int k = 0; k < 60; ++k) {
            filt2.update_joint(0, q_true[0], 1e-9);
            CHECK(filt2.last_status() == UpdateStatus::ok);
            filt2.update_position(4, p_true, PositionAxes::all(), 1e-3);
            CHECK(filt2.last_status() == UpdateStatus::ok);
        }
        const auto   p2 = static_cast<const Vec3<double>&>(filt2.tip().translation);
        const double e1 = (p2 - p_true).norm();
        CHECK(e1 < e0);
        CHECK(e1 < 0.35);
    }

    TEST_CASE("laser height SIL bounds free vertical drift") {
        const auto                     chain = digger_chain();
        const SerialArm<4, double>     arm(design::serial_arm(chain));
        constexpr double               dt = 0.01;
        auto                           design = design::serial_arm_pose(chain, ArmPoseNoise{.angle_walk = 0.03, .initial_angle_std = 0.15, .angle_std = 0.00316, .position_std = 0.01});
        SerialArmPoseFilter<4, double> filt(design, dig(0.0));

        damp::array<Quaternion<double>, 5> free_q{};
        {
            const auto f0 = arm.frames(dig(0.0));
            for (size_t i = 0; i < 5; ++i) {
                free_q[i] = f0[i].orientation;
            }
        }
        damp::array<double, 4> q_km2 = dig(0.0);
        damp::array<double, 4> q_km1 = dig(0.0);
        const Vec3<double>     bg{0.0, 0.04, 0.0};
        double                 max_free_z = 0.0;
        double                 max_filt_z = 0.0;

        for (int k = 1; k <= 600; ++k) {
            const double t = static_cast<double>(k) * dt;
            const auto   q_true = dig(t);
            auto         imus = synthetic_arm_imus(arm, q_km2, q_km1, q_true, dt);
            for (size_t i = 1; i < 5; ++i) {
                imus[i].gyro = imus[i].gyro + bg;
            }
            for (size_t i = 0; i < 5; ++i) {
                free_q[i] = free_q[i].integrate_body_rates(imus[i].gyro, dt);
            }
            auto q_free = joint_angles_from_frame_orientations(chain, free_q);
            q_free[0] = q_true[0];

            filt.step(imus, dt);
            filt.update_joint(0, q_true[0]);
            CHECK(filt.last_status() == UpdateStatus::ok);
            const double z_true = arm.forward(q_true).translation[2];
            // Sparse laser every 5 ticks on bucket tip
            if (k % 5 == 0) {
                filt.update_height(4, z_true, 1e-5);
                CHECK(filt.last_status() == UpdateStatus::ok);
            }

            max_free_z = damp::max(max_free_z, damp::abs(arm.forward(q_free).translation[2] - z_true));
            max_filt_z = damp::max(max_filt_z, damp::abs(filt.tip().translation[2] - z_true));
            q_km2 = q_km1;
            q_km1 = q_true;
        }
        CHECK(max_free_z > 0.08);
        CHECK(max_filt_z < 0.12);
        CHECK(max_filt_z < max_free_z);
    }

    TEST_CASE("SerialArmPoseFilter as float preserves joints and attitude") {
        const auto          chain = digger_chain();
        auto                design = design::serial_arm_pose(chain, ArmPoseNoise{}, LinkAttitude{.frame = 0, .noise = kImu});
        SerialArmPoseFilter filt_d(design, dig(0.3));
        const auto          R0 = Quaternion<double>::from_axis_angle(Vec3<double>{0, 1, 0}, 0.08).value();
        REQUIRE(filt_d.attitude().set_orientation(R0));

        const auto filt_f = filt_d.as<float>();
        CHECK(filt_f.attitude_frame() == 0);
        for (size_t i = 0; i < 4; ++i) {
            CHECK(filt_f.state()[i] == doctest::Approx(static_cast<float>(filt_d.state()[i])));
        }
        const auto err = (Quaternion<double>{filt_f.attitude().orientation()}.conjugate() * R0).normalized().log().norm();
        CHECK(err < 1e-5);
    }

    TEST_CASE("prismatic telescope: peel zeros stroke rate; length update tracks") {
        // Minimal telescopic-boom fragment (R + R + P), not a full product MEWP
        DHChain<3, double> chain{};
        const double       h = damp::numbers::pi_v<double> / 2.0;
        chain.joints[0] = DHJoint<double>{
            .a = 0.0,
            .alpha = h,
            .d = 1.0,
            .lower = -3.2,
            .upper = 3.2,
            .type = JointType::revolute
        };
        chain.joints[1] = DHJoint<double>{
            .a = 0.3,
            .alpha = -h,
            .d = 0.0,
            .lower = 0.0,
            .upper = 1.4,
            .type = JointType::revolute
        };
        chain.joints[2] = DHJoint<double>{
            .a = 0.0,
            .alpha = 0.0,
            .d = 0.0,
            .lower = 2.0,
            .upper = 8.0,
            .type = JointType::prismatic
        };
        const SerialArm<3, double>     arm(design::serial_arm(chain));
        damp::array<double, 3>         q0{0.1, 0.5, 4.0};
        auto                           design = design::serial_arm_pose(chain, ArmPoseNoise{.angle_walk = 0.02, .length_walk = 0.02, .initial_angle_std = 0.1, .initial_length_std = 0.1});
        SerialArmPoseFilter<3, double> filt(design, q0);

        // Synthetic dig-like motion on revolutes; telescope extends only via length sensor
        damp::array<double, 3> q_km2 = q0;
        damp::array<double, 3> q_km1 = q0;
        constexpr double       dt = 0.01;
        for (int k = 1; k <= 200; ++k) {
            const double           t = static_cast<double>(k) * dt;
            damp::array<double, 3> q_true{
                0.1 + 0.2 * damp::sin(0.4 * t),
                0.5 + 0.15 * damp::sin(0.5 * t),
                4.0 + 1.5 * damp::sin(0.3 * t),
            };
            q_true[2] = damp::clamp(q_true[2], 2.0, 8.0);
            const auto imus = synthetic_arm_imus(arm, q_km2, q_km1, q_true, dt);
            filt.step(imus, dt);
            filt.update_joint(0, q_true[0], 1e-8);
            CHECK(filt.last_status() == UpdateStatus::ok);
            filt.update_joint(1, q_true[1], 1e-8);
            CHECK(filt.last_status() == UpdateStatus::ok);
            if (k < 50) {
                // Without length update, telescope must not free-run from gyros
                CHECK(filt.state()[2] == doctest::Approx(4.0).epsilon(1e-12));
                CHECK(filt.joint_rates()[2] == doctest::Approx(0.0).epsilon(1e-12));
            } else {
                filt.update_joint(2, q_true[2], 1e-8);
                CHECK(filt.last_status() == UpdateStatus::ok);
            }
            q_km2 = q_km1;
            q_km1 = q_true;
        }
        CHECK(filt.state()[2] == doctest::Approx(q_km1[2]).epsilon(1e-5));
        const auto p_e = arm.forward(filt.state()).translation;
        const auto p_t = arm.forward(q_km1).translation;
        CHECK(
            (static_cast<const Vec3<double>&>(p_e) - static_cast<const Vec3<double>&>(p_t)).norm() < 0.08
        );
    }

    TEST_CASE("N=7 filter instantiates and peels revolutes") {
        // Free-N policy: multi-boom MEWP-scale chains are not capped at 6
        DHChain<7, double> chain{};
        const double       h = damp::numbers::pi_v<double> / 2.0;
        chain.joints[0] = {.a = 0.0, .alpha = h, .d = 1.0, .lower = -3.0, .upper = 3.0};
        for (size_t i = 1; i < 6; ++i) {
            chain.joints[i] = {.a = 0.5, .alpha = 0.0, .d = 0.0, .lower = -2.0, .upper = 2.0};
        }
        chain.joints[6] = {
            .a = 0.0,
            .alpha = 0.0,
            .d = 0.0,
            .lower = 0.5,
            .upper = 3.0,
            .type = JointType::prismatic
        };
        const SerialArm<7, double>     arm(design::serial_arm(chain));
        damp::array<double, 7>         q0{0.0, 0.2, 0.1, -0.1, 0.15, 0.0, 1.5};
        auto                           design = design::serial_arm_pose(chain, ArmPoseNoise{.angle_walk = 0.02, .length_walk = 0.02, .initial_angle_std = 0.1, .initial_length_std = 0.1});
        SerialArmPoseFilter<7, double> filt(design, q0);

        constexpr double       dt = 0.01;
        damp::array<double, 7> q_km2 = q0;
        damp::array<double, 7> q_km1 = q0;
        damp::array<double, 7> q1 = q0;
        q1[1] += 0.02;
        const auto imus = synthetic_arm_imus(arm, q_km2, q_km1, q1, dt);
        filt.step(imus, dt);
        CHECK(filt.joint_rates()[6] == doctest::Approx(0.0).epsilon(1e-12));
        CHECK(filt.state()[6] == doctest::Approx(1.5).epsilon(1e-12));
        filt.update_joint(6, 1.8, 1e-8);
        CHECK(filt.last_status() == UpdateStatus::ok);
        CHECK(filt.state()[6] == doctest::Approx(1.8).epsilon(1e-3));
    }

    TEST_CASE("update_position uses the Jacobian of frames_world with attitude above the base") {
        // With attitude on frame k, R_w0 = R_att·R_0kᵀ turns with the joints below k, so the world
        // tip does not move with the swing when k = 1. One x-axis fix must give the covariance of
        // the update with the finite-difference H of frames_world(), for a frame above k and below it.
        const auto   chain = digger_chain();
        const auto   q0 = dig(0.7);
        const auto   R_att = Quaternion<double>::from_euler(Euler<double, EulerOrder::ZYX>(0.2, 0.05, -0.03));
        const double h = 1e-6;
        const double R = 1e-3;
        for (const size_t k : {size_t{1}, size_t{2}}) {
            for (const size_t f : {size_t{1}, size_t{4}}) {
                CAPTURE(k);
                CAPTURE(f);
                const auto          design = design::serial_arm_pose(chain, ArmPoseNoise{.angle_walk = 0.05, .initial_angle_std = 0.2}, LinkAttitude{.frame = k, .noise = kImu});
                SerialArmPoseFilter filt(design, q0);
                REQUIRE(filt.attitude().set_orientation(R_att));

                ColVec<4, double> H{};
                for (size_t j = 0; j < 4; ++j) {
                    auto qp = q0;
                    auto qm = q0;
                    qp[j] += h;
                    qm[j] -= h;
                    auto fp = filt;
                    auto fm = filt;
                    REQUIRE(fp.set_state(qp));
                    REQUIRE(fm.set_state(qm));
                    H[j] = (fp.frames_world()[f].translation[0] - fm.frames_world()[f].translation[0]) / (2.0 * h);
                }
                const Matrix<4, 4, double> P = filt.covariance();
                const ColVec<4, double>    PH = P * H;
                double                     S = R;
                for (size_t j = 0; j < 4; ++j) {
                    S += H[j] * PH[j];
                }
                const Vec3<double> p = static_cast<const Vec3<double>&>(filt.frames_world()[f].translation);
                filt.update_position(f, p, PositionAxes{true, false, false}, R);
                CHECK(filt.last_status() == UpdateStatus::ok);
                for (size_t i = 0; i < 4; ++i) {
                    for (size_t j = 0; j < 4; ++j) {
                        CHECK(filt.covariance()(i, j) == doctest::Approx(P(i, j) - PH[i] * PH[j] / S).epsilon(1e-7));
                    }
                }
            }
        }
    }

    TEST_CASE("a full-turn revolute joint wraps across ±π; a limited joint takes the plain difference") {
        // Default DHJoint limits [−π, π]: a turntable crossing π with a wrapped absolute encoder.
        DHChain<1, double> turntable{};
        turntable.joints[0] = DHJoint<double>{.a = 1.0};
        SerialArmPoseFilter<1, double>    filt(design::serial_arm_pose(turntable, ArmPoseNoise{.angle_std = 0.01}), {3.0});
        constexpr double                  dt = 0.01;
        damp::array<IMUSample<double>, 2> imus{};
        imus[1].gyro = Vec3<double>{0.0, 0.0, 1.0};
        double q_true = 3.0;
        for (int k = 0; k < 100; ++k) {
            q_true += dt;
            filt.step(imus, dt);
            filt.update_joint(0, damp::wrap_pi(q_true));
            CHECK(filt.last_status() == UpdateStatus::ok);
        }
        CHECK(damp::abs(damp::wrap_pi(filt.state()[0] - q_true)) < 1e-6);
        CHECK(filt.state()[0] < 0.0); // wrapped into the range, past −π + 0.8

        // Range [0, 4.5] rad: a reading of 4.0 from 0.2 is reached through the range, not wrapped
        // to −2.48 (outside it) and clamped to 0.
        DHChain<1, double> limited{};
        limited.joints[0] = DHJoint<double>{.a = 1.0, .lower = 0.0, .upper = 4.5};
        SerialArmPoseFilter<1, double> lim(design::serial_arm_pose(limited, ArmPoseNoise{.angle_walk = 0.05, .initial_angle_std = 3.0}), {0.2});
        lim.update_joint(0, 4.0, 1e-6);
        CHECK(lim.last_status() == UpdateStatus::ok);
        CHECK(lim.state()[0] == doctest::Approx(4.0).epsilon(1e-4));

        // Multi-turn wrist at ±350°: past upper it clamps, not wraps a turn down, and tracks the encoder.
        const double       q_lim = 350.0 * damp::numbers::pi_v<double> / 180.0;
        DHChain<1, double> wrist{};
        wrist.joints[0] = DHJoint<double>{.a = 1.0, .lower = -q_lim, .upper = q_lim};
        SerialArmPoseFilter<1, double> wr(design::serial_arm_pose(wrist, ArmPoseNoise{}), {q_lim - 0.01});
        wr.step(imus, 0.02);
        CHECK(wr.state()[0] == doctest::Approx(q_lim));
        for (int k = 0; k < 50; ++k) {
            wr.update_joint(0, q_lim - 0.01, 1e-6);
            CHECK(wr.last_status() == UpdateStatus::ok);
        }
        CHECK(wr.state()[0] == doctest::Approx(q_lim - 0.01).epsilon(1e-6));
    }

    TEST_CASE("predict_joints keeps the designed prior and reset states it") {
        // P₀ = 9 rad² from the design stays 9 + Q·dt after one predict (no cap at 1).
        DHChain<1, double> chain{};
        chain.joints[0] = DHJoint<double>{.a = 1.0};
        const auto          d = design::serial_arm_pose(chain, ArmPoseNoise{.angle_walk = 0.05, .initial_angle_std = 3.0});
        SerialArmPoseFilter filt(d);
        filt.predict(damp::array<IMUSample<double>, 2>{}, 0.01);
        CHECK(filt.covariance()(0, 0) == doctest::Approx(9.0 + 0.05 * 0.05 * 0.01).epsilon(1e-12));

        filt.reset(); // to the design's P₀, not an identity
        CHECK(filt.covariance()(0, 0) == doctest::Approx(9.0));
    }

    TEST_CASE("the design refuses a bad chain, noise or attitude frame, and says which") {
        constexpr auto chain = digger_chain();
        constexpr auto good = design::serial_arm_pose(chain, ArmPoseNoise{.angle_walk = 0.02}, LinkAttitude{.frame = 4, .noise = kImu});
        static_assert(good.success && good.attitude.frame == 4);
        constexpr SerialArmPoseFilter filt{good.as<float>()};
        static_assert(filt.valid());

        auto inverted = chain;
        inverted.joints[2].upper = -5.0;
        CHECK(design::serial_arm_pose(inverted, ArmPoseNoise{}).status == DesignStatus::invalid_parameter);
        CHECK(design::serial_arm_pose(chain, ArmPoseNoise{}, LinkAttitude{.frame = 5, .noise = kImu}).status == DesignStatus::invalid_parameter);
        CHECK(design::serial_arm_pose(chain, ArmPoseNoise{}, LinkAttitude{.frame = 0, .noise = {.gyro_density = 0.003}}).status == DesignStatus::bad_weights); // no accelerometer noise
        CHECK(design::serial_arm_pose(chain, ArmPoseNoise{.angle_walk = -1.0}).status == DesignStatus::bad_weights);
        CHECK(design::serial_arm_pose(chain, ArmPoseNoise{.angle_std = -0.01}).status == DesignStatus::bad_weights);
        CHECK(design::serial_arm_pose(chain, ArmPoseNoise{.position_std = test::runtime_nan<double>()}).status == DesignStatus::bad_weights);

        IMUMounts<5> bent{};
        bent.orientation[3].x() = test::runtime_nan<double>();
        CHECK(design::serial_arm_pose(chain, ArmPoseNoise{}, bent).status == DesignStatus::invalid_parameter);

        //! A stroke is in the arm's own unit, so nothing stands in for its walk and its start.
        auto telescope = chain;
        telescope.joints[3].type = JointType::prismatic;
        CHECK(design::serial_arm_pose(telescope, ArmPoseNoise{.angle_std = 0.01, .length_std = 1.0}).status == DesignStatus::bad_weights);
        CHECK(design::serial_arm_pose(telescope, ArmPoseNoise{.length_walk = 5.0}).status == DesignStatus::bad_weights);
        const auto mm = design::serial_arm_pose(telescope, ArmPoseNoise{.angle_walk = 0.02, .length_walk = 5.0, .initial_angle_std = 0.1, .initial_length_std = 10.0, .angle_std = 0.01, .length_std = 0.5});
        REQUIRE(mm.success);
        CHECK(mm.Q[0] == doctest::Approx(0.02 * 0.02));
        CHECK(mm.Q[3] == doctest::Approx(25.0));
        CHECK(mm.P0[0] == doctest::Approx(0.01));
        CHECK(mm.P0[3] == doctest::Approx(100.0));
        CHECK(mm.R_joint[0] == doctest::Approx(1e-4));
        CHECK(mm.R_joint[3] == doctest::Approx(0.25));

        // A failed design's filter runs nothing.
        SerialArmPoseFilter bad{design::serial_arm_pose(inverted, ArmPoseNoise{})};
        CHECK_FALSE(bad.valid());
        bad.step({}, 0.01);
        CHECK(bad.last_status() == UpdateStatus::refused);
        CHECK_FALSE(SerialArmPoseFilter<4, float>{}.valid());
    }

    TEST_CASE("a lone joint's rate does not depend on where the arm is: axes twisted by any alpha") {
        // Every joint turning at its own rate, from several poses: the peel is the exact inverse of FK.
        auto chain = digger_chain();
        chain.joints[2].alpha = 0.7;
        const SerialArm<4, double>   arm(design::serial_arm(chain));
        const damp::array<double, 4> rate{0.3, -0.2, 0.5, 0.4};
        const double                 dt = 1e-4;
        for (const double t : {0.0, 2.0, 5.0}) {
            const auto q0 = dig(t);
            auto       q1 = q0;
            for (size_t j = 0; j < 4; ++j) {
                q1[j] += rate[j] * dt;
            }
            SerialArmPoseFilter filt(design::serial_arm_pose(chain, ArmPoseNoise{}), q0);
            filt.step(synthetic_arm_imus(arm, q0, q0, q1, dt), dt);
            for (size_t j = 0; j < 4; ++j) {
                CHECK(filt.joint_rates()[j] == doctest::Approx(rate[j]).epsilon(1e-3));
            }
        }
    }

    TEST_CASE_TEMPLATE("readings that are not finite are refused and the estimate holds", T, float, double) {
        const auto                   chain = digger_chain();
        const auto                   res = design::serial_arm_pose(chain, ArmPoseNoise{.angle_std = 0.01, .position_std = 0.03}, LinkAttitude{.frame = 0, .noise = kImu}, IMUMounts<5>{});
        SerialArmPoseFilter          filt(res.template as<T>(), {T(0.1), T(0.5), T(-1.0), T(-0.5)});
        damp::array<IMUSample<T>, 5> imus{};
        for (auto& imu : imus) {
            imu.accel = specific_force_at_rest(Quaternion<T>::identity(), NavFrame::ENU);
            imu.gyro = Vec3<T>{T(0.01), T(0.02), T(0.03)};
        }
        filt.step(imus, T(0.01));
        REQUIRE(filt.last_status() == UpdateStatus::ok);
        const auto before = filt;
        const auto held = [&] {
            bool same = filt.last_status() == UpdateStatus::refused;
            for (size_t i = 0; i < 4; ++i) {
                same = same && filt.state()[i] == before.state()[i] && filt.covariance()(i, i) == before.covariance()(i, i);
                same = same && filt.attitude().orientation()(i, 0) == before.attitude().orientation()(i, 0);
            }
            return same;
        };
        for (const T bad : {test::runtime_nan<T>(), test::runtime_inf<T>()}) {
            auto bad_gyro = imus;
            bad_gyro[3].gyro[1] = bad;
            filt.step(bad_gyro, T(0.01));
            CHECK(held());
            filt.step(imus, bad);
            CHECK(held());
            filt.update_joint(0, bad);
            CHECK(held());
            filt.update_joint(0, T(0.1), bad);
            CHECK(held());
            filt.update_height(4, bad);
            CHECK(held());
            filt.update_position(4, {bad, T(0), T(0)});
            CHECK(held());
            auto mounts = filt.mounts();
            mounts[1].x() = bad;
            CHECK_FALSE(filt.set_mounts(mounts));
            CHECK_FALSE(filt.set_state({bad, T(0), T(0), T(0)}));
            CHECK(filt.valid());
            CHECK(held());
        }
        filt.update_joint(4, T(0)); // no such joint
        CHECK(held());
        filt.update_position(5, {}); // no such frame
        CHECK(held());
        filt.update_position(4, {}, PositionAxes{false, false, false});
        CHECK(held());

        // A component the axes leave out is not read.
        filt.update_position(4, {test::runtime_nan<T>(), T(0), T(1)}, PositionAxes::z_only());
        CHECK(filt.last_status() == UpdateStatus::ok);

        // A dead accelerometer is refused alone: the gyros still carry the joints.
        const T rate_before = filt.state()[1];
        imus[0].accel[2] = test::runtime_nan<T>();
        imus[2].gyro[2] = T(1);
        filt.step(imus, T(0.01));
        CHECK(filt.last_status() == UpdateStatus::refused);
        CHECK(filt.state()[1] > rate_before + T(0.005));
        CHECK(damp::isfinite(filt.attitude().orientation()(0, 0)));

        // A reset forgets the last status.
        CHECK(filt.reset({}, Matrix<4, 4, T>::identity(), Matrix<6, 6, T>::identity()));
        CHECK(filt.valid());
        CHECK(filt.last_status() == UpdateStatus::ok);
    }

    TEST_CASE_TEMPLATE("a reset with an attitude covariance that is none is refused, and the filter runs on", T, float, double) {
        const auto                         res = design::serial_arm_pose(digger_chain(), ArmPoseNoise{}, LinkAttitude{.frame = 0, .noise = kImu});
        SerialArmPoseFilter                filt(res.template as<T>());
        const damp::array<T, 4>            q0{T(0.1), T(0.5), T(-1.0), T(-0.5)};
        const auto                         P0 = filt.covariance();
        const auto                         P0_att = filt.attitude().covariance();
        const damp::array<IMUSample<T>, 5> imus = [] {
            damp::array<IMUSample<T>, 5> out{};
            for (auto& imu : out) {
                imu.accel = specific_force_at_rest(Quaternion<T>::identity(), NavFrame::ENU);
            }
            out[2].gyro[2] = T(1);
            return out;
        }();
        CHECK_FALSE(filt.reset(q0, P0, P0_att * T(-1)));
        CHECK(filt.valid());
        CHECK(filt.state()[1] == T(0));
        CHECK(filt.attitude().covariance() == P0_att);
        CHECK(filt.reset(q0, P0, P0_att));
        CHECK(filt.state()[1] == q0[1]);
        filt.predict(imus, T(0.01));
        CHECK(filt.last_status() == UpdateStatus::ok);

        // reset() returns to the start: the filter as it was built
        REQUIRE(filt.state()[1] != T(0));
        filt.reset();
        const SerialArmPoseFilter fresh{damp::as<T>(res)};
        CHECK(filt.valid());
        CHECK(filt.state() == fresh.state());
        for (size_t i = 0; i < 4; ++i) {
            CHECK(filt.covariance()(i, i) == fresh.covariance()(i, i));
        }
        CHECK(test::within_ulps(filt.attitude().orientation().w(), T(1), T{4})); // reset normalizes, on a CPU's own estimate of 1/√ under fast-math
        CHECK(filt.attitude().covariance()(5, 5) == fresh.attitude().covariance()(5, 5));

        // Without a LinkAttitude a reset takes none.
        SerialArmPoseFilter fixed(design::serial_arm_pose(digger_chain(), ArmPoseNoise{}).template as<T>());
        static_assert(!requires { fixed.reset(q0, P0, P0_att); });
        CHECK(fixed.reset(q0, P0));
        CHECK(fixed.valid());
    }

    TEST_CASE("a reading whose noise neither the design nor the call gives is refused, and an option left out takes no memory") {
        const auto          chain = digger_chain();
        SerialArmPoseFilter filt(design::serial_arm_pose(chain, ArmPoseNoise{}), dig(0.0));
        const auto          before = filt.state();
        filt.update_joint(0, 0.5);
        CHECK(filt.last_status() == UpdateStatus::refused);
        filt.update_height(4, 1.0);
        CHECK(filt.last_status() == UpdateStatus::refused);
        CHECK(filt.state() == before);
        filt.update_joint(0, 0.5, 1e-6);
        CHECK(filt.last_status() == UpdateStatus::ok);

        using design::ArmPoseParts;
        using Plain = SerialArmPoseFilter<4, float>;
        using Mounted = SerialArmPoseFilter<4, float, ArmPoseParts::mounts>;
        using Tilting = SerialArmPoseFilter<4, float, ArmPoseParts::attitude>;
        using Levelled = SerialArmPoseFilter<4, float, ArmPoseParts::levels>;
        using Placed = SerialArmPoseFilter<4, float, ArmPoseParts::levels | ArmPoseParts::places>;
        static_assert(sizeof(Levelled) >= sizeof(Plain) + (5 * sizeof(Vec3<float>)));
        static_assert(sizeof(Placed) >= sizeof(Levelled) + (5 * sizeof(Vec3<float>))); // no positions given, none held
        static_assert(std::is_same_v<decltype(filt), SerialArmPoseFilter<4, double>>);
        static_assert(sizeof(Mounted) >= sizeof(Plain) + sizeof(Plain::Mounts));
        static_assert(sizeof(Tilting) >= sizeof(Plain) + sizeof(ESKFOrientationFilter<float, 3>));
    }

    // ---- the accelerometers as levels ---------------------------------------------------

    /// A digging arm whose IMUs have a bias and noise, on a base turned by `R0`, each IMU at `places` in its link's frame: the worst error of each joint after the first `settle` s of `end`.
    struct DigRun {
        double                       bias = 0.0;  // [rad/s], of every gyro, and 10 times it of every accelerometer [m/s²]
        double                       noise = 0.0; // the same
        Quaternion<double>           R0 = Quaternion<double>::identity();
        damp::array<Pose<double>, 5> places{};
        bool                         encoder = true; // on the swing
        double                       end = 60.0;
        double                       settle = 5.0;

        template<typename Filter>
        damp::array<double, 4> operator()(Filter& filt) const {
            constexpr double                       dt = 0.004;
            const SerialArm<4, double>             arm(design::serial_arm(digger_chain()));
            std::mt19937                           rng(7);
            std::uniform_real_distribution<double> uniform(-1.0, 1.0);
            damp::array<double, 4>                 worst{};
            damp::array<double, 4>                 before = dig(-dt);
            damp::array<double, 4>                 last = dig(0.0);
            for (int k = 1; k <= static_cast<int>(end / dt); ++k) {
                const auto now = dig(k * dt);
                auto       imus = synthetic_arm_imus(arm, before, last, now, dt, NavFrame::ENU, places, R0);
                for (size_t i = 0; i < 5; ++i) {
                    for (size_t a = 0; a < 3; ++a) {
                        const double sign = ((i + a) % 2 == 0) ? 1.0 : -1.0;
                        imus[i].gyro[a] += (sign * bias) + (noise * std::sqrt(3.0) * uniform(rng));
                        imus[i].accel[a] += 10.0 * ((sign * bias) + (noise * std::sqrt(3.0) * uniform(rng)));
                    }
                }
                using T = damp::remove_cvref_t<decltype(filt.state()[0])>;
                damp::array<IMUSample<T>, 5> fed{};
                for (size_t i = 0; i < 5; ++i) {
                    fed[i] = {.gyro = damp::as<T>(imus[i].gyro), .accel = damp::as<T>(imus[i].accel)};
                }
                filt.step(fed, static_cast<T>(dt));
                CHECK(filt.last_status() == UpdateStatus::ok);
                if (encoder) {
                    filt.update_joint(0, static_cast<T>(now[0]));
                }
                before = last;
                last = now;
                for (size_t j = 0; j < 4 && k * dt > settle; ++j) {
                    worst[j] = damp::max(worst[j], std::abs(double(filt.state()[j]) - now[j]));
                }
            }
            return worst;
        }
    };

    constexpr ArmPoseNoise<double> kDrifting{.angle_walk = 0.01, .initial_angle_std = 0.5, .angle_std = 1e-3};

    TEST_CASE_TEMPLATE("the links' accelerometers take out the gyros' drift, from any start and on a slope", T, float, double) {
        const auto levels = design::serial_arm_pose(digger_chain(), kDrifting, LinkLevels{.angle_std = 0.1});
        REQUIRE(levels.success);
        const auto   slope = Quaternion<double>::from_axis_angle(Vec3<double>{0.6, 0.8, 0.0}, 0.2).value();
        const DigRun biased{.bias = 0.004, .noise = 0.002};

        SerialArmPoseFilter gyros(design::serial_arm_pose(digger_chain(), kDrifting).template as<T>(), damp::array<T, 4>{});
        REQUIRE(gyros.reset({T(dig(0.0)[0]), T(dig(0.0)[1]), T(dig(0.0)[2]), T(dig(0.0)[3])}));
        CHECK(biased(gyros)[1] > 0.1); // 4 mrad/s for 60 s

        for (const auto& R0 : {Quaternion<double>::identity(), slope}) {
            DigRun run = biased;
            run.R0 = R0;
            SerialArmPoseFilter filt(levels.template as<T>(), damp::array<T, 4>{T(0), T(0.2), T(-0.9), T(-0.2)}); // off by up to 0.6 rad
            const auto          worst = run(filt);
            for (size_t j = 1; j < 4; ++j) {
                CAPTURE(j);
                CHECK(worst[j] < 0.025);
            }
        }
    }

    TEST_CASE("a joint about the vertical takes nothing from the levels, and on a slope it does") {
        const auto          levels = design::serial_arm_pose(digger_chain(), kDrifting, LinkLevels{.angle_std = 0.1});
        SerialArmPoseFilter with(levels, dig(0.0));
        SerialArmPoseFilter without(design::serial_arm_pose(digger_chain(), kDrifting), dig(0.0));
        const DigRun        flat{.bias = 0.004, .encoder = false, .end = 4.0, .settle = 0.0};
        CHECK(std::abs(flat(with)[0] - flat(without)[0]) < 1e-9);
        CHECK(with.covariance()(0, 0) == doctest::Approx(without.covariance()(0, 0)).epsilon(1e-9)); // and does not claim to have

        // On a side slope of 20° that an attitude filter knows, the swing's axis leans, and the levels find the swing.
        const auto R0 = Quaternion<double>::from_axis_angle(Vec3<double>{1.0, 0.0, 0.0}, 0.35).value();
        auto       start = dig(0.0);
        start[0] += 0.3;
        SerialArmPoseFilter tilted(design::serial_arm_pose(digger_chain(), kDrifting, LinkLevels{.angle_std = 0.1}, LinkAttitude{.frame = 0, .noise = kImu}), start);
        REQUIRE(tilted.attitude().set_orientation(R0));
        const DigRun side{.R0 = R0, .encoder = false, .end = 60.0, .settle = 30.0};
        CHECK(side(tilted)[0] < 0.01);
    }

    TEST_CASE("an IMU away from its frame's origin feels another motion, which its position takes out") {
        damp::array<Pose<double>, 5> places{};
        damp::array<Vec3<double>, 5> positions{};
        positions[2] = {-3.0, 0.3, 0.1}; // partway along the boom
        positions[3] = {-2.0, 0.2, -0.1};
        positions[4] = {-0.7, 0.0, 0.0};
        for (size_t i = 0; i < 5; ++i) {
            places[i].translation = positions[i];
        }
        places[3].orientation = Quaternion<double>::from_axis_angle(Vec3<double>{0.0, 0.6, 0.8}, 1.1).value();
        IMUMounts<5> turned{};
        turned.orientation[3] = places[3].orientation;

        // A level's variance this small follows the accelerometers at once, and takes every error of theirs
        const LinkLevels    sharp{.angle_std = 1e-3, .position = positions};
        const LinkLevels    unplaced{.angle_std = 1e-3};
        SerialArmPoseFilter filt(design::serial_arm_pose(digger_chain(), kDrifting, sharp, turned), dig(0.0));
        SerialArmPoseFilter wrong(design::serial_arm_pose(digger_chain(), kDrifting, unplaced, turned), dig(0.0));
        const DigRun        clean{.places = places, .end = 10.0, .settle = 0.5};
        const auto          with = clean(filt);
        const auto          without = clean(wrong);
        for (size_t j = 1; j < 4; ++j) {
            CAPTURE(j);
            CHECK(with[j] < 1e-3);
        }
        CHECK(damp::max(without[1], damp::max(without[2], without[3])) > 5.0 * damp::max(with[1], damp::max(with[2], with[3])));
    }

    TEST_CASE("an accelerometer that is not finite leaves out its own joints, and the gyros go on") {
        const auto                 q0 = dig(0.0);
        SerialArmPoseFilter        filt(design::serial_arm_pose(digger_chain(), kDrifting, LinkLevels{.angle_std = 0.1}), q0);
        const SerialArm<4, double> arm(design::serial_arm(digger_chain()));
        auto                       imus = synthetic_arm_imus(arm, q0, q0, q0, 0.01);
        filt.step(imus, 0.01);
        filt.step(imus, 0.01);
        const auto P = filt.covariance();
        imus[2].accel[1] = damp::test::runtime_nan<double>();
        filt.step(imus, 0.01);
        CHECK(filt.last_status() == UpdateStatus::refused);
        const double walk = 0.01 * 0.01 * 0.01;
        CHECK(filt.covariance()(1, 1) == doctest::Approx(P(1, 1) + walk).epsilon(1e-12)); // the boom's two links are 1 and 2, and the dipper's 2 and 3
        CHECK(filt.covariance()(2, 2) == doctest::Approx(P(2, 2) + walk).epsilon(1e-12));
        CHECK(filt.covariance()(3, 3) < P(3, 3)); // the bucket's are 3 and 4
        imus[2].accel[1] = 0.0;
        filt.step(imus, 0.01);
        CHECK(filt.last_status() == UpdateStatus::ok);
    }

    TEST_CASE("the design refuses levels without a deviation and a position that is not finite, and ticks with a stroke in a constant expression") {
        // A position for each of an arm's frames, or none: another count does not compile (checks/refusals/arm_pose_levels.cpp)
        static_assert(design::detail::levels_fit<4> && design::detail::levels_fit<4, LinkLevels<>> && design::detail::levels_fit<4, LinkAttitude<>, LinkLevels<5, float>>);
        static_assert(!design::detail::levels_fit<4, LinkLevels<4>> && !design::detail::levels_fit<4, LinkLevels<6>, IMUMounts<5>>);

        CHECK(design::serial_arm_pose(digger_chain(), kDrifting, LinkLevels<>{}).status == DesignStatus::bad_weights);
        CHECK(design::serial_arm_pose(digger_chain(), kDrifting, LinkLevels{.angle_std = -0.1}).status == DesignStatus::bad_weights);
        LinkLevels<5> lost{.angle_std = 0.1};
        lost.position[3][1] = damp::test::runtime_nan<double>();
        CHECK(design::serial_arm_pose(digger_chain(), kDrifting, lost).status == DesignStatus::invalid_parameter);

        constexpr bool kRuns = [] {
            auto chain = digger_chain();
            chain.joints[2].type = JointType::prismatic;
            chain.joints[2].lower = 0.0;
            chain.joints[2].upper = 2.0;
            const damp::array<double, 4> q0{0.0, 0.3, 1.0, -0.5};
            SerialArmPoseFilter          filt(
                design::serial_arm_pose(chain, ArmPoseNoise{.angle_walk = 0.01, .length_walk = 0.01, .initial_angle_std = 0.5, .initial_length_std = 0.1}, LinkLevels{.angle_std = 0.1}),
                damp::array<double, 4>{0.0, 0.4, 1.0, -0.6}
            );
            const auto imus = synthetic_arm_imus(SerialArm<4, double>(design::serial_arm(chain)), q0, q0, q0, 0.01);
            for (int k = 0; k < 20; ++k) {
                filt.step(imus, 0.01);
            }
            return damp::abs(filt.state()[1] - 0.3) < 0.01 && filt.state()[2] == 1.0 && damp::abs(filt.state()[3] + 0.5) < 0.01;
        }();
        static_assert(kRuns);
    }

    TEST_CASE("float tracks double, the gyros alone and with sparse readings, on a tilted machine") {
        //! 20 s of digging at 1 kHz: 20000 sums of a small move onto each joint. Each rounds at
        //! an ulp of the joint's value, one way or the other, so the gap grows as the root of their
        //! count. Readings do not widen it.
        const auto                 chain = digger_chain();
        const SerialArm<4, double> arm(design::serial_arm(chain));
        const auto                 R0 = Quaternion<double>::from_axis_angle(Vec3<double>{1, 0, 0}, 0.10).value();
        constexpr double           dt = 1e-3;
        constexpr int              ticks = 20000;
        constexpr auto             noise = ArmPoseNoise{.angle_walk = 0.02, .initial_angle_std = 0.1, .angle_std = 1e-3, .position_std = 0.01};

        SerialArmPoseFilter free_d(design::serial_arm_pose(chain, ArmPoseNoise{}), dig(0.0));
        SerialArmPoseFilter aided_d(design::serial_arm_pose(chain, noise, LinkAttitude{.frame = 0, .noise = kImu}), dig(0.0));
        REQUIRE(aided_d.attitude().set_orientation(R0));
        auto free_f = free_d.as<float>();
        auto aided_f = aided_d.as<float>();

        double free_gap = 0.0;
        double aided_gap = 0.0;
        double err_f = 0.0;
        double q_max = 0.0;
        auto   q2 = dig(0.0);
        auto   q1 = q2;
        for (int k = 1; k <= ticks; ++k) {
            const auto                       q = dig(k * dt);
            const auto                       imus = synthetic_arm_imus(arm, q2, q1, q, dt, NavFrame::ENU, {}, R0);
            damp::array<IMUSample<float>, 5> imus_f{};
            for (size_t i = 0; i < 5; ++i) {
                imus_f[i].gyro = imus[i].gyro.as<float>();
                imus_f[i].accel = imus[i].accel.as<float>();
            }
            free_d.step(imus, dt);
            free_f.step(imus_f, static_cast<float>(dt));
            aided_d.step(imus, dt);
            aided_f.step(imus_f, static_cast<float>(dt));
            if (k % 10 == 0) {
                aided_d.update_joint(0, q[0]);
                aided_f.update_joint(0, static_cast<float>(q[0]));
            }
            if (k % 50 == 0) {
                const double z = arm_frames_world(arm, q, R0)[4].translation[2];
                aided_d.update_height(4, z);
                aided_f.update_height(4, static_cast<float>(z));
            }
            for (size_t j = 0; j < 4; ++j) {
                free_gap = damp::max(free_gap, damp::abs(static_cast<double>(free_f.state()[j]) - free_d.state()[j]));
                aided_gap = damp::max(aided_gap, damp::abs(static_cast<double>(aided_f.state()[j]) - aided_d.state()[j]));
                q_max = damp::max(q_max, damp::abs(q[j]));
                err_f = damp::max(err_f, damp::abs(static_cast<double>(aided_f.state()[j]) - q[j]));
            }
            q2 = q1;
            q1 = q;
        }
        const double tol = 2.0 * damp::sqrt(static_cast<double>(ticks)) * static_cast<double>(eps<float>()) * q_max;
        CHECK(free_gap < tol);
        CHECK(aided_gap < tol);
        CHECK(err_f < tol); // and so from the true joints, on readings without noise
    }

    TEST_CASE_TEMPLATE("a joint's reading: its NIS and log-likelihood by hand, and a gate that rejects an outlier", T, float, double) {
        constexpr double    kStart = 0.1;
        constexpr double    kReading = 0.02;
        const auto          res = design::serial_arm_pose(digger_chain(), ArmPoseNoise{.initial_angle_std = kStart, .angle_std = kReading});
        SerialArmPoseFilter filt(damp::as<T>(res), {T(0.1), T(0.5), T(-1.0), T(-0.5)});
        CHECK(filt.nis() == T{0});
        CHECK(filt.log_likelihood() == T{0});

        // 0.05 rad off, with S = P + R = 0.01 + 0.0004
        const double S = (kStart * kStart) + (kReading * kReading);
        const auto   fits = [&](const auto& f, double nu, double s) {
            const double nis = nu * nu / s;
            const double fit = -0.5 * (nis + std::log(s) + std::log(2.0 * damp::numbers::pi_v<double>));
            return std::abs(static_cast<double>(f.nis()) - nis) < 1e-4 * nis && std::abs(static_cast<double>(f.log_likelihood()) - fit) < 1e-4;
        };
        auto plain = filt;
        auto gated = filt;
        plain.update_joint(1, T(0.55));
        CHECK(fits(plain, 0.05, S));
        gated.update_joint(1, T(0.55), {.max_nis = T(6.63)});
        CHECK(gated.last_status() == UpdateStatus::ok);
        CHECK(same_joints(gated, plain));
        CHECK(gated.nis() == plain.nis());

        // 0.4 rad off is 3.9 sigma: rejected, with the NIS that failed
        auto outlier = filt;
        outlier.update_joint(1, T(0.9), {.max_nis = T(6.63)});
        CHECK(outlier.last_status() == UpdateStatus::rejected);
        CHECK(same_joints(outlier, filt));
        CHECK(fits(outlier, 0.4, S));
        CHECK(outlier.valid());

        // With a variance of its own the same reading fits: S = 0.01 + 0.04
        outlier.update_joint(1, T(0.9), T(0.04), {.max_nis = T(6.63)});
        CHECK(outlier.last_status() == UpdateStatus::ok);
        CHECK(fits(outlier, 0.4, 0.05));

        // A gate that is none refuses the reading, and the last NIS stays
        const auto before = outlier;
        for (const T bad : {T{0}, T{-1}, test::runtime_nan<T>(), test::runtime_inf<T>()}) {
            outlier.update_joint(1, T(0.5), {.max_nis = bad});
            CHECK(outlier.last_status() == UpdateStatus::refused);
            outlier.update_height(4, T(1), T(0.01), {.max_nis = bad});
            CHECK(outlier.last_status() == UpdateStatus::refused);
            CHECK(same_joints(outlier, before));
            CHECK(outlier.nis() == before.nis());
        }

        // A copy in another scalar keeps the fit, and a reset forgets it
        CHECK(static_cast<double>(outlier.template as<double>().nis()) == static_cast<double>(outlier.nis()));
        outlier.reset();
        CHECK(outlier.nis() == T{0});
        CHECK(outlier.log_likelihood() == T{0});
    }

    TEST_CASE_TEMPLATE("a position is taken or rejected whole, on the NIS of all its components", T, float, double) {
        const auto                   chain = digger_chain();
        const SerialArm<4, double>   arm(design::serial_arm(chain));
        const damp::array<double, 4> q0{0.1, 0.5, -1.0, -0.5};
        const auto                   p = arm.forward(q0).translation;
        const auto                   res = design::serial_arm_pose(chain, ArmPoseNoise{.initial_angle_std = 0.02, .position_std = 0.03});
        const SerialArmPoseFilter    filt(damp::as<T>(res), {T(0.1), T(0.5), T(-1.0), T(-0.5)});
        const design::InnovationGate gate{.max_nis = T(11.34)};

        // A good reading: the gate changes nothing of what the update does
        const Vec3<T> good{static_cast<T>(p[0] + 0.03), static_cast<T>(p[1] - 0.02), static_cast<T>(p[2] + 0.04)};
        auto          plain = filt;
        auto          gated = filt;
        plain.update_position(4, good);
        gated.update_position(4, good, gate);
        CHECK(gated.last_status() == UpdateStatus::ok);
        CHECK(same_joints(gated, plain));
        CHECK_FALSE(same_joints(gated, filt));
        CHECK(gated.nis() == plain.nis());
        CHECK(gated.nis() > T{0});

        // One component 2 m off, whichever it is, takes the other two with it
        for (size_t i = 0; i < 3; ++i) {
            CAPTURE(i);
            Vec3<T> bad = good;
            bad[i] += T{2};
            auto held = filt;
            held.update_position(4, bad, gate);
            CHECK(held.last_status() == UpdateStatus::rejected);
            CHECK(same_joints(held, filt));
            CHECK(held.nis() > gate.max_nis);
        }

        // A component left out is not read, and a height is one component
        auto height = filt;
        height.update_position(4, {test::runtime_nan<T>(), T{0}, good[2]}, PositionAxes::z_only(), {.max_nis = T(6.63)});
        CHECK(height.last_status() == UpdateStatus::ok);
        auto same = filt;
        same.update_height(4, good[2], {.max_nis = T(6.63)});
        CHECK(same_joints(height, same));
        CHECK(height.nis() == same.nis());
        same.update_height(4, good[2] + T{2}, {.max_nis = T(6.63)});
        CHECK(same.last_status() == UpdateStatus::rejected);
        CHECK(same_joints(height, same));
        same.update_position(4, {good[0], good[1] + T{2}, good[2] + T{2}}, PositionAxes::all(), T{4}, gate); // 2 m is one sigma of that reading
        CHECK(same.last_status() == UpdateStatus::ok);
    }

    TEST_CASE_TEMPLATE("a position's NIS on a linear arm is that of S = H P Hᵀ + R whole", T, float, double) {
        // P = 0.04·I and R = 0.01·I, and H has orthogonal unit rows: S = 0.05·I
        const auto          res = design::serial_arm_pose(gantry_chain(), ArmPoseNoise{.length_walk = 0.1, .initial_length_std = 0.2, .position_std = 0.1});
        SerialArmPoseFilter filt(damp::as<T>(res));
        REQUIRE(filt.valid());
        filt.update_position(3, Vec3<T>{T(0.1), T(-0.2), T(0.3)});
        REQUIRE(filt.last_status() == UpdateStatus::ok);
        const double nis = (0.01 + 0.04 + 0.09) / 0.05;
        CHECK(static_cast<double>(filt.nis()) == doctest::Approx(nis).epsilon(1e-5));
        CHECK(static_cast<double>(filt.log_likelihood()) == doctest::Approx(-0.5 * (nis + (3.0 * std::log(2.0 * damp::numbers::pi_v<double> * 0.05)))).epsilon(1e-5));

        // Correlated joints, and a reading of x (the third stroke) and z (the first): by hand from its 2 × 2 S
        const Matrix<3, 3, T> P0{{T(0.04), T(0.01), T(0.02)}, {T(0.01), T(0.05), T(-0.01)}, {T(0.02), T(-0.01), T(0.06)}};
        REQUIRE(filt.reset({T{0}, T{0}, T{0}}, P0));
        filt.update_position(3, Vec3<T>{T(0.3), T{9}, T(-0.2)}, PositionAxes{.x = true, .y = false, .z = true});
        REQUIRE(filt.last_status() == UpdateStatus::ok);
        const double sx = 0.06 + 0.01;
        const double sz = 0.04 + 0.01;
        const double cross = 0.02;
        const double det = (sx * sz) - (cross * cross);
        const double pair = ((0.09 * sz) + (0.04 * sx) - (2.0 * cross * 0.3 * -0.2)) / det;
        CHECK(static_cast<double>(filt.nis()) == doctest::Approx(pair).epsilon(1e-5));
        CHECK(static_cast<double>(filt.log_likelihood()) == doctest::Approx(-0.5 * (pair + std::log(det) + (2.0 * std::log(2.0 * damp::numbers::pi_v<double>)))).epsilon(1e-5));
    }

    TEST_CASE("the NIS of simulated readings is χ² with the reading's size, and a gate at 1 % rejects about that many") {
        const auto                       chain = digger_chain();
        const SerialArm<4, double>       arm(design::serial_arm(chain));
        const auto                       res = design::serial_arm_pose(chain, ArmPoseNoise{.initial_angle_std = 0.01, .position_std = 0.03});
        const damp::array<double, 4>     mean{0.1, 0.5, -1.0, -0.5};
        std::mt19937                     engine{649};
        std::normal_distribution<double> normal{0.0, 1.0};
        constexpr int                    kRuns = 20000;
        double                           sum = 0.0;
        int                              rejected = 0;
        for (int k = 0; k < kRuns; ++k) {
            damp::array<double, 4> q = mean;
            for (double& angle : q) {
                angle += 0.01 * normal(engine);
            }
            Vec3<double> y = arm.forward(q).translation;
            for (size_t i = 0; i < 3; ++i) {
                y[i] += 0.03 * normal(engine);
            }
            SerialArmPoseFilter filt(res, mean);
            filt.update_position(4, y, {.max_nis = 11.34});
            sum += filt.nis();
            rejected += filt.last_status() == UpdateStatus::rejected ? 1 : 0;
        }
        CHECK(sum / kRuns == doctest::Approx(3.0).epsilon(0.03)); // its own deviation is √(6/20000) = 0.017
        CHECK(static_cast<double>(rejected) / kRuns > 0.005);
        CHECK(static_cast<double>(rejected) / kRuns < 0.015);
    }

    TEST_CASE("a gated update constant-evaluates") {
        static_assert([] {
            SerialArmPoseFilter filt(design::serial_arm_pose(digger_chain(), ArmPoseNoise{.initial_angle_std = 0.1, .angle_std = 0.02, .position_std = 0.03}));
            filt.update_joint(1, 0.5, {.max_nis = 6.63});
            const bool joint = filt.last_status() == UpdateStatus::rejected && filt.state()[1] == 0.0;
            filt.update_position(4, {0.0, 0.0, 99.0}, {.max_nis = 11.34});
            return joint && filt.last_status() == UpdateStatus::rejected && filt.nis() > 11.34;
        }());
    }
}
