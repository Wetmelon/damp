// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file arm_on_rail_controller.hpp
 * @brief Six-axis arm on a rail that lays a wavy bead of glue, 3 m long: where its spare joints go, and its moves, as the firmware deploys them
 *
 *   arm_on_rail_controller.hpp  — this file (the arm on its rail, the bead, the posture, the three moves, the machine's tick)
 *   arm_on_rail_sketch.cpp      — the firmware loop: a position and a speed out to each of seven drives
 *   arm_on_rail_sil.cpp         — host SIL: the drives, the nozzle against the bead, the same bead with the rail left to follow, and a 3D animation
 *   arm_on_rail_derivation.md   — the spare joints, and why the rail has a place of its own along the bead
 *
 * The moves are planned at start-up, as the arm's inverse kinematics iterates.
 */

#pragma once

#include "damp/control.hpp"
#include "damp/kinematics/serial_arm.hpp"
#include "damp/trajectory/cartesian_move.hpp"
#include "damp/trajectory/trajectory_design.hpp"

namespace damp::examples_arm_on_rail {

inline constexpr double kTs = 1e-3; // [s]

template<typename T = double>
using Joints = damp::array<T, 7>; // the rail [m], then the arm's six [rad]

// ---- The machine ---------------------------------------------------------------------------

inline constexpr auto kSixAxis = design::arm_spherical_wrist(kinematics::SphericalWristGeometry{.base_height = 0.5, .upper_arm = 0.6, .forearm = 0.55, .tool = 0.2});

/// The rail slides along the z axis of the arm's base frame, and its alpha stands the arm up
inline constexpr kinematics::DHJoint kRail{.alpha = -damp::numbers::pi_v<double> / 2, .lower = -1.8, .upper = 1.8, .type = kinematics::JointType::prismatic};

inline constexpr auto kLinks = design::serial_arm(kinematics::mount(kRail, kSixAxis.chain));

template<typename T = double>
inline constexpr kinematics::SerialArm kArm{kLinks.as<T>()};

/// A point of the workshop in the arm's base frame [m]: along the rail, across it toward the table, and up
[[nodiscard]] constexpr Vec3<double> workshop(double along, double across, double up) { return {across, up, along}; }

/// What a move may ask of each joint. The rail carries the whole arm, so 2 m/s² is all it has
inline constexpr design::JointLimits kJoints{.velocity = {1.5, 2.5, 2.5, 3.0, 5.0, 5.0, 6.0}, .acceleration = {2.0, 12.0, 12.0, 15.0, 40.0, 40.0, 60.0}};

// ---- The bead ------------------------------------------------------------------------------

inline constexpr double kLength = 3.0;  // [m], of the part
inline constexpr double kWave = 0.3;    // [m], from a wave to the next
inline constexpr double kHeight = 0.08; // [m], of a wave, to each side
inline constexpr double kAcross = 0.8;  // [m], from the rail to the middle of the bead
inline constexpr double kTable = 0.3;   // [m], the nozzle's height over the floor
inline constexpr double kSpeed = 0.36;  // [m/s], of the nozzle: an even bead needs an even speed

/** @brief The bead, from one end of the part to the other as @p u goes from 0 to 1. */
[[nodiscard]] constexpr Vec3<double> bead(double u) {
    const double along = kLength * (u - 0.5);
    return workshop(along, kAcross + (kHeight * damp::sin(2.0 * damp::numbers::pi_v<double> * along / kWave)), kTable);
}

/// The nozzle along the bead, straight down on it
[[nodiscard]] constexpr auto nozzle_path() { return trajectory::ToolPath{bead, workshop(0.0, 0.0, 1.0)}; }

// ---- Where the spare joints go -------------------------------------------------------------

/// The arm at work in the middle of the rail: its elbow up, and its wrist bent
inline constexpr Joints<> kWork{0.0, 0.0, 2.328, -0.034, 0.0, -0.723, 0.0};

/// The rail's way along the part [m], shorter than it, as the arm reaches the rest
inline constexpr double kRailTravel = 2.7;

/** @brief A point of the bead, and where the rail should be for it. */
struct Station {
    kinematics::ToolAim<double> nozzle{};
    double                      rail{};
};

/** @brief The nozzle along the bead, with the rail's even way beside it. */
struct Stations {
    decltype(nozzle_path()) path = nozzle_path();

    [[nodiscard]] constexpr Station operator()(double s) const { return {.nozzle = path(s), .rail = kRailTravel * ((s / path.length()) - 0.5)}; }
};

/** @brief The seven joints for a station: the rail where it should be, and the arm as near to kWork as the nozzle lets it. */
struct JointsAt {
    kinematics::ArmFollower<7, double> arm = kArm<>.follow(kWork);

    [[nodiscard]] constexpr auto operator()(const Station& at) const {
        kinematics::Posture posture{.joints = kWork, .weights = {1000.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0}}; // 3 cm of the rail cost as much as 1 rad
        posture.joints[0] = at.rail;
        return arm(at.nozzle, posture);
    }
};

// ---- The moves -----------------------------------------------------------------------------

inline constexpr Joints<> kHome{0.0, 0.0, 2.6, 0.35, 0.0, -1.38, 0.0}; // over the middle of the table

/** @brief Along the bead at its speed, which the joints may slow: @p joints_at gives the joints at each point of @p path. */
[[nodiscard]] constexpr auto plan_bead(const auto& path, const auto& joints_at) {
    return design::cartesian_move<256>(path, joints_at, nozzle_path().length(), design::VelocityLimit{kSpeed}, design::AccelerationLimit{1.5}, design::JerkLimit{15.0}, kJoints);
}

using BeadPlan = decltype(plan_bead(Stations{}, JointsAt{}));

/** @brief From one set of joints to another, which start and arrive together. */
[[nodiscard]] constexpr auto plan_joint_move(const Joints<>& from, const Joints<>& to) {
    return design::trajectory(
        design::StartBoundary{ColVec<7>{from}}, design::EndBoundary{ColVec<7>{to}}, design::VelocityLimit{ColVec{1.2, 2.0, 2.0, 2.4, 4.0, 4.0, 4.8}},
        design::AccelerationLimit{ColVec{1.5, 8.0, 8.0, 10.0, 25.0, 25.0, 40.0}}, design::JerkLimit{ColVec{10.0, 60.0, 60.0, 80.0, 200.0, 200.0, 300.0}}
    );
}

// ---- The machine's tick --------------------------------------------------------------------

using Plan = Joints<TrajectoryState<float>>; // what the joints should do at a tick

/** @brief The moves of the job, in their order. */
enum class Stage : uint8_t {
    approach, ///< From home to the bead's start
    glue,     ///< Along it, the glue running
    retreat,  ///< Home
};

/** @brief The job, one move after the other. */
struct Gluer {
    using JointMove = runtime_t<decltype(plan_joint_move(kHome, kHome)), float>;

    JointMove                  approach{};
    runtime_t<BeadPlan, float> glue{};
    JointMove                  retreat{};

    /** @brief Plans the job, once at start-up. False when a move could not be planned: then the machine must stand still. */
    [[nodiscard]] constexpr bool begin() { return begin(plan_bead(Stations{}, JointsAt{})); }

    /** @brief The same, with a plan for the bead. */
    [[nodiscard]] constexpr bool begin(const BeadPlan& plan) {
        return glue.set_profile(damp::as<float>(plan)) && approach.set_profile(damp::as<float>(plan_joint_move(kHome, plan.joints.position[0])))
            && retreat.set_profile(damp::as<float>(plan_joint_move(plan.joints.position[255], kHome)));
    }

    /** @brief Which move plays. */
    [[nodiscard]] constexpr Stage stage() const { return !approach.done() ? Stage::approach : (glue.done() ? Stage::retreat : Stage::glue); }

    /** @brief Whether the machine is home again. */
    [[nodiscard]] constexpr bool done() const { return retreat.done(); }

    /** @brief One tick: each joint's position and speed for its drive, the rail's in m and the arm's in rad. */
    constexpr Plan step() {
        constexpr float dt = static_cast<float>(kTs);
        switch (stage()) {
            case Stage::approach: return approach.step(dt);
            case Stage::glue: return glue.step(dt);
            case Stage::retreat: break;
        }
        return retreat.step(dt);
    }
};

} // namespace damp::examples_arm_on_rail
