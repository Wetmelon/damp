// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file coordinated_joints_controller.hpp
 * @brief Five-bar dispenser: two motors that arrive together, then draw a straight line in the least time, as the firmware deploys them
 *
 *   coordinated_joints_controller.hpp  — this file (nameplate, the limits, the two moves, the machine's tick)
 *   coordinated_joints_sketch.cpp      — the firmware loop: each motor's position and feedforward out
 *   coordinated_joints_sil.cpp         — host SIL: each motor's limits, the arrival, and the tool on its line, on every tick
 *   coordinated_joints_derivation.md   — how each move is timed
 *
 * Both moves are planned at compile time: the inverse kinematics never runs on the tick.
 */

#pragma once

#include "damp/control.hpp"
#include "damp/kinematics/five_bar.hpp"
#include "damp/trajectory/topp.hpp"
#include "damp/trajectory/trajectory_design.hpp"

namespace damp::examples_coordinated_joints {

inline constexpr double kTs = 1e-3; // [s]

// The linkage [m]: two motors 100 mm apart
inline constexpr kinematics::FiveBar kBar{design::five_bar(kinematics::FiveBarGeometry{.base_separation = 0.1, .proximal = 0.2, .distal = 0.3})};

// Each motor's limits
inline constexpr double kMotorSpeed = 4.0;   // [rad/s]
inline constexpr double kMotorAccel = 40.0;  // [rad/s²]
inline constexpr double kMotorJerk = 2000.0; // [rad/s³], on the way to the line

// Where the tool parks, and the line it draws [m]
inline constexpr Vec2<double>           kPark{0.05, 0.25};
inline constexpr Vec2<double>           kFrom{-0.15, 0.30};
inline constexpr Vec2<double>           kTo{0.15, 0.35};
inline constexpr trajectory::LinearPath kLine{kFrom, kTo};

/** @brief Returns the motors' angles that put the tool at a point. */
[[nodiscard]] constexpr auto motors_at(const Vec2<double>& p) { return kBar.inverse(p); }

inline constexpr auto kParked = motors_at(kPark);
inline constexpr auto kAtFrom = motors_at(kFrom);
static_assert(kParked && kAtFrom, "the tool reaches both points");

// To the line's start: one S-curve for the two motors, each its share of it, under a limit for each
inline constexpr auto kApproach = design::trajectory(
    design::StartBoundary{ColVec{kParked.values[0], kParked.values[1]}}, design::EndBoundary{ColVec{kAtFrom.values[0], kAtFrom.values[1]}},
    design::VelocityLimit{ColVec{kMotorSpeed, kMotorSpeed}}, design::AccelerationLimit{ColVec{kMotorAccel, kMotorAccel}},
    design::JerkLimit{ColVec{kMotorJerk, kMotorJerk}}
);

// Along the line in the least time both motors allow
inline constexpr design::JointLimits kMotors{.velocity = {kMotorSpeed, kMotorSpeed}, .acceleration = {kMotorAccel, kMotorAccel}};
inline constexpr auto                kDraw = design::topp<64>(kLine, motors_at, kLine.length(), kMotors);

/** @brief The two moves, one after the other. */
struct Dispenser {
    Law<kApproach, float> approach; // their plans in flash
    Law<kDraw, float>     draw;

    /** @brief One tick: each motor's position, velocity, and acceleration. */
    constexpr damp::array<TrajectoryState<float>, 2> step() {
        constexpr float dt = static_cast<float>(kTs);
        return approach.done() ? draw.step(dt) : approach.step(dt);
    }

    /** @brief Whether the line is drawn. */
    [[nodiscard]] constexpr bool done() const { return draw.done(); }
};

} // namespace damp::examples_coordinated_joints
