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
#include "damp/trajectory/scurve.hpp"
#include "damp/trajectory/topp.hpp"

namespace damp::examples_coordinated_joints {

inline constexpr double kTs = 1e-3; // [s]

// The linkage [m]: two motors 100 mm apart
inline constexpr kinematics::FiveBar kBar{design::five_bar(kinematics::FiveBarGeometry{.base_separation = 0.1, .proximal = 0.2, .distal = 0.3})};

// Each motor's limits [rad/s, rad/s², rad/s³]
inline constexpr trajectory::TrajectoryLimits kMotor{.max_velocity = 4.0, .max_acceleration = 40.0, .max_deceleration = 40.0, .max_jerk = 2000.0};

// Where the tool parks, and the line it draws [m]
inline constexpr Vec2<double>           kPark{0.05, 0.25};
inline constexpr Vec3<double>           kFrom{-0.15, 0.30, 0.0};
inline constexpr Vec3<double>           kTo{0.15, 0.35, 0.0};
inline constexpr trajectory::LinearPath kLine{kFrom, kTo};

/** @brief Returns the motors' angles that put the tool at a point. */
[[nodiscard]] constexpr auto motors_at(const Vec3<double>& p) { return kBar.inverse({p[0], p[1]}); }

inline constexpr auto kParked = kBar.inverse(kPark);
inline constexpr auto kAtFrom = motors_at(kFrom);
static_assert(kParked && kAtFrom, "the tool reaches both points");

// To the line's start: each motor in its own least time, and the bank slows the shorter move to the longer
inline constexpr auto kLeft = design::scurve(kParked.values[0], kAtFrom.values[0], kMotor);
inline constexpr auto kRight = design::scurve(kParked.values[1], kAtFrom.values[1], kMotor);

// Along the line in the least time both motors allow
inline constexpr auto kDraw = design::topp<64>(kLine, motors_at, kLine.length(), damp::array{kMotor, kMotor});

/** @brief The two moves, one after the other. */
struct Dispenser {
    trajectory::TrajectoryBank<2, trajectory::Trajectory<design::ScurveResult<float>>> approach{
        damp::array{trajectory::Trajectory{kLeft.as<float>()}, trajectory::Trajectory{kRight.as<float>()}}
    };
    trajectory::Trajectory<design::ToppResult<2, 64, float>> draw{kDraw.as<float>()};

    /** @brief One tick: each motor's position, velocity, and acceleration. */
    constexpr damp::array<TrajectoryState<float>, 2> step() {
        constexpr float dt = static_cast<float>(kTs);
        return approach.done() ? draw.step(dt) : approach.step(dt);
    }

    /** @brief Whether the line is drawn. */
    [[nodiscard]] constexpr bool done() const { return draw.done(); }
};

} // namespace damp::examples_coordinated_joints
