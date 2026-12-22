// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file vehicle_teleop_controller.hpp
 * @brief Vehicle teleop — the stick feel, the limits and the mixes the firmware deploys (single source of truth)
 *
 *   vehicle_teleop_controller.hpp  — this file
 *   vehicle_teleop_sketch.cpp      — the firmware loop of the tracked rover: two sticks in, two motor duties out
 *   vehicle_teleop_sil.cpp         — host SIL: the rover released, reversed and spun, and a mecanum base strafing
 *
 * Each body axis is a trajectory::JerkLimitedAxis between its stick and the wheel mix, so the
 * vehicle follows a smooth stick closely and never takes a step of acceleration from a rough one.
 * Every velocity is a fraction of full speed, the mixers' unit: 1 is full speed.
 */

#pragma once

#include "damp/control.hpp"
#include "damp/trajectory/jerk_limited_axis.hpp"

namespace damp::examples_vehicle_teleop {

inline constexpr float kTs = 0.01F; // [s], the radio's frame rate

// 1 s to full speed and 0.4 s to a stop from it, and a fast yaw [1/s, 1/s²]
inline constexpr trajectory::TrajectoryLimits<float> kTravel{.max_velocity = 1.0F, .max_acceleration = 1.0F, .max_deceleration = 2.5F, .max_jerk = 25.0F};
inline constexpr trajectory::TrajectoryLimits<float> kYaw{.max_velocity = 1.0F, .max_acceleration = 4.0F, .max_deceleration = 4.0F, .max_jerk = 60.0F};

// The axis closes on its stick at 8 rad/s, and stops at 0.8 full speeds a second at least
inline constexpr trajectory::AxisGains<float> kGains{.bandwidth = 8.0F, .min_deceleration = 0.8F};

/** @brief A stick reading in [-1, 1] as a velocity: 8 % of dead zone at the center, then a soft curve; one that is not finite is centered. */
[[nodiscard]] constexpr float shape_stick(float stick) {
    const float reading = damp::isfinite(stick) ? damp::clamp(stick, -1.0F, 1.0F) : 0.0F;
    return expo(scaled_deadband(reading, 0.08F), 0.45F);
}

/** @brief A tracked rover: a travel stick and a yaw stick to its two tracks. */
struct Rover {
    trajectory::JerkLimitedAxis<float> travel{kTravel, kTs, kGains};
    trajectory::JerkLimitedAxis<float> yaw{kYaw, kTs, kGains};

    /** @brief One tick: the tracks' speeds in [-1, 1]. */
    constexpr io::DrivePair<float> step(float travel_stick, float yaw_stick) {
        return io::differential_drive(travel.step(shape_stick(travel_stick)), yaw.step(shape_stick(yaw_stick)));
    }
};

/** @brief A mecanum base: the same axes and one more, to the side. */
struct MecanumBase {
    trajectory::JerkLimitedAxis<float> forward{kTravel, kTs, kGains};
    trajectory::JerkLimitedAxis<float> strafe{kTravel, kTs, kGains};
    trajectory::JerkLimitedAxis<float> yaw{kYaw, kTs, kGains};

    /** @brief One tick: the wheels' speeds in [-1, 1]. */
    constexpr io::HolonomicOutput<float> step(float forward_stick, float strafe_stick, float yaw_stick) {
        return io::holonomic_drive(strafe.step(shape_stick(strafe_stick)), forward.step(shape_stick(forward_stick)), yaw.step(shape_stick(yaw_stick)));
    }
};

} // namespace damp::examples_vehicle_teleop
