// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file input_shaper_controller.hpp
 * @brief Overhead crane: the trolley's move and the shaper that leaves the load hanging still, as the firmware deploys them
 *
 *   input_shaper_controller.hpp  — this file (nameplate, the limits, the shaper, the trolley's tick)
 *   input_shaper_sketch.cpp      — the firmware loop: a target in, the drive's speed out
 *   input_shaper_sil.cpp         — host SIL: the load's sway with and without the shaper, over the cable's lengths
 *   input_shaper_derivation.md   — the load's model, and why this shaper
 */

#pragma once

#include "damp/control.hpp"
#include "damp/trajectory/input_shaper.hpp"
#include "damp/trajectory/trajectory_design.hpp"
#include "damp/trajectory/trajectory_player.hpp"

namespace damp::examples_input_shaper {

inline constexpr double kTs = 0.02;      // [s], the period the drive takes a speed at
inline constexpr double kGravity = 9.81; // [m/s²]
inline constexpr double kCable = 5.0;    // [m], from the trolley to the load, at the middle of its travel
inline constexpr double kDamping = 0.01; // the swing's damping ratio

// The trolley's limits
inline constexpr design::VelocityLimit     kSpeed{1.0}; // [m/s]
inline constexpr design::AccelerationLimit kAccel{0.5}; // [m/s²]
inline constexpr design::JerkLimit         kJerk{2.0};  // [m/s³]

/** @brief Returns the frequency a load on a cable this long [m] swings at [Hz]. */
[[nodiscard]] constexpr double swing_frequency(double cable) { return damp::sqrt(kGravity / cable) / (2.0 * numbers::pi_v<double>); }

// At most 5 % of the swing over a band of frequencies, as the hoist changes the cable's length
inline constexpr auto kShaper = design::input_shaper({.frequency = swing_frequency(kCable), .damping_ratio = kDamping}, kTs, design::EI{.tolerance = 0.05});

/** @brief The trolley's command: an S-curve to the target, its speed shaped on the way to the drive. */
struct TrolleyCommand {
    trajectory::Trajectory<design::ScurveResult<float>> move{};
    Law<kShaper, float>                                 shaper{};

    /** @brief Goes to a position [m], on any tick, from the state the move has: false, the old move playing on, if it cannot be planned. */
    [[nodiscard]] constexpr bool go_to(float position) {
        return move.set_profile(design::trajectory(design::StartBoundary{move.eval(move.time())}, design::EndBoundary{position}, kSpeed, kAccel, kJerk));
    }

    /** @brief One tick: the speed for the drive [m/s]. */
    constexpr float step() { return shaper.step(move.step(static_cast<float>(kTs)).velocity); }
};

} // namespace damp::examples_input_shaper
