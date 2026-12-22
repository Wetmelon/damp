// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file encoder_velocity_estimator.hpp
 * @brief Encoder velocity — the nameplate and the tracker designs the firmware deploys (single source of truth)
 *
 * Folder layout (Arduino-style example):
 *
 *   encoder_velocity_estimator.hpp  — this file (nameplate, design::encoder_tracker)
 *   encoder_velocity_sketch.cpp     — the firmware loop: encoder counts in, the shaft's angle and speed out (float deploy)
 *   encoder_velocity_sil.cpp        — host SIL: the tracker against differencing, a low-pass and Levant's differentiator
 *   encoder_velocity_derivation.md  — the motion, the quantization and the estimators
 *
 * Copy this header + sketch onto target; replace the encoder read.
 */

#pragma once

#include "damp/control.hpp"

namespace damp::examples_encoder_velocity {

// Nameplate: a servo's 8 kHz current loop reads the shaft's encoder every tick
inline constexpr double kTs = 1.0 / 8000.0; // [s]

// A 14-bit absolute encoder, tracked at 1000 rad/s
inline constexpr double kCountsPerTurn = 16384.0;
inline constexpr double kNaturalFrequency = 1000.0; // [rad/s]

// The motor's hall sensors instead: 6 states an electrical turn, 7 pole pairs, 42 counts a turn.
// Coarse counts need a slower loop: 100 rad/s.
inline constexpr double kHallCountsPerTurn = 42.0;
inline constexpr double kHallNaturalFrequency = 100.0; // [rad/s]

/**
 * @brief The encoder PLL on the absolute encoder: its double pole at −ω_n with a reading every kTs,
 *        its position the loop's sub-count estimate (InterpolatePosition)
 *
 * The tracker takes counts and gives counts and counts/s; the firmware scales them to turns or
 * radians. ω_n·kTs is 0.125, well under the 0.5 that leaves room for a late reading.
 */
inline constexpr auto kTracker = design::encoder_tracker({.natural_frequency = kNaturalFrequency}, kTs, design::InterpolatePosition{});

/** @brief The same tracker on the hall sensors' 42 counts a turn, at 100 rad/s */
inline constexpr auto kHallTracker = design::encoder_tracker({.natural_frequency = kHallNaturalFrequency}, kTs, design::InterpolatePosition{});

} // namespace damp::examples_encoder_velocity
