// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file ins_navigator_estimator.hpp
 * @brief 15-state INS navigator — the nameplate and the design the firmware deploys (single source of truth)
 *
 * Folder layout (Arduino-style example):
 *
 *   ins_navigator_estimator.hpp  — this file (nameplate, the aids' noise, design::ins_eskf)
 *   ins_navigator_sketch.cpp     — the firmware loop: the IMU every tick, GPS and heading fixes when they arrive (float deploy)
 *   ins_navigator_sil.cpp        — host SIL: a vehicle with a biased IMU, under the sketch's navigator, checked and animated
 *   ins_navigator_derivation.md  — the mechanization, the error state, the noise and the aids
 *
 * Copy this header + sketch onto target; replace the IMU, GPS and heading reads. The design runs
 * at compile time and holds no sample time: the navigator integrates the IMU's densities over
 * each predict's dt.
 */

#pragma once

#include "damp/control.hpp"

namespace damp::examples_ins_navigator {

// Nameplate
inline constexpr double   kTs = 0.01;             // 100 Hz IMU [s]
inline constexpr NavFrame kFrame = NavFrame::ENU; // the local level: east, north, up
inline constexpr double   kGyroDensity = 0.003;   // gyro white noise, one-sided as a datasheet gives it [rad/s/√Hz]
inline constexpr double   kAccelDensity = 0.03;   // accelerometer white noise, one-sided [m/s²/√Hz]
inline constexpr double   kGyroBiasWalk = 1e-4;   // gyro bias random walk [rad/s/√s]
inline constexpr double   kAccelBiasWalk = 1e-3;  // accelerometer bias random walk [m/s²/√s]
inline constexpr double   kPositionStd = 1.0;     // a GPS fix, 1σ per axis [m]
inline constexpr double   kHeadingStd = 0.02;     // a dual-antenna heading along body x, 1σ [rad] (about 1°)

/**
 * @brief The 15-state INS ESKF's design: the IMU's densities drive the error state between fixes,
 *        and a position fix's 1σ is the navigator's default R for update_position
 *
 * No sample time: each predict integrates the densities over its own dt. The priors are the
 * design's defaults (attitude 0.1 rad, velocity 1 m/s, position 10 m, gyro bias 0.01 rad/s,
 * accelerometer bias 0.1 m/s²). Deployed as InsNavigator, its scalar deduced from the result.
 */
inline constexpr auto kIns = design::ins_eskf({
    .gyro_density = kGyroDensity,
    .accel_density = kAccelDensity,
    .gyro_bias_walk = kGyroBiasWalk,
    .accel_bias_walk = kAccelBiasWalk,
    .position_std = kPositionStd,
});

} // namespace damp::examples_ins_navigator
