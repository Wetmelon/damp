// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file eskf_estimator.hpp
 * @brief MARG attitude ESKF — flashable design + tick (single source of truth)
 *
 * Folder layout (Arduino-style example):
 *
 *   eskf_estimator.hpp  — this file (nameplate, design::eskf_marg, estimate_period)
 *   eskf_sketch.cpp     — thin setup/loop smoke (float deploy)
 *   eskf_sil.cpp        — finite-tick host smoke
 *   eskf_derivation.md  — filter / measurement model notes
 *
 * Copy this header + sketch onto target; replace mock IMU/mag reads.
 * Do not put plant, std::vector, or plotly here.
 */

#pragma once

#include "damp/control.hpp"

namespace damp::examples_eskf {

// Nameplate / rates
inline constexpr float dt = 0.01f;       // 100 Hz
inline constexpr float kGyroNd = 0.003f; // rad/s/√Hz
inline constexpr float kAccelStd = 0.3f; // m/s², 1σ of one reading (a 0.03 m/s²/√Hz density over a 100 Hz bandwidth)
inline constexpr float kMagStd = 3.0f;   // 1σ of one reading, in the magnetometer's units
inline constexpr float kBgRw = 0.0001f;  // rad/s/√s gyro bias random walk

// design::eskf_marg → constinit design payload (same DiD shape as LQR etc.)
inline constexpr auto kDesign = design::eskf_marg({.gyro_density = kGyroNd, .gyro_bias_walk = kBgRw, .accel_std = kAccelStd, .mag_std = kMagStd}, dt);

/**
 * @brief One estimation period: MARG step → orientation
 *
 * On target, pass driver samples. SIL/sketch use mock sensors at rest.
 */
template<typename T>
void estimate_period(
    ESKFOrientationFilter<T, 6>& filt,
    const Vec3<T>&               accel,
    const Vec3<T>&               gyro,
    const Vec3<T>&               mag
) {
    filt.step(accel, gyro, mag, static_cast<T>(dt));
}

} // namespace damp::examples_eskf
