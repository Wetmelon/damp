// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file eskf_estimator.hpp
 * @brief MARG attitude ESKF — the nameplate and the design the firmware deploys (single source of truth)
 *
 * Folder layout (Arduino-style example):
 *
 *   eskf_estimator.hpp  — this file (nameplate, the local field, design::eskf_marg)
 *   eskf_sketch.cpp     — the firmware loop: gyro, accelerometer and magnetometer in, the attitude out (float deploy)
 *   eskf_sil.cpp        — host SIL: a rotating body with a gyro bias, under the sketch's filter, checked and animated
 *   eskf_derivation.md  — the filter's error state, noise and measurement models
 *
 * Copy this header + sketch onto target; replace the sensor reads. The design runs at compile
 * time and holds no sample time: the filter integrates the gyro's densities over each step's dt.
 */

#pragma once

#include "damp/control.hpp"

namespace damp::examples_eskf {

// Nameplate
inline constexpr double kTs = 0.01;                 // 100 Hz IMU [s]
inline constexpr double kGyroDensity = 0.003;       // gyro white noise, one-sided as a datasheet gives it [rad/s/√Hz]
inline constexpr double kGyroBiasWalk = 1e-4;       // gyro bias random walk [rad/s/√s]
inline constexpr double kAccelStd = 0.3;            // accelerometer, 1σ of one reading [m/s²]
inline constexpr double kMagStd = 3.0;              // magnetometer, 1σ of one reading [µT]
inline constexpr double kInitialAttitudeStd = 0.5;  // the attitude at power-up, unknown to about 30° [rad]
inline constexpr double kInitialGyroBiasStd = 0.05; // the gyro's turn-on bias, up to about 3°/s [rad/s]

// The local magnetic field in ENU [µT]: 20 north, 45 down (a mid-latitude field, from a model such
// as the WMM for the site). The magnetometer reads it in the body frame, in the same units.
inline constexpr Vec3<double> kField{0.0, 20.0, -45.0};

/**
 * @brief The MARG attitude ESKF's design: the gyro's densities drive the error state between
 *        readings, the accelerometer and the magnetometer correct it, each reading's noise its 1σ
 *
 * No sample time: each step integrates the densities over its own dt, so a late or missed IMU
 * sample adds the noise of the longer step. Deployed as ESKFOrientationFilter, its size (6
 * readings: accelerometer and magnetometer) deduced from the result.
 */
inline constexpr auto kDesign = design::eskf_marg({
    .gyro_density = kGyroDensity,
    .gyro_bias_walk = kGyroBiasWalk,
    .accel_std = kAccelStd,
    .mag_std = kMagStd,
    .initial_attitude_std = kInitialAttitudeStd,
    .initial_gyro_bias_std = kInitialGyroBiasStd,
});

} // namespace damp::examples_eskf
