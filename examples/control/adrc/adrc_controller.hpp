// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file adrc_controller.hpp
 * @brief Position ADRC — the nameplate, the ADRC design the firmware deploys, and the PI-D design the SIL compares it with
 *
 * Folder layout:
 *
 *   adrc_controller.hpp  — this file (nameplate, the ADRC and PI-D designs)
 *   adrc_sketch.cpp      — thin setup/loop smoke (float ADRC)
 *   adrc_sil.cpp         — host plant: ADRC vs well-tuned PI-D + plot
 *   adrc_derivation.md   — plant, why PI-D loses, gain map
 *
 * Product path is ADRC. The PI-D is a fair nominal-plant tune in the same
 * header so the SIL does not invent a second law. Both designs carry the torque
 * limit, so each law clamps its own torque: the tick is law.step(r, y).
 */

#pragma once

#include "damp/control.hpp"

namespace damp::examples_adrc {

inline constexpr double Ts = 0.001;     // 1 kHz
inline constexpr double J_nom = 0.05;   // [kg·m²] nameplate inertia
inline constexpr double B_visc = 0.03;  // [N·m·s/rad]
inline constexpr double tau_c = 0.12;   // [N·m] Coulomb (smooth tanh)
inline constexpr double omega_c = 0.04; // [rad/s] tanh scale
inline constexpr double u_max = 2.5;    // [N·m]
inline constexpr double wc = 8.0;       // [rad/s] shared position bandwidth
inline constexpr double wo = 40.0;      // [rad/s] ESO (5× wc)

/// High-frequency gain the ADRC is told about: θ̈ ≈ b0·u + f.
inline constexpr double b0 = 1.0 / J_nom;

/// The ADRC: state feedback at wc on the observer's estimate, less f̂, the observer at wo, the torque clamped to ±u_max
inline constexpr auto position_adrc = design::adrc<2>({.bandwidth = wc, .observer_bandwidth = wo, .b0 = b0}, Ts, design::ActuatorLimits{.lower = {-u_max}, .upper = {u_max}});

/// Critically-damped PD at wc plus an I pole at wc/8 (load hold), its torque limit and its
/// integral term clamped to the same ±u_max
inline constexpr auto position_pid = design::pid(
    TransferFunction{.num = {1.0}, .den = {J_nom, 0.0, 0.0}},
    Ts,
    design::PolePlacement{.omega_n = wc, .damping_ratio = 1.0, .omega_i = wc / 8.0},
    design::ActuatorLimits{.lower = {-u_max}, .upper = {u_max}},
    design::AntiWindup{.limits = {.lower = -u_max, .upper = u_max}}
);

} // namespace damp::examples_adrc
