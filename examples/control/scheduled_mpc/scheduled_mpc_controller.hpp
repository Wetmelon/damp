// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file scheduled_mpc_controller.hpp
 * @brief Level of a conical tank by an MPC scheduled on the level: a design at each of four levels, each on
 *        the plant linearized there, as the tank's gain falls with the square of the level
 *
 * Folder layout:
 *
 *   scheduled_mpc_controller.hpp  — this file (the tank, its linearization, the table, and the tick)
 *   scheduled_mpc_sketch.cpp      — the firmware loop: the level in, the inflow out (float deploy)
 *   scheduled_mpc_sil.cpp         — host SIL: the tank under the sketch's tick and under one design, checked
 *   scheduled_mpc_derivation.md   — the model, the table, and the bands the SIL checks
 *
 * Copy this header + sketch onto target; replace the level read and the valve write, and the tank's
 * numbers with your own.
 */

#pragma once

#include "damp/control.hpp"

namespace damp::examples_scheduled_mpc {

// the tank: a cone on its tip, filled through a valve, and drained through an orifice at the tip
inline constexpr double slope = 0.4;         // [m/m] the cone's radius per height
inline constexpr double drain = 0.02;        // [m³/s per √m] the orifice: it drains drain·√h
inline constexpr double inflow_max = 0.06;   // [m³/s] the valve fully open
inline constexpr double inflow_slew = 0.005; // [m³/s per s] the valve's stroke takes 12 s

inline constexpr double Ts = 1.0; // [s]

/** @brief The tank, ḣ = (q − drain·√h) / (π·slope²·h²): the inflow q over the area of the surface at the level h. */
struct Tank {
    template<typename X, typename U>
    constexpr auto operator()(const X& x, const U& q) const {
        const auto h = x(0);
        return ColVec{(q(0) - (drain * damp::sqrt(h))) / (damp::numbers::pi_v<double> * slope * slope * h * h)};
    }
};

/** @brief The point at which the level @p h rests: the inflow is what drains there. */
[[nodiscard]] constexpr auto rest_at(double h) {
    return design::OperatingPoint{.x = ColVec{h}, .u = ColVec{drain * damp::sqrt(h)}, .y = ColVec{h}};
}

/**
 * @brief The MPC on the tank linearized at the level @p h: 20 s ahead with 4 moves, the valve's travel and
 *        stroke rate as limits, and a load on the inflow estimated from the level, so that a leak leaves no offset
 */
[[nodiscard]] constexpr auto level_mpc_at(double h) {
    return design::mpc<20, 4>(
        design::linearize(Tank{}, rest_at(h)), Ts,
        design::MPCCost{.Qy = 1.0, .Rdu = 400.0},
        design::ActuatorLimits{.lower = {0.0}, .upper = {inflow_max}},
        design::ActuatorRateLimits{.lower = {-inflow_slew}, .upper = {inflow_slew}},
        design::KalmanNoise{.Q = 1e-6, .R = 1e-6},
        design::InputDisturbance{.walk = 1e-3}
    );
}

/// The table: a design at each of four levels, and a margin above the noise and the ripple of the level read
inline constexpr auto level_table = design::schedule({0.5, 0.8, 1.3, 2.0}, level_mpc_at, design::SwitchHysteresis{.margin = 0.03});

/**
 * @brief The flashable tick: the design of the grid point nearest the level, then the MPC's step
 *
 * A level that is not finite leaves the design in force.
 *
 * @param law       A `Law<level_table, float>`, or any law with set_schedule(p) and step(y_ref, y)
 * @param level_ref The level to hold [m]
 * @param level     The level read [m]
 * @return The inflow to command [m³/s], inside the valve's travel
 */
template<typename Mpc>
[[nodiscard]] float level_tick(Mpc& law, float level_ref, float level) {
    static_cast<void>(law.set_schedule(level)); // refused for a level that is not finite: the design in force stays
    return law.step(level_ref, level);
}

} // namespace damp::examples_scheduled_mpc
