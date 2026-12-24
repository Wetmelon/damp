// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file handover.hpp
 * @brief Handover, the fade from the input a law tracked to its own command, a trailing option of
 *        the LQ designs, design::adrc, design::pid, design::smith_predictor, design::pr, and the lead-lag designs
 */

#include "damp/design/options.hpp"

namespace damp::design {

/**
 * @brief Makes the return from track() bumpless: the command starts at the tracked input and fades
 *        to the law's own with time constant fade_time.
 *
 * While another source drives the plant (an operator, another law), call `track(u, …)` in place of
 * `step(…)`, with `u` the input applied. An LQI or LQGI then preloads its integrators so that its
 * first command is `u`, and a PI or a PID its integral. An LQG with a disturbance model has learned
 * the load into `d̂` once the plant is at a steady state, and needs no preload there. An LQR, a plain
 * LQG, a P, and a PD have nothing to preload, and an LQG with a disturbance model has a transient
 * away from a steady state. A PR shifts its first resonator, which holds no constant: a constant `u`
 * comes back short by about @f$(\omega_0 T_s)^2 u@f$. A lead-lag preloads its last section, except
 * where that section's pole is at `z = 0`, which holds no memory of its output.
 *
 * With this option, the first `step()` after a `track()` stores the mismatch `e = u − u_law` and
 * adds it to the command, and `e` then decays by `exp(−Ts / fade_time)` each tick (by
 * `exp(−dt / fade_time)` on a PID's `step(r, y, dt)`). The sum is clamped into the actuator limits,
 * and the integrators take `e` as a feedforward, not as saturation. An LQI, an LQGI, a PI, and a PID
 * take the option too, for what their preload leaves: the least-squares remainder with fewer
 * integrators than inputs, or an integral held at its limit. A Smith predictor gives it to its
 * primary PID. A PR takes it for what its resonators cannot hold. A lead-lag design takes it only
 * where its last section's pole is at `z = 0`, and refuses it elsewhere with
 * `DesignStatus::invalid_parameter`, since the preload leaves nothing.
 *
 * Without it, the first `step()` returns the law's own command, at no cost: no storage and no work
 * per tick. With it, the law holds `NU` values, the decay factor and a flag.
 * The gain is the same either way.
 *
 * Of the laws with a `track()`, these do not take it:
 * - `design::mpc`, since an offset added outside the QP would break its constraints. An MPC hands over
 *   from its held input, the base of its first move;
 * - `design::stsmc`, whose integral holds all of `u`;
 * - `design::smc`, to which the offset is a disturbance. An `ActuatorRateLimits` ramps its command from `u`;
 * - `design::esc`, whose estimate of the optimum follows `u`;
 * - `design::repetitive`, which adds a correction to a law: give the `Handover` to that law.
 *
 * A `fade_time` that is not finite and positive is refused with `DesignStatus::invalid_parameter`.
 *
 * @code
 * // A heater handed from an operator's duty cycle to its PI without a bump
 * constexpr double kTs = 1.0; // [s]
 * constexpr auto kHeat = design::pid(design::FOPDT{.K = 2.5, .L = 4.0, .tau = 30.0}, kTs, design::SIMC{.tau_c = 4.0},
 *                                    design::ActuatorLimits{.lower = 0.0, .upper = 1.0},
 *                                    design::Handover{.fade_time = 20.0});
 * static constinit Law<kHeat, float> heater;
 * float heater_tick(bool manual, float duty, float r, float y) {
 *     if (manual) {
 *         heater.track(duty, r, y); // the operator drives the plant, the law follows
 *         return duty;
 *     }
 *     return heater.step(r, y); // starts at the operator's last duty, fades to the law's own in about 20 s
 * }
 * @endcode
 *
 * The guide's section on handing over covers every law (docs/guide.md, "Bumpless transfer").
 */
struct Handover {
    using option_kind = kind::Handover; ///< Design option kind
    double fade_time{0};                ///< Decay time constant [s] for the handover mismatch e (decays by exp(−Ts/fade_time) per tick); finite and > 0 (default 0 is refused)
};

} // namespace damp::design
