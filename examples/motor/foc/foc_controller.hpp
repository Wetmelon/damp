// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file foc_controller.hpp
 * @brief PMSM FOC current loop — the motor's nameplate, the dq current-loop designs, and the float regulator the firmware deploys
 *
 * Folder layout (Arduino-style example):
 *
 *   foc_controller.hpp  — this file (nameplate, the current-loop designs, the float regulator)
 *   foc_sketch.cpp      — the firmware loop: dq currents and speed in, the dq voltage out (float deploy)
 *   foc_sil.cpp         — host SIL: the windings at a fixed speed under the sketch's tick, PI against I-P, checked and plotted
 *   foc_derivation.md   — the dq model, the gains, and the scenario
 *
 * Copy this header + sketch onto target; replace the current and speed reads and the voltage
 * write. The designs run at compile time; the firmware ticks current_regulator(kLoopD, kLoopQ)
 * at Ts, inside the voltage circle Vmax.
 */

#pragma once

#include <cstdint>

#include "damp/control.hpp"
#include "damp/motor/foc.hpp"
#include "damp/motor/pmsm.hpp"

namespace damp::examples_foc {

using namespace damp::motor;

// Nameplate (Turnigy D5065 270KV surface PMSM, Ld = Lq)
inline constexpr double   Rs = 0.039;      // [ohm] phase resistance (phase-neutral)
inline constexpr double   Ls = 16e-6;      // [H]   phase inductance (Ld = Lq, phase-neutral)
inline constexpr double   Kt_spec = 0.031; // [Nm/A] torque constant (amplitude / peak per-phase)
inline constexpr uint32_t pole_pairs = 7;
inline constexpr double   Vdc = 24.0; // [V]  DC bus

// Loop timing
inline constexpr double fsw = 20000.0;  // [Hz] PWM / current-loop rate
inline constexpr double Ts = 1.0 / fsw; // [s]  control period

// The current loop's bandwidth: its pole is at −bw as it runs at fsw (current_loop_pi). At fsw/13 the
// wait for the PWM's register load, one Ts, still leaves the loop its margin.
inline constexpr double bw = 2.0 * numbers::pi_v<double> * fsw / 13.0;

// Plant flux linkage recovered from the datasheet Kt.
inline constexpr double lambda_pm = flux_from_torque_constant(Kt_spec, pole_pairs);
inline constexpr double Vmax = voltage_circle_radius(Vdc);

// The motor as the library's model has it: its torque, its voltage, and the current for a torque
inline constexpr PMSMModel kMotor{.R = Rs, .Ld = Ls, .Lq = Ls, .lambda = lambda_pm, .pole_pairs = pole_pairs};

// Inductance in DQ frame
inline constexpr DirectQuadrature<double> Ldq{Ls, Ls};

// Each axis's current-loop PI, about Kp = bw·L and Ki = bw·R, on the axis held over Ts.
inline constexpr auto kLoopD = current_loop_pi(Ldq.d, Rs, bw, Ts);
inline constexpr auto kLoopQ = current_loop_pi(Ldq.q, Rs, bw, Ts);

// The same gains as I-P, P on the measurement alone: the reference sees the R/L pole the PI
// cancels, so the step is slower and asks less voltage. The SIL runs it against the PI.
inline constexpr design::SetpointWeights<double> kIP{.b = 0.0};
inline constexpr auto                            kLoopD_IP = current_loop_pi(Ldq.d, Rs, bw, Ts, kIP);
inline constexpr auto                            kLoopQ_IP = current_loop_pi(Ldq.q, Rs, bw, Ts, kIP);

/**
 * @brief The current regulator on this motor in float, as the firmware deploys it: the
 *        decoupling feedforward on L and λ, and each axis's PI from its design
 *
 * Its tick is step(Idq_ref, Idq, ω_e, Ts, Vmax), in float. A failed design does not
 * compile where the regulator is constant-initialized (constinit).
 */
[[nodiscard]] constexpr FOController<float> current_regulator(const design::PIDResult<double>& d, const design::PIDResult<double>& q) {
    return FOController<float>{
        DirectQuadrature<float>{static_cast<float>(Ldq.d), static_cast<float>(Ldq.q)},
        static_cast<float>(Rs),
        static_cast<float>(lambda_pm),
        d,
        q,
    };
}

} // namespace damp::examples_foc
