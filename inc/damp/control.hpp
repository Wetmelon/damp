// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file control.hpp
 * @brief Embeddable core — matrix, math, design-is-deploy control/estimation, CST design.
 *
 * Compile-time control design in the same tree as firmware
 * (variant gains as @c constexpr), with the same runtime objects usable in SIL.
 *
 * Start here on the MCU: @c StateSpace (or TF / ZPK), @c design::state_feedback / @c design::pid / @c kalman,
 * @c Law<kRes, float> on a @c constexpr design, then @c step in the interrupt. Same objects in SIL.
 *
 * This umbrella is the embeddable surface:
 * - the matrix type and linear algebra (matrix.hpp, linalg.hpp) + pluggable math backend
 * - LTI systems (SS / TF / ZPK) + @c design:: synthesis (@c discretize, @c InputDelay and @c OutputDelay in N delay states)
 * - core design-is-deploy controllers and estimators (including MPC / MHE on the
 *   allocation-free QP, ESKF / attitude fusion, and the strapdown INS)
 * - identification on target: excitation sources, frequency-response and relay
 *   experiments, grey-box parameter fits
 * - common filters, fixed-step ODE integrators, geometry / Clarke-Park, toolbox helpers
 *
 * Nothing reachable from this header allocates on the heap or pulls a
 * third-party dependency. Host tools — frequency-domain analysis, ODE solvers,
 * closed-loop simulation, MATLAB®-style aliases — live behind @ref workbench.hpp.
 *
 * @code
 * #include "damp/control.hpp"          // MCU / embeddable path
 * using namespace damp;
 *
 * constexpr auto res = design::state_feedback(sys_d, design::LQRCost{.Q = Q, .R = R});
 * constinit LQR controller{res.as<float>()}; // a failed design does not compile
 * // ISR: auto u = controller.step(x);
 * @endcode
 *
 * @see workbench.hpp for host analysis / solvers / simulate / matlab::
 */

// --- Linear algebra + math core ---------------------------------------------
#include "damp/backend.hpp"         // IWYU pragma: export
#include "damp/math/complex.hpp"    // IWYU pragma: export
#include "damp/math/math.hpp"       // IWYU pragma: export
#include "damp/math/split_real.hpp" // IWYU pragma: export
#include "damp/math/turns.hpp"      // IWYU pragma: export
#include "damp/matrix/linalg.hpp"   // IWYU pragma: export
#include "damp/matrix/matrix.hpp"   // IWYU pragma: export

// --- Runtime taxonomy (controller/estimator/source concepts) -----------------
#include "damp/concepts.hpp" // IWYU pragma: export
#include "damp/holds.hpp"    // IWYU pragma: export

// --- LTI system types -------------------------------------------------------
#include "damp/systems/discretization.hpp"    // IWYU pragma: export
#include "damp/systems/dynamics.hpp"          // IWYU pragma: export
#include "damp/systems/friction.hpp"          // IWYU pragma: export
#include "damp/systems/model_concepts.hpp"    // IWYU pragma: export
#include "damp/systems/operating_point.hpp"   // IWYU pragma: export
#include "damp/systems/realization.hpp"       // IWYU pragma: export
#include "damp/systems/state_space.hpp"       // IWYU pragma: export
#include "damp/systems/transfer_function.hpp" // IWYU pragma: export
#include "damp/systems/zeros.hpp"             // IWYU pragma: export
#include "damp/systems/zpk.hpp"               // IWYU pragma: export

// --- Design / CST synthesis (init / offline) --------------------------------
#include "damp/design/actuator_limits.hpp"    // IWYU pragma: export
#include "damp/design/anti_windup.hpp"        // IWYU pragma: export
#include "damp/design/bryson_weights.hpp"     // IWYU pragma: export
#include "damp/design/close_loop.hpp"         // IWYU pragma: export
#include "damp/design/flexible_mode.hpp"      // IWYU pragma: export
#include "damp/design/fopdt.hpp"              // IWYU pragma: export
#include "damp/design/handover.hpp"           // IWYU pragma: export
#include "damp/design/invariant_set.hpp"      // IWYU pragma: export
#include "damp/design/linearization.hpp"      // IWYU pragma: export
#include "damp/design/lqr_cost.hpp"           // IWYU pragma: export
#include "damp/design/lyapunov.hpp"           // IWYU pragma: export
#include "damp/design/margins.hpp"            // IWYU pragma: export
#include "damp/design/measurement_filter.hpp" // IWYU pragma: export
#include "damp/design/minreal.hpp"            // IWYU pragma: export
#include "damp/design/model_inverse.hpp"      // IWYU pragma: export
#include "damp/design/model_reduction.hpp"    // IWYU pragma: export
#include "damp/design/model_result.hpp"       // IWYU pragma: export
#include "damp/design/options.hpp"            // IWYU pragma: export
#include "damp/design/pid_design.hpp"         // IWYU pragma: export
#include "damp/design/plant_model.hpp"        // IWYU pragma: export
#include "damp/design/pole_placement.hpp"     // IWYU pragma: export
#include "damp/design/poles.hpp"              // IWYU pragma: export
#include "damp/design/qp.hpp"                 // IWYU pragma: export
#include "damp/design/riccati.hpp"            // IWYU pragma: export
#include "damp/design/setpoint_weights.hpp"   // IWYU pragma: export
#include "damp/design/stability.hpp"          // IWYU pragma: export
#include "damp/design/state_limits.hpp"       // IWYU pragma: export
#include "damp/design/status.hpp"             // IWYU pragma: export
#include "damp/design/trim.hpp"               // IWYU pragma: export

// --- Core DiD controllers ---------------------------------------------------
#include "damp/controllers/action_governor.hpp"        // IWYU pragma: export
#include "damp/controllers/actuator_map.hpp"           // IWYU pragma: export
#include "damp/controllers/adaptive.hpp"               // IWYU pragma: export
#include "damp/controllers/adrc.hpp"                   // IWYU pragma: export
#include "damp/controllers/cascade.hpp"                // IWYU pragma: export
#include "damp/controllers/composition.hpp"            // IWYU pragma: export
#include "damp/controllers/control_allocation.hpp"     // IWYU pragma: export
#include "damp/controllers/esc.hpp"                    // IWYU pragma: export
#include "damp/controllers/explicit_mpc.hpp"           // IWYU pragma: export
#include "damp/controllers/feedforward.hpp"            // IWYU pragma: export
#include "damp/controllers/lead_lag.hpp"               // IWYU pragma: export
#include "damp/controllers/lq_shape.hpp"               // IWYU pragma: export
#include "damp/controllers/lqg.hpp"                    // IWYU pragma: export
#include "damp/controllers/lqgi.hpp"                   // IWYU pragma: export
#include "damp/controllers/lqi.hpp"                    // IWYU pragma: export
#include "damp/controllers/lqr.hpp"                    // IWYU pragma: export
#include "damp/controllers/mpc.hpp"                    // IWYU pragma: export
#include "damp/controllers/mpc_shape.hpp"              // IWYU pragma: export
#include "damp/controllers/nmpc.hpp"                   // IWYU pragma: export
#include "damp/controllers/nmpc_shape.hpp"             // IWYU pragma: export
#include "damp/controllers/per_channel.hpp"            // IWYU pragma: export
#include "damp/controllers/pid.hpp"                    // IWYU pragma: export
#include "damp/controllers/pr.hpp"                     // IWYU pragma: export
#include "damp/controllers/prefilter.hpp"              // IWYU pragma: export
#include "damp/controllers/repetitive.hpp"             // IWYU pragma: export
#include "damp/controllers/scheduled.hpp"              // IWYU pragma: export
#include "damp/controllers/series.hpp"                 // IWYU pragma: export
#include "damp/controllers/smc.hpp"                    // IWYU pragma: export
#include "damp/controllers/smith_predictor.hpp"        // IWYU pragma: export
#include "damp/controllers/state_feedback.hpp"         // IWYU pragma: export
#include "damp/controllers/state_feedback_runtime.hpp" // IWYU pragma: export
#include "damp/controllers/stsmc.hpp"                  // IWYU pragma: export
#include "damp/controllers/sum.hpp"                    // IWYU pragma: export
#include "damp/design/tracked_outputs.hpp"             // IWYU pragma: export
#include "damp/law.hpp"                                // IWYU pragma: export
#include "damp/law_crc.hpp"                            // IWYU pragma: export

// --- Core design-is-deploy estimators ---------------------------------------
#include "damp/estimation/delayed_ins.hpp"         // IWYU pragma: export
#include "damp/estimation/dob.hpp"                 // IWYU pragma: export
#include "damp/estimation/ekf.hpp"                 // IWYU pragma: export
#include "damp/estimation/eskf.hpp"                // IWYU pragma: export
#include "damp/estimation/eso.hpp"                 // IWYU pragma: export
#include "damp/estimation/fixed_gain_observer.hpp" // IWYU pragma: export
#include "damp/estimation/innovation_gate.hpp"     // IWYU pragma: export
#include "damp/estimation/ins_eskf.hpp"            // IWYU pragma: export
#include "damp/estimation/ins_mechanization.hpp"   // IWYU pragma: export
#include "damp/estimation/kalman.hpp"              // IWYU pragma: export
#include "damp/estimation/late_readings.hpp"       // IWYU pragma: export
#include "damp/estimation/mhe.hpp"                 // IWYU pragma: export
#include "damp/estimation/mhe_shape.hpp"           // IWYU pragma: export
#include "damp/estimation/navigation.hpp"          // IWYU pragma: export
#include "damp/estimation/observer.hpp"            // IWYU pragma: export
#include "damp/estimation/observer_shape.hpp"      // IWYU pragma: export
#include "damp/estimation/sensor_fusion.hpp"       // IWYU pragma: export
#include "damp/estimation/ukf.hpp"                 // IWYU pragma: export
#include "damp/estimation/update_status.hpp"       // IWYU pragma: export

// --- Identification on target (excitation, experiments, grey-box fits) ------
#include "damp/identification/excitation.hpp"            // IWYU pragma: export
#include "damp/identification/fopdt_fit.hpp"             // IWYU pragma: export
#include "damp/identification/frequency_response.hpp"    // IWYU pragma: export
#include "damp/identification/friction.hpp"              // IWYU pragma: export
#include "damp/identification/parameter_estimation.hpp"  // IWYU pragma: export
#include "damp/identification/parameter_estimator.hpp"   // IWYU pragma: export
#include "damp/identification/relay_autotune.hpp"        // IWYU pragma: export
#include "damp/identification/ring_down_fit.hpp"         // IWYU pragma: export
#include "damp/identification/rls.hpp"                   // IWYU pragma: export
#include "damp/identification/state_variable_filter.hpp" // IWYU pragma: export

// --- Filters, phase-locked loops + fixed-step ODE integrators ---------------
#include "damp/filters/filters.hpp"       // IWYU pragma: export
#include "damp/filters/pll.hpp"           // IWYU pragma: export
#include "damp/simulation/integrator.hpp" // IWYU pragma: export

// --- Frame math (3D attitude + three-phase Clarke/Park) ---------------------
#include "damp/math/geometry.hpp"   // IWYU pragma: export
#include "damp/math/transforms.hpp" // IWYU pragma: export

// --- Encoders: counts → exact position, smooth speed ------------------------
#include "damp/encoder/axis_position.hpp" // IWYU pragma: export
#include "damp/encoder/gate.hpp"          // IWYU pragma: export
#include "damp/encoder/quadrature.hpp"    // IWYU pragma: export
#include "damp/encoder/sincos.hpp"        // IWYU pragma: export
#include "damp/encoder/tracker.hpp"       // IWYU pragma: export
#include "damp/encoder/unwrap.hpp"        // IWYU pragma: export

// --- Embed helpers (controls-adjacent; pair with ETL for generic plumbing) --
#include "damp/toolbox/actuator.hpp"     // IWYU pragma: export
#include "damp/toolbox/bounds.hpp"       // IWYU pragma: export
#include "damp/toolbox/conditioning.hpp" // IWYU pragma: export
#include "damp/toolbox/iec61131.hpp"     // IWYU pragma: export
#include "damp/toolbox/io.hpp"           // IWYU pragma: export
#include "damp/toolbox/logic.hpp"        // IWYU pragma: export
#include "damp/toolbox/lookup.hpp"       // IWYU pragma: export
#include "damp/toolbox/scaling.hpp"      // IWYU pragma: export
#include "damp/toolbox/thermistor.hpp"   // IWYU pragma: export
#include "damp/toolbox/timing.hpp"       // IWYU pragma: export
