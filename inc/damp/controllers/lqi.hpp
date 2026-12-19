// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file lqi.hpp
 * @brief The linear-quadratic regulator with integral action: LQI, the StateFeedback of design::state_feedback with an IntegralAction, and LQIResult
 *
 * design::state_feedback(plant, [Ts,] LQRCost{.Q, .R, .N}, IntegralAction{.Q[, .outputs = {i, …}][, .paired_inputs = {j, …}]}[, InputDelay<N>{θ}])
 * (state_feedback.hpp) → LQIResult → LQI; an IntegralAction that lists no outputs integrates every one.
 * The integrators are on the plant's outputs y = C·x + D·u, as MATLAB®'s lqi: every one, so the
 * plant's C names what y_ref holds, or the ones IntegralAction lists, in that order.
 * Q_integral is the cost on the discrete integral state, not a block of an augmented Q on [x; ξ].
 * With an InputDelay the law holds the inputs still on their way, and update takes the plant state.
 * step(y_ref, x) is predict, update(x), control(y_ref). The low-latency tick is update(x), control(y_ref),
 * back_calculate, predict. With feedforward from a planned trajectory:
 * control(y_ref, x_ref, u_ref), step(y_ref, x_ref, u_ref, x). While another source drives the plant,
 * track(u, y_ref, x) takes step's place and preloads the integrators, so the first step starts from u.
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/lq_law.hpp" // IWYU pragma: export
#include "damp/controllers/detail/state_feedback_core.hpp"
#include "damp/controllers/state_feedback_runtime.hpp" // IWYU pragma: export
#include "damp/controllers/state_feedback_types.hpp"   // IWYU pragma: export
#include "damp/holds.hpp"                              // IWYU pragma: export (LQI<…, Holds::handover>)
#include "damp/law.hpp"                                // IWYU pragma: export

namespace damp {

namespace design {

/** @brief Names the result of an LQI design: the gain on [x; ξ], with the delay states of an input delay before ξ, and the integral action. */
template<size_t NX, size_t NU, size_t NI, typename T = double, size_t NY = NX, size_t NID = 0>
using LQIResult = StateFeedbackResult<NX, NU, T, NI, NY, NoEstimator, NI, NID>;

} // namespace design

/**
 * @ingroup discrete_controllers
 * @brief Runs an LQI on the measured state: the `StateFeedback` of a design with integrators and no
 *        estimator.
 *
 * `LQI law{res.as<float>()}` refuses a design without an `IntegralAction` or with an estimator,
 * with a message. `StateFeedback` lists the members, the order of the tick, and the limits.
 *
 * @code
 * static constinit LQI law{kRes.as<float>()};
 * // each tick:
 * u = law.step(y_ref, x);
 * @endcode
 *
 * The integrators ξ accumulate `y_ref − Ci·y`, with y the plant's output at the state x. The law is
 * `u = u* − K·[x − x*; ξ]`, where `(x*, u*)` is the steady state for `y_ref` at the design's
 * `IntegralAction::reference_weight`. `predict()` advances ξ, so it has to run every tick. A
 * planned trajectory goes after `y_ref`: `step(y_ref, x_ref, u_ref, x)`.
 *
 * `predict()` holds the integrators against the clamps on the command and on its move, and ξ stays
 * inside `IntegralAction::limits`. Call `back_calculate(u_sat)` before it where a stage after the
 * law clamps. With several inputs, `IntegralAction::paired_inputs` pairs each integrator with
 * one input, so a clamp holds its own integrator alone.
 *
 * With a `MeasuredDisturbance`, each form takes d before the measurement. The law feeds d forward
 * through the steady state that holds the integrated outputs at 0 under it, and the integrators
 * take up what the model leaves.
 *
 * With an `InputDelay`, `update(x)` still takes the plant's state, and the law holds the commands
 * on their way itself.
 *
 * `track(u, …)` preloads ξ so that `control` at this state would return u, clamped into the
 * actuator limits. That is exact with at least as many integrators as inputs, and the nearest
 * command to u with fewer. ξ is then clamped into its own limits. A `design::Handover` fades what
 * the preload leaves.
 *
 * @note Compare with MATLAB®'s `lqi`.
 *
 * @tparam NX    Plant states
 * @tparam NU    Inputs
 * @tparam NI    Integrators (at least one)
 * @tparam T     Scalar
 * @tparam NY    Measured outputs, the ones the integrators read through C
 * @tparam Store Where the matrices live (in the object by default)
 * @tparam NID   Input delay states per input the law holds (0: none)
 * @tparam NM    Measured-disturbance inputs (0: none)
 * @tparam NDU   Inputs with a move limit (an ActuatorRateLimits: NU; 0: none)
 * @tparam Parts What the law holds beyond its gains (damp::Holds): `Holds::handover`, the fade of what
 *               the preload leaves after a track (a Handover)
 * @tparam NYP   The operating point's outputs, for a design about one (0: none)
 * @tparam NZ    Tracked outputs, y_ref's: NI, or more with integrators on some of them
 */
template<size_t NX, size_t NU, size_t NI, typename T = float, size_t NY = NX, typename Store = detail::HeldGains, size_t NID = 0, size_t NM = 0, size_t NDU = 0, Holds Parts = Holds::none, size_t NYP = 0, size_t NZ = NI>
    requires(NI > 0)
using LQI = StateFeedback<NX, NU, T, NI, NY, NoEstimator, NZ, Store, NID, NM, NDU, Parts, NYP>;

} // namespace damp
