// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file lqgi.hpp
 * @brief The linear-quadratic Gaussian law with integral action: LQGI, the StateFeedback of design::state_feedback with a filter (a KalmanNoise, ObserverPoles, or an ObserverGain) and an IntegralAction, and LQGIResult
 *
 * design::state_feedback(plant, [Ts,] LQRCost{.Q, .R, .N}, KalmanNoise{.Q, .R}, IntegralAction{.Q[, .outputs = {i, …}][, .paired_inputs = {j, …}]}[, InputDelay<N>{θ}])
 * (state_feedback.hpp) → LQGIResult → LQGI. With an InputDelay the filter carries the inputs still on their way. step(y_ref, y) is predict, update(y), control(y_ref). The low-latency tick is
 * update(y), control(y_ref), back_calculate, predict. With feedforward from a
 * planned trajectory: control(y_ref, x_ref, u_ref), step(y_ref, x_ref, u_ref, y). While another source
 * drives the plant, track(u, y_ref, y) takes step's place and preloads the integrators.
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/lq_law.hpp" // IWYU pragma: export
#include "damp/controllers/detail/state_feedback_core.hpp"
#include "damp/controllers/state_feedback_runtime.hpp" // IWYU pragma: export
#include "damp/controllers/state_feedback_types.hpp"   // IWYU pragma: export
#include "damp/estimation/kalman.hpp"                  // IWYU pragma: export
#include "damp/estimation/observer.hpp"                // IWYU pragma: export
#include "damp/holds.hpp"                              // IWYU pragma: export (LQGI<…, Holds::handover>)
#include "damp/law.hpp"                                // IWYU pragma: export

namespace damp {

namespace design {

/** @brief Names the result of an LQGI design with a `KalmanNoise`: the gain on [x; ξ], the Kalman filter, and the integral action. */
template<size_t NX, size_t NU, size_t NY, size_t NI, typename T = double, size_t NW = NX, size_t NV = NY>
using LQGIResult = StateFeedbackResult<NX, NU, T, NI, NY, KalmanResult<NX, NU, NY, T, NW, NV, 0>, NI>;

} // namespace design

/**
 * @ingroup discrete_controllers
 * @brief Runs an LQGI, an LQI on an estimator's estimate: the `StateFeedback` of a design with an
 *        estimator and integrators.
 *
 * The design's estimator comes from a `KalmanNoise`, `ObserverPoles`, or an `ObserverGain`, and its
 * integrators from an `IntegralAction`. `LQGI law{res.as<float>()}` refuses a design without both,
 * with a message. The member `estimator` is the `FixedGainObserver`. `StateFeedback` lists the
 * members, the order of the tick, and the limits.
 *
 * @code
 * static constinit LQGI law{kRes.as<float>()};
 * // each tick, y the reading:
 * u = law.step(y_ref, y);
 * @endcode
 *
 * The integrators ξ accumulate `y_ref − Ci·y` on the last reading. The law is
 * `u = u* − K·[x̂ − x*; ξ]`, where `(x*, u*)` is the steady state for `y_ref` at the design's
 * `IntegralAction::reference_weight`. `predict()` advances ξ and the estimator. A planned
 * trajectory goes after `y_ref`: `step(y_ref, x_ref, u_ref, y)`.
 *
 * `predict()` moves the estimator on the clamped command, and holds the integrators against the
 * clamps on the command and on its move. ξ stays inside `IntegralAction::limits`. Call
 * `back_calculate(u_sat)` before it where a stage after the law clamps.
 *
 * With a `MeasuredDisturbance`, each form takes d before the measurement. The law feeds d forward
 * as an `LQI` does, and the estimator takes d as a known input.
 *
 * With an `InputDelay`, the estimator carries the commands on their way in its model.
 *
 * A disturbance model beside the integrators, on tracked outputs of its own, is an LQGI too, with
 * its estimator on `[x; d]`. A disturbance model without integrators is an `LQG`.
 *
 * `track(u, …)` keeps the estimate current and preloads ξ on it, as an `LQI` does. A
 * `design::Handover` fades what the preload leaves.
 *
 * @note Compare with MATLAB®'s `lqgtrack`.
 *
 * @tparam NX    Plant states
 * @tparam NU    Inputs
 * @tparam NY    Measured outputs
 * @tparam NI    Integrators (at least one)
 * @tparam T     Scalar
 * @tparam Est   The estimator: a FixedGainObserver on the law's model, with a disturbance model's
 *               states beside integrators on the other tracked outputs
 * @tparam Store Where the matrices live (in the object by default)
 * @tparam NID   Input delay states per input of the estimator's model (0: none)
 * @tparam NM    Measured-disturbance inputs (0: none)
 * @tparam NDU   Inputs with a move limit (an ActuatorRateLimits: NU; 0: none)
 * @tparam Parts What the law holds beyond its gains (damp::Holds): `Holds::handover`, the fade of what
 *               the preload leaves after a track (a Handover)
 * @tparam NYP   The operating point's outputs, for a design about one (0: none)
 * @tparam NZ    Tracked outputs, y_ref's: NI, or more with integrators on some of them
 */
template<size_t NX, size_t NU, size_t NY, size_t NI, typename T, typename Est, typename Store = detail::HeldGains, size_t NID = 0, size_t NM = 0, size_t NDU = 0, Holds Parts = Holds::none, size_t NYP = 0, size_t NZ = NI>
    requires(NI > 0 && detail::runs_filter<Est>)
using LQGI = StateFeedback<NX, NU, T, NI, NY, Est, NZ, Store, NID, NM, NDU, Parts, NYP>;

} // namespace damp
