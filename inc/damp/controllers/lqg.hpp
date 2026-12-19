// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file lqg.hpp
 * @brief The linear-quadratic Gaussian law: LQG, the StateFeedback of design::state_feedback with a filter (a KalmanNoise, ObserverPoles, or an ObserverGain), with or without a disturbance model, and LQGResult
 *
 * design::state_feedback(plant, [Ts,] LQRCost{.Q, .R, .N}, KalmanNoise{.Q, .R}[, TrackedOutputs{{i, …}} or a disturbance model][, InputDelay<N>{θ}])
 * (state_feedback.hpp) → LQGResult → LQG. With an InputDelay the filter carries the inputs still on their way.
 * step(y) is predict, update(y), control. The low-latency tick is update(y), control(),
 * back_calculate, predict. With tracked outputs or a disturbance model: control(y_ref), step(y_ref, y). With
 * feedforward from a planned trajectory: control([y_ref,] x_ref, u_ref), step([y_ref,] x_ref, u_ref, y).
 * While another source drives the plant, track(u, …) takes step's place: the filter runs on u.
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/lq_law.hpp" // IWYU pragma: export
#include "damp/controllers/detail/state_feedback_core.hpp"
#include "damp/controllers/state_feedback_runtime.hpp" // IWYU pragma: export
#include "damp/controllers/state_feedback_types.hpp"   // IWYU pragma: export
#include "damp/design/disturbance.hpp"                 // IWYU pragma: export
#include "damp/estimation/kalman.hpp"                  // IWYU pragma: export
#include "damp/estimation/observer.hpp"                // IWYU pragma: export
#include "damp/holds.hpp"                              // IWYU pragma: export (LQG<…, Holds::handover>)
#include "damp/law.hpp"                                // IWYU pragma: export

namespace damp {

namespace design {

/** @brief Names the result of an LQG design with a `KalmanNoise`: the gain and the steady-state Kalman filter. */
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = NX, size_t NV = NY>
using LQGResult = StateFeedbackResult<NX, NU, T, 0, NY, KalmanResult<NX, NU, NY, T, NW, NV, 0>, 0>;

} // namespace design

/**
 * @ingroup discrete_controllers
 * @brief Runs an LQG, an LQR on an estimator's estimate: the `StateFeedback` of a design with an
 *        estimator and no integrators.
 *
 * The design's estimator comes from a `KalmanNoise`, `ObserverPoles`, or an `ObserverGain`.
 * `LQG law{res.as<float>()}` refuses a design without one or with an `IntegralAction`, with a
 * message. The member `estimator` is the `FixedGainObserver`. `StateFeedback` lists the members,
 * the order of the tick, and the limits.
 *
 * @code
 * static constinit LQG law{kRes.as<float>()};
 * // each tick, y the reading:
 * u = law.step(y);
 * @endcode
 *
 * The regulator is `control()`, `step(y)`. With `TrackedOutputs` the law holds those outputs at
 * `y_ref`: `control(y_ref)`, `step(y_ref, y)`. A planned trajectory goes after `y_ref` in each
 * form: `step([y_ref,] x_ref, u_ref, y)`. `predict()` moves the estimator with the clamped command,
 * or with the one `back_calculate(u_sat)` recorded, so a clamp is not taken for a disturbance.
 *
 * With a disturbance model (`InputDisturbance`, `OutputDisturbance`, `PlantDisturbance`, or
 * `CustomDisturbance`), the law holds `y_ref` without offset under a constant load. Its estimator
 * is on `[x; d]`, and its target holds the tracked outputs at `y_ref` under d̂. `update()` clamps
 * d̂ into the design's `DisturbanceLimits`: the most of a load the law leans against.
 *
 * With a `MeasuredDisturbance`, each form takes d before the measurement. The target is the one
 * under d, and the estimator takes d as a known input, so it does not read the load as a model
 * error. Beside a disturbance model, d̂ estimates only the part of the load that d does not
 * measure.
 *
 * With an `InputDelay`, the estimator carries the commands on their way in its model.
 *
 * While another source drives the plant, `track(u, …)` keeps the estimate current, and with a
 * disturbance model d̂ learns the load the other source holds against. At a steady state the first
 * `step` after it then returns u. Otherwise the first `step` returns the law's own command, unless
 * the design took a `design::Handover`: that command is then u, and the difference from the law's
 * own decays by `exp(−Ts/fade_time)` each tick.
 *
 * @note Compare with MATLAB®'s `lqg`; with a disturbance model, `lqg` with an integrated-white-noise
 *       disturbance model (`setoutdist`, `setindist`).
 *
 * @tparam NX    Plant states
 * @tparam NU    Inputs
 * @tparam NY    Measured outputs
 * @tparam T     Scalar
 * @tparam Est   The estimator: a FixedGainObserver on the law's model, on [x; d] with a disturbance
 *               model
 * @tparam NZ    Outputs held at y_ref: the size of y_ref (0: none, the regulator)
 * @tparam Store Where the matrices live (in the object by default)
 * @tparam NID   Input delay states per input of the estimator's model (0: none)
 * @tparam NM    Measured-disturbance inputs (0: none)
 * @tparam NDU   Inputs with a move limit (an ActuatorRateLimits: NU; 0: none)
 * @tparam Parts What the law holds beyond its gains (damp::Holds): `Holds::handover`, the fade of the mismatch after a track (a Handover)
 * @tparam NYP   The operating point's outputs, for a design about one (0: none)
 */
template<size_t NX, size_t NU, size_t NY, typename T, typename Est, size_t NZ = 0, typename Store = detail::HeldGains, size_t NID = 0, size_t NM = 0, size_t NDU = 0, Holds Parts = Holds::none, size_t NYP = 0>
    requires(detail::runs_filter<Est>)
using LQG = StateFeedback<NX, NU, T, 0, NY, Est, NZ, Store, NID, NM, NDU, Parts, NYP>;

} // namespace damp
