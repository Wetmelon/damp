// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file lqr.hpp
 * @brief The linear-quadratic regulator: LQR, the StateFeedback of design::state_feedback's law on the measured state
 *
 * design::state_feedback(plant, [Ts,] LQRCost{.Q, .R, .N}, Poles{…} or Gain{.K}[, TrackedOutputs{{i, …}}][, MeasuredDisturbance{Bd}][, InputDelay<N>{θ}])
 * (state_feedback.hpp) → StateFeedbackResult → LQR. matlab::lqr, dlqr, and place are MATLAB®'s bare
 * gains: no runtime takes their results.
 * With an InputDelay the LQR holds the inputs still on their way. step(x) is predict, update(x), control
 * (predict is empty on LQR without an InputDelay). The low-latency tick is update(x), control(),
 * then back_calculate and predict() with an InputDelay. While another source drives the plant,
 * track(u, …) takes step's place, its arguments step's with the input applied first. With tracked
 * outputs: control(y_ref), step(y_ref, x). With feedforward from a planned trajectory: control([y_ref,]
 * x_ref, u_ref), step([y_ref,] x_ref, u_ref, x). With a measured disturbance d, after the reference
 * and its feedforward: control([y_ref,] [x_ref, u_ref,] d), step([y_ref,] [x_ref, u_ref,] d, x).
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/lq_law.hpp" // IWYU pragma: export
#include "damp/controllers/detail/state_feedback_core.hpp"
#include "damp/controllers/state_feedback_runtime.hpp" // IWYU pragma: export
#include "damp/controllers/state_feedback_types.hpp"   // IWYU pragma: export
#include "damp/holds.hpp"                              // IWYU pragma: export (LQR<…, Holds::handover>)
#include "damp/law.hpp"                                // IWYU pragma: export

namespace damp {

/**
 * @ingroup discrete_controllers
 * @brief Runs an LQR on the measured state: the `StateFeedback` of a design with no integrators and
 *        no estimator.
 *
 * `LQR law{res.as<float>()}` refuses any other kind of design, with a message. `LQR law{K}` runs a
 * gain of your own. `StateFeedback` lists the members, the order of the tick, and the limits.
 *
 * @code
 * static constinit LQR law{kRes.as<float>()};
 * // each tick:
 * u = law.step(x); // the regulator
 * @endcode
 *
 * The regulator drives the state to 0, or to the operating point of a design about one:
 * `control()`, `step(x)`. With `TrackedOutputs` the law holds those outputs at `y_ref`:
 * `control(y_ref)`, `step(y_ref, x)`. A planned trajectory goes after `y_ref` in each form:
 * `step([y_ref,] x_ref, u_ref, x)`.
 *
 * With a `MeasuredDisturbance`, each form takes d before the measurement, and the law holds the
 * target under it, `u = u_t(y_ref, d) − K·(x − x_t(y_ref, d))`. A regulator then holds every output
 * at 0 under d.
 *
 * With an `InputDelay`, `update(x)` still takes the plant's state, and the law holds the commands
 * on their way itself. `predict()` shifts the applied input into them, so it has to run every tick.
 * Without one it does nothing.
 *
 * `track(u, …)` has nothing to preload on a regulator, so the first `step` after it returns the
 * law's own command, within the move limit about u. With a `design::Handover` that command is u,
 * and the difference from the law's own decays by `exp(−Ts/fade_time)` each tick.
 *
 * @note Compare with MATLAB®'s `lqr` and `lqrd`.
 *
 * @tparam NX    Plant states
 * @tparam NU    Inputs
 * @tparam T     Scalar
 * @tparam NY    Measured outputs
 * @tparam NZ    Tracked outputs: the size of y_ref (0: none, the regulator)
 * @tparam Store Where the matrices live (in the object by default)
 * @tparam NID   Input delay states per input the law holds (0: none)
 * @tparam NM    Measured-disturbance inputs (0: none)
 * @tparam NDU   Inputs with a move limit (an ActuatorRateLimits: NU; 0: none)
 * @tparam Parts What the law holds beyond its gains (damp::Holds): `Holds::handover`, the fade of the mismatch after a track (a Handover)
 * @tparam NYP   The operating point's outputs, for a design about one (0: none)
 */
template<size_t NX, size_t NU, typename T = float, size_t NY = NX, size_t NZ = 0, typename Store = detail::HeldGains, size_t NID = 0, size_t NM = 0, size_t NDU = 0, Holds Parts = Holds::none, size_t NYP = 0>
using LQR = StateFeedback<NX, NU, T, 0, NY, NoEstimator, NZ, Store, NID, NM, NDU, Parts, NYP>;

} // namespace damp
