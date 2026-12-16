// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file lqg.hpp
 * @brief The linear-quadratic Gaussian law: LQG, the StateFeedback of design::state_feedback with a filter (a KalmanNoise, ObserverPoles or an ObserverGain), with or without a disturbance model, and LQGResult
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
#include "damp/controllers/law.hpp"                    // IWYU pragma: export
#include "damp/controllers/state_feedback_runtime.hpp" // IWYU pragma: export
#include "damp/controllers/state_feedback_types.hpp"   // IWYU pragma: export
#include "damp/design/disturbance.hpp"                 // IWYU pragma: export
#include "damp/estimation/kalman.hpp"                  // IWYU pragma: export
#include "damp/estimation/observer.hpp"                // IWYU pragma: export

namespace damp {

namespace design {

/** @brief an LQG design's result: the gain and the steady-state Kalman filter. */
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = NX, size_t NV = NY>
using LQGResult = StateFeedbackResult<NX, NU, T, 0, NY, KalmanResult<NX, NU, NY, T, NW, NV, 0>, 0>;

} // namespace design

/**
 * @ingroup discrete_controllers
 * @brief Linear-quadratic Gaussian law, LQR on a filter's estimate: the StateFeedback of a design with a filter and no integrators, with or without a disturbance model
 *
 * Runs design::state_feedback with a filter (a KalmanNoise, ObserverPoles or an ObserverGain). The estimator is a FixedGainObserver with the filter's fixed gain (design::observer's)
 * (`estimator`). The tick is step(y), or update(y), control(), back_calculate, predict()
 * (predict moves the filter): the regulator. A design with
 * TrackedOutputs holds those outputs at y_ref through its steady-state target: control(y_ref),
 * step(y_ref, y). Feedforward from a planned trajectory (x_ref, u_ref) adds to it:
 * control([y_ref,] x_ref, u_ref), step([y_ref,] x_ref, u_ref, y). The command is clamped into the
 * design's ActuatorLimits, and its move into an ActuatorRateLimits (unbounded by default; limits() reads
 * them and set_limits() moves them at run time), and predict() moves the observer with it,
 * or with the input back_calculate(u_sat) recorded for a stage that clamps after the law.
 *
 * A design with a disturbance model (InputDisturbance, OutputDisturbance, PlantDisturbance or
 * CustomDisturbance) holds y_ref without offset under a constant load. Its filter is on [x; d] and
 * holds deviations from the target, which holds the controlled outputs at y_ref under the disturbance
 * estimate d̂, about the reference point (x*, u*): step(y_ref, y), or update(y), control(y_ref),
 * back_calculate, predict(), with x* = 0 and u* = 0, and control(y_ref, x_ref, u_ref) or
 * step(y_ref, x_ref, u_ref, y) with a planned trajectory. predict() moves the filter with the clamped
 * command, so the clamp is not taken for a disturbance. update() clamps d̂ into
 * StateFeedbackLimits::disturbance (a DisturbanceLimits among the design's options; unbounded by
 * default), in d's units: the most of a load the law leans against, as the integrators' limits on
 * LQI.
 *
 * A design with an InputDelay (NID > 0) has its filter on [x; v(k−1); …; v(k−NID)] (then d):
 * predict shifts the applied input into the delay states. x_ref is the plant's; the delay states'
 * reference is u_ref.
 *
 * @note Compare with MATLAB®'s lqg; with a disturbance model, lqg with an integrated-white-noise
 *       disturbance model (setoutdist / setindist).
 *
 * A design with a MeasuredDisturbance (NM > 0) takes d each tick, after the reference and its
 * feedforward: the target under it, as on LQR (the regulator holding every output at 0), and the
 * filter's known input after u, so the estimate does not read the load as a model error:
 * control([y_ref,] d), step([y_ref,] d, y), control([y_ref,] x_ref, u_ref, d), step([y_ref,] x_ref, u_ref, d, y).
 * Beside a disturbance model the target holds y_ref under [d̂; d], so d̂ estimates only the part of a
 * load d does not measure.
 *
 * While another source drives the plant (an operator, another law), track(u, …) takes the place of
 * each step(…), its arguments step's with the input applied first: track(u, y), track(u, y_ref, y),
 * track(u, x_ref, u_ref, y), track(u, d, y), …. The filter predicts with u (and the measured d), so
 * its estimate is current at the handover, and with a disturbance model d̂ learns the load the
 * other source holds against: at a steady state the target's input is then u and the first step
 * returns it. Otherwise the law has nothing to preload, so its first step is its own command,
 * unless the design took a design::Handover: then that command is u, and the mismatch with the
 * law's own decays by exp(−Ts/fade_time) each tick, within its actuator limits.
 *
 * The alias takes a filter (Est a FixedGainObserver) and no integrators, so `LQG law{res}` refuses
 * an LQR's, an LQI's or an LQGI's design. StateFeedback lists the members and the tick.
 *
 * @tparam NX    Plant states
 * @tparam NU    Inputs
 * @tparam NY    Measured outputs
 * @tparam T     Scalar
 * @tparam Est   The filter: a FixedGainObserver on the law's model, on [x; d] with a disturbance model
 * @tparam NZ    Outputs held at y_ref: the size of y_ref (0: none, the regulator)
 * @tparam Store Where the matrices live (detail::HeldGains: members)
 * @tparam NID   Input delay states per input of the filter's model (0: none)
 * @tparam NM    Measured-disturbance inputs (0: none)
 * @tparam NDU   Inputs with a move limit (an ActuatorRateLimits: NU; 0: none)
 * @tparam HO    Whether the law fades the mismatch after a track (a Handover; false: none)
 * @tparam NYP   The operating point's outputs, for a design about one (0: none)
 */
template<size_t NX, size_t NU, size_t NY, typename T, typename Est, size_t NZ = 0, typename Store = detail::HeldGains, size_t NID = 0, size_t NM = 0, size_t NDU = 0, bool HO = false, size_t NYP = 0>
    requires(detail::runs_filter<Est>)
using LQG = StateFeedback<NX, NU, T, 0, NY, Est, NZ, Store, NID, NM, NDU, HO, NYP>;

} // namespace damp
