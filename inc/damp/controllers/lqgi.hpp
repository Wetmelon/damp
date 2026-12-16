// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file lqgi.hpp
 * @brief The linear-quadratic Gaussian law with integral action: LQGI, the StateFeedback of design::state_feedback with a filter (a KalmanNoise, ObserverPoles or an ObserverGain) and an IntegralAction, and LQGIResult
 *
 * design::state_feedback(plant, [Ts,] LQRCost{.Q, .R, .N}, KalmanNoise{.Q, .R}, IntegralAction{.Q[, .outputs = {i, …}]}[, InputDelay<N>{θ}])
 * (state_feedback.hpp) → LQGIResult → LQGI. With an InputDelay the filter carries the inputs still on their way. step(y_ref, y) is predict, update(y), control(y_ref). The low-latency tick is
 * update(y), control(y_ref), back_calculate, predict. With feedforward from a
 * planned trajectory: control(y_ref, x_ref, u_ref), step(y_ref, x_ref, u_ref, y). While another source
 * drives the plant, track(u, y_ref, y) takes step's place and preloads the integrators.
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/lq_law.hpp" // IWYU pragma: export
#include "damp/controllers/detail/state_feedback_core.hpp"
#include "damp/controllers/law.hpp"                    // IWYU pragma: export
#include "damp/controllers/state_feedback_runtime.hpp" // IWYU pragma: export
#include "damp/controllers/state_feedback_types.hpp"   // IWYU pragma: export
#include "damp/estimation/kalman.hpp"                  // IWYU pragma: export
#include "damp/estimation/observer.hpp"                // IWYU pragma: export

namespace damp {

namespace design {

/** @brief an LQGI design's result: the gain on [x; xi], the Kalman filter and the integral action. */
template<size_t NX, size_t NU, size_t NY, size_t NI, typename T = double, size_t NW = NX, size_t NV = NY>
using LQGIResult = StateFeedbackResult<NX, NU, T, NI, NY, KalmanResult<NX, NU, NY, T, NW, NV, 0>, NI>;

} // namespace design

/**
 * @ingroup discrete_controllers
 * @brief Linear-quadratic Gaussian law with integral action on the measured outputs: the StateFeedback of a design with a filter and integrators
 *
 * Runs design::state_feedback with a filter (a KalmanNoise, ObserverPoles or an ObserverGain) and an IntegralAction. The estimator is a FixedGainObserver with the filter's fixed gain (design::observer's)
 * (`estimator`). xi integrates y_ref − Ci·y on the last update's measurement; the law is
 * u = u* − K·[x̂ − x*; xi]. The tick is step(y_ref, y), or update(y), control(y_ref), back_calculate,
 * predict() (predict moves the filter and xi), with (x*, u*) the steady state for y_ref at the design's IntegralAction::reference_weight; feedforward from a planned trajectory (x_ref, u_ref) is control(y_ref, x_ref, u_ref), or
 * step(y_ref, x_ref, u_ref, y). The command is clamped into the design's ActuatorLimits, its move into an
 * ActuatorRateLimits, and xi into IntegralAction::limits (unbounded by default; limits() reads them
 * and set_limits() moves them at run time): predict() moves the filter on the clamped command
 * and holds the integrators against the clamp. back_calculate(u_sat) before it reports a stage
 * that clamps after the law.
 *
 * A design with an InputDelay (NID > 0) has its filter on [x; v(k−1); …; v(k−NID)]: predict
 * shifts the applied input into the delay states. x_ref is the plant's; the delay states' reference is
 * u_ref.
 *
 * @note Compare with MATLAB®'s lqgtrack.
 *
 * A design with a MeasuredDisturbance (NM > 0) feeds d forward as LQI does, and its filter takes d
 * as a known input after u: control(y_ref, d), step(y_ref, d, y), control(y_ref, x_ref, u_ref, d),
 * step(y_ref, x_ref, u_ref, d, y).
 *
 * While another source drives the plant (an operator, another law), track(u, …) takes the place of
 * each step(…), its arguments step's with the input applied first: track(u, y_ref, y),
 * track(u, y_ref, x_ref, u_ref, y), track(u, y_ref, d, y), track(u, y_ref, x_ref, u_ref, d, y). The filter
 * predicts with u (and the measured d), and ξ is preloaded on its estimate as on LQI, so that
 * control here would return u (u clamped into its actuator limits): exactly with NI ≥ NU, the
 * least-squares ξ with fewer. A design::Handover fades what the preload leaves.
 *
 * The alias takes a filter (Est a FixedGainObserver), and
 * integrators (NI > 0), so `LQGI law{res}` refuses a design without either. A disturbance model
 * beside the integrators, on tracked outputs of its own, is an LQGI too, its filter on [x; d]; one
 * without integrators runs as LQG. StateFeedback lists the members and the tick.
 *
 * @tparam NX    Plant states
 * @tparam NU    Inputs
 * @tparam NY    Measured outputs
 * @tparam NI    Integrators (at least one)
 * @tparam T     Scalar
 * @tparam Est   The filter: a FixedGainObserver on the law's model, with a disturbance model's states beside integrators on the other tracked outputs
 * @tparam Store Where the matrices live (detail::HeldGains: members)
 * @tparam NID   Input delay states per input of the filter's model (0: none)
 * @tparam NM    Measured-disturbance inputs (0: none)
 * @tparam NDU   Inputs with a move limit (an ActuatorRateLimits: NU; 0: none)
 * @tparam HO    Whether the law fades what the preload leaves after a track (a Handover; false: none)
 * @tparam NYP   The operating point's outputs, for a design about one (0: none)
 * @tparam NZ    Tracked outputs, y_ref's: NI, or more with integrators on some of them
 */
template<size_t NX, size_t NU, size_t NY, size_t NI, typename T, typename Est, typename Store = detail::HeldGains, size_t NID = 0, size_t NM = 0, size_t NDU = 0, bool HO = false, size_t NYP = 0, size_t NZ = NI>
    requires(NI > 0 && detail::runs_filter<Est>)
using LQGI = StateFeedback<NX, NU, T, NI, NY, Est, NZ, Store, NID, NM, NDU, HO, NYP>;

} // namespace damp
