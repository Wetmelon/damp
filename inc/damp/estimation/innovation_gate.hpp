// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file innovation_gate.hpp
 * @brief Says how far off a reading may be: InnovationGate, the gate of every filter's update.
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"

namespace damp {
namespace design {

/**
 * @brief Rejects a reading whose normalized innovation squared, νᵀ S⁻¹ ν with S = C P Cᵀ + R, passes a threshold.
 *
 * Pass it with the reading, `kf.update(y, C, R, {.max_nis = 11.34F})`, on KalmanFilter, ExtendedKalmanFilter, and
 * UnscentedKalmanFilter, and `obs.update(y, {.max_nis = 6.63F})` on a FixedGainObserver of a Kalman design, whose
 * innovation covariance is the design's. The error-state filters take it too: `update_innovation` of
 * ErrorStateKalmanFilter, every update of INSNavigator, and the `step` of ESKFOrientationFilter. So do the readings
 * of an arm's kinematics::SerialArmPoseFilter. The filter
 * forms the NIS before it applies any row of the reading, and a reading past the gate leaves the estimate and
 * the covariance as they were, with `last_status()` `rejected` and `nis()` the NIS that failed. For a reading
 * that fits the model the NIS is χ² with as many degrees of freedom as the reading has entries, so the
 * threshold is a quantile of that distribution: 6.63, 9.21, and 11.34 reject 1 % of good readings of 1, 2, and
 * 3 entries, and 10.83, 13.82, and 16.27 reject 0.1 %. An update without a gate
 * costs nothing for it.
 *
 * On a law it is an option of the design, `design::state_feedback(plant, kTs, cost, KalmanNoise{...}, InnovationGate{.max_nis = 6.63})`,
 * and of `design::mpc`, with a `KalmanNoise`, whose noise gives the innovation's covariance. The law's filter then
 * holds what the NIS takes, and every reading passes the gate, `step()`'s and `update(y)`'s. `update(y, {.max_nis = 9.0F})`
 * on that law puts one reading behind another threshold. A rejected reading costs that reading alone, as one that is
 * refused does: the law commands from the prediction, and its integrators hold for that tick.
 *
 * On `design::mhe` it is an option too, beside a `RecursiveArrival`, whose covariance weighs each reading:
 * `design::mhe<8>(plant, kTs, KalmanNoise{...}, RecursiveArrival{}, InnovationGate{.max_nis = 6.63})`. Every reading passes
 * the gate, and `update(y, gate)` puts one behind another threshold. The window goes on without a reading that is
 * rejected.
 *
 * @tparam T Scalar type
 */
template<typename T>
struct InnovationGate {
    using option_kind = kind::InnovationGate; ///< Design option kind

    T max_nis{0}; ///< The largest NIS taken, a χ² quantile for the reading's size, finite and > 0 (a gate that is not is refused)
};

/** @brief Deduce the gate's scalar from its threshold: `InnovationGate{.max_nis = 9.21F}`. */
template<typename T>
InnovationGate(T) -> InnovationGate<T>;

} // namespace design
} // namespace damp
