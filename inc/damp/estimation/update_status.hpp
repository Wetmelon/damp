// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file update_status.hpp
 * @brief Says what an estimator's last update or a law's last tick did: UpdateStatus, the type of every last_status().
 */

#include "damp/backend.hpp"

namespace damp {

/**
 * @brief Says what an estimator's last update or a law's last tick did: taken, refused, or rejected
 *        by a gate.
 *
 * Every estimator and every SISO law returns it from `last_status()`. Refused or rejected, the
 * estimate, a filter's covariance, and a law's memory are unchanged.
 */
enum class [[nodiscard]] UpdateStatus : uint8_t {
    ok,       ///< The reading or the tick was taken (or none has run since the object was built or reset)
    refused,  ///< The object not valid(), or an argument not finite; on a filter also R not positive semidefinite, or C P Cᵀ + R singular or past the scalar's range
    rejected, ///< The reading failed its InnovationGate: its NIS passed the threshold, and the estimate and the covariance are unchanged
};

} // namespace damp
