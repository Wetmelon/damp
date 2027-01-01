// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file update_status.hpp
 * @brief Says what an estimator's last update did: UpdateStatus, the type of every last_status().
 */

#include "damp/backend.hpp"

namespace damp {

/**
 * @brief Says what an estimator's last update did: took the reading, refused it, or rejected it by a gate.
 *
 * Every estimator returns it from `last_status()`, and so does a law that runs on one. Refused or rejected,
 * the reading alone is lost: the estimate and a filter's covariance stay as predicted, and the law commands
 * from them.
 */
enum class [[nodiscard]] UpdateStatus : uint8_t {
    ok,       ///< The reading was taken (or no update has run since the filter was built or reset)
    refused,  ///< The filter not valid(), R not positive semidefinite, C P Cᵀ + R singular or past the scalar's range, or the reading not finite
    rejected, ///< The reading failed its InnovationGate: its NIS passed the threshold, and the estimate and the covariance are unchanged
};

} // namespace damp
