// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/design/riccati.hpp"

/**
 * @file riccati_types.hpp
 * @brief The solver of a DARE by name, DareMethod, which dare() takes
 */

#include "damp/backend.hpp"

namespace damp {

/** @brief Selects the solver `dare()` uses. */
enum class DareMethod : uint8_t {
    Auto, ///< SDA when R > 0, QZ when R is singular or SDA fails, then Newton steps from the solution for Q = 0
    SDA,  ///< Structure-preserving doubling: needs R > 0
    QZ,   ///< Ordered generalized Schur form of the extended symplectic pencil: R ≥ 0
};

} // namespace damp
