// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file nmpc_shape.hpp
 * @brief Lists the sizes that a nonlinear MPC is made of, each one named: the template argument of NMPC and of
 *        design::NMPCResult.
 */

#include "damp/backend.hpp"

namespace damp {

/**
 * @brief Lists the sizes of a nonlinear MPC: its states, inputs, horizon, and limits.
 *
 * `runtime_t<decltype(res), float>` names a design's runtime with no size written out.
 */
struct NMPCShape {
    size_t nx{};   ///< States
    size_t nu{};   ///< Inputs
    size_t np{};   ///< Prediction horizon [steps]
    size_t nuc{0}; ///< Inputs with limits: nu with an ActuatorLimits (0: none)
    size_t ndu{0}; ///< Inputs with a limit on their rate: nu with an ActuatorRateLimits (0: none)
    size_t nxc{0}; ///< States with limits, a StateLimits' (0: none)

    /** @brief Returns the rows that one step has in the QP. */
    [[nodiscard]] constexpr size_t rows() const { return nuc + ndu + nxc; }

    /** @brief Returns the QP's variables: a correction of each input at every step, and the slack of the limits on the states. */
    [[nodiscard]] constexpr size_t variables() const { return (nu * np) + (nxc > 0 ? 1 : 0); }

    /** @brief Whether two shapes are the same. */
    [[nodiscard]] constexpr bool operator==(const NMPCShape&) const = default;
};

} // namespace damp
