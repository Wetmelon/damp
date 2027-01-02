// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file flexible_mode.hpp
 * @brief Describes a lightly damped mode by its natural frequency and its damping ratio: what a ring-down
 *        fits and design::input_shaper leaves at rest.
 */

#include "damp/detail/convert.hpp"

namespace damp::design {

/**
 * @struct FlexibleMode
 * @brief Describes a second-order mode that vibrates, by its natural frequency and its damping ratio.
 *
 * `design::fit_ring_down` fits one to a recorded free vibration, and `design::input_shaper` shapes a
 * command that leaves it at rest.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct FlexibleMode {
    T omega_n{T{0}};       ///< Natural frequency ωn [rad/s] (> 0): √(k/m) of a mass on a spring, √(g/L) of a load on a cable
    T damping_ratio{T{0}}; ///< Damping ratio ζ ∈ [0, 1): 0, left out, is an undamped mode

    /** @brief Returns the same mode in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr FlexibleMode<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

} // namespace damp::design
