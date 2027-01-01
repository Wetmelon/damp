// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/design/trim.hpp"

/**
 * @file trim_types.hpp
 * @brief Defines what design::trim returns, TrimResult: the operating point it found.
 */

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/systems/operating_point.hpp"

namespace damp::design {

/** @brief Holds what `design::trim` found: the operating point it reached, its iteration count, and its status. */
template<size_t NX, size_t NU, size_t NY, typename T = double>
struct [[nodiscard]] TrimResult {
    OperatingPoint<NX, NU, NY, T> operating_point{};                   ///< x and u found, and y = h(x, u) there (no y without h); the last iterate where the status is not_converged
    size_t                        iterations{0};                       ///< Number of Levenberg–Marquardt iterations performed
    bool                          success{false};                      ///< True when status == DesignStatus::ok
    DesignStatus                  status{DesignStatus::not_converged}; ///< DesignStatus::ok, or the reason trimming failed

    /** @brief True when the trim succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same result in the scalar @p U. */
    template<typename U>
    constexpr TrimResult<NX, NU, NY, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

} // namespace damp::design
