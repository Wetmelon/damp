// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file holds.hpp
 * @brief Says in a controller's C++ type which optional features it has, for the rare place where you write
 *        the type out yourself.
 *
 * Most code never needs this: `Law<kRes, float>` and `PIDController law{res}` get the type from the design.
 *
 * In a few places C++ needs the type written out, such as the return type of a function. There the type has
 * to say which optional features the design uses, because a feature that is left out takes no memory. A plain
 * PI is a `PIController<float>`, and one that works about an operating point is a
 * `PIController<float, Holds::point>`:
 * @code
 * // A PI tuned from a step test on an oven: it works about the power and the temperature that the test started from
 * PIController<float, Holds::point> oven_law(const StepLog& log);
 * @endcode
 * Join two features with `|`: `Holds::point | Holds::handover`.
 */

#include "damp/backend.hpp"
#include "damp/detail/parts.hpp"

namespace damp {

/**
 * @brief Lists the optional features that a controller's or an estimator's type can name, each with the
 *        design option that gives it.
 */
enum class Holds : uint16_t {
    none = 0,                    ///< No optional feature
    point = 1U << 0,             ///< Works about an operating point, on absolute readings and commands (an OperatingPoint option, or a linearized plant)
    handover = 1U << 1,          ///< Fades back to its own command after another source drove the actuator (a Handover)
    recursive_arrival = 1U << 2, ///< An MHE that updates the covariance of its oldest state on every tick (a RecursiveArrival)
    start_covariance = 1U << 3,  ///< An MHE that starts from a covariance you gave (an InitialCovariance)
    innovation_gate = 1U << 4,   ///< An MHE that rejects an outlier reading (an InnovationGate)
};

namespace detail {

/** @brief Holds is a set of parts (detail/parts.hpp). */
template<>
inline constexpr bool is_parts<Holds> = true;

} // namespace detail

using detail::operator|; // Holds::point | Holds::handover, found beside Holds

} // namespace damp
