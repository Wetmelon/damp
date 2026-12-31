// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file holds.hpp
 * @brief Names the parts a runtime holds beyond its gains, which its design's options switch on:
 *        `PIController<float, Holds::point>`.
 *
 * A runtime's type says what it holds, so an option a design leaves out costs its runtime nothing. A
 * declaration deduces it (`PIController law{res}`, `Law<kRes, T>`), and one that cannot, such as the
 * return type of a function that designs at start-up, names the parts with `|`:
 * @code
 * PIController<float, Holds::point> oven_law(const StepLog& log); // a PI about the step test's point
 * @endcode
 */

#include "damp/backend.hpp"
#include "damp/detail/parts.hpp"

namespace damp {

/**
 * @brief Lists the parts a runtime holds beyond its gains, each switched on by an option of its design;
 *        combine them with `|`.
 */
enum class Holds : uint16_t {
    none = 0,                    ///< The gains and the memory alone
    point = 1U << 0,             ///< An operating point (an OperatingPoint option or a linearized plant): readings, references, and commands absolute, deviations inside
    handover = 1U << 1,          ///< A Handover's fade, from the input applied after a track() to the law's own command
    recursive_arrival = 1U << 2, ///< An MHE's arrival covariance, which the tick propagates (a RecursiveArrival)
    start_covariance = 1U << 3,  ///< The P₀ that covariance starts from (an InitialCovariance), in place of P∞
    innovation_gate = 1U << 4,   ///< An MHE's gate, and the covariance at the newest sample that it weighs each reading with (an InnovationGate)
};

namespace detail {

/** @brief Holds is a set of parts (detail/parts.hpp). */
template<>
inline constexpr bool is_parts<Holds> = true;

} // namespace detail

using detail::operator|; // Holds::point | Holds::handover, found beside Holds

} // namespace damp
