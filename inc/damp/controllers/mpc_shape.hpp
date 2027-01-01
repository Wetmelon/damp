// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file mpc_shape.hpp
 * @brief Gives the sizes of an MPC in its C++ type, for the rare place where you write the type out yourself:
 *        `MPC<MPCShape{.nx = 2, .nu = 1, .ny = 1, .np = 10, .nc = 4, .nz = 1}, float>`.
 *
 * Most code never needs this. A design call works the sizes out from the plant, the horizons, and the
 * options, and `Law<kRes, T>` and `MPC law{res}` take them from its result. Where you write the type out,
 * name each size that is not 0:
 * @code
 * MPC<MPCShape{.nx = 2, .nu = 1, .ny = 1, .np = 15, .nc = 5, .nz = 1}, float> law{}; // assigned a design at start-up
 * @endcode
 * `runtime_t<decltype(res), float>` is often simpler: it is the same type, taken from the design's result
 * with no size written out.
 */

#include "damp/backend.hpp"
#include "damp/detail/parts.hpp"
#include "damp/holds.hpp" // IWYU pragma: export (MPCShape{…, .parts = Holds::point})

namespace damp {

/**
 * @brief Lists the sizes of an MPC, such as its states, inputs, horizons, and limited outputs, and its
 *        optional features.
 *
 * Each field is named where it is written, and a field left out is the design's without the option
 * that sets it: `MPC<MPCShape{.nx = 2, .nu = 1, .ny = 1, .np = 10, .nc = 4, .nz = 1, .nyc = 1}, float>`
 * is an MPC on two states over 10 steps and 4 moves that holds its output at y_ref and bounds it,
 * on the measured state.
 *
 * The disturbances have one name each: `nd` the disturbance states a filter estimates, `nm` the
 * inputs a MeasuredDisturbance measures, and `ndm()` the two together, the channels [d̂; d] of the QP
 * and the target.
 */
struct MPCShape {
    size_t nx{};               ///< Plant states
    size_t nu{};               ///< Inputs
    size_t ny{};               ///< Outputs the QP predicts and weights: every row of the plant's C
    size_t np{};               ///< Prediction horizon [steps]
    size_t nc{};               ///< Control horizon [moves], 1 ≤ nc ≤ np
    size_t nz{0};              ///< Outputs held at y_ref (0: a regulator, which takes no y_ref)
    size_t nd{0};              ///< Disturbance states the filter estimates, a disturbance model's (0: none)
    size_t nm{0};              ///< Measured-disturbance inputs, a MeasuredDisturbance's (0: none)
    size_t nmp{0};             ///< Measured-disturbance inputs a tick takes ahead, over the horizon: nm with a DisturbancePreview (0: d is held over it)
    size_t nid{0};             ///< Input delay states per input, nid·nu states after the plant's (0: none)
    size_t nuc{nu};            ///< Inputs with limits held: nu, or 0 on the Law of a `constexpr` design without an ActuatorLimits
    size_t ndu{0};             ///< Inputs with a move limit: nu with an ActuatorRateLimits (0: none)
    size_t nyc{0};             ///< Outputs with limits, an OutputLimits' (0: none)
    size_t nxc{0};             ///< States with limits, a StateLimits' (0: none)
    size_t ncl{0};             ///< Limits on combinations of signals, a CoupledLimits' (0: none)
    size_t nclp{0};            ///< Points of the horizon each of those holds at: nc, np, or np + 1 (detail::coupled_points; 0: none)
    size_t nui{0};             ///< Inputs that take integer values, an IntegerInputs' (0: none)
    size_t nh{0};              ///< Moves held as a HoldSteps says: nc with one (0: each for one period, the last to the horizon's end)
    size_t nt_max{0};          ///< Rows held for the terminal set, the room an `InvariantSet<N>` names (0: none)
    Holds  parts{Holds::none}; ///< What the law holds beyond its QP: `Holds::point`, an operating point (an OperatingPoint, or a linearization as the plant)

    /** @brief Returns the states of the law's model: the plant's, then the input delay states. */
    [[nodiscard]] constexpr size_t nxl() const { return nx + (nid * nu); }

    /** @brief Returns the disturbance channels [d̂; d] of the QP and the target: the nd estimated, then the nm measured. */
    [[nodiscard]] constexpr size_t ndm() const { return nd + nm; }

    /** @brief Whether the law runs about an operating point. */
    [[nodiscard]] constexpr bool about_point() const { return detail::has(parts, Holds::point); }

    /** @brief Whether two shapes are the same. */
    [[nodiscard]] constexpr bool operator==(const MPCShape&) const = default;
};

} // namespace damp
