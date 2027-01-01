// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file observer_shape.hpp
 * @brief Gives the sizes of a Kalman filter or an observer in its C++ type, for the rare place where you write
 *        the type out yourself: `KalmanFilter<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, float>`.
 *
 * Most code never needs this. A design call works the sizes out from the plant and the options, and
 * `Law<kRes, T>`, `KalmanFilter kf{res}`, and `FixedGainObserver obs{res}` take them from its result. Where
 * you write the type out, name each size that is not 0:
 * @code
 * FixedGainObserver<ObserverShape{.nx = 3, .nu = 1, .ny = 1, .nd = 1}, float> obs{}; // assigned a design at start-up
 * @endcode
 * `runtime_t<decltype(res), float>` is often simpler: it is the same type, taken from the design's result
 * with no size written out.
 */

#include "damp/backend.hpp"
#include "damp/systems/detail/point_plant.hpp"

namespace damp {

/**
 * @brief Lists the sizes of a Kalman filter or an observer: its states, inputs, readings, and disturbances.
 *
 * The sizes are the filter model's: `nx` counts the plant's states, its delay states, and the
 * disturbance states, and `nu` the plant's inputs, then a MeasuredDisturbance's. Each field is named
 * where it is written, and a field left out is the design's without the option that sets it:
 * `KalmanFilter<ObserverShape{.nx = 3, .nu = 1, .ny = 1, .nd = 1}, float>` is a Kalman filter on two
 * plant states and an input disturbance, with noise on every state and every reading. A
 * `FixedGainObserver` reads no noise, so its shape leaves `nw` and `nv` out.
 *
 * A filter about an operating point names the plant the point is of (`nxp`, `nup`, and `nidp`),
 * so that its `set_operating_point` takes the plant's point and places it on the model.
 */
struct ObserverShape {
    size_t nx{};    ///< The filter's states: the plant's, its delay states, then the nd disturbance states
    size_t nu{};    ///< Inputs: the plant's, then a MeasuredDisturbance's
    size_t ny{};    ///< Readings
    size_t nw{nx};  ///< Process-noise inputs, the columns of G (default: one per state; a FixedGainObserver leaves it out)
    size_t nv{ny};  ///< Measurement-noise inputs, the columns of H (default: one per reading; a FixedGainObserver leaves it out)
    size_t nd{0};   ///< Disturbance states, last among the nx (0: none)
    size_t nxp{0};  ///< The plant's states, for a filter about an operating point: the plant the point is of (0: no point)
    size_t nup{0};  ///< The plant's inputs, before a MeasuredDisturbance's (a filter about a point; 0 without one)
    size_t nidp{0}; ///< The plant's input delay states per input (a filter about a point; 0 without one)

    /** @brief Returns the states of the filter's model before the disturbance: the plant's, then its delay states. */
    [[nodiscard]] constexpr size_t nxe() const { return nx - nd; }

    /** @brief Whether the filter runs about an operating point. */
    [[nodiscard]] constexpr bool about_point() const { return nxp > 0; }

    /** @brief Whether two shapes are the same. */
    [[nodiscard]] constexpr bool operator==(const ObserverShape&) const = default;
};

namespace detail {

/** @brief The plant a filter of the shape @p s runs about a point of (zeros without one): what places the point on its model (filter_point). */
[[nodiscard]] constexpr PointPlant point_plant(const ObserverShape& s) { return PointPlant{.states = s.nxp, .inputs = s.nup, .input_delays = s.nidp}; }

/** @brief The shape @p s about a point of the plant @p plant: its states, its inputs, and its input delay states per input. */
[[nodiscard]] constexpr ObserverShape observer_shape_about(ObserverShape s, const PointPlant& plant) {
    s.nxp = plant.states;
    s.nup = plant.inputs;
    s.nidp = plant.input_delays;
    return s;
}

/** @brief Whether the shapes @p a and @p b run about the same point: about none, or about a point of the same plant. */
[[nodiscard]] constexpr bool same_point(const ObserverShape& a, const ObserverShape& b) { return point_plant(a) == point_plant(b); }

/** @brief The shape of the FixedGainObserver of a design of the shape @p s: the same, the noise inputs left out, since it reads no noise. */
[[nodiscard]] constexpr ObserverShape fixed_gain_shape(const ObserverShape& s) {
    return ObserverShape{.nx = s.nx, .nu = s.nu, .ny = s.ny, .nd = s.nd, .nxp = s.nxp, .nup = s.nup, .nidp = s.nidp};
}

} // namespace detail

namespace design {
namespace detail {

using ::damp::detail::fixed_gain_shape;
using ::damp::detail::observer_shape_about;
using ::damp::detail::point_plant;

} // namespace detail
} // namespace design
} // namespace damp
