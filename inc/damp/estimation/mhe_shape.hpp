// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file mhe_shape.hpp
 * @brief Gives the sizes of a moving-horizon estimator in its C++ type, for the rare place where you write the
 *        type out yourself: `MHE<MheShape{.nx = 2, .nu = 1, .ny = 1, .nh = 8}, float>`.
 *
 * Most code never needs this. A design call works the sizes out from the plant, the window, and the
 * options, and `Law<kRes, T>` and `MHE estimator{res}` take them from its result. Where you write the type
 * out, name each size that is not 0:
 * @code
 * MHE<MheShape{.nx = 2, .nu = 1, .ny = 1, .nh = 8, .nxc = 1}, float> estimator{}; // assigned a design at start-up
 * @endcode
 * `runtime_t<decltype(res), float>` is often simpler: it is the same type, taken from the design's result
 * with no size written out.
 */

#include "damp/backend.hpp"
#include "damp/detail/parts.hpp"
#include "damp/holds.hpp" // IWYU pragma: export (MheShape{…, .parts = Holds::point})

namespace damp {

/**
 * @brief Says who holds an MHE's input delay states: the runtime, which records the inputs applied, or the
 *        window, which estimates them.
 *
 * The states of an InputDelay are the inputs applied over the last NID periods. The runtime knows them, so
 * it holds them and the window reads them as inputs, at no cost to the QP. An InputDisturbance on a delayed
 * input adds d to u on its way through them, so they are unknown and the window estimates them.
 * design::mhe picks it from its options, and a declaration deduces it (`MHE estimator{res}`).
 */
enum class InputDelayStates : uint8_t {
    held,      ///< The runtime holds them and the window reads them as inputs (every design but an InputDisturbance on a delayed input)
    estimated, ///< The window estimates them, after the plant's states (an InputDisturbance on a delayed input)
};

/**
 * @brief Lists the sizes of a moving-horizon estimator, such as its states, readings, and window, and its
 *        optional features.
 *
 * Each field is named where it is written, and a field left out is the design's without the option
 * that sets it: `MHE<MheShape{.nx = 2, .nu = 1, .ny = 1, .nh = 8, .nd = 1, .nxc = 1}, float>` is an
 * MHE on two states over a window of 9 that estimates one disturbance state and bounds one state.
 *
 * The estimate is on the design's model, [x; v; late readings; d]: `nxl()` is the plant with its input
 * delay states, `nxe()` the model before the disturbance, and `nxk()` the whole, what `MHE::state()`
 * returns. Each window state holds `nxw()` of them, the ones the window estimates.
 */
struct MheShape {
    size_t           nx{};                          ///< Plant states
    size_t           nu{};                          ///< Plant inputs u
    size_t           ny{};                          ///< Outputs
    size_t           nh{};                          ///< Estimation horizon [samples]: the window holds nh + 1 states, nh ≥ 1
    size_t           nd{0};                         ///< Disturbance states of a disturbance model, last in each window state (0: none)
    size_t           nm{0};                         ///< Measured-disturbance inputs after u, a MeasuredDisturbance's (0: none)
    size_t           nid{0};                        ///< Input delay states per input, an InputDelay's: nid·nu states after the plant's (0: none)
    size_t           nod{0};                        ///< Delay states per output of a late reading, an OutputDelay's (0: none)
    size_t           nxc{0};                        ///< States with limits, a StateLimits' (0: none, no rows)
    size_t           ndc{nd};                       ///< Disturbance states with rows on d̂: nd, or 0 on the Law of a `constexpr` design without a DisturbanceLimits
    InputDelayStates delay{InputDelayStates::held}; ///< Who holds the input delay states: the runtime, or the window where an InputDisturbance adds d to them
    Holds            parts{Holds::none};            ///< What the estimator holds beyond its window: `Holds::point`, an operating point, `Holds::recursive_arrival`, a RecursiveArrival's covariance, `Holds::start_covariance`, the P₀ it starts from, and `Holds::innovation_gate`, an InnovationGate

    /** @brief Returns the plant's states and its input delay states: where the late readings' states start on the model. */
    [[nodiscard]] constexpr size_t nxl() const { return nx + (nid * nu); }

    /** @brief Returns the late readings' delay states, nod per output. */
    [[nodiscard]] constexpr size_t nxr() const { return nod * ny; }

    /** @brief Returns the states of the model before the disturbance: the plant's, the input delay states, then the late readings'. */
    [[nodiscard]] constexpr size_t nxe() const { return nxl() + nxr(); }

    /** @brief Returns the filter's states, the model [x; v; late readings; d]: what `MHE::state()` returns. */
    [[nodiscard]] constexpr size_t nxk() const { return nxe() + nd; }

    /** @brief Whether the runtime holds the input delay states (false: the window estimates them). */
    [[nodiscard]] constexpr bool holds_input_delay() const { return delay == InputDelayStates::held; }

    /**
     * @brief Returns the input delay states the runtime holds, the inputs applied over the last nid
     *        periods (0 where the window estimates them).
     */
    [[nodiscard]] constexpr size_t nxd() const { return holds_input_delay() ? (nid * nu) : 0; }

    /**
     * @brief Returns the states the window estimates at each sample: the model's but the input
     *        delay states the runtime holds, and the late readings' past the first of each output,
     *        which are earlier window states' readings.
     */
    [[nodiscard]] constexpr size_t nxw() const { return nxk() - nxd() - ((nod > 1) ? ((nod - 1) * ny) : 0); }

    /** @brief Returns the inputs the runtime takes, [u; d]: u, then the measured disturbance. */
    [[nodiscard]] constexpr size_t nut() const { return nu + nm; }

    /** @brief Returns the inputs the window reads, [u; d; v]: the runtime's, then the input delay states it holds. */
    [[nodiscard]] constexpr size_t nuw() const { return nut() + nxd(); }

    /** @brief Whether the estimator runs about an operating point. */
    [[nodiscard]] constexpr bool about_point() const { return detail::has(parts, Holds::point); }

    /** @brief Whether the estimator propagates its arrival covariance each tick, a RecursiveArrival's (false: the arrival's weight is the design's). */
    [[nodiscard]] constexpr bool recursive_arrival() const { return detail::has(parts, Holds::recursive_arrival); }

    /** @brief Whether the design gave the covariance the arrival starts from, an InitialCovariance's P₀ (false: P∞). */
    [[nodiscard]] constexpr bool start_covariance() const { return detail::has(parts, Holds::start_covariance); }

    /** @brief Whether every reading passes a gate, the design's InnovationGate. */
    [[nodiscard]] constexpr bool gated() const { return detail::has(parts, Holds::innovation_gate); }

    /** @brief Returns the states of the filter whose covariance the gate weighs a reading with: the model's but the input delay states the runtime holds. */
    [[nodiscard]] constexpr size_t nxg() const { return nxk() - nxd(); }

    /** @brief Whether two shapes are the same. */
    [[nodiscard]] constexpr bool operator==(const MheShape&) const = default;
};

namespace detail {

/**
 * @brief The sizes of the limits of an MHE of the shape @p S: its bounded states and its disturbance
 *        states, the rest left out, so that the estimators whose limits have the same sizes (the Law and
 *        the ::Dense of one design) hold the same MHELimits.
 */
template<MheShape S>
inline constexpr MheShape mhe_limits_shape = MheShape{.nd = S.nd, .nxc = S.nxc};

/** @brief The sizes of the limits an MHE of the shape @p S holds rows for: its bounded states, and d̂ where it has rows on it. */
template<MheShape S>
inline constexpr MheShape mhe_held_limits_shape = MheShape{.nd = S.ndc, .nxc = S.nxc};

/** @brief The shape @p s with rows on @p ndc disturbance states: an MHE's rows on every one of d̂, or on none. */
[[nodiscard]] constexpr MheShape with_disturbance_rows(MheShape s, size_t ndc) {
    s.ndc = ndc;
    return s;
}

} // namespace detail

namespace design {
namespace detail {

using ::damp::detail::mhe_held_limits_shape;

} // namespace detail
} // namespace design
} // namespace damp
