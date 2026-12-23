// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file lq_shape.hpp
 * @brief Names the sizes of an LQ law and the parts it holds, as one value:
 *        `LQR<LqShape{.nx = 2, .nu = 1}, float>`.
 *
 * A design call fills the shape of its `design::StateFeedbackResult` from the plant and the
 * options, and `StateFeedback law{res}`, `LQR law{res}`, and `Law<kRes, T>` deduce it. A type
 * written out names each size it sets, and leaves out the rest:
 * @code
 * LQI<LqShape{.nx = 2, .nu = 1, .ni = 1, .ny = 1}, float> law{}; // assigned a design at start-up
 * @endcode
 * `runtime_t<decltype(res), float>` names the same runtime from a result's type, with no shape
 * written out.
 */

#include "damp/backend.hpp"
#include "damp/holds.hpp" // IWYU pragma: export (LqShape{…, .parts = Holds::handover})

namespace damp {

/**
 * @brief Names the design an LQ law comes from, which picks the name that runs it: `LQR`, `LQI`,
 *        `LQG`, and `LQGI` run `design::state_feedback`'s, and `ADRC` runs `design::adrc`'s.
 */
enum class LqFamily : uint8_t {
    state_feedback, ///< design::state_feedback: LQR, LQI, LQG, or LQGI, by its options
    adrc,           ///< design::adrc: ADRC, which reports its last command as every SISO law does
};

/**
 * @brief Names the sizes of an LQ law and what it holds beyond its gains: the shape of a
 *        `design::StateFeedbackResult` and of the `StateFeedback` that runs it.
 *
 * Each field is named where it is written, and a field left out is the design's without the option
 * that sets it: `LQI<LqShape{.nx = 2, .nu = 1, .ni = 1, .ny = 1}, float>` is an LQI on two states that
 * integrates one output, with no TrackedOutputs.
 *
 * `nd` repeats the disturbance states of the law's filter, which its type names too: the limits
 * read it, `detail::StateFeedbackLimits` taking the limits' sizes alone (`nx`, `nu`, `ni`, `nd`,
 * `ndu`, and `nc`), and the law and its result refuse a shape whose `nd` is not their filter's. An
 * LQG with a disturbance model written out names it in both shapes:
 * `LQG<LqShape{.nx = 1, .nu = 1, .nz = 1, .nd = 1}, FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1, .nd = 1}, double>, double>`.
 */
struct LqShape {
    size_t nx{};               ///< Plant states
    size_t nu{};               ///< Inputs
    size_t ni{0};              ///< Integrators (0: none)
    size_t ny{nx};             ///< Measured outputs: a filter's readings, or those the integrators read through C on a measured state
    size_t nz{0};              ///< Outputs held at y_ref by the steady-state target (0: none)
    size_t nid{0};             ///< Input delay states per input, nid·nu states after the plant's (0: none)
    size_t nd{0};              ///< The filter's disturbance states, d̂ beside x̂, with a disturbance model (0: none)
    size_t nm{0};              ///< Measured-disturbance inputs (0: none)
    size_t ndu{0};             ///< Inputs with a move limit: nu with an ActuatorRateLimits (0: none)
    size_t nyp{0};             ///< The operating point's outputs, the plant's ny, for a design about one (0: none)
    size_t nc{1};              ///< The demand limit's caps: 1 for a DemandLimit or none, more for nested DemandLimits
    Holds  parts{Holds::none}; ///< What the law holds beyond its gains: `Holds::handover`, the fade of the mismatch after a track (a Handover)

    /** @brief The design it comes from: `LqFamily::adrc` for design::adrc's, which only ADRC runs, else design::state_feedback's. */
    LqFamily family{LqFamily::state_feedback};

    /** @brief The law's model: the plant's states, then the input delay states. */
    [[nodiscard]] constexpr size_t nxl() const { return nx + (nid * nu); }

    /** @brief The gain's state: the law's model, then the integrators. */
    [[nodiscard]] constexpr size_t nk() const { return nxl() + ni; }

    /** @brief The size of y_ref: the held outputs, or one per integrator (0: a regulator). */
    [[nodiscard]] constexpr size_t nr() const { return (nz > 0) ? nz : ni; }

    /** @brief Whether two shapes are the same. */
    [[nodiscard]] constexpr bool operator==(const LqShape&) const = default;
};

namespace detail {

/**
 * @brief The sizes of the limits of an LQ law of the shape @p S: its states, inputs, integrators,
 *        disturbance states, moves, and demand caps, the rest left out, so that the laws whose
 *        limits have the same sizes take the same StateFeedbackLimits.
 */
template<LqShape S>
inline constexpr LqShape lq_limits_shape = LqShape{.nx = S.nx, .nu = S.nu, .ni = S.ni, .nd = S.nd, .ndu = S.ndu, .nc = S.nc};

} // namespace detail

namespace design::detail {
using ::damp::detail::lq_limits_shape;
} // namespace design::detail

} // namespace damp
