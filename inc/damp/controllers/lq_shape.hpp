// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file lq_shape.hpp
 * @brief Gives the sizes of an LQ controller in its C++ type, for the rare place where you write the type
 *        out yourself: `LQR<LqShape{.nx = 2, .nu = 1}, float>`.
 *
 * Most code never needs this. A design call works the sizes out from the plant and the options, and
 * `Law<kRes, T>`, `LQR law{res}`, and `StateFeedback law{res}` take them from its result. Where you write
 * the type out, name each size that is not 0:
 * @code
 * LQI<LqShape{.nx = 2, .nu = 1, .ni = 1, .ny = 1}, float> law{}; // assigned a design at start-up
 * @endcode
 * `runtime_t<decltype(res), float>` is often simpler: it is the same type, taken from the design's result
 * with no size written out.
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
 * @brief Lists the sizes of an LQ controller, such as its states, inputs, and integrators, and its optional
 *        features.
 *
 * Each field is named where it is written, and a field left out is the design's without the option
 * that sets it: `LQI<LqShape{.nx = 2, .nu = 1, .ni = 1, .ny = 1}, float>` is an LQI on two states that
 * integrates one output, with no TrackedOutputs.
 *
 * `nd` repeats the disturbance states of the law's filter, which its type names too: the limits
 * read it, `detail::StateFeedbackLimits` taking the limits' sizes alone (`nx`, `nu`, `ni`, `nd`,
 * and `ndu`), and the law and its result refuse a shape whose `nd` is not their filter's. An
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
    Holds  parts{Holds::none}; ///< What the law holds beyond its gains: `Holds::handover`, the fade of the mismatch after a track (a Handover)

    /** @brief Names the design it comes from: `LqFamily::adrc` for design::adrc's, which only ADRC runs, else design::state_feedback's. */
    LqFamily family{LqFamily::state_feedback};

    /** @brief Returns the states of the law's model: the plant's, then the input delay states. */
    [[nodiscard]] constexpr size_t nxl() const { return nx + (nid * nu); }

    /** @brief Returns the states the gain reads: the law's model's, then the integrators. */
    [[nodiscard]] constexpr size_t nk() const { return nxl() + ni; }

    /** @brief Returns the size of y_ref: the held outputs, or one per integrator (0: a regulator). */
    [[nodiscard]] constexpr size_t nr() const { return (nz > 0) ? nz : ni; }

    /** @brief Whether two shapes are the same. */
    [[nodiscard]] constexpr bool operator==(const LqShape&) const = default;
};

namespace detail {

/**
 * @brief The sizes of the limits of an LQ law of the shape @p S: its states, inputs, integrators,
 *        disturbance states, and moves, the rest left out, so that the laws whose limits have the
 *        same sizes take the same StateFeedbackLimits.
 */
template<LqShape S>
inline constexpr LqShape lq_limits_shape = LqShape{.nx = S.nx, .nu = S.nu, .ni = S.ni, .nd = S.nd, .ndu = S.ndu};

} // namespace detail

namespace design::detail {
using ::damp::detail::lq_limits_shape;
} // namespace design::detail

} // namespace damp
