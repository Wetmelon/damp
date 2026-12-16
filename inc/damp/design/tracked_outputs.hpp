// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file tracked_outputs.hpp
 * @brief The outputs a law holds at y_ref: the TrackedOutputs option
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"

namespace damp {

namespace design {

/**
 * @brief Lists the outputs a law holds at y_ref through its steady-state target, whichever way it
 *        takes their offset out.
 *
 * `TrackedOutputs{0}` lists them, in that order (the references y_ref follow it). Left out, the law is
 * a regulator and takes no y_ref. A law takes it with or without a filter.
 *
 * The target is the model's: x* = Nₓ·y_ref, u* = Nᵤ·y_ref. A model error or a constant disturbance
 * leaves an offset; integral action (an LQI, an LQGI) or a disturbance model (an LQG or an
 * MPC) removes it. An MPC's QP still weighs every output,
 * those it does not list toward C·x*. Beside it, an IntegralAction and a disturbance model each act
 * on every output it lists, or on the ones their own .outputs lists, none in both lists: an output
 * neither acts on is tracked in feedforward alone. It does not compile with a
 * list longer than the plant's inputs, or as TrackedOutputs{} on a plant with more outputs than
 * inputs: a steady state holds at most one output per input. An index past the plant's outputs or
 * listed twice is refused with DesignStatus::bad_output_lists.
 *
 * NZ is the count listed, `TrackedOutputs{0, 2}` (or `TrackedOutputs{{0, 2}}`, @ref outputs in its
 * braces); `TrackedOutputs{}` is every measured output.
 *
 * @see "Feedback Control of Dynamic Systems" (Franklin, Powell & Emami-Naeini), the reference
 *      input of state-space design (N_x, N_u)
 *
 * @tparam NZ Outputs held at y_ref, listed in @ref outputs (0: every measured output)
 */
template<size_t NZ = 0>
struct TrackedOutputs {
    static constexpr size_t listed = NZ;      ///< The outputs listed
    using option_kind = kind::TrackedOutputs; ///< Its kind of design option
    size_t outputs[NZ]{};                     ///< Indices of the measured outputs held at y_ref, each once, in order: y_ref follows it (left out: every measured output)
};

/** @brief Every measured output held at y_ref: no list. */
template<>
struct TrackedOutputs<0> {
    static constexpr size_t listed = 0;       ///< None: every measured output
    using option_kind = kind::TrackedOutputs; ///< Its kind of design option
};

/** @brief TrackedOutputs{0, 2}: NZ from the indices, as Poles{…} takes its count. */
template<typename I, typename... Rest>
    requires(damp::is_integral_v<I> && (damp::is_integral_v<Rest> && ...))
TrackedOutputs(I, Rest...) -> TrackedOutputs<1 + sizeof...(Rest)>;
/** @brief TrackedOutputs{{0, 2}} and TrackedOutputs{.outputs = {0, 2}}: NZ from the braces. */
template<size_t NZ>
TrackedOutputs(size_t (&&)[NZ]) -> TrackedOutputs<NZ>;

} // namespace design

} // namespace damp
