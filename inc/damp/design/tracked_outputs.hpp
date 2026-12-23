// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file tracked_outputs.hpp
 * @brief Picks the outputs a law holds at y_ref: the TrackedOutputs option.
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"

namespace damp {

namespace design {

/**
 * @brief Gives a law a y_ref without integral action or a disturbance model, or picks which outputs
 *        y_ref covers.
 *
 * A law takes a `y_ref` when one of its options says which outputs it covers: this one, an
 * `IntegralAction`, or a disturbance model. With none of them it is a regulator: it ticks with
 * `step(x)` and has no `step(y_ref, x)`. The other two cover the outputs in their own `.outputs`,
 * or every output, so a design needs `TrackedOutputs` in two cases:
 * - To track in feedforward alone: an LQR, an LQG, or an MPC with nothing to remove the offset.
 * - To track more outputs than an `IntegralAction` or a disturbance model acts on.
 *
 * `TrackedOutputs{0}` and `TrackedOutputs{0, 2}` list plant outputs by zero-based index, and
 * `y_ref` follows the list's order. `TrackedOutputs{}` is every measured output. A law takes it
 * with or without a filter.
 *
 * The law holds the listed outputs through the model's steady-state target, `x* = Nₓ·y_ref` and
 * `u* = Nᵤ·y_ref`, the reference input of a textbook state-space design: the law
 * `u = u* − K·(x − x*)` is MATLAB® users' precompensator `Nbar = Nᵤ + K·Nₓ` on `y_ref`, formed
 * from the model (`StateFeedbackResult::reference_gain()`). A model error or a constant
 * disturbance leaves an offset. An `IntegralAction`
 * (LQI, LQGI) or a disturbance model (LQG, MPC) removes it, on every tracked output or on the ones
 * its own `.outputs` lists. In a design with both, each lists its own outputs and no output is in
 * both lists. An output that neither acts on is tracked in feedforward alone. An MPC's QP still
 * weights every plant output, and pulls the ones not listed here toward `C·x*`.
 *
 * A steady state holds at most one output per input. A list longer than the plant's inputs does not
 * compile, and neither does `TrackedOutputs{}` on a plant with more outputs than inputs. An index
 * out of range or listed twice is refused with `DesignStatus::bad_index_lists`.
 *
 * `NZ` is deduced from the list, `TrackedOutputs{0, 2}` or `TrackedOutputs{{0, 2}}`.
 *
 * @code
 * // A DC motor: x = [angle, speed], u = voltage, y = angle
 * constexpr double kTs = 0.001; // [s]
 * constexpr StateSpace motor{
 *     .A = Matrix{{0.0, 1.0}, {0.0, -20.0}},
 *     .B = Matrix{{0.0}, {200.0}},
 *     .C = Matrix{{1.0, 0.0}},
 * };
 * // An LQR on the measured state that holds the angle at angle_ref, in feedforward alone
 * static constexpr auto kLqr = design::state_feedback(motor, kTs, design::LQRCost{.Q = diag(100.0, 0.01), .R = 0.1},
 *                                                     design::TrackedOutputs{0});
 * static constinit Law<kLqr, float> law;
 * float motor_tick(float angle_ref, const ColVec<2, float>& x) {
 *     return law.step(angle_ref, x); // u* − K·(x − x*), with x* and u* from angle_ref
 * }
 * @endcode
 *
 * The guide compares the ways to hold `y_ref` (docs/guide.md, "LQR with TrackedOutputs, or LQI").
 *
 * @see "Feedback Control of Dynamic Systems" (Franklin, Powell & Emami-Naeini, 2019), the
 *      reference input of state-space design (N_x, N_u)
 *
 * @tparam NZ Number of outputs held at y_ref (0: every measured output)
 */
template<size_t NZ = 0>
struct TrackedOutputs {
    static constexpr size_t listed = NZ;      ///< Number of listed outputs
    using option_kind = kind::TrackedOutputs; ///< Design option kind
    size_t outputs[NZ]{};                     ///< Zero-based indices of the measured outputs held at y_ref, each once; y_ref follows their order (left out: every measured output)
};

/** @brief Holds every measured output at y_ref: no list. */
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
