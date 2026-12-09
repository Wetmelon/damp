// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private: a public header that exports it provides its names

/**
 * @file anti_windup.hpp
 * @brief Conditional integration against a clamp: the anti-windup the scalar laws with an
 *        integral share when no other is set
 */

#include "damp/backend.hpp"

namespace damp {
namespace detail {

/**
 * @brief Take back from @p state what its last step added, as far as a clamp cut the command
 *        off, and no further
 *
 * @p excess is u_sat − u_asked, negative when the command was clamped from above. A step that
 * pushed the command further past that limit is removed up to the excess, so the state stops
 * where the command meets the limit and never gives up what it held before the step: a jump of
 * another term through the limit does not reset it, as a short tracking time would. The state
 * enters the command with unit gain, so both are in the command's units.
 *
 * @param state  The integral
 * @param step   What the last tick added to it, reduced here by what is taken back: reports of
 *               a clamp take back no more than the step in all, but each takes up to its own
 *               excess, so a clamp is reported once
 * @param excess u_sat − u_asked
 *
 * @see "Advanced PID Control" (Åström & Hägglund, 2006), §3.5: conditional integration
 */
template<typename T>
constexpr void hold_against_clamp(T& state, T& step, T excess) {
    if (excess < T{0} && step > T{0}) {
        const T back = damp::min(step, -excess);
        state -= back;
        step -= back;
    } else if (excess > T{0} && step < T{0}) {
        const T back = damp::max(step, -excess);
        state -= back;
        step -= back;
    }
}

/**
 * @brief Hold @p state back toward @p base, its value before the last tick's step, as far as a clamp
 *        cut the command off from @p side, and no further
 *
 * The same conditional integration as the overload on a step, kept as the value it started from:
 * the step is state − base, so a report of a clamp reduces it by moving the state alone, and the
 * tick stores the base once where it stored the step. The clamp's side decides (where it compared
 * its operands, damp::clamp_with_side, or a back_calculate compared the input applied with the
 * command), and @p excess, u_sat − u_asked, only bounds what is taken back: a state that stepped
 * toward the side the command was cut from goes back toward its base by at most the excess, to
 * the base exactly where the excess covers the step.
 *
 * @param state  The integral
 * @param base   Its value before the last step: reports of a clamp take back no more than the step in all
 * @param side   The side the clamp cut the command from
 * @param excess u_sat − u_asked (negative from above), read where @p side is not none
 *
 * @see "Advanced PID Control" (Åström & Hägglund, 2006), §3.5: conditional integration
 */
template<typename T>
constexpr void hold_against_clamp(T& state, T base, ClampSide side, T excess) {
    if (side == ClampSide::upper && base < state) {
        state = damp::max(base, state + excess);
    } else if (side == ClampSide::lower && state < base) {
        state = damp::min(base, state + excess);
    }
}

} // namespace detail
} // namespace damp
