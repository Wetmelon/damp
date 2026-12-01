// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file siso_command.hpp
 * @brief A one-input law's command: its limits (InputLimits, InputRateLimits), the clamp of each
 *        tick's command into them, and the record of the last command and of the input applied,
 *        the base of the next move. Every SISO law holds one.
 */

#include "damp/backend.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {
namespace detail {

/**
 * @brief A one-input law's command: the box on u, the box on its rate per second, the last
 *        command and the base of the next move
 *
 * Each tick the law hands its unclamped command u and the tick's period h to @ref emit, which
 * clamps it into u_prev + input_rate·h, then into input, and records it: the command the law
 * returns. h is the law's T_s on step(r, y), the measured dt on step(r, y, dt); move_bound forms
 * each end's product, an unbounded end left unbounded. Where u_prev
 * lies outside the input box (after a limit change) the two boxes do not meet and the input box
 * wins, as on an LQ law (StateFeedbackCore) and an MPC. The law compares what emit returned with
 * the u it asked for, so its memory (an integral, resonators, a last section, an ESO) holds against
 * the move limit as against the input box, its own clamp as one reported after it.
 *
 * u_prev, the base of the move, is the law's share of the input applied last tick: the command it
 * emitted, or, after a clamp downstream, what @ref applied records, u_sat − u_ff; after a
 * @ref hand_over, the u another source applied; 0 after construction and @ref reset, as an LQ law's
 * and an MPC's held input. The rate is in u's units per second, as an InputRateLimits is, and is
 * what input_rate() reads back; an unbounded end (∓max(), the default) is never passed, so no sum
 * with it is formed.
 *
 * Its storage is the two boxes and two scalars: the rate box is stored per second, and each tick
 * multiplies it by h, which a measured dt needs anyway. A law without a move limit runs the same
 * clamp with the box unbounded: comparisons that never pass, and no product.
 *
 * @tparam T Scalar
 */
template<typename T>
class SisoCommand {
public:
    constexpr SisoCommand() = default;

    /** @brief The limits @p input on u and @p input_rate on its move, nothing emitted yet. */
    constexpr SisoCommand(const Bounds<1, T>& input, const Bounds<1, T>& input_rate) : input_(input), rate_(input_rate) {}

    /** @brief The same command in another scalar: the limits (an unbounded end stays one), the last command and the base. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr explicit SisoCommand(const SisoCommand<U>& o)
        : input_(o.input().template as<T>()), rate_(o.input_rate().template as<T>()), last_(static_cast<T>(o.last())), base_(static_cast<T>(o.base())) {}

    /** @brief The limits on u. */
    [[nodiscard]] constexpr const Bounds<1, T>& input() const { return input_; }

    /** @brief The limits on u's rate, in u's units per second. */
    [[nodiscard]] constexpr const Bounds<1, T>& input_rate() const { return rate_; }

    /** @brief The last command emitted, or the u the last hand_over recorded. */
    [[nodiscard]] constexpr T last() const { return last_; }

    /** @brief u_prev: the base of the next move, the law's share of the input applied last tick. */
    [[nodiscard]] constexpr T base() const { return base_; }

    /** @brief Both limits are boxes: every end finite (∓max() for none), no lower end above its upper one. */
    [[nodiscard]] constexpr bool valid() const { return input_.valid() && rate_.valid(); }

    /**
     * @brief The limits @p input and @p input_rate, both or neither: refused (false, nothing
     *        changed) when either is not a box (Bounds::valid)
     */
    [[nodiscard]] constexpr bool set(const Bounds<1, T>& input, const Bounds<1, T>& input_rate) {
        if (!input.valid() || !input_rate.valid()) {
            return false;
        }
        // Each copied, then moved in: a copy assignment's self-test compares addresses, which g++
        // cannot evaluate on a `constinit` law under construction.
        input_ = Bounds<1, T>(input);
        rate_ = Bounds<1, T>(input_rate);
        return true;
    }

    /** @brief @p u clamped into the input box alone: what a track hands over from, the move's base being u itself. */
    [[nodiscard]] constexpr T saturate(T u) const { return input_.saturate(u); }

    /**
     * @brief The command: @p u clamped into its move's box about u_prev over the period @p h [s],
     *        input_rate·h, then into the input box, which wins where the two do not meet; recorded
     *        as the last command and the next base
     */
    [[nodiscard]] constexpr T emit(T u, T h) {
        T       out = u;
        const T move = u - base_; // an unbounded end is never passed, so no sum with ±max() is formed
        const T up = move_bound(rate_.upper(0), h);
        const T down = move_bound(rate_.lower(0), h);
        if (move > up) {
            out = base_ + up;
        } else if (move < down) {
            out = base_ + down;
        }
        out = input_.saturate(out);
        last_ = out;
        base_ = out;
        return out;
    }

    /** @brief A clamp after the law: @p u_sat went out, @p u_ff of it added outside the law, so the next move is from u_sat − u_ff. */
    constexpr void applied(T u_sat, T u_ff) { base_ = u_sat - u_ff; }

    /** @brief Another source applied @p u (a track): the last command, and the base of the first move after it. */
    constexpr void hand_over(T u) {
        last_ = u;
        base_ = u;
    }

    /** @brief Nothing emitted: the last command and the base 0. The limits stay. */
    constexpr void reset() {
        last_ = T{0};
        base_ = T{0};
    }

private:
    Bounds<1, T> input_{};    ///< The limits on u (InputLimits; default unbounded)
    Bounds<1, T> rate_{};     ///< The limits on u's rate, per second (InputRateLimits; default unbounded)
    T            last_{T{0}}; ///< The last command emitted, or the u the last hand_over recorded
    T            base_{T{0}}; ///< u_prev: the base of the next move
};

} // namespace detail
} // namespace damp
