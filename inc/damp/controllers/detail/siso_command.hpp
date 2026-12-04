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
#include "damp/controllers/detail/law_detail.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {
namespace detail {

/**
 * @brief What every SISO law's structure says of its command and its design: which limits it holds,
 *        and whether its design was checked when the program was built
 *
 * The runtime holds both limits and checks its design at run time, the default. A `constexpr`
 * design's Law<kRes, T> and its ::Tunable take it from the design (siso_shape_of): a limit the
 * design leaves out (an InputLimits or InputRateLimits that bounds nothing, or none) is no code and
 * no RAM, and set_limits refuses to add it (false, nothing changed). Their design is checked where
 * the Law is declared, so valid() is true with no flag and no branch (Validity).
 */
struct SisoShape {
    bool input{true};      ///< The InputLimits' box on u
    bool input_rate{true}; ///< The InputRateLimits' box on u's rate, and its move a tick
    bool checked{false};   ///< A `constexpr` design's, checked where its Law is declared: valid() is true
};

/** @brief The shape of a `constexpr` design whose limits are @p lim (a SISO family's): the boxes that bound something, checked. */
template<typename Limits>
[[nodiscard]] constexpr SisoShape siso_shape_of(const Limits& lim) {
    return {.input = bounds_anything(lim.input), .input_rate = bounds_anything(lim.input_rate), .checked = true};
}

/** @brief Whether the law @p L holds a limit on its command: its holds_input_limit, or true for a law that does not say. */
template<typename L>
inline constexpr bool holds_input_limit_v = [] {
    if constexpr (requires { L::holds_input_limit; }) {
        return static_cast<bool>(L::holds_input_limit);
    } else {
        return true;
    }
}();

/** @brief Whether the law @p L holds a limit on its command's move: its holds_move_limit, or true for a law that does not say. */
template<typename L>
inline constexpr bool holds_move_limit_v = [] {
    if constexpr (requires { L::holds_move_limit; }) {
        return static_cast<bool>(L::holds_move_limit);
    } else {
        return true;
    }
}();

/**
 * @brief A `constexpr` SISO design's limits as constants of the type: what its Law<kRes, T>
 *        reads in place of limit members, in the runtime's scalar
 *
 * The command's box, its rate's box and the move a tick at the design's T_s, and the boxes of the
 * family's own memory where its result has one (a PID's integral, a PR's resonant sum, an ESC's
 * operating point; unbounded where it has none). A box the design leaves out stays unbounded, and
 * the law holds no clamp for it either (SisoShape). That Law has no set_limits: the limits are the
 * type's, as its gains are.
 *
 * @tparam Res A SISO design's result, `constexpr`
 * @tparam T   The runtime's scalar
 */
template<const auto& Res, typename T>
struct ConstantSisoLimits {
    static constexpr auto         design = Res.template as<T>(); ///< The design, in the runtime's scalar
    static constexpr Bounds<1, T> input = design.limits.input;   ///< The box on u (InputLimits)
    static constexpr Bounds<1, T> input_rate = [] {
        if constexpr (requires { design.limits.input_rate; }) {
            return design.limits.input_rate;
        } else {
            return Bounds<1, T>{};
        }
    }(); ///< The box on u's rate, per second (InputRateLimits)
    static constexpr Bounds<1, T> input_move = move_box(input_rate, design.Ts); ///< The box on one tick's move at T_s
    static constexpr Bounds<1, T> integral = [] {
        if constexpr (requires { design.limits.integral; }) {
            return design.limits.integral;
        } else {
            return Bounds<1, T>{};
        }
    }(); ///< A PID's I term's (AntiWindup::limits)
    static constexpr Bounds<1, T> resonant = [] {
        if constexpr (requires { design.limits.resonant; }) {
            return design.limits.resonant;
        } else {
            return Bounds<1, T>{};
        }
    }(); ///< A PR's resonant sum's (AntiWindup::limits)
    static constexpr Bounds<1, T> operating_point = [] {
        if constexpr (requires { design.limits.operating_point; }) {
            return design.limits.operating_point;
        } else {
            return Bounds<1, T>{};
        }
    }(); ///< An ESC's operating point's (OperatingPointLimits)
};

/** @brief Where a SISO law's limits are: members (void), the default. */
template<typename Gains>
struct fixed_limits {
    using type = void; ///< Members
};

/** @brief A `constexpr` design's Law's gain store names its limits' constants (ConstantSisoLimits): its Limits. */
template<typename Gains>
    requires requires { typename Gains::Limits; }
struct fixed_limits<Gains> {
    using type = typename Gains::Limits; ///< Constants of the type
};

/** @brief void where a SISO law's limits are members, else the constants of the type they are: its gain store's Limits (fixed_limits). */
template<typename Gains>
using fixed_limits_t = typename fixed_limits<Gains>::type;

/**
 * @brief A one-input law's command: the box on u, the box on its rate per second and on one tick's
 *        move at the law's period, the last command and the base of the next move
 *
 * Each tick the law hands its unclamped command u to @ref emit, which clamps it into u_prev plus
 * the move box, then into the input box, and records it: the command the law returns. The
 * fixed-rate tick, step(r, y), reads the move box formed once at the law's T_s (MoveLimit), where
 * the limit or the period was set; step(r, y, dt) hands its measured dt and forms its own,
 * input_rate·dt (move_bound), an unbounded end left unbounded. Where u_prev lies outside the input
 * box (after a limit change) the two boxes do not meet and the input box wins, as on an LQ law
 * (StateFeedbackCore) and an MPC. The law compares what emit returned with the u it asked for, so
 * its memory (an integral, resonators, a last section, an ESO) holds against the move limit as
 * against the input box, its own clamp as one reported after it: a PID's or a super-twisting
 * law's integral on the side @ref emit_with_side reads off that comparison, a PR's resonators on
 * the excess, a last section or an ESO on the value.
 *
 * u_prev, the base of the move, is the law's share of the input applied last tick: the command it
 * emitted, or, after a clamp downstream, what @ref applied records, u_sat − u_ff; after a
 * @ref hand_over, the u another source applied; 0 after construction and @ref reset, as an LQ law's
 * and an MPC's held input. The rate is in u's units per second, as an InputRateLimits is, and is
 * what input_rate() reads back; an unbounded end (∓max(), the default) is never passed, so no sum
 * with it is formed.
 *
 * Its storage is the boxes @p S holds and the last command: the input box; the rate box per second,
 * its move at T_s and the base of the next move. A box @p S leaves out is no member and no clamp,
 * reads back unbounded, and set() refuses one that bounds something. The runtime holds both, and a
 * law without a move limit there runs the same clamp with the move box unbounded: comparisons that
 * never pass. With @p Fixed (a `constexpr` design's Law, ConstantSisoLimits) the boxes are
 * constants of the type: no RAM for them, and no set().
 *
 * @tparam T     Scalar
 * @tparam S     The limits held (SisoShape): both on the runtime, a `constexpr` design's on its Law
 * @tparam Fixed void, the limits members; or the constants of the type they are (ConstantSisoLimits)
 */
template<typename T, SisoShape S = SisoShape{}, typename Fixed = void>
class SisoCommand {
    template<typename, SisoShape, typename>
    friend class SisoCommand;

    static constexpr bool kFixed = !damp::is_same_v<Fixed, void>; ///< The limits are constants of the type

public:
    static constexpr bool holds_input = S.input;           ///< The box on u is held
    static constexpr bool holds_input_rate = S.input_rate; ///< The box on u's rate is held

    constexpr SisoCommand() = default;

    /**
     * @brief The limits @p input on u and @p input_rate on its move, per second, over the law's
     *        period @p Ts [s], nothing emitted yet; a box @p S leaves out is not kept (admits says
     *        whether it bounds nothing), and with @p Fixed none is: they are the type's
     */
    constexpr SisoCommand(const Bounds<1, T>& input, const Bounds<1, T>& input_rate, T Ts) : input_(held_input(input)), rate_(held_rate(input_rate, Ts)) {}

    /**
     * @brief The same command in another scalar, at its law's period @p Ts in it: the limits (an
     *        unbounded end stays one), the move box formed again at @p Ts, the last command and the base
     */
    template<typename U, SisoShape R, typename F>
    constexpr SisoCommand(const SisoCommand<U, R, F>& o, T Ts)
        : input_(held_input(o.input().template as<T>())),
          rate_(held_rate(o.input_rate().template as<T>(), Ts)),
          last_(static_cast<T>(o.last())),
          base_(held_base(static_cast<T>(o.base()))) {}

    /** @brief The limits on u (unbounded where none is held). */
    [[nodiscard]] constexpr Bounds<1, T> input() const {
        if constexpr (!S.input) {
            return Bounds<1, T>{};
        } else if constexpr (kFixed) {
            return Fixed::input;
        } else {
            return input_;
        }
    }

    /** @brief The limits on u's rate, in u's units per second (unbounded where none is held). */
    [[nodiscard]] constexpr Bounds<1, T> input_rate() const {
        if constexpr (!S.input_rate) {
            return Bounds<1, T>{};
        } else if constexpr (kFixed) {
            return Fixed::input_rate;
        } else {
            return rate_.rate;
        }
    }

    /** @brief The limits on one tick's move at the law's period: input_rate()·T_s (unbounded where none is held). */
    [[nodiscard]] constexpr Bounds<1, T> input_move() const {
        if constexpr (!S.input_rate) {
            return Bounds<1, T>{};
        } else if constexpr (kFixed) {
            return Fixed::input_move;
        } else {
            return rate_.move;
        }
    }

    /** @brief The last command emitted, or the u the last hand_over recorded. */
    [[nodiscard]] constexpr T last() const { return last_; }

    /** @brief u_prev: the base of the next move, the law's share of the input applied last tick (the last command where no move limit is held). */
    [[nodiscard]] constexpr T base() const {
        if constexpr (S.input_rate) {
            return base_;
        } else {
            return last_;
        }
    }

    /** @brief Both limits are boxes: every end finite (∓max() for none), no lower end above its upper one. */
    [[nodiscard]] constexpr bool valid() const { return input().valid() && input_rate().valid(); }

    /** @brief Whether the boxes @p input and @p input_rate fit the limits held: each a box, and none bounding something where @p S leaves it out. */
    [[nodiscard]] static constexpr bool admits(const Bounds<1, T>& input, const Bounds<1, T>& input_rate) {
        return input.valid() && input_rate.valid() && (S.input || !bounds_anything(input)) && (S.input_rate || !bounds_anything(input_rate));
    }

    /**
     * @brief The limits @p input and @p input_rate, the move box formed at the law's period @p Ts,
     *        both or neither: refused (false, nothing changed) when either is not a box
     *        (Bounds::valid), or bounds something where the structure @p S leaves it out. Absent
     *        where the limits are constants of the type (@p Fixed).
     */
    [[nodiscard]] constexpr bool set(const Bounds<1, T>& input, const Bounds<1, T>& input_rate, T Ts)
        requires(!kFixed)
    {
        if (!admits(input, input_rate)) {
            return false;
        }
        // Each built, then moved in: a copy assignment's self-test compares addresses, which g++
        // cannot evaluate on a `constinit` law under construction.
        input_ = held_input(input);
        rate_ = held_rate(input_rate, Ts);
        return true;
    }

    /** @brief @p u clamped into the input box alone: what a track hands over from, the move's base being u itself. */
    [[nodiscard]] constexpr T saturate(T u) const {
        if constexpr (S.input) {
            return input().saturate(u);
        } else {
            return u;
        }
    }

    /**
     * @brief The fixed-rate command: @p u clamped into its move's box about u_prev at the law's
     *        period, input_rate·T_s formed when the limit was set, then into the input box, which
     *        wins where the two do not meet; recorded as the last command and the next base
     */
    [[nodiscard]] constexpr T emit(T u) {
        if constexpr (S.input_rate) {
            const Bounds<1, T> m = input_move();
            return record(moved(u, m.lower(0), m.upper(0)));
        } else {
            return record(u);
        }
    }

    /** @brief The command over a measured period @p h [s]: as emit(u), the move's box input_rate·h formed for it. */
    [[nodiscard]] constexpr T emit(T u, T h) {
        if constexpr (S.input_rate) {
            const Bounds<1, T> r = input_rate();
            return record(moved(u, move_bound(r.lower(0), h), move_bound(r.upper(0), h)));
        } else {
            static_cast<void>(h);
            return record(u);
        }
    }

    /**
     * @brief emit(@p u), and the side its clamps cut it from: read off the command against @p u, as
     *        damp::clamp_with_side reads one clamp's (upper where it came down, lower where up,
     *        none where it is u itself, bit for bit), the net side where the move's box and the
     *        input box both bind
     */
    [[nodiscard]] constexpr Clamped<T> emit_with_side(T u) { return with_side(emit(u), u); }

    /** @brief emit(@p u, @p h) and the side its clamps cut it from, as emit_with_side(@p u). */
    [[nodiscard]] constexpr Clamped<T> emit_with_side(T u, T h) { return with_side(emit(u, h), u); }

    /**
     * @brief The side a clamp after the law cut its last command from: @p u_sat against that
     *        command plus @p u_ff, as the caller summed them (an operand comparison: none where
     *        nothing after the law clamped)
     */
    [[nodiscard]] constexpr ClampSide side_after(T u_sat, T u_ff) const { return with_side(u_sat, last_ + u_ff).side; }

    /** @brief A clamp after the law: @p u_sat went out, @p u_ff of it added outside the law, so the next move is from u_sat − u_ff. */
    constexpr void applied(T u_sat, T u_ff) {
        if constexpr (S.input_rate) {
            base_ = u_sat - u_ff;
        } else {
            static_cast<void>(u_sat);
            static_cast<void>(u_ff);
        }
    }

    /** @brief Another source applied @p u (a track): the last command, and the base of the first move after it. */
    constexpr void hand_over(T u) {
        last_ = u;
        if constexpr (S.input_rate) {
            base_ = u;
        }
    }

    /** @brief Nothing emitted: the last command and the base 0. The limits stay. */
    constexpr void reset() {
        last_ = T{0};
        if constexpr (S.input_rate) {
            base_ = T{0};
        }
    }

private:
    using Input = maybe<S.input && !kFixed, Bounds<1, T>, OffSlot::siso_input>;             ///< The box on u, where held as a member
    using Rate = maybe<S.input_rate && !kFixed, MoveLimit<1, T>, OffSlot::siso_input_rate>; ///< The box on its rate and move, where held as a member
    using Base = maybe<S.input_rate, T, OffSlot::siso_move_base>;                           ///< The base of the next move, where a move limit is held

    /** @brief The box @p input as held: itself, or nothing where @p S leaves it out or it is a constant of the type. */
    [[nodiscard]] static constexpr Input held_input(const Bounds<1, T>& input) {
        if constexpr (S.input && !kFixed) {
            return input;
        } else {
            static_cast<void>(input);
            return Input{};
        }
    }

    /** @brief The rate box @p input_rate per second and its move at @p Ts as held, or nothing where @p S leaves them out or they are constants of the type. */
    [[nodiscard]] static constexpr Rate held_rate(const Bounds<1, T>& input_rate, T Ts) {
        if constexpr (S.input_rate && !kFixed) {
            return MoveLimit<1, T>(input_rate, Ts);
        } else {
            static_cast<void>(input_rate);
            static_cast<void>(Ts);
            return Rate{};
        }
    }

    /** @brief @p out, what clamps made of @p asked, and the side they cut it from (damp::clamp_side). */
    [[nodiscard]] static constexpr Clamped<T> with_side(T out, T asked) {
        return {out, damp::clamp_side(out, asked)};
    }

    /** @brief The base @p u as held, or nothing where no move limit is held. */
    [[nodiscard]] static constexpr Base held_base(T u) { return held_or_off<Base>(u); }

    /** @brief @p u with its move from u_prev clamped into [@p down, @p up] (an end never passed where it is unbounded). */
    [[nodiscard]] constexpr T moved(T u, T down, T up) const
        requires(S.input_rate)
    {
        T       out = u;
        const T move = u - base_; // an unbounded end is never passed, so no sum with ±max() is formed
        if (move > up) {
            out = base_ + up;
        } else if (move < down) {
            out = base_ + down;
        }
        return out;
    }

    /** @brief @p u clamped into the input box, recorded as the last command and the next base. */
    [[nodiscard]] constexpr T record(T u) {
        const T out = saturate(u);
        last_ = out;
        if constexpr (S.input_rate) {
            base_ = out;
        }
        return out;
    }

    [[no_unique_address]] Input input_{}; ///< The limits on u (InputLimits; default unbounded): none where S leaves them out or they are the type's
    [[no_unique_address]] Rate  rate_{};  ///< The limits on u's rate per second (InputRateLimits; default unbounded) and on one tick's move at T_s: none where S leaves them out or they are the type's
    T                           last_{};  ///< The last command emitted, or the u the last hand_over recorded
    [[no_unique_address]] Base  base_{};  ///< u_prev: the base of the next move, where a move limit is held
};

} // namespace detail
} // namespace damp
