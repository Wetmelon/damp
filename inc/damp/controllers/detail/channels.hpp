// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file channels.hpp
 * @brief What a composite on a law with several commands or references holds for each of them: a value of its
 *        own type (detail::ChannelValues), and the limits and the record of its command (detail::ChannelCommands)
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/siso_command.hpp"
#include "damp/design/detail/limit_options.hpp"
#include "damp/detail/convert.hpp"
#include "damp/matrix/matrix_traits.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {
namespace detail {

// ---- a value for each channel ----------------------------------------------------------

/** @brief The @p I-th channel's value. */
template<size_t I, typename V>
struct ChannelSlot {
    V value{}; ///< The value

    constexpr ChannelSlot() = default;
    /** @brief From the value. */
    constexpr explicit ChannelSlot(const V& v) : value(v) {}

    /** @brief The value. */
    [[nodiscard]] constexpr V& get() { return value; }
    /** @brief The value. */
    [[nodiscard]] constexpr const V& get() const { return value; }
};

/** @brief A value that holds nothing: not stored, and made where it is used. */
template<size_t I, typename V>
    requires damp::is_empty_v<V>
struct ChannelSlot<I, V> {
    constexpr ChannelSlot() = default;
    /** @brief Nothing to take. */
    constexpr explicit ChannelSlot(const V& /*v*/) {}

    /** @brief The value. */
    [[nodiscard]] constexpr V get() const { return V{}; }
};

/** @brief One value for each channel, each of its own type: one that holds nothing takes no storage. */
template<typename Index, typename... V>
class ChannelSlots;

/** @brief The values over their indices. */
template<size_t... I, typename... V>
class ChannelSlots<damp::index_sequence<I...>, V...> : ChannelSlot<I, V>... {
    template<size_t J, typename W>
    static constexpr ChannelSlot<J, W>& slot(ChannelSlot<J, W>& s) {
        return s;
    }
    template<size_t J, typename W>
    static constexpr const ChannelSlot<J, W>& slot(const ChannelSlot<J, W>& s) {
        return s;
    }

public:
    constexpr ChannelSlots() = default;
    /** @brief From the values, in the channels' order. */
    constexpr explicit ChannelSlots(const V&... v) : ChannelSlot<I, V>(v)... {}

    /** @brief The @p J-th channel's: a reference, or by value one that holds nothing. */
    template<size_t J>
    [[nodiscard]] constexpr decltype(auto) at() {
        return slot<J>(*this).get();
    }
    /** @brief The @p J-th channel's, read only. */
    template<size_t J>
    [[nodiscard]] constexpr decltype(auto) at() const {
        return slot<J>(*this).get();
    }

    /** @brief The same in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr auto as() const {
        return ChannelSlots<damp::index_sequence<I...>, damp::remove_cvref_t<decltype(damp::as<U>(damp::declval<const V&>()))>...>{damp::as<U>(at<I>())...};
    }

    /** @brief The values, for a name that holds them (feed_constants). */
    [[nodiscard]] constexpr damp::tuple<V...> law_values() const { return damp::tuple<V...>{at<I>()...}; }
};

/** @brief One value for each channel, of the types @p V. */
template<typename... V>
using ChannelValues = ChannelSlots<damp::make_index_sequence<sizeof...(V)>, V...>;

/** @brief Whether @p V is a ChannelValues. */
template<typename V>
inline constexpr bool is_channel_values = false;
/** @brief One is. */
template<typename Index, typename... V>
inline constexpr bool is_channel_values<ChannelSlots<Index, V...>> = true;

/** @brief What @p v holds for the @p I-th channel: its value there (ChannelValues), its entry (a ColVec), or @p v itself, on a law with one channel. */
template<size_t I, typename V>
[[nodiscard]] constexpr decltype(auto) at_channel(V& v) {
    using Held = damp::remove_cvref_t<V>;
    if constexpr (is_channel_values<Held>) {
        return v.template at<I>();
    } else if constexpr (MatrixLike<Held>) {
        return (v(I));
    } else {
        static_assert(I == 0, "at_channel: a law with one channel.");
        return (v);
    }
}

/** @brief The part of @p part for the @p I-th channel: that of a design::per_channel or of its runtime, or @p part itself on a law with one channel. */
template<size_t I, typename Part>
[[nodiscard]] constexpr decltype(auto) part_of_channel(Part& part) {
    if constexpr (requires { part.template part<I>(); }) {
        return part.template part<I>();
    } else {
        static_assert(I == 0, "part_of_channel: a part for one channel.");
        return (part);
    }
}

/** @brief The box of the @p i-th channel of @p b, alone. */
template<size_t N, typename T>
[[nodiscard]] constexpr Bounds<1, T> channel_box(const Bounds<N, T>& b, size_t i) {
    Bounds<1, T> out{};
    out.lower(0) = b.lower(i);
    out.upper(0) = b.upper(i);
    return out;
}

// ---- the commands of a law with several --------------------------------------------------

/** @brief The limits of the @p I-th command of a `constexpr` design as constants of the type, from the whole design's (ConstantSisoLimits), as its SisoCommand reads them; void where they are members. */
template<typename Fixed, size_t I>
struct ChannelLimits {
    static constexpr auto actuator = channel_box(Fixed::design.limits.actuator, I);           ///< The box on the command (ActuatorLimits)
    static constexpr auto actuator_rate = channel_box(Fixed::design.limits.actuator_rate, I); ///< The box on its rate, per second (ActuatorRateLimits)
    static constexpr auto actuator_move = move_box(actuator_rate, Fixed::design.Ts);          ///< The box on one tick's move
};

/** @brief ChannelLimits, or void where the limits are members, @p Fixed void. */
template<typename Fixed, size_t I>
struct channel_limits {
    using type = ChannelLimits<Fixed, I>; ///< Constants of the type
};

/** @brief Members. */
template<size_t I>
struct channel_limits<void, I> {
    using type = void; ///< Members
};

/**
 * @brief The commands of a law with several, as a SisoCommand is of a law with one: a SisoCommand for each, their
 *        limits, last commands, and moves read and set as vectors
 *
 * @tparam T     Scalar
 * @tparam Shape The limits held, on every command
 * @tparam Fixed void, the limits members; or the constants of the type they are (ConstantSisoLimits)
 * @tparam Index The commands' indices
 */
template<typename T, SisoShape Shape, typename Fixed, typename Index>
class ChannelCommands;

/** @brief The commands over their indices. */
template<typename T, SisoShape Shape, typename Fixed, size_t... I>
class ChannelCommands<T, Shape, Fixed, damp::index_sequence<I...>> {
    static constexpr size_t N = sizeof...(I); ///< The commands
    using Vector = ColVec<N, T>;              ///< One entry per command
    template<size_t J>
    using One = SisoCommand<T, Shape, typename channel_limits<Fixed, J>::type>; ///< The J-th command's

    ChannelValues<One<I>...> one_{}; ///< Each command's limits and record

public:
    /** @brief Whether the box of the option kind @p Kind is held. */
    template<typename Kind>
    static constexpr bool holds = One<0>::template holds<Kind>;

    constexpr ChannelCommands() = default;

    /** @brief The limits @p actuator and @p actuator_rate, per second, over the period @p Ts [s], nothing emitted yet, as SisoCommand's. */
    constexpr ChannelCommands(const Bounds<N, T>& actuator, const Bounds<N, T>& actuator_rate, T Ts)
        : one_(One<I>{channel_box(actuator, I), channel_box(actuator_rate, I), Ts}...) {}

    /** @brief Both limits (unbounded where none is held). */
    [[nodiscard]] constexpr CommandLimits<T, N> limits() const {
        CommandLimits<T, N> out{};
        (place(out.actuator, I, one_.template at<I>().actuator()), ...);
        (place(out.actuator_rate, I, one_.template at<I>().actuator_rate()), ...);
        return out;
    }

    /** @brief The limits on one tick's move. */
    [[nodiscard]] constexpr Bounds<N, T> actuator_move() const {
        Bounds<N, T> out{};
        (place(out, I, one_.template at<I>().actuator_move()), ...);
        return out;
    }

    /** @brief The limits given, on every command or on none: false, nothing changed, where one of them is refused (SisoCommand::set). */
    [[nodiscard]] constexpr bool set(const Bounds<N, T>& actuator, const Bounds<N, T>& actuator_rate, T Ts)
        requires damp::is_same_v<Fixed, void>
    {
        if (!(One<I>::admits(channel_box(actuator, I), channel_box(actuator_rate, I)) && ...)) {
            return false;
        }
        return (one_.template at<I>().set(channel_box(actuator, I), channel_box(actuator_rate, I), Ts) && ...);
    }

    /** @brief @p u clamped into the actuator boxes alone. */
    [[nodiscard]] constexpr Vector saturate(const Vector& u) const { return Vector{one_.template at<I>().saturate(u(I))...}; }

    /** @brief The commands @p u clamped into the limits, and recorded. */
    [[nodiscard]] constexpr Vector emit(const Vector& u) { return Vector{one_.template at<I>().emit(u(I))...}; }

    /** @brief The last commands emitted, or those the last hand_over recorded. */
    [[nodiscard]] constexpr Vector last() const { return Vector{one_.template at<I>().last()...}; }

    /** @brief Whether one of them is at a limit. */
    [[nodiscard]] constexpr bool saturated() const { return (one_.template at<I>().saturated() || ...); }

    /** @brief A clamp after the law: @p u_sat went out, @p u_ff of it added outside the law. */
    constexpr void applied(const Vector& u_sat, const Vector& u_ff) { (one_.template at<I>().applied(u_sat(I), u_ff(I)), ...); }

    /** @brief Another source applied @p u. */
    constexpr void hand_over(const Vector& u) { (one_.template at<I>().hand_over(u(I)), ...); }

    /** @brief Nothing emitted. */
    constexpr void reset() { (one_.template at<I>().reset(), ...); }

private:
    /** @brief The box @p one in the @p i-th channel of @p all. */
    static constexpr void place(Bounds<N, T>& all, size_t i, const Bounds<1, T>& one) {
        all.lower(i) = one.lower(0);
        all.upper(i) = one.upper(0);
    }
};

/** @brief What a composite holds of the @p N commands it returns: a SisoCommand on a law with one, else a ChannelCommands. */
template<size_t N, typename T, SisoShape Shape, typename Fixed>
struct command_record {
    using type = ChannelCommands<T, Shape, Fixed, damp::make_index_sequence<N>>; ///< Several
};

/** @brief One. */
template<typename T, SisoShape Shape, typename Fixed>
struct command_record<1, T, Shape, Fixed> {
    using type = SisoCommand<T, Shape, Fixed>; ///< One
};

} // namespace detail

namespace design::detail {
using ::damp::detail::at_channel; // a result's number for each command
using ::damp::detail::part_of_channel;
} // namespace design::detail

} // namespace damp
