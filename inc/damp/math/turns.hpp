// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file turns.hpp
 * @brief Holds an angle in turns on an integer count: TurnPhase within one turn, MultiTurn across many, and the step both take.
 *
 * An angle integrated from a speed should not be a float. Each addition to one rounds, and at
 * 10 kHz the roundings of a float phase add up to about 4e-7 turn per revolution, 0.4 turn after
 * 10⁶ revolutions, in turns and radians alike; -ffast-math deletes the compensation that would
 * recover them. Here the angle is an integer count of 2⁻³² turn. Adding a step is an integer addition: it
 * wraps by overflow, it is exact, and no floating-point flag changes it. What is left is the
 * rounding of the step itself, at most 2⁻³³ turn per tick, plus the error of the speed it is formed
 * from.
 *
 * @code
 * TurnPhase<float>     theta{};                                       // an oscillator's or a rotor's angle
 * constexpr TurnStep   kStep{50.0 * 1e-4};                            // 50 turns/s at 10 kHz, converted once
 * theta += kStep;                                                     // each tick
 * theta += TurnStep{speed * kTs};                                     // or from a speed in turns/s each tick
 * const auto [s, c] = sincos_turns(theta.electrical(kPolePairs));     // the electrical angle's sine and cosine
 * @endcode
 *
 * `encoder/` counts in a SplitReal, in turns or any other unit. A MultiTurn converts to one and back,
 * `shaft.split()` and `MultiTurn{position}`; an AxisPosition's `periods()` is such a position, and a
 * PhaseUnwrapper takes a TurnPhase. An angle is in [−½, ½) turn on both sides.
 *
 * @see SplitReal for an exact count with a floating-point remainder in any other unit
 */

#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/math/split_real.hpp"

namespace damp {

/**
 * @brief An angle increment as an integer count of 2⁻³² turn, the step TurnPhase and MultiTurn take
 *
 * Formed from turns, a speed in turns/s times the sample time, rounded once to the nearest count.
 * A constant speed converts once, in double at compile time; a measured one each tick, which
 * costs no library call on a single-precision FPU.
 */
struct TurnStep {
    int64_t count{0}; ///< [2⁻³² turn]

    constexpr TurnStep() = default;

    /**
     * @brief From @p turns, any number of them, rounded to the nearest 2⁻³² turn
     *
     * A step that is not finite, or of 2³⁰ turns or more, is no increment: the count is 0.
     */
    template<typename T>
        requires damp::is_floating_point_v<T>
    constexpr explicit TurnStep(T turns) {
        if (!damp::isfinite(turns) || !(damp::abs(turns) < T{1073741824})) {
            return;
        }
        // The whole turns and the rest apart, each within an int32, so neither needs an int64
        // conversion, a library call on a Cortex-M. The rest is exact, in [−½, ½]; ½ is 2³¹ counts,
        // one past int32, so it is taken as −½ of the next turn.
        const T whole = detail::nearbyint(turns);
        const T rest = detail::nearbyint((turns - whole) * T{4294967296});
        const T carry = (rest >= T{2147483648}) ? T{1} : T{0};
        count = (int64_t{static_cast<int32_t>(whole + carry)} * 4294967296) + static_cast<int32_t>(rest - (carry * T{4294967296}));
    }

    [[nodiscard]] constexpr TurnStep operator-() const { return from_count(static_cast<int64_t>(uint64_t{0} - static_cast<uint64_t>(count))); }

    /** @brief Adds two steps, wrapping as the count does. */
    [[nodiscard]] friend constexpr TurnStep operator+(TurnStep a, TurnStep b) { return from_count(static_cast<int64_t>(static_cast<uint64_t>(a.count) + static_cast<uint64_t>(b.count))); }
    /** @brief Subtracts a step, wrapping as the count does. */
    [[nodiscard]] friend constexpr TurnStep operator-(TurnStep a, TurnStep b) { return a + -b; }

    /** @brief @p n steps, exact: a ratio that is not whole scales the turns the step is formed from. */
    /** @brief Multiplies a step by a whole number of ticks. */
    template<typename I>
        requires damp::is_integral_v<I>
    [[nodiscard]] friend constexpr TurnStep operator*(TurnStep step, I n) {
        return from_count(static_cast<int64_t>(static_cast<uint64_t>(step.count) * static_cast<uint64_t>(n)));
    }
    /** @brief Multiplies a step by a whole number of ticks. */
    template<typename I>
        requires damp::is_integral_v<I>
    [[nodiscard]] friend constexpr TurnStep operator*(I n, TurnStep step) {
        return step * n;
    }

    /** @brief From a count of 2⁻³² turn, as it is. */
    [[nodiscard]] static constexpr TurnStep from_count(int64_t count_in) {
        TurnStep step{};
        step.count = count_in;
        return step;
    }

    /** @brief Compares two steps exactly, count for count. */
    [[nodiscard]] friend constexpr bool operator==(const TurnStep&, const TurnStep&) = default;
};

/**
 * @brief An angle on one turn as a uint32 count of 2⁻³² turn, wrapping by overflow
 *
 * The phase of an oscillator, a rotor, or a PLL. Adding a TurnStep is one integer addition, exact for
 * any number of ticks. As SplitReal, it is an affine type: the difference of two phases is a plain
 * @p T in turns, and a phase plus a step is a phase.
 *
 * @tparam T Scalar type the angle reads out as (float on target); @ref as gives the same count in another
 */
template<typename T = float>
struct TurnPhase {
    uint32_t count{0}; ///< [2⁻³² turn] The angle in [−½, ½) turn as a two's complement int32

    constexpr TurnPhase() = default;

    /** @brief From @p turns, any finite angle, its whole turns dropped (0 for ±Inf or NaN). */
    constexpr explicit TurnPhase(T turns) : count(damp::isfinite(turns) ? static_cast<uint32_t>(TurnStep{turns - detail::nearbyint(turns)}.count) : 0U) {}

    /** @brief From a count of 2⁻³² turn: an n-bit absolute encoder's reading is `count << (32 - n)`. */
    [[nodiscard]] static constexpr TurnPhase from_count(uint32_t count_in) {
        TurnPhase phase{};
        phase.count = count_in;
        return phase;
    }

    /** @brief The angle in turns, in [−½, ½), one closer to ½ than @p T resolves reading as ½. */
    [[nodiscard]] constexpr T turns() const { return static_cast<T>(static_cast<int32_t>(count)) * static_cast<T>(0x1p-32); }

    /** @brief The same angle, read out in @p U: `theta.as<double>()` for a double sine, or a difference from a double phase. */
    template<typename U>
    [[nodiscard]] constexpr TurnPhase<U> as() const {
        return TurnPhase<U>::from_count(count);
    }

    /** @brief The electrical angle of a machine with @p pole_pairs: the phase times the pole pairs, exact, wrapped to one turn. */
    [[nodiscard]] constexpr TurnPhase electrical(uint32_t pole_pairs) const { return from_count(count * pole_pairs); }

    constexpr TurnPhase& operator+=(TurnStep step) {
        count += static_cast<uint32_t>(step.count); // modular: whole turns drop out
        return *this;
    }
    constexpr TurnPhase& operator-=(TurnStep step) { return *this += -step; }

    /** @brief Advances a phase by a step, wrapping at one turn. */
    [[nodiscard]] friend constexpr TurnPhase operator+(TurnPhase phase, TurnStep step) { return phase += step; }
    /** @brief Moves a phase back by a step, wrapping at one turn. */
    [[nodiscard]] friend constexpr TurnPhase operator-(TurnPhase phase, TurnStep step) { return phase -= step; }

    /** @brief The signed difference @p a − @p b the short way round, in turns, in [−½, ½) as turns(). */
    [[nodiscard]] friend constexpr T operator-(TurnPhase a, TurnPhase b) { return from_count(a.count - b.count).turns(); }

    /** @brief Compares two phases exactly, count for count. */
    [[nodiscard]] friend constexpr bool operator==(const TurnPhase&, const TurnPhase&) = default;
};

/**
 * @brief Sine and cosine of a TurnPhase, {sin(2πθ), cos(2πθ)}
 *
 * The quadrant is the count's top bits and the remainder an integer, so the reduction is exact and
 * needs no floating-point rounding step. The remainder's rounding to T adds to sincos_turns(T)'s error:
 * 8.8e-8 in float, against its 7.2e-8. Exactly 0 and ±1 at each quarter turn. A platform with trig hardware overrides MathBackend\<T\>::sincos_phase.
 */
template<typename T>
constexpr damp::pair<T, T> sincos_turns(TurnPhase<T> phase) {
    if (damp::is_constant_evaluated()) {
        const auto sc = detail::sincos_phase<T>(phase.count);
        return {sc.sin, sc.cos};
    }
    return MathBackend<T>::sincos_phase(phase.count);
}

/**
 * @brief An angle over many turns as an int64 count of 2⁻³² turn: exact over ±2³¹ turns
 *
 * A shaft's or a joint's angle from home. The whole turns and the TurnPhase of the last one are the
 * count's two halves, so phase() costs nothing and the resolution is the same at any number of
 * turns. Past ±2³¹ turns the count wraps, as a hardware counter does, and differences stay right
 * across the wrap. As SplitReal, an affine type: the difference of two angles is a plain @p T in
 * turns, and an angle plus a step is an angle.
 *
 * @tparam T Scalar type the angle reads out as (float on target); @ref as gives the same count in another
 */
template<typename T = float>
struct MultiTurn {
    int64_t count{0}; ///< [2⁻³² turn]

    constexpr MultiTurn() = default;

    /** @brief From @p turns, rounded to 2⁻³² turn (0 for an angle that is not finite, or of 2³⁰ turns or more). */
    constexpr explicit MultiTurn(T turns) : count(TurnStep{turns}.count) {}

    /** @brief From a position in turns, an AxisPosition's periods() or a PhaseUnwrapper's: rounded to 2⁻³² turn, its whole turns modulo 2³². */
    constexpr explicit MultiTurn(const SplitReal<T>& turns) : count(static_cast<int64_t>((static_cast<uint64_t>(turns.whole) << 32U) + static_cast<uint64_t>(TurnStep{turns.frac}.count))) {}

    /** @brief From a count of 2⁻³² turn. */
    [[nodiscard]] static constexpr MultiTurn from_count(int64_t count_in) {
        MultiTurn angle{};
        angle.count = count_in;
        return angle;
    }

    /** @brief The angle on its last turn, exact. */
    [[nodiscard]] constexpr TurnPhase<T> phase() const { return TurnPhase<T>::from_count(static_cast<uint32_t>(count)); }

    /**
     * @brief The angle in turns as whole turns and a remainder, the whole turns exact at any angle
     *
     * `AxisPosition<float>{.counts = shaft.split()}` is an axis whose count is a turn.
     */
    [[nodiscard]] constexpr SplitReal<T> split() const {
        const auto rest = static_cast<int32_t>(static_cast<uint32_t>(count));
        return {(count >> 32) + (rest < 0 ? 1 : 0), static_cast<T>(rest) * static_cast<T>(0x1p-32)};
    }

    /** @brief The same angle, read out in @p U. */
    template<typename U>
    [[nodiscard]] constexpr MultiTurn<U> as() const {
        return MultiTurn<U>::from_count(count);
    }

    /** @brief The angle in turns as one number. Lossy for large angles; prefer differences. */
    [[nodiscard]] constexpr T turns() const {
        const auto rest = static_cast<int32_t>(static_cast<uint32_t>(count));
        const auto below = static_cast<int32_t>(count >> 32);
        // Each half an int32: no int64 conversion. With a negative rest the whole turns are below + 1,
        // 2³¹ at the top of the count and so one past int32: −(~below) is that sum without the overflow.
        const int32_t sign = rest >> 31; // −1 or 0: a select without a branch
        const T       whole = static_cast<T>(below ^ sign) * static_cast<T>(sign | 1);
        return whole + (static_cast<T>(rest) * static_cast<T>(0x1p-32));
    }

    constexpr MultiTurn& operator+=(TurnStep step) {
        count = static_cast<int64_t>(static_cast<uint64_t>(count) + static_cast<uint64_t>(step.count)); // modular: no signed overflow
        return *this;
    }
    constexpr MultiTurn& operator-=(TurnStep step) { return *this += -step; }

    /** @brief Advances an angle by a step, carrying whole turns. */
    [[nodiscard]] friend constexpr MultiTurn operator+(MultiTurn angle, TurnStep step) { return angle += step; }
    /** @brief Moves an angle back by a step, carrying whole turns. */
    [[nodiscard]] friend constexpr MultiTurn operator-(MultiTurn angle, TurnStep step) { return angle -= step; }

    /** @brief The difference @p a − @p b in turns: exact before the one rounding to @p T. */
    [[nodiscard]] friend constexpr T operator-(MultiTurn a, MultiTurn b) {
        return from_count(static_cast<int64_t>(static_cast<uint64_t>(a.count) - static_cast<uint64_t>(b.count))).turns();
    }

    /** @brief Compares two angles exactly, turns and count. */
    [[nodiscard]] friend constexpr bool operator==(const MultiTurn&, const MultiTurn&) = default;
};

} // namespace damp
