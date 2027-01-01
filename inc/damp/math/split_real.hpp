// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file damp/math/split_real.hpp
 * @brief Keeps a number that grows without bound, such as a distance, as an integer and a fraction, so that it does not lose resolution.
 *
 * `SplitReal` is `MultiTurn`'s idea in any unit: an exact count of whole units and a fraction of
 * one. An encoder counts in it, periods of a scale or turns of a shaft (`AxisPosition`,
 * `PhaseUnwrapper`), and so can odometry in metres or energy in joules, where a `float` total would
 * stop taking small steps.
 *
 * @par Example
 * @code
 * SplitReal<float>       odometer{};             // metres travelled
 * odometer += 1e-4f;                             // each tick: 0.1 mm, at the same resolution at any distance
 * const SplitReal<float> start = odometer;
 * odometer += 2.5f;
 * const float            leg = odometer - start; // 2.5 m, a plain float
 * @endcode
 */

#include "damp/backend.hpp"
#include "damp/math/math.hpp" // damp::floor, damp::ceil, damp::abs, damp::isfinite

namespace damp {

/**
 * @brief Holds a real number as an exact integer part and a floating-point remainder.
 *
 * For quantities that accumulate small steps over a large range: a multi-turn shaft
 * angle (turns), a multi-period encoder or linear-scale position (periods), odometry
 * (metres), metered energy (joules over decades). A plain float keeps relative
 * precision, so it loses absolute resolution every time the value doubles — and once
 * the total dwarfs the step, adding the step changes nothing. Here the integer part
 * is exact and the remainder stays in [−0.5, 0.5), so the resolution is the
 * remainder's (≈6·10⁻⁸ units for float) whatever the magnitude, up to ±2⁶³ units
 * (the integer part wraps modulo 2⁶⁴ past that, like a hardware counter).
 *
 * It is an affine type, like a time point: the difference of two values is a plain
 * @c T, and a value plus a @c T is a value. Keep differences, not values, in vectors
 * and filter states — estimators hold their state relative to an anchor and
 * controllers work on errors — so the type never needs to be a matrix element. A
 * difference is exact while the two values are within 2²⁴ units (float) of each other.
 *
 * The remainder's range matches a wrapped angle in turns: for a rotary axis counted
 * in turns, @c frac is the single-turn angle.
 *
 * A plain @c T converts implicitly (no information is lost, as float → double), so a
 * reference or setpoint near zero can be written as a number. It is deliberately not an
 * aggregate: brace elision would otherwise let `{0, v, t}` fill @c whole and @c frac of
 * a SplitReal member from a struct's later fields.
 *
 * @tparam T Scalar type of the remainder (float on target).
 */
template<typename T = float>
struct SplitReal {
    int64_t whole{0}; ///< Exact integer part.
    T       frac{0};  ///< Remainder, in [−0.5, 0.5).

    constexpr SplitReal() noexcept = default;

    /** @brief Splits a plain value into its integer part and remainder; implicit, since nothing is lost. */
    constexpr SplitReal(T value) noexcept : frac(value) { normalize(); } // NOLINT(google-explicit-constructor)

    /** @brief Makes a value of an integer part and a remainder of any size, normalized. */
    constexpr SplitReal(int64_t whole_in, T frac_in) noexcept : whole(whole_in), frac(frac_in) { normalize(); }

    /** @brief Returns the value as one number: lossy for large magnitudes, so prefer differences. */
    [[nodiscard]] constexpr T value() const { return static_cast<T>(whole) + frac; }

    /** @brief Adds a step in place, carrying whole units into the integer part. */
    constexpr SplitReal& operator+=(T step) {
        frac += step;
        normalize();
        return *this;
    }
    /** @brief Subtracts a step in place, borrowing whole units from the integer part. */
    constexpr SplitReal& operator-=(T step) { return *this += -step; }

    /** @brief Adds a step, carrying whole units into the integer part. */
    [[nodiscard]] friend constexpr SplitReal operator+(SplitReal r, T step) { return r += step; }
    /** @brief Subtracts a step, borrowing whole units from the integer part. */
    [[nodiscard]] friend constexpr SplitReal operator-(SplitReal r, T step) { return r -= step; }

    /** @brief Returns the difference @p a − @p b as a plain number. */
    [[nodiscard]] friend constexpr T operator-(const SplitReal& a, const SplitReal& b) {
        // Modular difference: defined for any two values (a signed subtraction could overflow).
        const auto dw = static_cast<int64_t>(static_cast<uint64_t>(a.whole) - static_cast<uint64_t>(b.whole));
        return static_cast<T>(dw) + (a.frac - b.frac);
    }

    /** @brief Compares two values exactly, part for part. */
    [[nodiscard]] friend constexpr bool operator==(const SplitReal&, const SplitReal&) = default;

    /** @brief Returns the same value with its remainder in @p U. */
    template<typename U>
    [[nodiscard]] constexpr SplitReal<U> as() const {
        return {whole, static_cast<U>(frac)};
    }

private:
    /** @brief Moves whole units out of the remainder so it lands in [−0.5, 0.5). */
    constexpr void normalize() {
        // A step this large is not an accumulation; leave it rather than cast an
        // out-of-range float to an integer (undefined behaviour). NaN and ±Inf are left too,
        // tested on the bit pattern: under -ffast-math a comparison may assume them away.
        constexpr T limit = static_cast<T>(int64_t{1} << 62);
        if (!damp::isfinite(frac) || !(damp::abs(frac) < limit)) {
            return;
        }
        // Exact split: frac − trunc(frac) rounds nothing for either sign, and the single fold
        // (r ∓ 1 with |r| in [0.5, 1)) is exact, so the value never moves and the remainder
        // lands in [−0.5, 0.5). (frac − floor(frac) would round a negative remainder onto
        // the grid of [0.5, 1) and drop small negative steps.)
        T n = (frac >= T{0}) ? damp::floor(frac) : damp::ceil(frac);
        T r = frac - n;
        if (r >= static_cast<T>(0.5)) {
            n += T{1};
            r -= T{1};
        } else if (r < static_cast<T>(-0.5)) {
            n -= T{1};
            r += T{1};
        }
        const auto step = static_cast<uint64_t>(static_cast<int64_t>(n));
        whole = static_cast<int64_t>(static_cast<uint64_t>(whole) + step); // modular: no signed overflow
        frac = r;
    }
};

} // namespace damp
