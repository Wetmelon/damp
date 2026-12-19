// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file toolbox/scaling.hpp
 * @brief Converts a raw reading to an engineering value with linear interpolation, range rescaling, an affine calibration, and a polynomial evaluation.
 *
 * These are the first step after an ADC or a counter: a raw number in, a value in units out.
 * Which one for which sensor:
 * - a sensor that is linear, with a gain and an offset from its datasheet or from two
 *   readings at known points: `AffineCal`, built with `two_point_cal`, which also converts
 *   back with `invert`;
 * - a range onto another, as Arduino®'s `map()` does: `rescale`, and `lerp` and
 *   `inverse_lerp` for a fraction of a range;
 * - a curve given as a polynomial, such as a calibration fitted offline: `poly_horner`;
 * - a curve given as a table of points: `Lut1D` on the Lookup tables page.
 *
 * @par Example
 * @code
 * // A 4-20 mA transmitter for 0 to 10 bar, on a 165 Ω shunt into a 12-bit ADC at 3.3 V:
 * // 4 mA reads 819 counts and 20 mA reads 4095
 * constexpr auto kBar = two_point_cal(819.0f, 0.0f, 4095.0f, 10.0f); // counts → bar
 * const float    bar = kBar.apply(static_cast<float>(adc_counts));
 * const float    volts = rescale(static_cast<float>(adc_counts), 0.0f, 4095.0f, 0.0f, 3.3f);
 * @endcode
 *
 * Each is `constexpr`, allocation-free, and keeps no state, so it runs in an interrupt
 * handler and in a `constexpr` table of constants alike.
 *
 * @see Lut1D, io::AnalogInput
 */

#include "damp/backend.hpp"
#include "damp/detail/convert.hpp"
#include "damp/matrix/matrix.hpp" // RowVec

namespace damp {

/**
 * @brief Interpolates linearly between @p a and @p b by the fraction @p t.
 *
 * Returns `a + (b − a)·t`. `t = 0` gives `a`, `t = 1` gives `b`; values outside
 * [0, 1] extrapolate (use clamp on `t` first if that is unwanted).
 */
template<typename T>
    requires damp::is_floating_point_v<T>
[[nodiscard]] constexpr T lerp(T a, T b, T t) {
    return a + ((b - a) * t);
}

/**
 * @brief Returns the fraction @p t such that `lerp(a, b, t) == x`.
 *
 * It returns `(x − a) / (b − a)`. When `a == b` the fraction is undefined, and it
 * returns 0 (the lower endpoint) instead of Inf or NaN.
 */
template<typename T>
    requires damp::is_floating_point_v<T>
[[nodiscard]] constexpr T inverse_lerp(T a, T b, T x) {
    const T den = b - a;
    if (den == T{0}) {
        return T{0};
    }
    return (x - a) / den;
}

/**
 * @brief Maps @p x linearly from the input range onto the output range.
 *
 * It composes @ref inverse_lerp and lerp, mapping `[in_lo, in_hi]` onto
 * `[out_lo, out_hi]`. It does what the Arduino® `map()` idiom does, with the ranges
 * named. The input range must be non-degenerate (`in_lo != in_hi`).
 *
 * @code
 * float volts = rescale(adc_counts, 0.0f, 4095.0f, 0.0f, 3.3f);
 * @endcode
 */
template<typename T>
    requires damp::is_floating_point_v<T>
[[nodiscard]] constexpr T rescale(T x, T in_lo, T in_hi, T out_lo, T out_hi) {
    return lerp(out_lo, out_hi, inverse_lerp(in_lo, in_hi, x));
}

/**
 * @brief Converts a raw reading to an engineering value with `y = gain·x + offset`.
 *
 * Build one directly, or from two known points with @ref two_point_cal.
 *
 * @tparam T Scalar type (default: float)
 */
template<typename T = float>
struct AffineCal {
    T gain{1};   ///< Slope applied to the raw value.
    T offset{0}; ///< Constant added after scaling.

    /** @brief Converts a raw reading to engineering units: `gain·x + offset`. */
    [[nodiscard]] constexpr T apply(T x) const { return (gain * x) + offset; }

    /** @brief Converts an engineering value back to a raw reading: `(y − offset) / gain`, or 0 when `gain == 0` (no inverse). */
    [[nodiscard]] constexpr T invert(T y) const { return (gain != T{0}) ? ((y - offset) / gain) : T{0}; }

    /** @brief Converts the coefficients to scalar type U. */
    template<typename U>
    [[nodiscard]] constexpr AffineCal<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Builds the AffineCal that passes through two `(raw, engineering)` points.
 *
 * @param raw0 Raw reading at the first point.
 * @param eng0 Engineering value at the first point.
 * @param raw1 Raw reading at the second point.
 * @param eng1 Engineering value at the second point.
 * @return The AffineCal that reproduces both points; with `raw0 == raw1` there is no
 *         slope to fit, and it is the constant `eng0` (gain 0).
 */
template<typename T>
    requires damp::is_floating_point_v<T>
[[nodiscard]] constexpr AffineCal<T> two_point_cal(T raw0, T eng0, T raw1, T eng1) {
    if (raw1 == raw0) {
        return AffineCal<T>{T{0}, eng0};
    }
    const T gain = (eng1 - eng0) / (raw1 - raw0);
    return AffineCal<T>{gain, eng0 - (gain * raw0)};
}

/**
 * @brief Evaluates a polynomial at @p x by Horner's method.
 *
 * Coefficients are in ascending power order: `coeffs[0]` is the constant
 * term, so the result is `coeffs[0] + coeffs[1]·x + coeffs[2]·x² + …`.
 *
 * @code
 * // Calibration curve c0 + c1·r + c2·r²:
 * constexpr RowVec c{0.1f, 2.0e-3f, -5.0e-7f};
 * float eng = poly_horner(c, raw);
 * @endcode
 *
 * @tparam N Number of coefficients (polynomial degree N−1; must be ≥ 1).
 * @tparam T Scalar type.
 */
template<size_t N, typename T>
    requires damp::is_floating_point_v<T>
[[nodiscard]] constexpr T poly_horner(const RowVec<N, T>& coeffs, T x) {
    static_assert(N >= 1, "poly_horner needs at least one coefficient");
    T result = coeffs[N - 1];
    for (size_t i = N - 1; i > 0; --i) {
        result = (result * x) + coeffs[i - 1];
    }
    return result;
}

} // namespace damp
