// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file math.hpp
 * @brief Computes the scalar math functions, `damp::sin` to `damp::sqrt`, at compile time in a design and at run time through your math backend.
 *
 * Call `damp::sin`, `damp::sqrt`, and the rest of this header in place of `std::`'s. Each one runs at
 * compile time, in a `constexpr` design, and at run time, in a tick, through the math backend your
 * profile picks: `std::` (`<cmath>`) by default, Damp's own `float` and `double` kernels, a series with
 * no libm, or a target's own (docs/configuration.md, "Math backends"). Each is a template on its
 * argument, `float` or `double`, and returns that type.
 *
 * @par Example
 * @code
 * constexpr double kTs = 0.001;
 * constexpr double kPole = damp::exp(-2.0 * numbers::pi_v<double> * 20.0 * kTs); // a 20 Hz pole at Ts, at compile time
 *
 * float heading_error(float heading, float target) {
 *     return damp::wrap_pi(target - heading); // in a tick, through the backend: the short way round, in [−π, π)
 * }
 * @endcode
 *
 * Angles are in radians in every call but `sincos_turns`, which takes turns. `wrap_pi` and
 * `wrap_two_pi` fold an angle into one turn, and `rad2deg`, `deg2rad`, `mag2db`, and `db2mag` convert
 * units.
 *
 * The domain guards are in this header, ahead of either path, so a design and its tick agree at the
 * edges, where `<cmath>` would return a NaN or an infinity, which `-ffast-math` does not handle:
 * `sqrt`, `log`, and `log10` of a value outside their domain return 0, `asin` and `acos` clamp their
 * argument to [−1, 1], `fmod` by 0 returns 0, and `exp` and `pow` saturate at the largest finite
 * value. Test a value with `damp::isfinite`, `finite_positive`, or `finite_non_negative`, which
 * read the bit pattern and hold under `-ffast-math`, where `std::isfinite` may be folded to true.
 *
 * At compile time each function is within a few ulp (`float` within 4, `double` about 1) on every
 * backend, so a design gives the same gains on the host and on the target. At run time the accuracy
 * and the cost are the backend's: the C library's on the default `std::` backend.
 *
 * @par Algorithm
 * Each function asks `std::is_constant_evaluated()`. At compile time it runs Damp's series and
 * Newton–Raphson bodies (constexpr_math.hpp), which a `constexpr` design needs: `<cmath>`'s
 * functions are not `constexpr`. At run time it calls `MathBackend<T>`, bound from the profile's macros
 * (math_backend.hpp). The guards above run before either path, so both agree by construction.
 */


#include "damp/backend.hpp"
#include "damp/math/constexpr_math.hpp" // IWYU pragma: export
#include "damp/math/math_backend.hpp"   // IWYU pragma: export

namespace damp {

/**
 * @brief Returns the square root √x, and 0 for x < 0.
 *
 * A negative x returns 0 on both paths, since a NaN cannot be tested under `-ffinite-math-only`
 * or formed in constant evaluation. For x ≥ 0: Newton–Raphson at compile time, the backend's
 * `sqrt` at run time.
 *
 * @tparam T Numeric type (floating-point)
 */
template<typename T>
constexpr T sqrt(T x) {
    if (x < T{0}) {
        return T{0};
    }
    if (damp::is_constant_evaluated()) {
        return detail::sqrt(x);
    }
    return MathBackend<T>::sqrt(x);
}

/**
 * @brief Returns the absolute value |x|.
 * @tparam T Numeric type
 */
template<typename T>
constexpr T abs(T x) {
    if (damp::is_constant_evaluated()) {
        return detail::abs(x);
    }
    return MathBackend<T>::abs(x);
}

namespace detail {

/**
 * @brief √(x² + y²) with no guard on the squares, for values whose squares stay in range: a unit
 *        vector's parts, a rotation's entries, or volts, amps, and readings.
 *
 * Two multiplies, an addition, and a square root, with no division and no branch. A part past √max
 * (1.8e19 in float) overflows, and a result below about 3e-16 in float loses digits, then reads 0.
 */
template<typename T>
[[nodiscard]] constexpr T plain_hypot(T x, T y) {
    return damp::sqrt((x * x) + (y * y));
}

} // namespace detail

/**
 * @brief Returns √(x² + y²), the length of the vector (x, y), without overflow in the squares.
 *
 * Scales by the larger magnitude before squaring, so it stays finite where x² or y² would
 * overflow, and is exact on the axes. The same body runs at compile time and at run time, on
 * `damp::sqrt` and `damp::abs`. The scaling costs a division: where the squares are known to stay
 * in range, `sqrt((x * x) + (y * y))` is cheaper.
 *
 * A NaN in x or y gives a NaN. Under `-ffast-math` a compiler may still drop one beside a larger
 * number, so test a reading with `damp::isfinite` first.
 *
 * @note Compare with MATLAB®'s hypot(x, y).
 * @tparam T Numeric type (floating-point)
 */
template<typename T>
constexpr T hypot(T x, T y) {
    // Do not take √(x² + y²) where it is in range and this form otherwise, as norm2 does: g++ 16.2 at -O3 -ffast-math
    // -march=x86-64-v3 then gives a wrong complex SVD, unless with -fno-tree-slp-vectorize (#692).
    const T ax = damp::abs(x);
    const T ay = damp::abs(y);
    const auto [lo, hi] = damp::minmax(ax, ay);
    if (!(hi > T{0})) {
        return ax + ay; // 0, or a NaN
    }
    const T r = detail::opaque_value(lo / hi); // or g++ 17 under -ffast-math squares lo and hi first, which overflows (#690)
    return hi * damp::sqrt(T{1} + (r * r));
}

/**
 * @brief Returns the cube root ∛x, negative for a negative x.
 * @tparam T Numeric type (floating-point)
 */
template<typename T>
constexpr T cbrt(T x) {
    if (damp::is_constant_evaluated()) {
        return detail::cbrt(x);
    }
    return MathBackend<T>::cbrt(x);
}

/**
 * @brief Returns the angle of the point (x, y) from the x axis, atan2(y, x), in [−π, π] rad.
 * @note Compare with MATLAB®'s atan2(y, x).
 * @tparam T Numeric type (floating-point)
 */
template<typename T>
constexpr T atan2(T y, T x) {
    if (damp::is_constant_evaluated()) {
        return detail::atan2(y, x);
    }
    return MathBackend<T>::atan2(y, x);
}

/**
 * @brief Returns the arctangent of x, in (−π/2, π/2) rad.
 * @tparam T Numeric type (floating-point)
 */
template<typename T>
constexpr T atan(T x) {
    if (damp::is_constant_evaluated()) {
        return detail::atan(x);
    }
    return MathBackend<T>::atan(x);
}

/**
 * @brief Returns the arcsine of x, in [−π/2, π/2] rad, with x clamped to [−1, 1].
 *
 * The clamp is the same at compile time and at run time, where `std::asin` would return NaN for
 * |x| > 1.
 *
 * @tparam T Numeric type (floating-point)
 */
template<typename T>
constexpr T asin(T x) {
    constexpr T half_pi = damp::numbers::pi_v<T> / T{2};
    if (x >= T{1}) {
        return half_pi;
    }
    if (x <= T{-1}) {
        return -half_pi;
    }
    if (damp::is_constant_evaluated()) {
        return detail::asin(x);
    }
    return MathBackend<T>::asin(x);
}

/**
 * @brief Returns the arccosine of x, in [0, π] rad, with x clamped to [−1, 1].
 *
 * The clamp is the same at compile time and at run time, where `std::acos` would return NaN for
 * |x| > 1.
 *
 * @tparam T Numeric type (floating-point)
 */
template<typename T>
constexpr T acos(T x) {
    if (x >= T{1}) {
        return T{0};
    }
    if (x <= T{-1}) {
        return damp::numbers::pi_v<T>;
    }
    if (damp::is_constant_evaluated()) {
        return detail::acos(x);
    }
    return MathBackend<T>::acos(x);
}

/**
 * @brief Returns the cosine of an angle x in radians.
 * @tparam T Numeric type (floating-point)
 * @param x Angle in radians
 */
template<typename T>
constexpr T cos(T x) {
    if (damp::is_constant_evaluated()) {
        return detail::cos(x);
    }
    return MathBackend<T>::cos(x);
}

/**
 * @brief Returns the sine of an angle x in radians.
 * @tparam T Numeric type (floating-point)
 * @param x Angle in radians
 */
template<typename T>
constexpr T sin(T x) {
    if (damp::is_constant_evaluated()) {
        return detail::sin(x);
    }
    return MathBackend<T>::sin(x);
}

namespace detail {

/** @brief 1 in T: a scalar's 1, or a square matrix's identity (`T::identity()`). */
template<typename T>
[[nodiscard]] constexpr T unit_of() {
    if constexpr (requires { T::identity(); }) {
        return T::identity();
    } else {
        return T{1};
    }
}

} // namespace detail

/**
 * @brief Holds the sine and cosine of one angle, each by its name, `.sin` and `.cos`.
 *
 * `sincos` and `sincos_turns` return one, and the Park transforms take one, so a tick that rotates
 * at one angle twice takes its sine and cosine once. The transforms take only a named `SinCos`:
 * bare braces, `park_transform(ab, {c, s})`, do not compile, so the two are never read in the wrong
 * order. Build one by hand as `SinCos{.sin = s, .cos = c}`.
 * @code
 * const auto sc   = sincos_turns(theta.electrical(kPolePairs)); // one sine and cosine per tick
 * const auto i_dq = park_transform(clarke_transform(i_abc), sc);
 * const auto v_ab = inverse_park_transform(v_dq, sc);
 * @endcode
 * `const auto [s, c] = sincos(x);` reads both. `mat::sincos(A)` returns the sine and cosine of a
 * square matrix in one too, a `SinCos<Matrix<N, N, T>>`.
 *
 * @tparam T Scalar, or a square `Matrix`
 */
template<typename T>
struct [[nodiscard]] SinCos {
    T sin{};                     ///< The sine of the angle
    T cos{detail::unit_of<T>()}; ///< The cosine of the angle; with `sin`, the angle 0 by default (1, or the identity)

    /** @brief Compares both exactly. */
    [[nodiscard]] friend constexpr bool operator==(const SinCos&, const SinCos&) = default;
};

/**
 * @brief Returns the sine and cosine of an angle x in radians, `.sin` and `.cos`, from one call.
 *
 * Prefer it to `sin` and `cos` where both are needed, as `park_transform` does: a backend that
 * reduces the angle once for both, as Damp's own does, costs about half of two calls. The default
 * `std::` backend calls `std::sin` and `std::cos`.
 *
 * @tparam T Numeric type (floating-point)
 * @param x Angle in radians
 */
template<typename T>
constexpr SinCos<T> sincos(T x) {
    if (damp::is_constant_evaluated()) {
        const auto sc = detail::sincos(x);
        return {sc.sin, sc.cos};
    }
    const auto [s, c] = MathBackend<T>::sincos(x); // a struct of the two, or a backend's pair
    return {s, c};
}

/**
 * @brief Returns the sine and cosine of an angle t in turns, sin(2πt) and cos(2πt), `.sin` and `.cos`.
 *
 * An angle in turns wraps at 1, which is exact, and its reduction to a quadrant is exact too, so the
 * result is as accurate at 10⁶ turns as the angle itself, and exactly 0 and ±1 at every quarter
 * turn. No 2π is multiplied in before the polynomials, so none rounds. Measured absolute error, at
 * any angle: float 7.2e-8 (5.3e-8 with fused multiply-adds), double 1.6e-16.
 *
 * The std::, Damp, and freestanding backends run this kernel, at compile time and at run time alike.
 * A platform whose hardware takes an angle in turns overrides `MathBackend<T>::sincos_turns`, as
 * c29_backend.hpp does, and the accuracy is then the hardware's.
 *
 * @note Compare with MATLAB®'s sinpi(2·t) and cospi(2·t), and IEEE 754-2019's sinPi and cosPi.
 * @tparam T Numeric type (floating-point)
 * @param t Angle in turns, any finite value (±Inf and NaN give a result that is not finite)
 * @see damp::TurnPhase for an angle in turns that is integrated without drift
 */
template<typename T>
constexpr SinCos<T> sincos_turns(T t) {
    if (damp::is_constant_evaluated()) {
        const auto sc = detail::sincos_turns(t);
        return {sc.sin, sc.cos};
    }
    const auto [s, c] = MathBackend<T>::sincos_turns(t);
    return {s, c};
}

/**
 * @brief Returns the tangent of an angle x in radians.
 * @note Compare with MATLAB®'s tan(x).
 * @tparam T Numeric type (floating-point)
 * @param x Angle in radians
 */
template<typename T>
constexpr T tan(T x) {
    if (damp::is_constant_evaluated()) {
        return detail::tan(x);
    }
    return MathBackend<T>::tan(x);
}

/**
 * @brief Returns eˣ, saturated at the largest finite value where it would overflow.
 *
 * Neither path returns an infinity, which `-ffinite-math-only` does not handle: an overflow gives
 * `numeric_limits<T>::max()`, and an underflow 0. At compile time, a reduction by ln 2 and a
 * Taylor series; at run time, the backend's `exp`.
 *
 * @tparam T Numeric type (floating-point)
 */
template<typename T>
constexpr T exp(T x) {
    if (damp::is_constant_evaluated()) {
        return detail::exp(x);
    }
    const T r = MathBackend<T>::exp(x);
    return detail::isfinite(r) ? r : damp::numeric_limits<T>::max();
}

/**
 * @brief Returns the natural logarithm ln x, and 0 for x ≤ 0.
 *
 * An x ≤ 0 returns 0 on both paths, since NaN and −∞ cannot be tested under
 * `-ffinite-math-only` or formed in constant evaluation. For x > 0: an atanh series at compile
 * time, the backend's `log` at run time.
 *
 * @tparam T Numeric type (floating-point)
 */
template<typename T>
constexpr T log(T x) {
    if (x <= T{0}) {
        return T{0};
    }
    if (damp::is_constant_evaluated()) {
        return detail::log(x);
    }
    return MathBackend<T>::log(x);
}

template<typename T>
constexpr T floor(T x);

/**
 * @brief Returns @p base to a real power @p exponent, and 0 where that is not a real number.
 *
 * The same on both paths: an exponent of 0 gives 1; a base of 0, or a negative base with an
 * exponent that is not whole, gives 0. A negative base with a whole exponent keeps its sign, as
 * `std::pow` does. Otherwise exp(exponent · ln|base|) at compile time and the backend's `pow` at run
 * time, an overflow saturated at ±`numeric_limits<T>::max()`.
 *
 * The exponent takes the type of @p base (it does not take part in deduction), so
 * a float base with a double exponent stays on this overload. Pass an integer
 * type for an exact integer power (the binary-exponentiation overload).
 *
 * @tparam T Floating-point type
 */
template<typename T>
    requires damp::is_floating_point_v<T>
constexpr T pow(T base, damp::type_identity_t<T> exponent) {
    if (exponent == T{0}) {
        return T{1};
    }
    const bool signed_integral = (base < T{0}) && (exponent == damp::floor(exponent));
    if ((base <= T{0}) && !signed_integral) {
        return T{0};
    }
    if (damp::is_constant_evaluated()) {
        return detail::pow(base, exponent);
    }
    const T r = MathBackend<T>::pow(base, exponent);
    if (detail::isfinite(r)) {
        return r;
    }
    return (r < T{0}) ? -damp::numeric_limits<T>::max() : damp::numeric_limits<T>::max();
}

/**
 * @brief Returns @p base to a whole power @p up, by binary exponentiation.
 *
 * The same body runs at compile time and at run time, on no backend. A base of 0 returns 0 for any
 * exponent, a negative one included, since no infinity is returned. A result past the finite range
 * saturates at ±`numeric_limits<T>::max()`, and a negative power whose magnitude would pass it
 * returns 0; no intermediate product overflows, so this holds in constant evaluation too.
 *
 * @tparam T Floating-point type
 * @tparam I Integer type of the exponent
 * @param base Base value
 * @param up   Integer exponent
 */
template<typename T, damp::integral I>
    requires damp::is_floating_point_v<T>
constexpr T pow(T base, I up) {
    if (up == I{0}) {
        return T{1};
    }
    if (base == T{0}) {
        return T{0};
    }
    using U = damp::make_unsigned_t<I>;
    constexpr T max = damp::numeric_limits<T>::max();
    // Factors at or below lim cannot overflow a product (lim² ≤ max/4); only past it
    // is the exact max/a test needed.
    constexpr T lim = detail::sqrt(max) / T{2};
    // |up| in unsigned arithmetic: −min() overflows I.
    U          e = (up >= I{0}) ? static_cast<U>(up) : static_cast<U>(U{0} - static_cast<U>(up));
    const bool negative_result = (base < T{0}) && ((e & U{1}) != U{0});
    T          b = detail::abs(base);
    T          p = T{1};
    bool       saturated = false;
    while (true) {
        if ((e & U{1}) != U{0}) {
            if (((p > lim) || (b > lim)) && (p > max / b)) {
                saturated = true;
                break;
            }
            p *= b;
        }
        e >>= 1U;
        if (e == U{0}) {
            break;
        }
        if ((b > lim) && (b > max / b)) {
            saturated = true; // a later set bit multiplies by b² > max (and p ≥ 1 here)
            break;
        }
        b *= b;
    }
    T out{};
    if (up > I{0}) {
        out = saturated ? max : p;
    } else if (saturated) {
        out = T{0};
    } else {
        // 1/p would round past max: covers p == 0 and a subnormal p (kept without FTZ and
        // in constant evaluation). `<=`, since 1/fl(1/max) itself rounds past max.
        out = (p <= T{1} / max) ? max : T{1} / p;
    }
    return negative_result ? -out : out;
}

/**
 * @brief Returns the largest integer ≤ x.
 * @tparam T Numeric type (floating-point)
 */
template<typename T>
constexpr T floor(T x) {
    if (damp::is_constant_evaluated()) {
        return detail::floor(x);
    }
    return MathBackend<T>::floor(x);
}

/**
 * @brief Returns the smallest integer ≥ x.
 * @tparam T Numeric type (floating-point)
 */
template<typename T>
constexpr T ceil(T x) {
    if (damp::is_constant_evaluated()) {
        return detail::ceil(x);
    }
    return MathBackend<T>::ceil(x);
}

/**
 * @brief Rounds x to the nearest integer, ties to even.
 *
 * Every backend and the compile-time path round the same way, as `std::nearbyint` does in the
 * default rounding mode, `FE_TONEAREST`.
 *
 * @tparam T Numeric type (floating-point)
 */
template<typename T>
constexpr T nearbyint(T x) {
    if (damp::is_constant_evaluated()) {
        return detail::nearbyint(x);
    }
    return MathBackend<T>::nearbyint(x);
}

/**
 * @brief Returns the remainder of x / y with the sign of x, x − y·trunc(x/y), as `std::fmod` does.
 *
 * A y of 0 returns 0 on both paths, where `std::fmod` returns NaN.
 *
 * @tparam T Numeric type (floating-point)
 */
template<typename T>
constexpr T fmod(T x, T y) {
    if (y == T{0}) {
        return T{0};
    }
    if (damp::is_constant_evaluated()) {
        return detail::fmod(x, y);
    }
    return MathBackend<T>::fmod(x, y);
}

/**
 * @brief Returns the base-10 logarithm log₁₀ x, and 0 for x ≤ 0.
 *
 * An x ≤ 0 returns 0 on both paths. For x > 0: ln(x)/ln(10) at compile time, the backend's
 * `log10` at run time.
 *
 * @tparam T Numeric type (floating-point)
 */
template<typename T>
constexpr T log10(T x) {
    if (x <= T{0}) {
        return T{0};
    }
    if (damp::is_constant_evaluated()) {
        return detail::log10(x);
    }
    return MathBackend<T>::log10(x);
}

/**
 * @brief Returns the sign of @p val as an int: −1, 0, or 1.
 *
 * It compares, and calls no backend.
 */
template<typename T>
constexpr int sgn(T val) {
    return (T(0) < val) - (val < T(0));
}

namespace detail {

/**
 * @brief Whether a runtime can hold 1/@p x for a divisor @p x set at run time: finite, and at least
 *        the smallest normal number in magnitude, so 1/x is finite (at most 2¹²⁶ in float)
 *
 * The test a law's set_gains and its design share where they form a reciprocal once for the tick
 * (a sliding-mode law's 1/φ, RLS's 1/λ): a divisor that is 0, NaN, ±Inf, or subnormal
 * is refused where it is set. It forms no quotient, so constant evaluation, where an overflowing
 * one does not compile, refuses it too.
 */
template<typename T>
[[nodiscard]] constexpr bool invertible(T x) {
    return detail::isfinite(x) && (damp::abs(x) >= damp::numeric_limits<T>::min());
}

/**
 * @brief smooth_sign()'s quintic on u = x/w clamped to [−1, 1], given @p x and 1/w: exactly ±1 at
 *        and past the band's edges, since s(±1) = ±8/8
 *
 * A law that smooths its sign by one width every tick checks the width and forms 1/w where the
 * width is set, then calls this (STSMCController): no test and no division in its tick.
 */
template<typename T>
[[nodiscard]] constexpr T smooth_sign_scaled(T x, T inv_width) {
    const T u = damp::clamp(x * inv_width, T{-1}, T{1});
    const T u2 = u * u;
    return u * (T{15} - (T{10} * u2) + (T{3} * u2 * u2)) / T{8};
}

} // namespace detail

/**
 * @brief Returns a smoothed sign of x: an odd quintic through ±@p width, exactly ±1 outside it.
 *
 * @f$ s(u) = \tfrac{u}{8}(15 - 10u^2 + 3u^4) @f$ on @f$ u = x/w \in [-1, 1] @f$: value ±1 and
 * zero first and second derivatives at the band edges (C²), slope 15/(8w) through zero.
 * Unlike tanh or x/(|x|+ε) it reaches ±1 exactly, so outside the band it is the true sign,
 * and it costs a few multiplies, a test of @p width, and one division. A @p width ≤ 0, not
 * finite, or subnormal (too small to invert) gives the plain sign.
 */
template<typename T>
[[nodiscard]] constexpr T smooth_sign(T x, T width) {
    if (!(width > T{0}) || !detail::invertible(width)) {
        return static_cast<T>(sgn(x)); // a band too narrow to scale by is the plain sign, to rounding
    }
    return detail::smooth_sign_scaled(x, T{1} / width);
}

/**
 * @brief Returns the magnitude of @p mag with the sign of @p sgn_src.
 * @tparam T Numeric type (floating-point)
 */
template<typename T>
constexpr T copysign(T mag, T sgn_src) {
    if (damp::is_constant_evaluated()) {
        return detail::copysign(mag, sgn_src);
    }
    return MathBackend<T>::copysign(mag, sgn_src);
}

/**
 * @brief Tests whether x is finite: false for NaN and ±∞, under `-ffast-math` too.
 *
 * It reads the IEEE 754 exponent bits, at compile time and at run time, where `std::isfinite` and
 * a comparison may be folded away under `-ffast-math` or `-ffinite-math-only`. A guard that
 * refuses a value tests it with this, `finite_positive`, or `finite_non_negative`. A guard against
 * values that are large but finite still needs a bound on the magnitude.
 *
 * @tparam T Numeric type (floating-point)
 */
template<typename T>
constexpr bool isfinite(T x) {
    return detail::isfinite(x);
}

/**
 * @brief Tests whether @p x is finite and greater than 0.
 *
 * The check a design makes on a cutoff frequency, a duration, an amplitude, or a sample time,
 * under `-ffast-math` too.
 *
 * @tparam T Numeric type (floating-point)
 */
template<typename T>
[[nodiscard]] constexpr bool finite_positive(T x) {
    return damp::isfinite(x) && (x > T{0});
}

/**
 * @brief Tests whether @p x is finite and at least 0.
 *
 * @tparam T Numeric type (floating-point)
 */
template<typename T>
[[nodiscard]] constexpr bool finite_non_negative(T x) {
    return damp::isfinite(x) && (x >= T{0});
}

namespace detail {

/** @brief Whether every entry of @p a, a damp::array, a Matrix, or a vector, is finite (damp::isfinite). */
template<typename A>
[[nodiscard]] constexpr bool all_finite(const A& a) {
    for (const auto& entry : a) {
        if (!damp::isfinite(entry)) {
            return false;
        }
    }
    return true;
}

} // namespace detail

/**
 * @brief Converts a magnitude to decibels, 20·log₁₀(mag).
 * @note Compare with MATLAB®'s mag2db(mag).
 * @tparam T Numeric type (floating-point)
 * @return 20·log10(mag); −max() (the finite stand-in for −∞) for mag ≤ 0
 */
template<typename T = double>
    requires damp::is_floating_point_v<T>
constexpr T mag2db(T mag) {
    if (!(mag > T{0})) {
        return -damp::numeric_limits<T>::max();
    }
    return T{20} * damp::log10(mag);
}

/**
 * @brief Converts decibels to a magnitude, 10^(db/20).
 * @note Compare with MATLAB®'s db2mag(db).
 * @tparam T Numeric type (floating-point)
 */
template<typename T = double>
    requires damp::is_floating_point_v<T>
constexpr T db2mag(T db) {
    return damp::pow(T{10}, db / T{20});
}

/**
 * @brief Converts radians to degrees, rad·180/π.
 * @note Compare with MATLAB®'s rad2deg(rad).
 * @tparam T Numeric type (floating-point)
 */
template<typename T = double>
    requires damp::is_floating_point_v<T>
constexpr T rad2deg(T rad) {
    return rad * (T{180} / damp::numbers::pi_v<T>);
}

/**
 * @brief Converts degrees to radians, deg·π/180.
 * @note Compare with MATLAB®'s deg2rad(deg).
 * @tparam T Numeric type (floating-point)
 */
template<typename T = double>
    requires damp::is_floating_point_v<T>
constexpr T deg2rad(T deg) {
    return deg * (damp::numbers::pi_v<T> / T{180});
}

/**
 * @brief Folds @p x into the half-open interval [min, max), whose width max − min is the period.
 *
 * It rounds about the interval's midpoint:
 * `x − range·nearbyint((x − mid)·(1/range))`.
 * For an angle, `wrap(θ, −π, π)`, it is the cheap phase reduction: where the bounds are
 * compile-time constants, such as ±π, the reciprocal is one too, with or without `-ffast-math`, so
 * the inlined form is one multiply and one round to nearest, with no division at run time.
 *
 * Once ulp(x) approaches the period (|x| ≳ range/ε) the product above no longer
 * holds the remainder; the result then falls back to the exact remainder of x
 * and stays in [min, max), but x itself no longer resolves the angle. An empty
 * interval (max ≤ min), or one whose width is not finite or is subnormal, returns min.
 * An x that is not finite is returned as it is, so a check after the wrap still sees it.
 *
 * @tparam T Numeric type (floating-point)
 */
template<typename T>
    requires damp::is_floating_point_v<T>
constexpr T wrap(T x, T min, T max) noexcept {
    const T range = max - min;
    if (!damp::isfinite(range) || !(range >= damp::numeric_limits<T>::min())) {
        return min;
    }
    if (!damp::isfinite(x)) { // the comparisons below may fold a NaN into the interval under -ffast-math (#689)
        return x;
    }
    const T midpoint = min + (range / T{2});
    const T per_range = T{1} / range; // a constant where the bounds are: without fast-math the compiler keeps a division as one
    T       y = x - (range * damp::nearbyint((x - midpoint) * per_range));

    // Rounding ties or floating error can land on max or just outside [min, max).
    // Fold once more so the result is half-open.
    if (y < min) {
        y += range;
    }
    if (y >= max) {
        y -= range;
    }
    if ((y < min) || (y >= max)) { // |x| ≫ range: fall back to the exact remainder
        y = min + damp::fmod(x - min, range);
        if (y < min) {
            y += range;
        }
        if (y >= max) {
            y = min;
        }
    }
    return y;
}

/**
 * @brief Folds an angle into [−π, π).
 *
 * The signed error the short way round: a heading's innovation, a PLL's phase error, a joint's
 * nearest branch, or a motor's electrical angle where a range about 0 suits. For a stored phase
 * that locks near 0, prefer `wrap_two_pi`, so the seam sits at a full turn rather than at ±π (180°).
 * An angle integrated over many turns is better kept in turns, as a `TurnPhase`.
 *
 * @note Compare with MATLAB®'s wrapToPi(θ).
 * @tparam T Numeric type (floating-point)
 * @param theta Angle [rad]
 * @return θ folded into [−π, π)
 */
template<typename T = double>
    requires damp::is_floating_point_v<T>
[[nodiscard]] constexpr T wrap_pi(T theta) {
    return wrap(theta, -damp::numbers::pi_v<T>, damp::numbers::pi_v<T>);
}

/**
 * @brief Folds an angle into [0, 2π).
 *
 * The range for a PLL's or an oscillator's phase that locks about 0: noise near lock does not
 * flicker across the seam, and 180° of a split phase lies inside the interval, where `wrap_pi` has
 * its seam.
 *
 * @note Compare with MATLAB®'s wrapTo2Pi(θ).
 * @tparam T Numeric type (floating-point)
 * @param theta Angle [rad]
 * @return θ folded into [0, 2π)
 */
template<typename T = double>
    requires damp::is_floating_point_v<T>
[[nodiscard]] constexpr T wrap_two_pi(T theta) {
    return wrap(theta, T{0}, T{2} * damp::numbers::pi_v<T>);
}

namespace detail {

/**
 * @brief @p x folded into [@p min, @p max) with one add or subtract of the period, for an x less
 *        than a period outside it; wrap() for one further out
 *
 * A phase advanced each tick by less than a turn from inside the interval (a PLL's θ̂, a tone's
 * phase) needs one compare and one add, not wrap()'s reduction: the subtraction is exact (Sterbenz),
 * so the result is wrap()'s. An addition that rounds onto @p max, and an x a period or more
 * outside, take wrap(), whose result is the same angle.
 */
template<typename T>
    requires damp::is_floating_point_v<T>
[[nodiscard]] constexpr T wrap_once(T x, T min, T max) {
    const T range = max - min;
    T       y = x;
    if (y >= max) {
        y -= range;
    } else if (y < min) {
        y += range;
    }
    if (y >= min && y < max) {
        return y;
    }
    return damp::wrap(x, min, max);
}

/**
 * @brief 1 − e^{−x} over x, without the cancellation of 1 − e^{−x} at small |x|: x·f(x) is a
 *        first-order lag's step over a period, 1 − e^{−ω·Ts}, to working precision (design::pid's
 *        placement, the DOB's per-sample gains, sampled_pole_pair)
 */
template<typename T>
[[nodiscard]] constexpr T one_minus_exp_neg_over_x(T x) {
    // Below |x| = 1/16 the series through x⁷/8! is accurate to about 3ε in double, and the
    // direct form loses at most ε/|x| = 16ε above it.
    if (damp::abs(x) < static_cast<T>(0.0625)) {
        // Σ (−x)ᵏ/(k + 1)!, k = 0 … 7.
        T term = T{1};
        T sum = T{1};
        for (int k = 1; k <= 7; ++k) {
            term *= -x / static_cast<T>(k + 1);
            sum += term;
        }
        return sum;
    }
    return (T{1} - damp::exp(-x)) / x;
}

/** @brief A pair of s-plane poles sampled at a period, z₁ and z₂, as a loop's gains read them, each formed without the cancellation near z = 1 (sampled_pole_pair). */
template<typename T>
struct SampledPolePair {
    T decay{}; ///< 1 − z₁z₂
    T reach{}; ///< (1 − z₁)(1 − z₂)
};

/**
 * @brief The roots of s² + 2ζω s + ω² at z = e^{s·Ts}: what a PI on a first-order plant sampled by a
 *        zero-order hold, and a PLL or an encoder tracker, whose phase integrates, place their loop by
 *
 * A PI, its integral the backward-Euler one of the runtimes, closes the plant b/(z − a) with
 * b·Kp = decay − (1 − a) and b·Kᵢ·Ts = reach, and a phase that integrates is a = 1. nullopt for an
 * ω, a ζ, or a Ts that is not finite and positive, and for a pair whose damped frequency is at or
 * above the Nyquist frequency, which no sampled loop has.
 */
template<typename T>
[[nodiscard]] constexpr damp::optional<SampledPolePair<T>> sampled_pole_pair(T omega, T zeta, T Ts) {
    const T x = omega * Ts;
    const T damped = zeta * x;
    if (!damp::finite_positive(omega) || !damp::finite_positive(zeta) || !damp::finite_positive(Ts) || !damp::finite_positive(x) || !damp::finite_positive(damped)) {
        return damp::nullopt;
    }
    const auto step = [](T y) { return y * one_minus_exp_neg_over_x(y); }; // 1 − e^{−y}
    const T    decay = step(T{2} * damped);
    if (zeta < T{1}) {
        const T turn = x * damp::sqrt((T{1} - zeta) * (T{1} + zeta));
        if (!(turn < damp::numbers::pi_v<T>)) {
            return damp::nullopt;
        }
        const T gone = step(damped);
        const T half = damp::sin(turn / T{2});
        return SampledPolePair<T>{.decay = decay, .reach = (gone * gone) + (T{4} * (T{1} - gone) * half * half)};
    }
    const T fast = zeta + damp::sqrt((zeta - T{1}) * (zeta + T{1})); // the poles at −ω·fast and −ω/fast
    return SampledPolePair<T>{.decay = decay, .reach = step(x * fast) * step(x / fast)};
}

} // namespace detail

/** @brief A first-order lag's step, all_finite, and invertible under the designs' own detail: the designs call them as the runtimes' set_gains do. */
namespace design::detail {

using ::damp::detail::all_finite;
using ::damp::detail::invertible; // design::adrc refuses a b₀ as a law refuses a divisor
using ::damp::detail::one_minus_exp_neg_over_x;
using ::damp::detail::sampled_pole_pair;

} // namespace design::detail

} // namespace damp
