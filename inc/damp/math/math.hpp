// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file math.hpp
 * @brief Public scalar math: dispatches between compile-time and runtime paths.
 *
 * Each function uses std::is_constant_evaluated() to choose:
 * - At compile time: the constexpr series / Newton-Raphson bodies in
 *   constexpr_math.hpp (necessary for consteval design functions).
 * - At runtime: MathBackend\<T\> (platform-specific or the std:: fallback).
 *
 * This keeps consteval design code working while runtime controllers get full
 * hardware-math performance. Shared domain guards (asin/acos clamping, fmod's
 * divide-by-zero) live in the dispatcher so both paths agree by construction.
 *
 * @see constexpr_math.hpp for the compile-time implementations
 * @see math_backend.hpp for backend selection via damp_profile.hpp
 */


#include "damp/backend.hpp"
#include "damp/math/constexpr_math.hpp" // IWYU pragma: export
#include "damp/math/math_backend.hpp"   // IWYU pragma: export

namespace damp {

/**
 * @brief Square root.
 *
 * Domain x < 0 is guarded before the compile/runtime dispatch so both paths
 * return 0 (NaN is unavailable under -ffinite-math-only / constant evaluation).
 * For x ≥ 0: compile-time Newton-Raphson, runtime MathBackend\<T\>::sqrt.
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
 * @brief Absolute value, |x|.
 * @tparam T Numeric type
 */
template<typename T>
constexpr T abs(T x) {
    if (damp::is_constant_evaluated()) {
        return detail::abs(x);
    }
    return MathBackend<T>::abs(x);
}

/**
 * @brief Euclidean distance hypot(x, y) = √(x² + y²), without overflow.
 *
 * Scales by the larger magnitude before squaring, so it stays finite when x² or
 * y² would overflow (and is exact at the axes). Backend-independent — built on
 * damp::sqrt/abs, so the same body serves compile and run time.
 *
 * @note Compare with MATLAB®'s hypot(x, y).
 * @tparam T Numeric type (floating-point)
 */
template<typename T>
constexpr T hypot(T x, T y) {
    const T ax = damp::abs(x);
    const T ay = damp::abs(y);
    const auto [lo, hi] = damp::minmax(ax, ay);
    if (hi == T{0}) {
        return T{0};
    }
    const T r = lo / hi;
    return hi * damp::sqrt(T{1} + (r * r));
}

/**
 * @brief Cube root (preserves sign for negative x).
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
 * @brief Two-argument arctangent, atan2(y, x) ∈ [−π, π].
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
 * @brief Single-argument arctangent ∈ (−π/2, π/2).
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
 * @brief Arcsine ∈ [−π/2, π/2]. Input is clamped to [−1, 1] in both paths so
 *        behavior matches at compile and run time (std::asin would return NaN
 *        for |x| > 1).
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
 * @brief Arccosine ∈ [0, π]. Input is clamped to [−1, 1] in both paths.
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
 * @brief Cosine.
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
 * @brief Sine.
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
    const auto sc = MathBackend<T>::sincos(x);
    return {sc.first, sc.second};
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
    const auto sc = MathBackend<T>::sincos_turns(t);
    return {sc.first, sc.second};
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
 * @brief Exponential function.
 *
 * Compile time: ln2 argument reduction + Taylor series, with over/underflow
 * saturated to max() / 0 (no ±inf — the library builds under -ffinite-math-only).
 * Runtime: MathBackend\<T\>::exp, with overflow saturated to max() the same way.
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
 * @brief Natural logarithm.
 *
 * Domain x ≤ 0 is guarded before the compile/runtime dispatch so both paths
 * return 0 (NaN/−inf unavailable under -ffinite-math-only / constant evaluation).
 * For x > 0: compile-time atanh series, runtime MathBackend\<T\>::log.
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
 * @brief Power function with a real exponent, base^exponent.
 *
 * Domain guards (before dispatch, both paths): exponent == 0 → 1; base == 0, or
 * base < 0 with a non-integral exponent, → 0. A negative base with an integral
 * exponent keeps its sign, as std::pow. Otherwise compile-time
 * exp(exponent · ln|base|), runtime MathBackend\<T\>::pow, with overflow saturated
 * to ±max().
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
 * @brief Integer power, base^up, via binary exponentiation.
 *
 * Exact and backend-independent (the same implementation at compile and run
 * time), so it is not routed through MathBackend. base == 0 returns 0 for any
 * exponent (including negative — no ±inf under -ffinite-math-only). A result
 * past the finite range saturates to ±max(), and a negative power whose
 * magnitude would exceed max() returns 0; no intermediate overflows, so this
 * holds in constant evaluation too.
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
 * @brief Floor — largest integer ≤ x.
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
 * @brief Ceiling — smallest integer ≥ x.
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
 * @brief Round to nearest integer; ties to even (IEEE default / `FE_TONEAREST`).
 *
 * Compile-time path and freestanding series backend use the same policy as the
 * hosted runtime backends (`std::nearbyint`, `fast_nearbyint`).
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
 * @brief Floating-point remainder, x − y·trunc(x/y) (sign of x), matching
 *        std::fmod's truncated-quotient convention.
 *
 * y == 0 is guarded in both paths and returns 0 rather than std::fmod's NaN.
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
 * @brief Base-10 logarithm, log10(x) = ln(x) / ln(10).
 *
 * Domain x ≤ 0 is guarded before the compile/runtime dispatch so both paths
 * return 0. For x > 0: compile-time ln(x)/ln(10), runtime MathBackend\<T\>::log10.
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
 * @brief Sign function — −1 if val < 0, 1 if val > 0, 0 if val == 0.
 *
 * Backend-independent (pure comparisons), so it is not routed through
 * MathBackend.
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
 * (ADRC's 1/b₀, a sliding-mode law's 1/φ, RLS's 1/λ): a divisor that is 0, NaN, ±Inf, or subnormal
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
 */
template<typename T>
[[nodiscard]] constexpr T smooth_sign_scaled(T x, T inv_width) {
    const T u = damp::clamp(x * inv_width, T{-1}, T{1});
    const T u2 = u * u;
    return u * (T{15} - (T{10} * u2) + (T{3} * u2 * u2)) / T{8};
}

} // namespace detail

/**
 * @brief Smoothed sign: an odd quintic through ±@p width, exactly ±1 outside it.
 *
 * @f$ s(u) = \tfrac{u}{8}(15 - 10u^2 + 3u^4) @f$ on @f$ u = x/w \in [-1, 1] @f$: value ±1 and
 * zero first and second derivatives at the band edges (C²), slope 15/(8w) through zero.
 * Unlike tanh or x/(|x|+ε) it reaches ±1 exactly, so outside the band it is the true sign,
 * and it costs a few multiplies. @p width ≤ 0, not finite, or subnormal (too small to invert)
 * gives the plain sign.
 *
 * A law that smooths its sign by one width every tick checks the width and forms 1/w where the
 * width is set, then calls detail::smooth_sign_scaled (STSMCController): no test and no division
 * in its tick.
 */
template<typename T>
[[nodiscard]] constexpr T smooth_sign(T x, T width) {
    if (!(width > T{0}) || !detail::invertible(width)) {
        return static_cast<T>(sgn(x)); // a band too narrow to scale by is the plain sign, to rounding
    }
    return detail::smooth_sign_scaled(x, T{1} / width);
}

/**
 * @brief Copy sign — magnitude of @p mag with the sign of @p sgn_src.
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
 * @brief Finiteness test — false for NaN and ±∞.
 *
 * Always uses IEEE-754 exponent bit inspection (`detail::isfinite`), not
 * `std::isfinite` and not a pure FP comparison. Correct at compile time and at
 * runtime even under `-ffast-math` / `-ffinite-math-only` (where libm
 * `isfinite` is allowed to be a no-op). Divergence guards that only care about
 * large finite values should still use a magnitude bound.
 *
 * @tparam T Numeric type (floating-point)
 */
template<typename T>
constexpr bool isfinite(T x) {
    return detail::isfinite(x);
}

/**
 * @brief True if @p x is finite and strictly greater than zero.
 *
 * Validation helper for design configs (cutoff frequencies, durations,
 * amplitudes, sample periods, …).
 *
 * @tparam T Numeric type (floating-point)
 */
template<typename T>
[[nodiscard]] constexpr bool finite_positive(T x) {
    return damp::isfinite(x) && (x > T{0});
}

/**
 * @brief True if @p x is finite and non-negative (x ≥ 0).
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
 * @brief Magnitude to decibels, 20·log10(mag).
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
 * @brief Decibels to magnitude, 10^(db/20).
 * @note Compare with MATLAB®'s db2mag(db).
 * @tparam T Numeric type (floating-point)
 */
template<typename T = double>
    requires damp::is_floating_point_v<T>
constexpr T db2mag(T db) {
    return damp::pow(T{10}, db / T{20});
}

/**
 * @brief Radians to degrees, rad·180/π.
 * @note Compare with MATLAB®'s rad2deg(rad).
 * @tparam T Numeric type (floating-point)
 */
template<typename T = double>
    requires damp::is_floating_point_v<T>
constexpr T rad2deg(T rad) {
    return rad * (T{180} / damp::numbers::pi_v<T>);
}

/**
 * @brief Degrees to radians, deg·π/180.
 * @note Compare with MATLAB®'s deg2rad(deg).
 * @tparam T Numeric type (floating-point)
 */
template<typename T = double>
    requires damp::is_floating_point_v<T>
constexpr T deg2rad(T deg) {
    return deg * (damp::numbers::pi_v<T> / T{180});
}

/**
 * @brief Wrap @p x into the half-open interval [min, max) (period max − min).
 *
 * Round-to-nearest reduction about the interval midpoint: `x − range·nearbyint((x
 * − mid)·(1/range))`. For the common angle case `wrap(θ, −π, π)` this is the cheap
 * phase-reduction kernel — when the bounds are compile-time constants (e.g. ±π)
 * the reciprocal is one too, with or without -ffast-math, so the inlined form is one
 * multiply by it plus one round-to-nearest, with no runtime divide.
 *
 * Once ulp(x) approaches the period (|x| ≳ range/ε) the product above no longer
 * holds the remainder; the result then falls back to the exact remainder of x
 * and stays in [min, max), but x itself no longer resolves the angle. An empty
 * interval (max ≤ min), or one whose width is not finite or is subnormal, returns min.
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
 * @brief Wrap an angle to [−π, π)
 *
 * Shortest-arc residual / signed phase error: heading innovation, PLL angle
 * error, joint nearest-branch, motor electrical angle when a bipolar wrap is
 * preferred. For a *stored* PLL phase that locks near 0, prefer @ref wrap_two_pi
 * so the discontinuity sits at a full turn rather than at ±π (180°).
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
 * @brief Wrap an angle to [0, 2π)
 *
 * Natural range for a PLL / VCO phase integrator that locks about 0: noise near
 * lock does not flicker across a wrap seam, and split-phase 180° is interior to
 * the open interval of @ref wrap_pi.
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
 *        sampled placement, the DOB's and the PLL's per-sample gains)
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

} // namespace detail

/** @brief A first-order lag's step under the designs' own detail: design::pid and design::innovation_dob take it, as the InnovationDOB's set_gains does. */
namespace design::detail {

using ::damp::detail::all_finite;
using ::damp::detail::one_minus_exp_neg_over_x;

} // namespace design::detail

} // namespace damp
