// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/math/math.hpp"

/**
 * @file constexpr_math.hpp
 * @brief Compile-time scalar math for the damp:: dispatch layer.
 *
 * Bodies used when `std::is_constant_evaluated()` is true (and by the freestanding
 * `SeriesMathBackend`): Newton–Raphson (`sqrt`, `cbrt` after exact power-of-two
 * scaling), atanh series `log` after exact power-of-two scaling, fdlibm polynomial kernels on |r| ≤ π/4 after π/2 quadrant reduction
 * (`sin`/`cos`/`sincos`/`tan`), Taylor `exp`, fdlibm-style multi-interval atan
 * (asin/acos via atan2), Cody–Waite argument reduction with per-type splits,
 * cast-based `floor`/`ceil`/`fmod`, and a bit-pattern `isfinite`.
 *
 * No damp backend coupling: this header includes only freestanding standard
 * headers (`<bit>`, `<cstdint>`, `<limits>`, `<type_traits>`). It does not pull
 * `damp/backend.hpp` (std/ETL vocabulary) or `MathBackend` / libm. π and the
 * `sincos` result type are local; public wrappers map them to `damp::numbers` /
 * `damp::pair` in math.hpp / series_backend.hpp.
 *
 * Everything here lives in namespace damp::detail and is not part of the public
 * API; call the dispatching wrappers in math.hpp instead. Domain policies
 * (non-positive → 0, `|x|>1` clamp for inverse trig, `fmod` by zero → 0) are
 * self-contained here so freestanding callers match the public dispatcher.
 *
 * @see math.hpp for the public dispatch layer
 */

#include "damp/backend.hpp"

namespace damp::detail {

/** @brief Local π (same digits as `damp::numbers::pi_v`; kept here to avoid backend.hpp). */
template<typename T>
inline constexpr T pi_v = static_cast<T>(3.141592653589793238462643383279502884L);

/** @brief `{sin, cos}` result — plain aggregate so this header never needs `damp::pair`. */
template<typename T>
struct sincos_result {
    T sin;
    T cos;
};

// ---------------------------------------------------------------------------
// Inverse-trig kernel — fdlibm / SunPro atan (public domain notice preserved
// in the coefficient block). Multi-interval reduction + odd/even split poly,
// ~1 ULP on double; evaluated entirely in constexpr without integer bit casts.
// ---------------------------------------------------------------------------

// Coefficients from FreeBSD msun s_atan.c (SunPro). Decimal values round-trip
// to the intended IEEE doubles.
inline constexpr double atan_aT[] = {
    +3.33333333333329318027e-01,
    -1.99999999998764832476e-01,
    +1.42857142725034663711e-01,
    -1.11111104054623557880e-01,
    +9.09088713343650656196e-02,
    -7.69187620504482999495e-02,
    +6.66107313738753120669e-02,
    -5.83357013379057348645e-02,
    +4.97687799461593236017e-02,
    -3.65315727442169155270e-02,
    +1.62858201153657823623e-02,
};

inline constexpr double atan_hi[] = {
    +4.63647609000806093515e-01, // atan(0.5)
    +7.85398163397448278999e-01, // atan(1)
    +9.82793723247329054082e-01, // atan(1.5)
    +1.57079632679489655800e+00, // atan(inf) = π/2
};

inline constexpr double atan_lo[] = {
    +2.26987774529616870924e-17,
    +3.06161699786838301793e-17,
    +1.39033110312309984516e-17,
    +6.12323399573676603587e-17,
};

/**
 * @brief True when @p x is strictly inside the open range of `long long` after cast to
 * `T` (so `static_cast<long long>(x)` is defined). Outside that range every
 * finite binary `float`/`double` is already an integer (ulp ≥ 1 long before
 * |x| reaches 2⁶³), so floor/ceil/trunc can return @p x unchanged.
 */
template<typename T>
constexpr bool in_long_long_cast_range(T x) {
    // LLONG_MAX is not exactly representable as double (rounds to 2⁶³); LLONG_MIN
    // is exact (−2⁶³). Open bounds avoid a cast at the unrepresentable endpoint.
    constexpr T hi = static_cast<T>(damp::numeric_limits<long long>::max());
    constexpr T lo = static_cast<T>(damp::numeric_limits<long long>::min());
    return (x > lo) && (x < hi);
}

/**
 * @brief Round to nearest integer (ties away from zero), returned as long long.
 *
 * Used for argument reduction in the constexpr trig/exp paths. Values outside
 * the long-long range are clamped; @ref reduce_half_pi bounds the remainder
 * that results.
 */
template<typename T>
constexpr long long lround_away(T x) {
    const T y = x >= T{0} ? x + static_cast<T>(0.5) : x - static_cast<T>(0.5);
    if (!in_long_long_cast_range(y)) {
        return y >= T{0} ? damp::numeric_limits<long long>::max()
                         : damp::numeric_limits<long long>::min();
    }
    return static_cast<long long>(y);
}

/**
 * @brief Keep @p v as computed: stops `-ffast-math` from reassociating a Cody–Waite
 * reduction `(x − k·hi) − k·lo` into `x − k·(hi + lo)` when the series run at
 * runtime (constant evaluation is never reassociated). Where the compiler has no builtin for it, an
 * empty asm hands @p v back unchanged: not volatile, so the compiler still schedules around it.
 */
template<typename T>
constexpr T assoc_barrier(T v) {
#if defined(__has_builtin)
#if __has_builtin(__builtin_assoc_barrier)
    return __builtin_assoc_barrier(v);
#elif defined(__clang__) && (defined(__x86_64__) || defined(__i386__)) && __has_builtin(__arithmetic_fence)
    if (!damp::is_constant_evaluated()) {
        return __arithmetic_fence(v); // clang implements the fence on x86 targets only
    }
#endif
#endif
#if (defined(__GNUC__) || defined(__clang__)) && defined(__arm__) && defined(__ARM_FP)
    if (!damp::is_constant_evaluated()) { // clang on ARM has neither builtin: an empty asm pins v in a VFP register
        if constexpr (damp::is_same_v<T, float>) {
            asm("" : "+t"(v));
        } else {
            asm("" : "+w"(v));
        }
    }
#elif (defined(__GNUC__) || defined(__clang__)) && defined(__aarch64__)
    if (!damp::is_constant_evaluated()) { // AArch64 has no "t" constraint; "w" is any FP/SIMD register
        asm("" : "+w"(v));
    }
#elif defined(__GNUC__) && !defined(__clang__) && (__GNUC__ < 12) && defined(__x86_64__)
    if (!damp::is_constant_evaluated()) { // GCC 11 has no builtin: an empty asm pins v in an SSE register
        asm("" : "+x"(v));
    }
#elif defined(__clang__)
    if (!damp::is_constant_evaluated()) { // any other clang target (TI C29, RISC-V, soft-float ARM)
#if defined(__C29__)
        if constexpr (damp::is_same_v<T, float>) {
            asm("" : "+M"(v)); // an FPU32 register: no instruction
            return v;
        }
#endif
        asm("" : "+m"(v)); // no register constraint to name: through memory, a store and a reload
    }
#endif
    return v;
}

/**
 * @brief Horner's rule on coeffs[First], coeffs[First + Stride], … over @p Count of them, steps `J`,
 * each sum through assoc_barrier: a function whose parameters are the data, not a closure
 */
template<size_t First, size_t Stride, size_t Count, typename T, size_t N, size_t... J>
constexpr T horner_steps(T x, const T (&coeffs)[N], damp::index_sequence<J...> /*steps*/) {
    T p = coeffs[First + (Stride * (Count - 1))];
    ((p = assoc_barrier(coeffs[First + (Stride * (Count - 2 - J))] + (x * p))), ...);
    return p;
}

/**
 * @brief Σ coeffs[First + Stride·j]·x^j by Horner, unrolled at compile time
 *
 * Every sum passes through assoc_barrier, so each compiler and flag set evaluates this order: the
 * bits then differ only where a target fuses the multiply-adds.
 */
template<size_t First = 0, size_t Stride = 1, typename T, size_t N>
constexpr T horner_strided(T x, const T (&coeffs)[N]) {
    constexpr size_t count = (N - First + Stride - 1) / Stride;
    static_assert(count >= 1, "horner_strided requires at least one coefficient");
    return horner_steps<First, Stride, count>(x, coeffs, damp::make_index_sequence<count - 1>{});
}

/**
 * @brief Round @p x to the nearest integer, ties to even, where |x| ≤ 2²² (float) or 2⁵¹ (double)
 *
 * Adding 1.5·2²³ (1.5·2⁵²) leaves no fraction bits, so the addition rounds x, and subtracting it
 * back is exact: two additions on any FPU, no branch and no library call. The fences keep
 * -fassociative-math from cancelling the pair, and from moving it into the caller's x − n.
 */
template<typename T>
constexpr T round_even_bounded(T x) {
    constexpr T shift = static_cast<T>(1.5) / damp::numeric_limits<T>::epsilon();
    return assoc_barrier(assoc_barrier(x + shift) - shift);
}

/**
 * @brief Keep @p bits opaque at run time, so an integer test on a float's bit pattern
 * is not folded from the float's value class.
 *
 * Under `-ffinite-math-only` (implied by `-ffast-math`) clang marks float arguments
 * `nofpclass(nan inf)` and folds an exponent-mask test on their `std::bit_cast` to
 * "finite". The empty asm hides the integer from that analysis; GCC does not fold the
 * test today, but gets the barrier too. Mask before the barrier (pass `bits & mask`):
 * the bare cast as an asm operand makes arm-none-eabi-gcc spill the float through the
 * stack instead of one vmov. Constant evaluation is unaffected.
 */
template<typename U>
constexpr U opaque_bits(U bits) {
    if (!damp::is_constant_evaluated()) {
        asm("" : "+r"(bits));
    }
    return bits;
}

/**
 * @brief Keep @p v opaque at run time, so no rewrite sees how it was computed.
 *
 * For a value divided by a scale so that its square stays in range: under -ffast-math g++ 17
 * rewrites (a/b)² as a²/b², whose squares overflow or underflow (#690). assoc_barrier does not
 * stop it. The value passes through an integer register, two moves on ARM.
 */
template<typename T>
constexpr T opaque_value(T v) {
    if (damp::is_constant_evaluated()) {
        return v;
    }
    if constexpr (damp::is_same_v<T, float>) {
        return damp::bit_cast<float>(opaque_bits(damp::bit_cast<uint32_t>(v)));
    } else if constexpr (damp::is_same_v<T, double>) {
        return damp::bit_cast<double>(opaque_bits(damp::bit_cast<uint64_t>(v)));
    } else {
        return assoc_barrier(v);
    }
}

/** @brief |x|. */
template<typename T>
constexpr T abs(T x) {
    return x >= T{0} ? x : -x;
}

template<typename T>
constexpr bool isfinite(T x); // bit-pattern test, defined at the end of this header

/**
 * @brief Round to nearest integer; ties to even (IEEE default / `std::nearbyint`
 *        under `FE_TONEAREST`).
 *
 * Adds and subtracts 2²³ (float, 2⁵² for double) on |x|, as @ref round_even_bounded does, so it
 * needs no integer conversion and no library call. Full range: |x| ≥ 2²³ is already an integer,
 * and is returned as it is, as ±Inf and NaN are.
 */
template<typename T>
constexpr T nearbyint(T x) {
    constexpr T shift = T{1} / damp::numeric_limits<T>::epsilon();
    const T     ax = abs(x);
    const T     n = assoc_barrier(assoc_barrier(ax + shift) - shift);
    return (ax < shift) ? (x < T{0} ? -n : n) : x;
}

/** @brief Argument and scale of @ref reduce_for_root. */
template<typename T, int Root>
struct RootReduced {
    T x;     ///< Reduced argument in [1, 2^Root)
    T scale; ///< 2^k with root(input) = scale · root(x)
};

/**
 * @brief Exact power-of-two range reduction for the Newton root kernels.
 *
 * Rescales finite @p x > 0 by 2^(Root·k) into [1, 2^Root) and returns the
 * matching 2^k in @c scale, so root(x_in) = scale · root(x). Every multiply is
 * by a power of two (exact, subnormals included), and coarse 2^(±16·Root) steps
 * bound the loop count over the whole float/double exponent range.
 */
template<typename T, int Root>
constexpr RootReduced<T, Root> reduce_for_root(T x) {
    constexpr T big = static_cast<T>(1ULL << (Root * 16)); // 2^(16·Root)
    constexpr T big_root = T{65536};                       // 2^16
    constexpr T step = static_cast<T>(1ULL << Root);       // 2^Root
    T           scale = T{1};
    while (x >= big) {
        x /= big;
        scale *= big_root;
    }
    while (x < T{1} / big) {
        x *= big;
        scale /= big_root;
    }
    while (x >= step) {
        x /= step;
        scale *= T{2};
    }
    while (x < T{1}) {
        x *= step;
        scale /= T{2};
    }
    return {x, scale};
}

/**
 * @brief Square root via Newton–Raphson after exact power-of-four reduction into
 * [1, 4) (converges in a handful of steps for any finite @p x). Domain
 * @p x < 0 → 0 (library policy under `-ffinite-math-only` / constant
 * evaluation — no NaN).
 */
template<typename T>
constexpr T sqrt(T x) {
    if (x <= T{0}) {
        return T{0};
    }
    if (!isfinite(x)) {
        return x; // +inf / NaN pass through (the reduction loops need a finite x)
    }
    const auto red = reduce_for_root<T, 2>(x);
    // Tangent of √ at 9/4: lies above the concave √ (so Newton decreases
    // monotonically) and is within 8.4% on [1, 4) — about one step saved over (x+1)/2.
    T guess = (red.x / T{3}) + static_cast<T>(0.75);
    for (int i = 0; i < 50; ++i) {
        const T next = (guess + (red.x / guess)) / T{2};
        if (next >= guess) {
            break;
        }
        guess = next;
    }
    return guess * red.scale;
}

/**
 * @brief Cube root via Newton–Raphson after exact power-of-eight reduction into
 * [1, 8); preserves sign for negative x.
 */
template<typename T>
constexpr T cbrt(T x) {
    if (x == T{0} || !isfinite(x)) {
        return x; // ±0, ±inf, NaN pass through
    }
    const bool neg = x < T{0};
    const auto red = reduce_for_root<T, 3>(neg ? -x : x);
    // Tangent of ∛ at 27/8: above the concave ∛ (monotone Newton), within 15% on [1, 8).
    T guess = (red.x / static_cast<T>(6.75)) + T{1};
    for (int i = 0; i < 50; ++i) {
        const T next = ((T{2} * guess) + (red.x / (guess * guess))) / T{3};
        if (next >= guess) {
            break;
        }
        guess = next;
    }
    const T r = guess * red.scale;
    return neg ? -r : r;
}

/**
 * @brief Arctangent on [0, ∞) — fdlibm range reduction + split odd/even poly.
 *
 * Breakpoints at 7/16, 11/16, 19/16, 39/16; kernel
 * @f$ x - x(s_1+s_2) @f$ or @f$ \mathrm{atanhi}_k - ((x(s_1+s_2)-\mathrm{atanlo}_k)-x) @f$.
 */
template<typename T>
constexpr T atan_nonneg(T x) {
    // |x| ≥ 2^66 → ±π/2 (argument is already non-negative here).
    if (x >= static_cast<T>(0x1p66)) {
        return static_cast<T>(atan_hi[3]) + static_cast<T>(atan_lo[3]);
    }

    int id = -1;
    if (x < static_cast<T>(0.4375)) { // [0, 7/16)
        if (x < static_cast<T>(0x1p-27)) {
            return x; // underflow / identity
        }
    } else if (x < static_cast<T>(1.1875)) { // [7/16, 19/16)
        if (x < static_cast<T>(0.6875)) {    // [7/16, 11/16)
            id = 0;
            x = ((T{2} * x) - T{1}) / (T{2} + x);
        } else { // [11/16, 19/16)
            id = 1;
            x = (x - T{1}) / (x + T{1});
        }
    } else if (x < static_cast<T>(2.4375)) { // [19/16, 39/16)
        id = 2;
        x = (x - static_cast<T>(1.5)) / (T{1} + (static_cast<T>(1.5) * x));
    } else { // [39/16, 2^66)
        id = 3;
        x = -T{1} / x;
    }

    const T z = x * x;
    const T w = z * z;
    // Split sum aT[i] z^{i+1} into odd/even parts in w = z² (fdlibm layout).
    T s1 = static_cast<T>(atan_aT[10]);
    s1 = static_cast<T>(atan_aT[8]) + (w * s1);
    s1 = static_cast<T>(atan_aT[6]) + (w * s1);
    s1 = static_cast<T>(atan_aT[4]) + (w * s1);
    s1 = static_cast<T>(atan_aT[2]) + (w * s1);
    s1 = static_cast<T>(atan_aT[0]) + (w * s1);
    s1 *= z;

    T s2 = static_cast<T>(atan_aT[9]);
    s2 = static_cast<T>(atan_aT[7]) + (w * s2);
    s2 = static_cast<T>(atan_aT[5]) + (w * s2);
    s2 = static_cast<T>(atan_aT[3]) + (w * s2);
    s2 = static_cast<T>(atan_aT[1]) + (w * s2);
    s2 *= w;

    if (id < 0) {
        return x - (x * (s1 + s2));
    }
    const T hi = static_cast<T>(atan_hi[id]);
    const T lo = static_cast<T>(atan_lo[id]);
    return hi - (((x * (s1 + s2)) - lo) - x);
}

/** @brief Single-argument arctangent ∈ (−π/2, π/2). Odd; uses @ref atan_nonneg. */
template<typename T>
constexpr T atan(T x) {
    const T ax = x >= T{0} ? x : -x;
    const T r = atan_nonneg(ax);
    return x < T{0} ? -r : r;
}

/**
 * @brief Two-argument arctangent ∈ [−π, π].
 *
 * Uses @ref atan_nonneg on the magnitude ratio (argument ≤ 1), then restores
 * quadrant from the signs of @p x and @p y.
 */
template<typename T>
constexpr T atan2(T y, T x) {
    constexpr T pi = pi_v<T>;
    constexpr T half_pi = pi / T{2};

    if (x == T{0}) {
        if (y > T{0}) {
            return half_pi;
        }
        if (y < T{0}) {
            return -half_pi;
        }
        return T{0};
    }

    const T ax = x >= T{0} ? x : -x;
    const T ay = y >= T{0} ? y : -y;
    T       a = (ay > ax) ? (half_pi - atan_nonneg(ax / ay)) : atan_nonneg(ay / ax);
    if (x < T{0}) {
        a = pi - a;
    }
    return y < T{0} ? -a : a;
}

/**
 * @brief Arcsine ∈ [−π/2, π/2]. Clamps |x| > 1.
 *
 * @f$ \arcsin x = \mathrm{atan2}\bigl(x,\sqrt{(1-x)(1+x)}\bigr) @f$ — product form
 * under the root avoids cancellation near |x| = 1.
 */
template<typename T>
constexpr T asin(T x) {
    constexpr T half_pi = pi_v<T> / T{2};
    if (x >= T{1}) {
        return half_pi;
    }
    if (x <= T{-1}) {
        return -half_pi;
    }
    return atan2(x, sqrt((T{1} - x) * (T{1} + x)));
}

/**
 * @brief Arccosine ∈ [0, π]. Clamps |x| > 1.
 *
 * @f$ \arccos x = \mathrm{atan2}\bigl(\sqrt{(1-x)(1+x)}, x\bigr) @f$.
 */
template<typename T>
constexpr T acos(T x) {
    if (x >= T{1}) {
        return T{0};
    }
    if (x <= T{-1}) {
        return pi_v<T>;
    }
    return atan2(sqrt((T{1} - x) * (T{1} + x)), x);
}

/** @brief Result of `reduce_half_pi`: x = k·π/2 + r. */
template<typename T>
struct QuadrantReduced {
    T   r;        ///< Remainder in about [−π/4, π/4], bounded to [−1, 1]
    int quadrant; ///< k mod 4, in {0, 1, 2, 3}
};

/**
 * @brief Quadrant reduction: x = k·π/2 + r with |r| ≲ π/4 (Cody–Waite).
 *
 * The π/2 split is per type, with the low bits of the leading words cleared so
 * the products k·word are exact: double uses two words (exact for |k| < 2²⁰,
 * |x| ≲ 1.6·10⁶ rad), float four words whose first three hold 8 bits each
 * (exact for |k| < 2¹⁶, |x| ≲ 10⁵ rad). Past that range the remainder carries an
 * error of about ulp(x). Where that error leaves the polynomial chart (ulp(x) of
 * order 1 rad) r is clamped to [−1, 1], so sin and cos stay in [−1, 1] and tan
 * stays finite for every finite argument; the value carries no information there.
 *
 * @see "Software Manual for the Elementary Functions" (Cody, Waite, 1980), §8.
 */
template<typename T>
constexpr QuadrantReduced<T> reduce_half_pi(T x) {
    if (abs(x) <= static_cast<T>(0.785398163397448309616)) { // |x| ≤ π/4: already reduced
        return {x, 0};
    }
    constexpr T     two_over_pi = static_cast<T>(0.63661977236758134308);
    const long long k = lround_away(x * two_over_pi);
    const T         kreal = static_cast<T>(k);
    T               r{};
    if constexpr (damp::is_same_v<T, float>) {
        r = assoc_barrier(x - (kreal * 1.5703125f));
        r = assoc_barrier(r - (kreal * 4.825592041015625e-04f));
        r = assoc_barrier(r - (kreal * 1.2665987014770508e-06f));
        r = r - (kreal * 9.92093629470503e-10f);
    } else {
        constexpr T half_pi_hi = static_cast<T>(1.57079632673412561417);
        constexpr T half_pi_lo = static_cast<T>(6.07710050650619224932e-11);
        r = assoc_barrier(x - (kreal * half_pi_hi)) - (kreal * half_pi_lo);
    }
    if (r > T{1}) {
        r = T{1};
    } else if (r < T{-1}) {
        r = T{-1};
    }
    return {r, static_cast<int>(k & 3LL)};
}

/**
 * @brief Sine kernel on |r| ≤ π/4: fdlibm's minimax polynomial in r² (error < 2⁻⁵⁸).
 * Straight-line Horner keeps constant evaluation cheap.
 */
template<typename T>
constexpr T sin_kernel(T r) {
    constexpr T S1 = static_cast<T>(-1.66666666666666324348e-01);
    constexpr T S2 = static_cast<T>(8.33333333332248946124e-03);
    constexpr T S3 = static_cast<T>(-1.98412698298579493134e-04);
    constexpr T S4 = static_cast<T>(2.75573137070700676789e-06);
    constexpr T S5 = static_cast<T>(-2.50507602534068634195e-08);
    constexpr T S6 = static_cast<T>(1.58969099521155010221e-10);
    const T     z = r * r;
    const T     p = S2 + (z * (S3 + (z * (S4 + (z * (S5 + (z * S6)))))));
    return r + ((z * r) * (S1 + (z * p)));
}

/** @brief Cosine kernel on |r| ≤ π/4: fdlibm's minimax polynomial in r² (error < 2⁻⁵⁸). */
template<typename T>
constexpr T cos_kernel(T r) {
    constexpr T C1 = static_cast<T>(4.16666666666666019037e-02);
    constexpr T C2 = static_cast<T>(-1.38888888888741095749e-03);
    constexpr T C3 = static_cast<T>(2.48015872894767294178e-05);
    constexpr T C4 = static_cast<T>(-2.75573143513906633035e-07);
    constexpr T C5 = static_cast<T>(2.08757232129817482790e-09);
    constexpr T C6 = static_cast<T>(-1.13596475577881948265e-11);
    const T     z = r * r;
    const T     p = z * (C1 + (z * (C2 + (z * (C3 + (z * (C4 + (z * (C5 + (z * C6))))))))));
    return T{1} - ((static_cast<T>(0.5) * z) - (z * p));
}

/** @brief {sin(x), cos(x)} from one quadrant reduction and the |r| ≤ π/4 kernels. */
template<typename T>
constexpr sincos_result<T> sincos(T x) {
    const auto red = reduce_half_pi(x);
    const T    s = sin_kernel(red.r);
    const T    c = cos_kernel(red.r);
    switch (red.quadrant) {
        case 0:
            return {s, c};
        case 1:
            return {c, -s};
        case 2:
            return {-s, -c};
        default:
            return {-c, s};
    }
}

// The two tables name their size: in constant evaluation clang 19 reads a variable template's array of
// deduced bound as one of unknown bound, and refuses it.

/** @brief sin(2πr) = r·P(u), u = r², |r| ≤ 1/8 turn: minimax, the float fit on its own rounded coefficients (absolute error 5e-9, double 3.3e-18) */
template<typename T>
inline constexpr T sin_turns_coeffs[7] = {
    static_cast<T>(0x1.921fb54442d18p+2),
    static_cast<T>(-0x1.4abbce625be41p+5),
    static_cast<T>(0x1.466bc67758700p+6),
    static_cast<T>(-0x1.32d2cce2d5363p+6),
    static_cast<T>(0x1.50782fca38d4fp+5),
    static_cast<T>(-0x1.e30063a0372b0p+3),
    static_cast<T>(0x1.e3eed5cfb0124p+1),
};
template<>
inline constexpr float sin_turns_coeffs<float>[] = {
    +6.283185005187988e+0f,
    -4.134150695800781e+1f,
    +8.157170104980469e+1f,
    -7.461544799804688e+1f,
};

/** @brief cos(2πr) = 1 + u·Q(u), u = r², |r| ≤ 1/8 turn: minimax, the float fit on its own rounded coefficients (absolute error 4e-10, double 3.3e-20) */
template<typename T>
inline constexpr T cos_turns_coeffs[7] = {
    static_cast<T>(-0x1.3bd3cc9be45dep+4),
    static_cast<T>(0x1.03c1f081b5ab0p+6),
    static_cast<T>(-0x1.55d3c7e3c95bcp+6),
    static_cast<T>(0x1.e1f50683b42c5p+5),
    static_cast<T>(-0x1.a6d1ecb73fce9p+4),
    static_cast<T>(0x1.f9cc6acf8adcdp+2),
    static_cast<T>(-0x1.b26fe84938730p+0),
};
template<>
inline constexpr float cos_turns_coeffs<float>[] = {
    -1.973920822143555e+1f,
    +6.493914031982422e+1f,
    -8.542311859130860e+1f,
    +5.856117248535156e+1f,
};

/**
 * @brief {sin, cos} of quadrant/4 + r turns, |r| ≤ 1/8; only the quadrant's low two bits count
 *
 * Polynomials in r itself, so no product with 2π rounds. sin is r·c₀ plus a small r³ term, so a
 * fused multiply-add leaves one rounding at the result's size. At r = 0 the pair is exact: ±1 and 0. The
 * quadrant swaps and signs the pair by selects.
 */
template<typename T>
constexpr sincos_result<T> sincos_quadrant_turns(T r, uint32_t quadrant) {
    const T    u = r * r;
    const T    s = assoc_barrier((r * sin_turns_coeffs<T>[0]) + assoc_barrier((r * u) * horner_strided<1>(u, sin_turns_coeffs<T>)));
    const T    c = assoc_barrier(T{1} + (u * horner_strided(u, cos_turns_coeffs<T>)));
    const bool swap = (quadrant & 1U) != 0U;
    const T    sin_abs = swap ? c : s;
    const T    cos_abs = swap ? s : c;
    return {((quadrant & 2U) != 0U) ? -sin_abs : sin_abs, (((quadrant + 1U) & 2U) != 0U) ? -cos_abs : cos_abs};
}

/** @brief |t| ≥ 2²⁰ (float) or 2²⁸ (double), so that round(4t) fits an int32; ±Inf or NaN, on the bit pattern (-ffast-math may fold a comparison). */
template<typename T>
constexpr bool turns_past_hot_range(T t) {
    if constexpr (damp::is_same_v<T, float>) {
        return opaque_bits(damp::bit_cast<uint32_t>(t) & 0x7fffffffU) >= 0x49800000U;
    } else {
        return opaque_bits(static_cast<uint32_t>(damp::bit_cast<uint64_t>(t) >> 32U) & 0x7fffffffU) >= 0x41b00000U;
    }
}

/**
 * @brief {sin(2πt), cos(2πt)} of an angle in turns
 *
 * The quadrant is q = round(4t) and the remainder r = t − q/4 is exact for every t, since both are
 * multiples of ulp(t) and r is the smaller: the only errors are the polynomial's and the rounding
 * of its evaluation. Past 2²⁰ turns (float; 2²⁸ for double) the whole turns come off first, which
 * is exact too. ±Inf and NaN are returned in both.
 */
template<typename T>
constexpr sincos_result<T> sincos_turns(T t) {
    if (turns_past_hot_range(t)) [[unlikely]] {
        if (!isfinite(t)) {
            return {t, t};
        }
        t -= nearbyint(t);
    }
    const T n = round_even_bounded(T{4} * t);
    return sincos_quadrant_turns(t - (static_cast<T>(0.25) * n), static_cast<uint32_t>(static_cast<int32_t>(n)));
}

/** @brief {sin, cos} of count · 2⁻³² turn: the quadrant and the remainder are integers, so the reduction is exact */
template<typename T>
constexpr sincos_result<T> sincos_phase(uint32_t count) {
    const uint32_t quadrant = (count + (uint32_t{1} << 29U)) >> 30U; // round(4θ)
    const auto     rest = static_cast<int32_t>(count - (quadrant << 30U));
    return sincos_quadrant_turns(static_cast<T>(rest) * static_cast<T>(0x1p-32), quadrant);
}

/**
 * @brief Sine (quadrant reduction + polynomial kernel).
 *
 * A few ulp for |x| ≲ 100 rad, relative accuracy kept next to the zeros; over the
 * exact-reduction range of @ref reduce_half_pi the absolute error stays near
 * ulp(1). Bounded to [−1, 1] beyond it.
 */
template<typename T>
constexpr T sin(T x) {
    const auto red = reduce_half_pi(x); // one kernel per quadrant, not both
    switch (red.quadrant) {
        case 0:
            return sin_kernel(red.r);
        case 1:
            return cos_kernel(red.r);
        case 2:
            return -sin_kernel(red.r);
        default:
            return -cos_kernel(red.r);
    }
}

/** @brief Cosine (quadrant reduction + polynomial kernel; accuracy as @ref sin). */
template<typename T>
constexpr T cos(T x) {
    const auto red = reduce_half_pi(x);
    switch (red.quadrant) {
        case 0:
            return cos_kernel(red.r);
        case 1:
            return -sin_kernel(red.r);
        case 2:
            return -cos_kernel(red.r);
        default:
            return sin_kernel(red.r);
    }
}

/**
 * @brief Tangent as a kernel ratio after quadrant reduction: sin r / cos r for even
 * k, −cos r / sin r for odd k. Within the exact-reduction range of
 * @ref reduce_half_pi the reduced r keeps relative accuracy next to the poles,
 * so tan stays relatively accurate there.
 */
template<typename T>
constexpr T tan(T x) {
    const auto red = reduce_half_pi(x);
    const T    s = sin_kernel(red.r);
    const T    c = cos_kernel(red.r);
    return ((red.quadrant & 1) == 0) ? (s / c) : (-c / s);
}

/**
 * @brief ln 2 = hi + lo with the low bits of hi cleared, so k·hi is exact for every
 * binary exponent k of @p T (float: hi holds 16 bits; double: 32 bits).
 */
template<typename T>
inline constexpr T ln2_hi_v = damp::is_same_v<T, float> ? static_cast<T>(6.93145751953125e-01f)
                                                        : static_cast<T>(6.93147180369123816490e-01);

/** @brief Low word of the ln 2 split: ln 2 − @ref ln2_hi_v, rounded to @p T. */
template<typename T>
inline constexpr T ln2_lo_v = damp::is_same_v<T, float> ? static_cast<T>(1.428606765330187e-06f)
                                                        : static_cast<T>(1.90821492927058770002e-10);

/**
 * @brief exp via ln2 argument reduction (eˣ = 2ᵏ·eʳ, |r| ≤ ln2/2) and a
 * Taylor series on the remainder. Over/underflow saturates to `max()` / `0`
 * (no ±inf under `-ffinite-math-only`); thresholds are per-`T` (`float` vs
 * `double` range).
 */
template<typename T>
constexpr T exp(T x) {
    // Largest x whose exp(x) is finite (float: the float just below ln(FLT_MAX)),
    // and ~log(min subnormal), type-scaled.
    constexpr T overflow_x = damp::is_same_v<T, float> ? static_cast<T>(88.72283172607421875f)
                                                       : static_cast<T>(709.782712893384);
    constexpr T underflow_x = damp::is_same_v<T, float> ? static_cast<T>(-103.278929f)
                                                        : static_cast<T>(-745.133219101941);
    if (x > overflow_x) {
        return damp::numeric_limits<T>::max();
    }
    if (x < underflow_x) {
        return T{0};
    }
    if (!isfinite(x)) {
        return x; // NaN (±inf were saturated above)
    }

    constexpr T     inv_ln2 = static_cast<T>(1.44269504088896340736);
    const long long k = lround_away(x * inv_ln2);
    const T         kreal = static_cast<T>(k);
    const T         r = assoc_barrier(x - (kreal * ln2_hi_v<T>)) - (kreal * ln2_lo_v<T>);

    T result = T{1};
    T term = T{1};
    for (int n = 1; n <= 14; ++n) {
        term *= r / T(n);
        result += term;
    }

    // Scale by 2^k via repeated doubling/halving on the O(1)-magnitude series
    // result so intermediates stay finite — forming 2^k directly would overflow
    // to ∞ on the final squaring for large k, which is not a constant expression
    // even when the final exp(x) is finite.
    if (k >= 0) {
        for (long long i = 0; i < k; ++i) {
            result *= T{2};
        }
    } else {
        for (long long i = 0; i < -k; ++i) {
            result *= static_cast<T>(0.5);
        }
    }
    return result;
}

/**
 * @brief Natural log: exact power-of-two reduction, then an atanh series.
 *
 * @f$ x = 2^m y @f$ with @f$ y \in [1/\sqrt2, \sqrt2) @f$ (exact scaling, so
 * subnormals and 1e±300 cost a few steps and lose nothing), then
 * @f$ \ln y = 2\,\mathrm{atanh}\,s @f$, @f$ s = (y-1)/(y+1) @f$, |s| < 0.172,
 * and @f$ \ln x = m \ln 2 + \ln y @f$ with a two-part ln 2.
 * Domain @p x ≤ 0 → 0; +inf / NaN pass through.
 */
template<typename T>
constexpr T log(T x) {
    if (x <= T{0}) {
        return T{0};
    }
    if (!isfinite(x)) {
        return x;
    }
    constexpr T big = static_cast<T>(1ULL << 32);
    constexpr T sqrt2 = static_cast<T>(1.41421356237309504880);
    T           m = T{0};
    while (x >= big) {
        x /= big;
        m += T{32};
    }
    while (x < T{1} / big) {
        x *= big;
        m -= T{32};
    }
    while (x >= sqrt2) {
        x /= T{2};
        m += T{1};
    }
    while (x < sqrt2 / T{2}) {
        x *= T{2};
        m -= T{1};
    }

    const T s = (x - T{1}) / (x + T{1});
    const T s2 = s * s;
    T       term = s;
    T       sum = s;
    for (int n = 1; n <= 12; ++n) { // s^25/25 < 1e-20
        term *= s2;
        sum += term / T((2 * n) + 1);
    }
    return (m * ln2_hi_v<T>)+((m * ln2_lo_v<T>)+(T{2} * sum));
}

template<typename T>
constexpr T floor(T x);
template<typename T>
constexpr T fmod(T x, T y);

/**
 * @brief base^exponent = exp(exponent · ln base).
 * `exponent == 0` → 1 (including 0⁰); a negative base with an integral exponent
 * gives ±|base|^exponent (sign from the exponent's parity); `base == 0`, or a
 * negative base with a non-integral exponent, → 0.
 */
template<typename T>
constexpr T pow(T base, T exponent) {
    if (exponent == T{0}) {
        return T{1};
    }
    if ((base < T{0}) && (exponent == floor(exponent))) {
        const T mag = exp(log(-base) * exponent);
        return (fmod(exponent, T{2}) != T{0}) ? -mag : mag;
    }
    if (base <= T{0}) {
        return T{0};
    }
    return exp(log(base) * exponent);
}

/** @brief Largest integer ≤ @p x (full finite range; no long-long UB on huge |x|). */
template<typename T>
constexpr T floor(T x) {
    if (!in_long_long_cast_range(x)) {
        // |x| ≥ 2⁶³ (or so): every finite binary float/double is already integral.
        return x;
    }
    T int_part = static_cast<T>(static_cast<long long>(x)); // toward zero
    if (x < T{0} && x != int_part) {
        int_part -= T{1};
    }
    return int_part;
}

/** @brief Smallest integer ≥ @p x (full finite range). */
template<typename T>
constexpr T ceil(T x) {
    return -floor(-x);
}

/**
 * @brief Non-negative remainder @p x mod @p y for @p x ≥ 0, @p y > 0, result in [0, y).
 * Binary (shift-and-subtract) reduction — exact for large |x/y| where
 * `x - y·trunc(x/y)` loses all precision in the product.
 */
template<typename T>
constexpr T fmod_positive(T x, T y) {
    if (x < y) {
        return x;
    }
    T   d = y;
    int shifts = 0;
    // Double while 2d ≤ x, so the top d is the largest y·2ᵏ ≤ x (stopping at d = x/2 would
    // leave x − d = d, and the lower levels would then return y instead of 0).
    // Cover the full binary64 exponent span with margin; each step doubles d.
    constexpr int max_shifts = 4096;
    while (shifts < max_shifts && d <= (x * static_cast<T>(0.5)) && d < (damp::numeric_limits<T>::max() * static_cast<T>(0.5))) {
        d *= T{2};
        ++shifts;
    }
    for (int i = 0; i <= shifts; ++i) {
        if (x >= d) {
            x -= d;
        }
        d *= static_cast<T>(0.5);
    }
    return x;
}

/**
 * @brief Floating-point remainder, x − y·trunc(x/y) (sign of x),
 * matching `std::fmod`'s truncated-quotient convention. @p y == 0 → 0.
 * Full finite range (no long-long UB; no catastrophic cancellation for huge x/y).
 */
template<typename T>
constexpr T fmod(T x, T y) {
    if (y == T{0}) {
        return T{0};
    }
    const T ay = y >= T{0} ? y : -y;
    const T ax = x >= T{0} ? x : -x;
    const T r = fmod_positive(ax, ay);
    return x >= T{0} ? r : -r;
}

/** @brief log₁₀(x) = ln(x)/ln(10). Domain @p x ≤ 0 → 0. */
template<typename T>
constexpr T log10(T x) {
    if (x <= T{0}) {
        return T{0};
    }
    return log(x) / log(T{10});
}

/**
 * @brief Magnitude of @p mag with the sign of @p sgn_src from a comparison
 * (`sgn_src < 0`), not IEEE `signbit` (so −0 is treated as non-negative).
 */
template<typename T>
constexpr T copysign(T mag, T sgn_src) {
    const T m = mag >= T{0} ? mag : -mag;
    return sgn_src < T{0} ? -m : m;
}

/**
 * @brief Finiteness test — false for NaN and ±∞ (IEEE-754 bit patterns)
 *
 * Inspects the exponent field via `std::bit_cast` so the result stays correct
 * under `-ffast-math` / `-ffinite-math-only`. Those flags may make
 * `std::isfinite` and FP comparisons (`|x| ≤ max`) optimize to "always true"
 * because the compiler assumes no NaNs/Infs. Clang also folds a plain bit test
 * on the cast (the argument carries `nofpclass(nan inf)`), so the bits pass
 * through @ref opaque_bits first.
 *
 * @note Prefer magnitude guards (`abs(x) > bound`) for *divergence* detection
 *       when values grow without necessarily becoming Inf.
 */
template<typename T>
constexpr bool isfinite(T x) {
    if constexpr (damp::is_same_v<T, float>) {
        return opaque_bits(damp::bit_cast<uint32_t>(x) & 0x7f800000u) != 0x7f800000u;
    } else if constexpr (damp::is_same_v<T, double>) {
        return opaque_bits(damp::bit_cast<uint64_t>(x) & 0x7ff0000000000000ull) != 0x7ff0000000000000ull;
    } else {
        // long double / extended: fall back to comparison (best-effort)
        return abs(x) <= damp::numeric_limits<T>::max();
    }
}

/**
 * @brief Whether @p x is +∞, by its bits, as isfinite tests them: correct under
 *        `-ffinite-math-only`, where a comparison with +∞ may fold either way.
 */
template<typename T>
constexpr bool is_plus_infinity(T x) {
    if constexpr (damp::is_same_v<T, float>) {
        return opaque_bits(damp::bit_cast<uint32_t>(x)) == 0x7f800000u;
    } else if constexpr (damp::is_same_v<T, double>) {
        return opaque_bits(damp::bit_cast<uint64_t>(x)) == 0x7ff0000000000000ull;
    } else {
        return !isfinite(x) && (x > T{0}); // long double / extended: best-effort, as isfinite
    }
}

} // namespace damp::detail

/** @brief The designs fence a coefficient they write to two places (design::allpass), and read a tolerance of +∞ as none (design::BrysonWeights). */
namespace damp::design::detail {

using ::damp::detail::assoc_barrier;
using ::damp::detail::is_plus_infinity;

} // namespace damp::design::detail

/** @brief The simulations' noise runs on the series, the same on every toolchain (sim::RandomSource). */
namespace damp::sim::detail {

using ::damp::detail::cos;
using ::damp::detail::log;
using ::damp::detail::sin;
using ::damp::detail::sqrt;

} // namespace damp::sim::detail
