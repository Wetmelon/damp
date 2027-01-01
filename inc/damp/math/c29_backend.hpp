// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file c29_backend.hpp
 * @brief Math backend on the TMU and fast-math instructions of TI's C29 (F29H85x), through c29clang's intrinsics
 *
 * Selected by name in damp_profile.hpp:
 *
 * @code
 * #define DAMP_MATH_BACKEND_HEADER "damp/math/c29_backend.hpp"
 * @endcode
 *
 * In float, sin, cos, tan, sincos, sincos_turns, sincos_phase, asin, acos, atan, atan2, sqrt, abs,
 * exp, log, log10, floor, ceil, and fmod run on PUSINF, PUCOSF, PUATANF, QUADF, DIVF, SQRTF, ABSF,
 * LOG2F, IEXP2F, and FRACF (zero library calls). Everything else, and double (aside from ABSF under
 * -mfpu=f64), is DAMP_MATH_BACKEND_DAMP's. So is all of it on another compiler, so one profile
 * serves the firmware and its host SIL. Constant evaluation never comes here: a constexpr design
 * gets the same gains as anywhere.
 *
 * @par Division
 * c29clang 2.2.2 makes a plain float / a call to a software divide, __divsf3, and with -fapprox-func
 * or -ffast-math one DIVF: build control ticks with one of them. damp::wrap divides by nothing where
 * its bounds are constants, whatever the flags.
 *
 * @par Remainder
 * fmod is exact, as the C library's is. __builtin_c29_fast_fmodf is not: it takes the fraction of x/y,
 * so once that quotient rounds it can be a whole y off or have the wrong sign, which is where
 * damp::wrap relies on it. Under -ffast-math std::fmod is that same sequence. Here each DIVF gives at
 * most 12 bits of the quotient, whose products with the two halves of y are exact in float, so the
 * C29 needs no fused multiply-add for it.
 *
 * @par Angles
 * The instructions work in turns, so sincos_turns is the direct call and an angle in radians costs
 * one multiply by 1/(2π). That multiply rounds: it moves the angle by up to 1.0e-7·|x| rad, 3e-7 rad
 * at π, where the portable kernels reduce by a split π. Keep an angle in turns (TurnPhase), or
 * wrapped, rather than let it grow. No reduction to one turn runs before the instruction: c29clang
 * itself compiles sinf(x) of any x, under -ffast-math, to this multiply and PUSINF alone.
 * TI does not say what PUSINF and PUCOSF do past one turn. The C28's instructions of the same unit,
 * SINPUF32 and COSPUF32, take the fraction of their input first (SPRUHS1), so they wrap at any angle.
 *
 * @par Exponentials and logs
 * log and log10 use LOG2F (domain x > 0). exp uses IEXP2F, which computes 2^(−|u|): for x ≤ 0 it
 * returns 2^(−|x·log₂e|) directly, and for x > 0 its reciprocal 1 / IEXP2F(x·log₂e). Above
 * x ≈ 87.3 (e^87.3 ≈ 7.8e37) the reciprocal overflows to +Inf slightly before float's 88.7 limit
 * if IEXP2F flushes subnormals.
 *
 * @par Accuracy
 * Unmeasured: Damp has not run this on a C29. Nor do TI's public C29 documents (SPRUIY2, SPRUJG0,
 * the compiler guide) bound the instructions' error. The compiler guide says only that the fast
 * sequences trade some accuracy for speed, and the F29 SDK's sinf and atan2f examples accept an
 * absolute error of 1e-5. The bounds that damp::sincos_turns and trig.hpp state are the portable
 * kernels', and so is the exact 0 and ±1 at a quarter turn: do not count on either here.
 *
 * @par Values that are not finite
 * TI does not document what the instructions return for ±Inf and NaN. The portable kernels return a
 * value that is not finite; here, test an angle that may not be with damp::isfinite first.
 *
 * @see "C29x Clang Compiler Tools v2.2.0.LTS User's Guide" (Texas Instruments), §3.2, Built-In Functions and Intrinsics
 * @see "TMS320C28x Extended Instruction Sets" (Texas Instruments, SPRUHS1), §7, Trigonometric Math Unit (TMU)
 * @see "Application Software Optimization on the C29 CPU" (Texas Instruments, SPRUJG0), §2.3.2
 */

// Not self-contained. Bound by math_backend.hpp after MathBackend\<T\> is declared.
#include "damp/backend.hpp"
#include "damp/math/fast_backend.hpp"
#include "damp/math/math_backend.hpp"

namespace damp {

#if defined(__C29_OPTF32__) // c29clang with a hardware float, -mfpu=f32 or f64

template<>
struct MathBackend<float> : FastMathBackend<float> {
    static float sin(float x) { return __builtin_c29_i32_pusinf32_m(x * kTurnsPerRadian); }
    static float cos(float x) { return __builtin_c29_i32_pucosf32_m(x * kTurnsPerRadian); }

    static float tan(float x) {
        const float t = x * kTurnsPerRadian;
        return __builtin_c29_fast_div_f32(__builtin_c29_i32_pusinf32_m(t), __builtin_c29_i32_pucosf32_m(t));
    }

    static detail::sincos_result<float> sincos(float x) { return sincos_turns(x * kTurnsPerRadian); }

    static detail::sincos_result<float> sincos_turns(float t) {
        return {__builtin_c29_i32_pusinf32_m(t), __builtin_c29_i32_pucosf32_m(t)};
    }

    /** @brief The count read as signed, in [−½, ½) turn, so its rounding to float is at most 2⁻²⁶ turn. */
    static detail::sincos_result<float> sincos_phase(uint32_t count) {
        return sincos_turns(static_cast<float>(static_cast<int32_t>(count)) * 0x1p-32f);
    }

    static float asin(float x) { return __builtin_c29_fast_asinf(x); }
    static float acos(float x) { return __builtin_c29_fast_acosf(x); }
    static float atan(float x) { return __builtin_c29_fast_atanf(x); }

    /** @brief With both arguments below the least normal float, x is 1, so atan2(0, 0) is 0 and not 0/0. */
    static float atan2(float y, float x) {
        constexpr float min_normal = 1.17549435082228750797e-38f;
        const float     hi = damp::max(__builtin_fabsf(x), __builtin_fabsf(y));
        return __builtin_c29_fast_atan2f(y, (hi < min_normal) ? 1.0f : x);
    }

    static float sqrt(float x) { return __builtin_c29_i32_sqrtf32_m(x); }
    static float abs(float x) { return __builtin_c29_i32_absf32_m(x); }

    static float log(float x) { return __builtin_c29_fast_logf(x); }
    static float log10(float x) { return __builtin_c29_i32_log2f32_m(x) * kLog10Of2; }

    /** @brief Computes eˣ via IEXP2F (2^(−|u|)): direct for x ≤ 0, reciprocal for x > 0. */
    static float exp(float x) {
        const float y = __builtin_c29_i32_iexp2f32_m(x * kLog2OfE);
        return (x > 0.0f) ? __builtin_c29_fast_div_f32(1.0f, y) : y;
    }

    static float floor(float x) { return __builtin_c29_fast_floorf(x); }
    static float ceil(float x) { return __builtin_c29_fast_ceilf(x); }

    /**
     * @brief Computes x − y·trunc(x/y), exact, with the sign of x: one DIVF for a quotient under
     *        2¹², and one more per 11 bits past it. A NaN or an infinite x gives a result that is
     *        not finite.
     *
     * It holds for a DIVF within 2⁻¹⁷ of the quotient, which TI gives no figure for. A y under 2⁻¹⁰²,
     * whose low half would be subnormal, and an x from 2¹²⁷, where a multiple of y could overflow, take
     * the portable kernel's bit loop.
     */
    static float fmod(float x, float y) {
        constexpr uint32_t kInf = 0x7f800000U;
        constexpr uint32_t kTiny = 0x0c800000U; // 2⁻¹⁰²
        constexpr uint32_t kHuge = 0x7f000000U; // 2¹²⁷
        const uint32_t     sign = damp::bit_cast<uint32_t>(x) & 0x80000000U;
        const uint32_t     x_bits = damp::bit_cast<uint32_t>(x) & 0x7fffffffU;
        const uint32_t     y_bits = damp::bit_cast<uint32_t>(y) & 0x7fffffffU;
        if (x_bits >= kHuge || y_bits < kTiny || y_bits > kInf) {
            return (x_bits >= kInf || y_bits > kInf) ? x * y : detail::fmod(x, y);
        }
        if (x_bits < y_bits) {
            return x;
        }
        float    r = damp::bit_cast<float>(x_bits);
        uint32_t shift = (x_bits >> 23) - (y_bits >> 23); // r < 2·2^shift·|y|, and so after each pass
        do {
            shift = (shift > 11U) ? shift - 11U : 0U;
            r = remainder_12_bits(r, y_bits + (shift << 23));
        } while (shift != 0U);
        return damp::bit_cast<float>(damp::bit_cast<uint32_t>(r) | sign);
    }

private:
    /**
     * @brief @p r mod the float d of bits @p d_bits, exact, for 0 ≤ r < 2¹²·d
     *
     * d = hi + lo of 12 bits each, so n·hi, n·lo, and both differences are floats. The quotient is taken
     * a little high, so n is right or one too many: r − n·d is then at most d in size, which a float
     * holds, where one too few could leave more than d and round.
     */
    static float remainder_12_bits(float r, uint32_t d_bits) {
        const float d = damp::bit_cast<float>(d_bits);
        const float hi = damp::bit_cast<float>(d_bits & 0xfffff000U);
        const float lo = detail::assoc_barrier(d - hi);
        const float n = __builtin_c29_fast_truncf(__builtin_c29_fast_div_f32(r, d) * (1.0f + 0x1p-16f));
        r = detail::assoc_barrier(r - detail::assoc_barrier(n * hi));
        r = detail::assoc_barrier(r - detail::assoc_barrier(n * lo));
        return (r < 0.0f) ? r + d : r;
    }

    static constexpr float kTurnsPerRadian = 0.5f * damp::numbers::inv_pi_v<float>;
    static constexpr float kLog2OfE = damp::numbers::log2e_v<float>;
    static constexpr float kLog10Of2 = 0.30102999566398119521f;
};

#else

template<>
struct MathBackend<float> : FastMathBackend<float> {};

#endif

#if defined(__C29_OPTF64__) // c29clang with hardware double, -mfpu=f64

template<>
struct MathBackend<double> : FastMathBackend<double> {
    static double abs(double x) { return __builtin_c29_i32_absf64_xm(x); }
};

#else

template<>
struct MathBackend<double> : FastMathBackend<double> {};

#endif

} // namespace damp
