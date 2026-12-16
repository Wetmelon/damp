// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file c29_backend.hpp
 * @brief Math backend on the trig instructions of TI's C29 (F29H85x), through c29clang's intrinsics
 *
 * Selected by name in damp_profile.hpp:
 *
 * @code
 * #define DAMP_MATH_BACKEND_HEADER "damp/math/c29_backend.hpp"
 * @endcode
 *
 * In float, sin, cos, sincos, sincos_turns, atan, atan2 and sqrt run on PUSINF, PUCOSF, PUATANF,
 * QUADF, DIVF and SQRTF. Everything else, and double, is DAMP_MATH_BACKEND_DAMP's. So is all of it
 * on another compiler, so one profile serves the firmware and its host SIL.
 * Constant evaluation never comes here: a constexpr design gets the same gains as anywhere.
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

    static damp::pair<float, float> sincos(float x) { return sincos_turns(x * kTurnsPerRadian); }

    static damp::pair<float, float> sincos_turns(float t) {
        return {__builtin_c29_i32_pusinf32_m(t), __builtin_c29_i32_pucosf32_m(t)};
    }

    /** @brief The count read as signed, in [−½, ½) turn, so its rounding to float is at most 2⁻²⁶ turn. */
    static damp::pair<float, float> sincos_phase(uint32_t count) {
        return sincos_turns(static_cast<float>(static_cast<int32_t>(count)) * 0x1p-32f);
    }

    static float atan(float x) { return __builtin_c29_fast_atanf(x); }

    /** @brief With both arguments below the least normal float, x is 1, so atan2(0, 0) is 0 and not 0/0. */
    static float atan2(float y, float x) {
        constexpr float min_normal = 1.17549435082228750797e-38f;
        const float     hi = damp::max(__builtin_fabsf(x), __builtin_fabsf(y));
        return __builtin_c29_fast_atan2f(y, (hi < min_normal) ? 1.0f : x);
    }

    static float sqrt(float x) { return __builtin_c29_i32_sqrtf32_m(x); }

private:
    static constexpr float kTurnsPerRadian = 0.5f * damp::numbers::inv_pi_v<float>;
};

#else

template<>
struct MathBackend<float> : FastMathBackend<float> {};

#endif

template<>
struct MathBackend<double> : FastMathBackend<double> {};

} // namespace damp
