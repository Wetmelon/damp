// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The C29 math backend's own arithmetic, on the host: the scaling to turns, a TurnPhase's count and
// atan2's guard (#489). The intrinsics are stand-ins from <cmath> here, with the units TI's compiler
// gives them, so this says nothing about the hardware's accuracy. Its own executable: the backend is
// ODR-incompatible with the one the rest of the suite links.

#include <cmath>
#include <cstdint>
#include <numbers>

namespace {
int   calls = 0;             // intrinsics run
float quotient_scale = 1.0f; // what the divide's stand-in multiplies its quotient by: the instruction's error

double two_pi(double turns) { return 2.0 * std::numbers::pi * turns; }
} // namespace

#define __C29_OPTF32__ 1
#define DAMP_MATH_BACKEND_HEADER "damp/math/c29_backend.hpp"

static float __builtin_c29_i32_pusinf32_m(float t) { return ++calls, static_cast<float>(std::sin(two_pi(static_cast<double>(t)))); }
static float __builtin_c29_i32_pucosf32_m(float t) { return ++calls, static_cast<float>(std::cos(two_pi(static_cast<double>(t)))); }
static float __builtin_c29_i32_sqrtf32_m(float x) { return ++calls, std::sqrt(x); }
static float __builtin_c29_i32_absf32_m(float x) { return ++calls, std::abs(x); }
static float __builtin_c29_i32_log2f32_m(float x) { return ++calls, std::log2(x); }
static float __builtin_c29_i32_iexp2f32_m(float x) { return ++calls, std::exp2(-std::abs(x)); }
static float __builtin_c29_fast_div_f32(float a, float b) { return ++calls, (a / b) * quotient_scale; }
static float __builtin_c29_fast_truncf(float x) { return ++calls, std::trunc(x); }
static float __builtin_c29_fast_asinf(float x) { return ++calls, std::asin(x); }
static float __builtin_c29_fast_acosf(float x) { return ++calls, std::acos(x); }
static float __builtin_c29_fast_atanf(float x) { return ++calls, std::atan(x); }
// 0/0 is undocumented on the hardware: a value no test accepts
static float __builtin_c29_fast_atan2f(float y, float x) { return ++calls, (x == 0.0f && y == 0.0f) ? 99.0f : std::atan2(y, x); }
static float __builtin_c29_fast_logf(float x) { return ++calls, std::log(x); }
static float __builtin_c29_fast_floorf(float x) { return ++calls, std::floor(x); }
static float __builtin_c29_fast_ceilf(float x) { return ++calls, std::ceil(x); }

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "damp/math/math.hpp"
#include "damp/math/turns.hpp"
#include "doctest.h"
#include "nonfinite.hpp"

TEST_SUITE("c29_backend") {
    TEST_CASE("radians reach the instructions as turns, within the documented 1e-7 of the angle") {
        for (int i = -2000; i <= 2000; ++i) {
            const float  x = 0.05f * static_cast<float>(i);
            const double xd = static_cast<double>(x);
            const double tol = (1.0e-7 * std::abs(xd)) + 6.0e-8; // and the stand-in's rounding to float
            const auto [s, c] = damp::sincos(x);
            REQUIRE(std::abs(static_cast<double>(s) - std::sin(xd)) <= tol);
            REQUIRE(std::abs(static_cast<double>(c) - std::cos(xd)) <= tol);
            REQUIRE(damp::sin(x) == s);
            REQUIRE(damp::cos(x) == c);
        }
    }

    TEST_CASE("turns go to the instructions as they are") {
        const auto [s, c] = damp::sincos_turns(0.125f);
        CHECK(s == static_cast<float>(std::sin(two_pi(0.125))));
        CHECK(c == static_cast<float>(std::cos(two_pi(0.125))));
    }

    TEST_CASE("a TurnPhase reads as a signed turn over the whole count") {
        for (uint32_t k = 0; k < 4096; ++k) {
            const uint32_t count = (k << 20U) + 0x7ffffU; // every sign and quadrant, low bits set
            const double   angle = two_pi(static_cast<double>(count) * 0x1p-32);
            const auto [s, c] = damp::sincos_turns(damp::TurnPhase<float>::from_count(count));
            // 2⁻²⁶ turn of rounding, 9.4e-8 rad, and the stand-in's
            REQUIRE(std::abs(static_cast<double>(s) - std::sin(angle)) <= 1.6e-7);
            REQUIRE(std::abs(static_cast<double>(c) - std::cos(angle)) <= 1.6e-7);
        }
    }

    TEST_CASE("atan2: the argument order, the quadrants and (0, 0)") {
        CHECK(damp::atan2(0.5f, -2.0f) == std::atan2(0.5f, -2.0f));
        CHECK(damp::atan2(-3.0f, 0.0f) == std::atan2(-3.0f, 0.0f));
        CHECK(damp::atan2(-1e-30f, -1e-30f) == std::atan2(-1.0f, -1.0f));
        CHECK(damp::atan2(0.0f, 0.0f) == 0.0f);
    }

    TEST_CASE("the intrinsics run at run time only, and double stays portable") {
        calls = 0;
        constexpr float kSin = damp::sin(0.5f);
        constexpr auto  kTurn = damp::sincos_turns(damp::TurnPhase<float>{0.25f});
        CHECK(double{kSin} == doctest::Approx(0.479425539));
        CHECK(kTurn.first == 1.0f);
        CHECK(damp::sin(0.5) == doctest::Approx(0.479425538604203).epsilon(1e-14));
        CHECK(calls == 0);

        volatile float x = 0.5f;
        CHECK(damp::sqrt(static_cast<float>(x)) == std::sqrt(0.5f));
        CHECK(damp::atan(static_cast<float>(x)) == std::atan(0.5f));
        CHECK(calls == 2);
    }

    TEST_CASE("TMU and fast-math intrinsics cover tan, inverse trig, log, exp, and rounding") {
        calls = 0;
        CHECK(double{damp::tan(0.6f)} == doctest::Approx(std::tan(0.6)).epsilon(1e-6));
        CHECK(damp::asin(0.5f) == std::asin(0.5f));
        CHECK(damp::acos(0.5f) == std::acos(0.5f));
        CHECK(damp::abs(-3.5f) == 3.5f);
        CHECK(damp::log(2.5f) == std::log(2.5f));
        CHECK(double{damp::log10(100.0f)} == doctest::Approx(2.0).epsilon(1e-6));
        CHECK(double{damp::exp(0.0f)} == doctest::Approx(1.0).epsilon(1e-6));
        CHECK(double{damp::exp(-2.5f)} == doctest::Approx(std::exp(-2.5)).epsilon(1e-6));
        CHECK(double{damp::exp(2.5f)} == doctest::Approx(std::exp(2.5)).epsilon(1e-6));
        CHECK(damp::floor(-1.2f) == -2.0f);
        CHECK(damp::ceil(-1.2f) == -1.0f);
        CHECK(calls == 14);
    }

    TEST_CASE("fmod is exact on a divide that is not, at any quotient") {
        // The remainder of two floats is a float, and the one in double is exact
        const auto exact = [](float x, float y) { return static_cast<float>(std::fmod(static_cast<double>(x), static_cast<double>(y))); };
        const auto bits = [](float v) { return damp::bit_cast<uint32_t>(v); };
        const auto real = [](uint32_t b) { return damp::bit_cast<float>(b); };
        uint32_t   seed = 1;
        const auto draw = [&seed] { // xorshift32
            seed ^= seed << 13U;
            seed ^= seed >> 17U;
            seed ^= seed << 5U;
            return seed;
        };
        for (const float scale : {1.0f, 1.0f - 0x1p-17f, 1.0f + 0x1p-17f}) {
            CAPTURE(scale);
            quotient_scale = scale;
            // Beside every multiple of y up to the first pass's last, where a quotient rounds across an integer
            for (const float y : {0.1f, 1.0f, 3.0f, 6.2831855f, real(0x3fffffffU), real(0x3f800001U), real(0x3f800fffU), real(0x3ffff000U)}) {
                for (uint32_t n = 1; n <= 4100; ++n) {
                    const uint32_t at = bits(static_cast<float>(n) * y);
                    for (uint32_t b = at - 3U; b <= at + 3U; ++b) {
                        REQUIRE(bits(damp::fmod(real(b), y)) == bits(exact(real(b), y)));
                    }
                }
            }
            // Any sign and size, y from 2⁻¹⁰² up
            for (int i = 0; i < 2000000; ++i) {
                const uint32_t x_size = 0x00800000U + (draw() % 0x7f000000U);
                const uint32_t y_size = 0x0c800000U + (draw() % 0x73000000U);
                const uint32_t signs = draw();
                const float    x = real(x_size | (signs & 0x80000000U));
                const float    y = real(y_size | ((signs << 1U) & 0x80000000U));
                REQUIRE(bits(damp::fmod(x, y)) == bits(exact(x, y)));
            }
            // The largest floats less an ulp or so of 2¹²⁸, a multiple of these y that overflows
            for (uint32_t b = 0x7f7ffff0U; b <= 0x7f7fffffU; ++b) {
                for (const float y : {0x1p127f, 0x1p120f, 0x1p117f, 0x1p100f}) {
                    REQUIRE(bits(damp::fmod(real(b), y)) == bits(exact(real(b), y)));
                }
            }
        }
        quotient_scale = 1.0f;

        // One pass to a quotient of 2¹², and one more per 11 bits: a divide and a truncation each
        const auto passes = [](float x, float y) {
            calls = 0;
            static_cast<void>(damp::fmod(x, y));
            return calls / 2;
        };
        CHECK(passes(0.5f, 1.0f) == 0);
        CHECK(passes(5.5f, 2.0f) == 1);
        CHECK(passes(4095.0f, 1.0f) == 1);
        CHECK(passes(0x1p24f, 1.0f) == 3);

        // Past them: a y whose low half would be subnormal, an infinite one, and an x or a y with no remainder
        CHECK(damp::fmod(1.0f, 3e-33f) == exact(1.0f, 3e-33f));
        CHECK(damp::fmod(-2.5f, damp::test::runtime_inf<float>()) == -2.5f);
        CHECK_FALSE(damp::isfinite(damp::fmod(damp::test::runtime_inf<float>(), 2.0f)));
        CHECK_FALSE(damp::isfinite(damp::fmod(damp::test::runtime_nan<float>(), 2.0f)));
        CHECK_FALSE(damp::isfinite(damp::MathBackend<float>::fmod(2.0f, damp::test::runtime_nan<float>()))); // past damp::fmod's y == 0, which fast-math may read a NaN as
    }

    TEST_CASE("wrap stays in its interval where x no longer resolves the angle: fmod's remainder") {
        constexpr float pi = std::numbers::pi_v<float>;
        for (float x = 1e7f; x < 1e14f; x *= 1.00037f) {
            const float w = damp::wrap_pi(x);
            REQUIRE(w >= -pi);
            REQUIRE(w < pi);
        }
    }
}
