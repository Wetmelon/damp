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
int calls = 0; // intrinsics run

double two_pi(double turns) { return 2.0 * std::numbers::pi * turns; }
} // namespace

#define __C29_OPTF32__ 1
#define DAMP_MATH_BACKEND_HEADER "damp/math/c29_backend.hpp"

static float __builtin_c29_i32_pusinf32_m(float t) { return ++calls, static_cast<float>(std::sin(two_pi(static_cast<double>(t)))); }
static float __builtin_c29_i32_pucosf32_m(float t) { return ++calls, static_cast<float>(std::cos(two_pi(static_cast<double>(t)))); }
static float __builtin_c29_i32_sqrtf32_m(float x) { return ++calls, std::sqrt(x); }
static float __builtin_c29_fast_atanf(float x) { return ++calls, std::atan(x); }
// 0/0 is undocumented on the hardware: a value no test accepts
static float __builtin_c29_fast_atan2f(float y, float x) { return ++calls, (x == 0.0f && y == 0.0f) ? 99.0f : std::atan2(y, x); }

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "damp/math/math.hpp"
#include "damp/math/turns.hpp"
#include "doctest.h"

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
}
