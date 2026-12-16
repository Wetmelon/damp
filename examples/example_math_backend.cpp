// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file example_math_backend.cpp
 * @brief Pluggable math backend: a Clarke/Park round trip through MathBackend<float>, checked
 *
 * Demonstrates how to select and extend a math backend for embedded deployment.
 * The library's damp:: math functions (sin, cos, sqrt, etc.) dispatch through
 * MathBackend<T> at runtime. By providing a damp_profile.hpp anywhere in your
 * project's include path, you route math operations to hardware-accelerated
 * implementations without changing any library or application code.
 *
 * The compile-time path (constexpr design functions evaluated by the compiler,
 * static_assert checks) always uses the built-in constexpr series expansions
 * regardless of backend. Backends only affect runtime execution.
 *
 * Backend selection is done via a user-created, macro-only damp_profile.hpp (see
 * damp/config.hpp for the full surface):
 *
 * @code
 * // damp_profile.hpp  — place anywhere in your project's include path (macros only)
 *
 * // Option 1: std:: backend (desktop / host builds — the default, no macro needed)
 *
 * // Option 2: built-in fast float math (damp/math/trig.hpp)
 * #define DAMP_MATH_BACKEND_DAMP
 *
 * // Option 3: custom platform backend — point at a header that defines it:
 * #define DAMP_MATH_BACKEND_HEADER "my_platform_math.hpp"
 *
 * // (for TI's C29 Damp has one: "damp/math/c29_backend.hpp", on the CPU's trig instructions)
 *
 * // ...where my_platform_math.hpp inherits StdMathFallback<T> and overrides only
 * // the functions the platform provides:
 * namespace damp {
 * template<>
 * struct MathBackend<float> : StdMathFallback<float> {
 *     static float sin(float x)  { return my_platform_sinf(x); }
 *     static float cos(float x)  { return my_platform_cosf(x); }
 *     static float sqrt(float x) { return my_platform_sqrtf(x); }
 *     // Unoverridden functions (cbrt, exp, log, etc.) fall through to std::
 * };
 * } // namespace damp
 * @endcode
 *
 * With no damp_profile.hpp and no backend macro, the library uses its host defaults, stdlib
 * containers and the std:: math backend, without a warning. A backend macro set with -D and no
 * profile draws a #warning: every file in the program must agree on the backend, and a profile on
 * the include path is the one place they all read it from.
 *
 * The check: a balanced current in phase with the rotor reads d = 1, q = 0 at every angle, and
 * dq → αβ → abc gives back the phases. Both hold to rounding only if the backend's sin and cos
 * agree with each other, so a backend that breaks them fails here.
 */

// This example uses the std:: backend via examples/damp_profile.hpp.
#include <cstddef>

#include "damp/control.hpp"
#include "fmt/base.h"
#include "fmt/core.h"
#include "tests/ulps.hpp"

using namespace damp;

int main() {
    // Park/Clarke transforms call damp::sin and damp::cos at runtime, so they dispatch through
    // MathBackend<float>. With DAMP_MATH_BACKEND_DAMP (or a custom DAMP_MATH_BACKEND_HEADER),
    // runtime math uses that backend; this example's damp_profile keeps the default std:: path.
    constexpr float pi = numbers::pi_v<float>;
    constexpr float third = 2.0f * pi / 3.0f;
    constexpr int   steps = 360;  // one electrical turn, a degree at a time
    constexpr float ulps = 16.0f; // std:: is off by at most 3 eps here, DAMP_MATH_BACKEND_DAMP's fast sin and cos by 13

    fmt::print("=== FOC transforms (damp::sin, damp::cos -> MathBackend<float>) ===\n\n");

    float worst_dq = 0.0f;
    float worst_abc = 0.0f;
    bool  ok = true;
    for (int k = 0; k < steps; ++k) {
        const float theta = (2.0f * pi * static_cast<float>(k) / static_cast<float>(steps)) - pi;

        // A balanced three-phase current of unit amplitude, in phase with the rotor at theta
        const ColVec iabc{damp::cos(theta), damp::cos(theta - third), damp::cos(theta + third)};

        // ABC → αβ (Clarke) → dq (Park), and back: dq → αβ (inverse Park) → ABC (inverse Clarke)
        const auto ab = clarke_transform(iabc);
        const auto dq = park_transform(ab, theta);
        const auto iabc2 = inverse_clarke_transform(inverse_park_transform(dq, theta));

        worst_dq = damp::max(worst_dq, damp::max(damp::abs(dq.d - 1.0f), damp::abs(dq.q)));
        for (size_t i = 0; i < 3; ++i) {
            worst_abc = damp::max(worst_abc, damp::abs(iabc2[i] - iabc[i]));
        }
        // Each value is what is left of unit-amplitude terms, so the scale is 1
        const bool dq_ok = damp::test::within_ulps(dq.d, 1.0f, ulps, 1.0f) && damp::test::within_ulps(dq.q, 0.0f, ulps, 1.0f);
        const bool abc_ok = damp::test::within_ulps(iabc2, iabc, ulps, 1.0f);
        if (ok && !(dq_ok && abc_ok)) {
            fmt::print("FAIL at theta = {:.4f} rad: dq = [{:.7f}, {:.7f}], abc out - in = [{:.2e}, {:.2e}, {:.2e}]\n", static_cast<double>(theta), static_cast<double>(dq.d), static_cast<double>(dq.q), static_cast<double>(iabc2[0] - iabc[0]), static_cast<double>(iabc2[1] - iabc[1]), static_cast<double>(iabc2[2] - iabc[2]));
        }
        ok = ok && dq_ok && abc_ok;
    }

    fmt::print("{} angles: worst |dq - [1, 0]| = {:.2e}, worst |abc out - abc in| = {:.2e} (float eps {:.2e})\n", steps, static_cast<double>(worst_dq), static_cast<double>(worst_abc), static_cast<double>(eps<float>()));
    if (!ok) {
        fmt::print("FAIL: a current in phase with the rotor reads d = 1, q = 0, and dq -> abc gives it back, to {:.0f} ulps\n", static_cast<double>(ulps));
    }
    return ok ? 0 : 1;
}
