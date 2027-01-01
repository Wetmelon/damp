// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>

#include "damp/backend.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/math/transforms.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/power/modulation.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;
using namespace damp::power;

namespace {
constexpr double kPi = std::numbers::pi;

AlphaBeta<double> polar(double mag, double th) {
    return {.alpha = mag * std::cos(th), .beta = mag * std::sin(th)};
}

/// Hava, Kerkman & Lipo (1999) §III-C literal DPWM3 rule: the reference with the
/// intermediate magnitude defines v₀ = sign(v_mid)·Vdc/2 − v_mid.
double hava_dpwm3_v0(const ColVec<3, double>& v, double v_dc) {
    size_t idx[3] = {0, 1, 2};
    std::sort(idx, idx + 3, [&](size_t a, size_t b) { return std::abs(v[a]) < std::abs(v[b]); });
    const double mid = v[idx[1]];
    return std::copysign(v_dc / 2.0, mid) - mid;
}

} // namespace

/**
 * @brief Tests for reference-frame transforms and power-electronics modulation
 */

TEST_SUITE("Transforms & Modulation") {
    TEST_CASE("AlphaBeta and DirectQuadrature default-construct to zero") {
        const AlphaBeta<float>        ab;
        const DirectQuadrature<float> dq;
        CHECK(ab.alpha == 0.0f);
        CHECK(ab.beta == 0.0f);
        CHECK(dq.d == 0.0f);
        CHECK(dq.q == 0.0f);
        static_assert(AlphaBeta<double>{}.beta == 0.0);
        static_assert(DirectQuadrature<double>{}.q == 0.0);
    }

    TEST_CASE("Clarke transform") {
        // Test balanced three-phase
        const ColVec abc = {1.0f, -0.5f, -0.5f};

        const auto [alpha, beta] = clarke_transform(abc);

        // For balanced system: α = (2a - b - c)/3, β = (b - c)/√3
        CHECK(alpha == doctest::Approx(1.0f));
        CHECK(beta == doctest::Approx(0.0f).epsilon(1e-6f));
    }

    TEST_CASE("Inverse Clarke transform") {
        // Test round-trip
        const ColVec abc_orig = {1.0f, -0.5f, -0.5f};

        const auto ab = clarke_transform(abc_orig);
        const auto abc = inverse_clarke_transform(ab);

        CHECK(abc[0] == doctest::Approx(abc_orig[0]).epsilon(1e-6f));
        CHECK(abc[1] == doctest::Approx(abc_orig[1]).epsilon(1e-6f));
        CHECK(abc[2] == doctest::Approx(abc_orig[2]).epsilon(1e-6f));
    }

    TEST_CASE("Park transform") {
        // Test with θ = 0 (should be identity)
        const AlphaBeta<float> ab = {.alpha = 1.0f, .beta = 0.5f};
        const float            theta = 0.0f;

        const auto [d, q] = park_transform(ab, theta);

        CHECK(d == doctest::Approx(ab.alpha));
        CHECK(q == doctest::Approx(ab.beta));
    }

    TEST_CASE("Park transform with rotation") {
        const AlphaBeta<float> ab = {.alpha = 1.0f, .beta = 0.0f};
        const float            theta = std::numbers::pi_v<float> / 4.0f; // 45°

        const auto [d, q] = park_transform(ab, theta);

        const float expected_d = ab.alpha * std::cos(theta);
        const float expected_q = -ab.alpha * std::sin(theta);

        CHECK(d == doctest::Approx(expected_d).epsilon(1e-6f));
        CHECK(q == doctest::Approx(expected_q).epsilon(1e-6f));
    }

    TEST_CASE("Park d-axis convention: space vector at theta maps to ( |v|, 0 )") {
        // θ is the electrical angle of the d-axis: a pure αβ vector at angle θ
        // lands entirely on d (q leads d by +90° electrical).
        const float            theta = std::numbers::pi_v<float> / 3.0f;
        const float            mag = 2.0f;
        const AlphaBeta<float> ab = {
            .alpha = mag * std::cos(theta),
            .beta = mag * std::sin(theta),
        };
        const auto [d, q] = park_transform(ab, theta);
        CHECK(d == doctest::Approx(mag).epsilon(1e-6f));
        CHECK(q == doctest::Approx(0.0f).epsilon(1e-6f));
        // q-lead: rotate the space vector +90° → pure +q.
        const AlphaBeta<float> ab_q = {
            .alpha = mag * std::cos(theta + std::numbers::pi_v<float> / 2.0f),
            .beta = mag * std::sin(theta + std::numbers::pi_v<float> / 2.0f),
        };
        const auto dq_q = park_transform(ab_q, theta);
        CHECK(dq_q.d == doctest::Approx(0.0f).epsilon(1e-6f));
        CHECK(dq_q.q == doctest::Approx(mag).epsilon(1e-6f));
    }

    TEST_CASE("Inverse Park transform") {
        // Test round-trip
        const DirectQuadrature<float> dq_orig = {.d = 0.8f, .q = 0.3f};
        const float                   theta = std::numbers::pi_v<float> / 6.0f; // 30°

        const auto ab = inverse_park_transform(dq_orig, theta);
        const auto [d, q] = park_transform(ab, theta);

        CHECK(d == doctest::Approx(dq_orig.d).epsilon(1e-6f));
        CHECK(q == doctest::Approx(dq_orig.q).epsilon(1e-6f));
    }

    TEST_CASE("Clarke-Park combined transform") {
        // Test three-phase to dq
        const ColVec<3, float> abc = {
            std::cos(0.0f),
            std::cos(2.0f * std::numbers::pi_v<float> / 3.0f),
            std::cos(4.0f * std::numbers::pi_v<float> / 3.0f),
        };
        const float theta = 0.0f;

        const auto [d, q] = clarke_park_transform(abc, theta);

        // At θ = 0, d should be the amplitude, q should be 0
        CHECK(d == doctest::Approx(1.0f).epsilon(1e-6f)); // Clarke transform normalizes to 1.0
        CHECK(q == doctest::Approx(0.0f).epsilon(1e-6f));
    }

    TEST_CASE("Inverse Park-Clarke combined transform") {
        // Test dq to three-phase round-trip
        const DirectQuadrature<float> dq = {.d = 1.0f, .q = 0.5f};
        const float                   theta = std::numbers::pi_v<float> / 4.0f;

        const auto abc = inverse_park_clarke_transform(dq, theta);
        const auto [d2, q2] = clarke_park_transform(abc, theta);

        CHECK(d2 == doctest::Approx(dq.d).epsilon(1e-6f));
        CHECK(q2 == doctest::Approx(dq.q).epsilon(1e-6f));
    }

    TEST_CASE("SVM duty cycles") {
        // Test zero voltage
        const auto svm = modulation_duty_cycles<float>({.alpha = 0.0f, .beta = 0.0f}, 100.0f);

        CHECK(svm.duties[0] == doctest::Approx(0.5f));
        CHECK(svm.duties[1] == doctest::Approx(0.5f));
        CHECK(svm.duties[2] == doctest::Approx(0.5f));
        CHECK_FALSE(svm.clipped);

        // Test maximum linear voltage (peak phase = Vdc/√3 with SVPWM injection)
        const float v_max = 100.0f / std::numbers::sqrt3_v<float>;
        const auto  svm_max = modulation_duty_cycles<float>({.alpha = v_max, .beta = 0.0f}, 100.0f);

        CHECK(svm_max.duties[0] >= 0.0f);
        CHECK(svm_max.duties[0] <= 1.0f);
        CHECK(svm_max.duties[1] >= 0.0f);
        CHECK(svm_max.duties[1] <= 1.0f);
        CHECK(svm_max.duties[2] >= 0.0f);
        CHECK(svm_max.duties[2] <= 1.0f);
        CHECK_FALSE(svm_max.clipped); // exactly on the inscribed circle, not clipped
    }

    TEST_CASE("SVM Vdc <= 0 returns mid-rail duties (finite, no Inf)") {
        const AlphaBeta<float> v = {.alpha = 10.0f, .beta = -5.0f};
        for (float vdc : {0.0f, -48.0f}) {
            const auto svm = modulation_duty_cycles<float>(v, vdc);
            CHECK(svm.duties[0] == doctest::Approx(0.5f));
            CHECK(svm.duties[1] == doctest::Approx(0.5f));
            CHECK(svm.duties[2] == doctest::Approx(0.5f));
            CHECK(svm.clipped);
            CHECK(damp::isfinite(svm.duties[0]));
            CHECK(damp::isfinite(svm.duties[1]));
            CHECK(damp::isfinite(svm.duties[2]));
        }
    }

    TEST_CASE("SPWM has zero common-mode; line-line matches SVPWM in linear range") {
        const float            Vdc = 48.0f;
        const float            Vpk = 15.0f; // well inside SPWM limit Vdc/2
        const AlphaBeta<float> v = {.alpha = Vpk, .beta = 0.0f};

        const auto spwm = modulation_duty_cycles<float>(v, Vdc, PWMScheme::SPWM);
        const auto svpwm = modulation_duty_cycles<float>(v, Vdc, PWMScheme::SVPWM);

        // SPWM: d = 0.5 + v_phase/Vdc (no ZS) — phase A peak.
        CHECK(spwm.duties[0] == doctest::Approx(0.5f + Vpk / Vdc).epsilon(1e-5f));
        CHECK_FALSE(spwm.clipped);
        CHECK_FALSE(svpwm.clipped);

        // Line-to-line (duty differences) are ZS-invariant for continuous schemes.
        for (size_t i = 0; i < 3; ++i) {
            const size_t j = (i + 1) % 3;
            CHECK((spwm.duties[i] - spwm.duties[j]) == doctest::Approx(svpwm.duties[i] - svpwm.duties[j]).epsilon(1e-5f));
        }
    }

    TEST_CASE("THIPWM 1/6 injection and line-line identity vs SVPWM") {
        const float Vdc = 100.0f;
        const float Vpk = 40.0f; // linear for both THIPWM and SVPWM
        // θ = 0 → v0 = −Vpk/6 (flattens phase a peak)
        {
            const AlphaBeta<float> v = {.alpha = Vpk, .beta = 0.0f};
            const float            v0 = thipwm_zero_sequence(v);
            CHECK(v0 == doctest::Approx(-Vpk / 6.0f).epsilon(1e-5f));

            const auto thi = modulation_duty_cycles<float>(v, Vdc, PWMScheme::THIPWM);
            const auto svm = modulation_duty_cycles<float>(v, Vdc, PWMScheme::SVPWM);
            CHECK_FALSE(thi.clipped);
            for (size_t i = 0; i < 3; ++i) {
                const size_t j = (i + 1) % 3;
                CHECK((thi.duties[i] - thi.duties[j]) == doctest::Approx(svm.duties[i] - svm.duties[j]).epsilon(1e-5f));
            }
        }
        // θ = 90° → cos(3θ) = cos(270°) = 0
        {
            const AlphaBeta<float> v = {.alpha = 0.0f, .beta = Vpk};
            CHECK(thipwm_zero_sequence(v) == doctest::Approx(0.0f).epsilon(1e-5f));
        }
        // θ = 60° → cos(180°) = -1 → v0 = +Vpk/6
        {
            const float            c60 = 0.5f;
            const float            s60 = std::numbers::sqrt3_v<float> / 2.0f;
            const AlphaBeta<float> v = {.alpha = Vpk * c60, .beta = Vpk * s60};
            CHECK(thipwm_zero_sequence(v) == doctest::Approx(Vpk / 6.0f).epsilon(1e-5f));
        }
    }

    TEST_CASE_TEMPLATE("THIPWM's zero sequence is -(V/6) cos 3θ around the circle, at any amplitude from a nanovolt up, and 0 at 0", T, float, double) {
        // Below that V³ leaves float's range, where fast-math multiplies it out, for an error of 2e-15 V
        for (const T V : {static_cast<T>(1e-9), static_cast<T>(0.01), T{1}, T{48}, T{800}, static_cast<T>(1e6)}) {
            T worst{0};
            for (int k = 0; k < 3600; ++k) {
                const double th = numbers::pi_v<double> * k / 1800.0;
                const T      alpha = V * static_cast<T>(std::cos(th));
                const T      beta = V * static_cast<T>(std::sin(th));
                const double mag = std::hypot(static_cast<double>(alpha), static_cast<double>(beta));
                const double trig = -(mag / 6.0) * std::cos(3.0 * std::atan2(static_cast<double>(beta), static_cast<double>(alpha)));
                worst = damp::max(worst, damp::abs(thipwm_zero_sequence<T>({.alpha = alpha, .beta = beta}) - static_cast<T>(trig)));
            }
            CHECK(worst <= T{2} * eps<T>() * V);
        }
        CHECK(thipwm_zero_sequence<T>({.alpha = T{0}, .beta = T{0}}) == T{0});
        CHECK(thipwm_zero_sequence<T>({.alpha = damp::numeric_limits<T>::min(), .beta = T{0}}) == T{0}); // V² underflows
        CHECK(thipwm_zero_sequence<T>({.alpha = test::runtime_inf<T>(), .beta = T{0}}) == T{0});
    }

    TEST_CASE("DPWMMAX clamps max duty to 1; DPWMMIN clamps min duty to 0") {
        const float Vdc = 100.0f;
        // Sweep electrical angle at moderate MI (linear hexagon interior).
        const float Vpk = 30.0f;
        const int   N = 24;
        for (int k = 0; k < N; ++k) {
            const float            th = 2.0f * std::numbers::pi_v<float> * static_cast<float>(k) / static_cast<float>(N);
            const AlphaBeta<float> v = {.alpha = Vpk * std::cos(th), .beta = Vpk * std::sin(th)};

            const auto dmax = modulation_duty_cycles<float>(v, Vdc, PWMScheme::DPWMMAX);
            const auto dmin = modulation_duty_cycles<float>(v, Vdc, PWMScheme::DPWMMIN);

            const float mx = std::max({dmax.duties[0], dmax.duties[1], dmax.duties[2]});
            const float mn = std::min({dmin.duties[0], dmin.duties[1], dmin.duties[2]});
            CHECK(mx == doctest::Approx(1.0f).epsilon(1e-5f));
            CHECK(mn == doctest::Approx(0.0f).epsilon(1e-5f));
            CHECK_FALSE(dmax.clipped);
            CHECK_FALSE(dmin.clipped);

            // Line-line preserved vs SVPWM (no overmod).
            const auto svm = modulation_duty_cycles<float>(v, Vdc);
            for (size_t i = 0; i < 3; ++i) {
                const size_t j = (i + 1) % 3;
                CHECK((dmax.duties[i] - dmax.duties[j]) == doctest::Approx(svm.duties[i] - svm.duties[j]).epsilon(1e-5f));
                CHECK((dmin.duties[i] - dmin.duties[j]) == doctest::Approx(svm.duties[i] - svm.duties[j]).epsilon(1e-5f));
            }
        }
    }

    TEST_CASE("DPWM1 clamps either max to 1 or min to 0 each sample") {
        const float Vdc = 100.0f;
        const float Vpk = 35.0f;
        const int   N = 36;
        int         high_clamps = 0;
        int         low_clamps = 0;
        for (int k = 0; k < N; ++k) {
            const float            th = 2.0f * std::numbers::pi_v<float> * static_cast<float>(k) / static_cast<float>(N);
            const AlphaBeta<float> v = {.alpha = Vpk * std::cos(th), .beta = Vpk * std::sin(th)};
            const auto             d = modulation_duty_cycles<float>(v, Vdc, PWMScheme::DPWM1);

            const float mx = std::max({d.duties[0], d.duties[1], d.duties[2]});
            const float mn = std::min({d.duties[0], d.duties[1], d.duties[2]});
            const bool  hi = std::abs(mx - 1.0f) < 1e-4f;
            const bool  lo = std::abs(mn - 0.0f) < 1e-4f;
            const bool  rail = hi || lo;
            CHECK(rail);
            if (hi) {
                ++high_clamps;
            }
            if (lo) {
                ++low_clamps;
            }
            CHECK_FALSE(d.clipped);
        }
        // Both polarities appear over a full fundamental (60° windows).
        CHECK(high_clamps > 0);
        CHECK(low_clamps > 0);
    }

    TEST_CASE("DPWM0/2/3 always rail-clamp one phase in linear range") {
        const float     Vdc = 80.0f;
        const float     Vpk = 25.0f;
        const PWMScheme schemes[] = {PWMScheme::DPWM0, PWMScheme::DPWM2, PWMScheme::DPWM3};
        const int       N = 24;
        for (const auto scheme : schemes) {
            for (int k = 0; k < N; ++k) {
                const float            th = 2.0f * std::numbers::pi_v<float> * static_cast<float>(k) / static_cast<float>(N);
                const AlphaBeta<float> v = {.alpha = Vpk * std::cos(th), .beta = Vpk * std::sin(th)};
                const auto             d = modulation_duty_cycles<float>(v, Vdc, scheme);
                const float            mx = std::max({d.duties[0], d.duties[1], d.duties[2]});
                const float            mn = std::min({d.duties[0], d.duties[1], d.duties[2]});
                const bool             rail = (std::abs(mx - 1.0f) < 1e-4f) || (std::abs(mn - 0.0f) < 1e-4f);
                CHECK(rail);
                CHECK_FALSE(d.clipped);
            }
        }
    }

    TEST_CASE("DPWM1 peak angle clamps phase A high") {
        // θ = 0: phase A is the positive peak → DPWM1 high-clamps A.
        const float            Vdc = 100.0f;
        const float            Vpk = 40.0f;
        const AlphaBeta<float> v = {.alpha = Vpk, .beta = 0.0f};
        const auto             d = modulation_duty_cycles<float>(v, Vdc, PWMScheme::DPWM1);
        CHECK(d.duties[0] == doctest::Approx(1.0f).epsilon(1e-5f));
        CHECK(d.duties[0] >= d.duties[1]);
        CHECK(d.duties[0] >= d.duties[2]);
    }

    TEST_CASE("modulation_index and linear/six-step voltage helpers") {
        const float Vdc = 100.0f;
        CHECK(linear_voltage_limit(Vdc, PWMScheme::SVPWM) == doctest::Approx(Vdc / std::numbers::sqrt3_v<float>).epsilon(1e-6f));
        CHECK(six_step_fundamental_voltage(Vdc) == doctest::Approx(2.0f * Vdc / std::numbers::pi_v<float>).epsilon(1e-6f));

        const float            Vlin = linear_voltage_limit(Vdc, PWMScheme::SVPWM);
        const AlphaBeta<float> v_lin = {.alpha = Vlin, .beta = 0.0f};
        CHECK(modulation_index(v_lin, Vdc) == doctest::Approx(1.0f).epsilon(1e-5f));
        CHECK(modulation_index({.alpha = 0.0f, .beta = 0.0f}, Vdc) == doctest::Approx(0.0f));
        CHECK(modulation_index(v_lin, 0.0f) == doctest::Approx(0.0f));

        // Inside circle: not clipped; well outside: clipped.
        CHECK_FALSE(modulation_duty_cycles<float>({.alpha = 0.5f * Vlin, .beta = 0.0f}, Vdc).clipped);
        CHECK(modulation_duty_cycles<float>({.alpha = 1.2f * Vlin, .beta = 0.0f}, Vdc).clipped);
    }

    TEST_CASE("six_step_duty_cycles: 180° square per phase, 120° apart") {
        // θ = 0 → A high, B low, C low (cos(0)>0, cos(-120)<0, cos(+120)<0)
        {
            const auto d = six_step_duty_cycles<float>({.alpha = 1.0f, .beta = 0.0f});
            CHECK(d.duties[0] == doctest::Approx(1.0f));
            CHECK(d.duties[1] == doctest::Approx(0.0f));
            CHECK(d.duties[2] == doctest::Approx(0.0f));
            CHECK(d.clipped);
        }
        // θ = 60° → A: cos(60)>0, B: cos(-60)>0, C: cos(180)<0 → {1,1,0}
        {
            const float c60 = 0.5f;
            const float s60 = std::numbers::sqrt3_v<float> / 2.0f;
            const auto  d = six_step_duty_cycles<float>({.alpha = c60, .beta = s60});
            CHECK(d.duties[0] == doctest::Approx(1.0f));
            CHECK(d.duties[1] == doctest::Approx(1.0f));
            CHECK(d.duties[2] == doctest::Approx(0.0f));
        }
        // Zero vector → mid-rail, still flagged non-linear
        {
            const auto d = six_step_duty_cycles<float>({.alpha = 0.0f, .beta = 0.0f});
            CHECK(d.duties[0] == doctest::Approx(0.5f));
            CHECK(d.clipped);
        }
    }

    TEST_CASE("ThreePhaseVSI forwards its scheme") {
        ThreePhaseVSI<float>   mod{.scheme = PWMScheme::THIPWM};
        const float            Vdc = 50.0f;
        const AlphaBeta<float> v = {.alpha = 10.0f, .beta = -5.0f};
        const auto             a = mod.modulate(v, {.v_dc = Vdc});
        const auto             b = modulation_duty_cycles<float>(v, Vdc, PWMScheme::THIPWM);
        for (size_t i = 0; i < 3; ++i) {
            CHECK(a.duties[i] == doctest::Approx(b.duties[i]));
        }
    }

    TEST_CASE("constexpr modulation maps are compile-time evaluable") {
        constexpr AlphaBeta<double> v{.alpha = 10.0, .beta = 0.0};
        constexpr double            Vdc = 48.0;
        constexpr auto              svm = modulation_duty_cycles(v, Vdc);
        constexpr auto              thi = modulation_duty_cycles(v, Vdc, PWMScheme::THIPWM);
        constexpr auto              dp1 = modulation_duty_cycles(v, Vdc, PWMScheme::DPWM1);
        constexpr auto              mi = modulation_index(v, Vdc);
        static_assert(svm.duties[0] > 0.5);
        static_assert(thi.duties[0] > 0.5);
        static_assert(dp1.duties[0] == 1.0);
        static_assert(mi > 0.0);
        CHECK(svm.duties[0] > 0.5);
        CHECK(dp1.duties[0] == doctest::Approx(1.0));
        CHECK(mi > 0.0);
    }

    TEST_CASE("Zero sequence: common-mode DC lands in zero, not αβ") {
        // Identical DC bias on all three phases is pure common-mode.
        const float            d = 0.7f;
        const ColVec<3, float> abc = {d, d, d};
        const auto             ab = clarke_transform<float>(abc);

        CHECK(ab.alpha == doctest::Approx(0.0f).epsilon(1e-6f));
        CHECK(ab.beta == doctest::Approx(0.0f).epsilon(1e-6f));
        CHECK(zero_sequence<float>(abc) == doctest::Approx(d).epsilon(1e-6f));
    }

    TEST_CASE("Zero sequence: per-phase DC leaks into αβ") {
        // Offset on phase a only: 2d/3 into alpha, d/3 into zero.
        const float            d = 0.9f;
        const ColVec<3, float> abc = {d, 0.0f, 0.0f};
        const auto             ab = clarke_transform<float>(abc);

        CHECK(ab.alpha == doctest::Approx(2.0f * d / 3.0f).epsilon(1e-6f));
        CHECK(ab.beta == doctest::Approx(0.0f).epsilon(1e-6f));
        CHECK(zero_sequence<float>(abc) == doctest::Approx(d / 3.0f).epsilon(1e-6f));
    }

    TEST_CASE("Clarke round-trip abc → αβ + zero → abc") {
        const ColVec abc = {1.3f, -0.4f, 0.2f};
        const auto   ab = clarke_transform<float>(abc);
        const auto   z = zero_sequence<float>(abc);
        const auto   rt = inverse_clarke_transform(ab, z);

        for (size_t i = 0; i < 3; ++i) {
            CHECK(rt[i] == doctest::Approx(abc[i]).epsilon(1e-6f));
        }
    }

    TEST_CASE("Symmetrical components: balanced set is pure positive sequence") {
        using Cplx = damp::complex<float>;
        // Balanced positive-sequence phasors: a, a·e^{-j120}, a·e^{-j240}
        const Cplx a = {1.0f, 0.0f};
        const Cplx b = {-0.5f, -std::numbers::sqrt3_v<float> / 2.0f}; // 1∠-120°
        const Cplx c = {-0.5f, std::numbers::sqrt3_v<float> / 2.0f};  // 1∠-240°

        const auto seq = symmetrical_components<float>({a, b, c});

        CHECK(seq.zero.abs() == doctest::Approx(0.0f).epsilon(1e-6f));
        CHECK(seq.negative.abs() == doctest::Approx(0.0f).epsilon(1e-6f));
        CHECK(seq.positive.real() == doctest::Approx(1.0f).epsilon(1e-6f));
        CHECK(seq.positive.imag() == doctest::Approx(0.0f).epsilon(1e-6f));
    }

    TEST_CASE("Symmetrical components: round-trip 012 → abc → 012") {
        using Cplx = damp::complex<float>;
        const ColVec<3, Cplx> abc = {Cplx{1.0f, 0.2f}, Cplx{-0.4f, -0.9f}, Cplx{0.1f, 0.7f}};

        const auto seq = symmetrical_components<float>(abc);
        const auto rt = inverse_symmetrical_components<float>(seq);

        for (size_t i = 0; i < 3; ++i) {
            CHECK(rt[i].real() == doctest::Approx(abc[i].real()).epsilon(1e-6f));
            CHECK(rt[i].imag() == doctest::Approx(abc[i].imag()).epsilon(1e-6f));
        }
    }

    TEST_CASE("Power-invariant Clarke: magnitude scaling and round-trip") {
        using damp::Convention;
        const ColVec abc = {1.0f, -0.4f, 0.3f};

        const auto amp = clarke_transform<float>(abc); // amplitude-invariant (default)
        const auto pwr = clarke_transform<float, Convention::PowerInvariant>(abc);

        // Power-invariant αβ is √(3/2)× the amplitude-invariant αβ.
        const float ratio = std::sqrt(1.5f);
        CHECK(pwr.alpha == doctest::Approx(amp.alpha * ratio).epsilon(1e-6f));
        CHECK(pwr.beta == doctest::Approx(amp.beta * ratio).epsilon(1e-6f));

        // Round-trip through the power-invariant inverse with zero (exact).
        const auto z = zero_sequence<float, Convention::PowerInvariant>(abc);
        const auto rt = inverse_clarke_transform(pwr, z);
        for (size_t i = 0; i < 3; ++i) {
            CHECK(rt[i] == doctest::Approx(abc[i]).epsilon(1e-6f));
        }
    }

    TEST_CASE("Fused Park-Clarke round-trip with scalar zero passthrough") {
        const ColVec abc = {1.3f, -0.4f, 0.2f};
        const float  theta = 0.9f;

        const auto dq = clarke_park_transform<float>(abc, theta);
        const auto z = zero_sequence<float>(abc);
        const auto rt = inverse_park_clarke_transform(dq, theta, z);
        for (size_t i = 0; i < 3; ++i) {
            CHECK(rt[i] == doctest::Approx(abc[i]).epsilon(1e-5f));
        }

        // Zero is rotation-invariant: same scalar before/after Park.
        CHECK(z == doctest::Approx(zero_sequence<float>(rt)).epsilon(1e-5f));
        // Three-wire inverse (zero = 0) drops residual common-mode.
        const auto rt0 = inverse_park_clarke_transform(dq, theta);
        CHECK(damp::abs(rt0[0] - abc[0]) > 0.1f);
    }

    TEST_CASE("Instantaneous power: balanced load, αβ and dq agree") {
        // Balanced 3φ voltage, unity-PF current (in phase), amplitude 1 each.
        const float            tp = 2.0f * std::numbers::pi_v<float> / 3.0f;
        const float            th = 0.37f;
        const ColVec<3, float> v = {std::cos(th), std::cos(th - tp), std::cos(th + tp)};
        const ColVec<3, float> i = v; // unity power factor, equal amplitude

        const auto p_ab = instantaneous_power<float>(clarke_transform<float>(v), clarke_transform<float>(i));

        // P = 3/2 · V·I (peak) = 1.5 for unit peak, balanced, unity PF; Q = 0.
        CHECK(p_ab.p == doctest::Approx(1.5f).epsilon(1e-5f));
        CHECK(p_ab.q == doctest::Approx(0.0f).epsilon(1e-5f));

        // dq form agrees (frame-invariant scalars).
        const auto p_dq = instantaneous_power<float>(clarke_park_transform<float>(v, th), clarke_park_transform<float>(i, th));
        CHECK(p_dq.p == doctest::Approx(p_ab.p).epsilon(1e-5f));
        CHECK(p_dq.q == doctest::Approx(p_ab.q).epsilon(1e-5f));
    }

    TEST_CASE("Instantaneous power: convention scaling differs by 3/2") {
        using damp::Convention;
        const ColVec v = {1.0f, -0.5f, -0.5f};
        const ColVec i = {0.8f, -0.2f, -0.6f};

        const auto p_amp = instantaneous_power<float>(clarke_transform<float>(v), clarke_transform<float>(i));
        const auto vp = clarke_transform<float, Convention::PowerInvariant>(v);
        const auto ip = clarke_transform<float, Convention::PowerInvariant>(i);
        const auto p_pwr = instantaneous_power<float, Convention::PowerInvariant>(vp, ip);

        // Both report the same real watts.
        CHECK(p_pwr.p == doctest::Approx(p_amp.p).epsilon(1e-5f));
        CHECK(p_pwr.q == doctest::Approx(p_amp.q).epsilon(1e-5f));
    }

    TEST_CASE("InstantaneousPower: apparent power, angle, power factor") {
        // v on d-axis, current at 45° (equal active/reactive) → φ = -45°.
        const auto s = instantaneous_power<float>(DirectQuadrature<float>{1.0f, 0.0f}, DirectQuadrature<float>{1.0f, 1.0f});

        CHECK(s.p == doctest::Approx(1.5f));
        CHECK(s.q == doctest::Approx(-1.5f));
        CHECK(s.abs() == doctest::Approx(1.5f * std::numbers::sqrt2_v<float>));
        CHECK(s.arg() == doctest::Approx(-std::numbers::pi_v<float> / 4.0f));
        CHECK(s.power_factor() == doctest::Approx(1.0f / std::numbers::sqrt2_v<float>));

        // Degenerate: zero power → zero pf, no division by zero.
        CHECK(InstantaneousPower<float>{}.power_factor() == doctest::Approx(0.0f));
    }

    TEST_CASE("Complex power via αβ conj/product matches instantaneous_power") {
        const AlphaBeta<float> v = {0.9f, -0.3f};
        const AlphaBeta<float> i = {0.4f, 0.7f};

        // S = 3/2 · V · conj(I), expressed directly with the complex operators.
        const AlphaBeta<float> s = (v * i.conj()) * 1.5f;
        const auto             p = instantaneous_power<float>(v, i);

        CHECK(s.alpha == doctest::Approx(p.p));
        CHECK(s.beta == doctest::Approx(p.q));

        // conj() and complex operator* sanity: j · conj(j) = j · (−j) = 1.
        const AlphaBeta<float> j = {0.0f, 1.0f};
        const AlphaBeta<float> one = j * j.conj();
        CHECK(one.alpha == doctest::Approx(1.0f));
        CHECK(one.beta == doctest::Approx(0.0f));
    }

    TEST_CASE("ThreePhaseVSI default SVPWM matches modulation_duty_cycles; Spwm differs") {
        const AlphaBeta<float> Vab{10.0f, 5.0f};
        const float            Vdc = 48.0f;

        ThreePhaseVSI<float> mod{}; // default Svpwm
        const auto           out_sv = mod.modulate(Vab, {.v_dc = Vdc});
        const auto           ref = modulation_duty_cycles(Vab, Vdc);
        for (size_t i = 0; i < 3; ++i) {
            CHECK(out_sv.duties[i] == doctest::Approx(ref.duties[i]));
            CHECK(out_sv.duties[i] >= 0.0f);
            CHECK(out_sv.duties[i] <= 1.0f);
        }

        mod.scheme = PWMScheme::SPWM;
        const auto out_sp = mod.modulate(Vab, {.v_dc = Vdc});
        const bool differ = (out_sv.duties[0] != out_sp.duties[0]) || (out_sv.duties[1] != out_sp.duties[1])
                         || (out_sv.duties[2] != out_sp.duties[2]);
        CHECK(differ);
    }

    TEST_CASE("ThreePhaseVSI budget follows the scheme's linear limit") {
        const float          Vdc = 48.0f;
        ThreePhaseVSI<float> vsi{.max_modulation = 0.9f};
        CHECK(vsi.vmax(Vdc) == doctest::Approx(0.9f * Vdc / std::sqrt(3.0f)));
        vsi.scheme = PWMScheme::SPWM;
        CHECK(vsi.vmax(Vdc) == doctest::Approx(0.9f * Vdc * 0.5f));
        for (const PWMScheme sch : {PWMScheme::THIPWM, PWMScheme::DPWM1, PWMScheme::DPWMMAX}) {
            vsi.scheme = sch;
            CHECK(vsi.vmax(Vdc) == doctest::Approx(0.9f * Vdc / std::sqrt(3.0f)));
        }

        // A command at the SPWM budget is linear (no clip); just past it clips.
        vsi = ThreePhaseVSI<float>{.scheme = PWMScheme::SPWM};
        CHECK_FALSE(vsi.modulate({.alpha = 0.999f * vsi.vmax(Vdc), .beta = 0.0f}, {.v_dc = Vdc}).clipped);
        CHECK(vsi.modulate({.alpha = 1.05f * vsi.vmax(Vdc), .beta = 0.0f}, {.v_dc = Vdc}).clipped);
    }

    TEST_CASE_TEMPLATE("ThreePhaseVSI says what voltage its legs apply: the command, or what is left of it past the hexagon", T, float, double) {
        const T    v_dc = T{600};
        const auto line = [](const auto& legs) { return ColVec<2, T>{legs[0] - legs[1], legs[1] - legs[2]}; }; // what the load sees
        int        cut = 0;
        for (const PWMScheme scheme : {PWMScheme::SPWM, PWMScheme::SVPWM, PWMScheme::DPWM1}) {
            const ThreePhaseVSI<T> vsi{.scheme = scheme};
            const ThreePhaseVSI<T> blanked{.scheme = scheme, .dead_time = {.duration = static_cast<T>(1e-6), .pwm_frequency = T{20000}, .current_band = T{1}}};
            for (const double share : {0.3, 0.8, 1.05, 1.4, 4.0}) {
                for (int k = 0; k < 48; ++k) {
                    const double       angle = k * std::numbers::pi / 24.0;
                    const AlphaBeta<T> v{static_cast<T>(share * 346.4 * std::cos(angle)), static_cast<T>(share * 346.4 * std::sin(angle))};
                    const auto         out = vsi.modulate(v, {.v_dc = v_dc});
                    const auto         legs = line(ColVec<3, T>(out.duties * v_dc));
                    const auto         told = line(inverse_clarke_transform(out.v_sat));
                    CHECK(mat::all_of(ColVec<2, T>(told - legs), [&](T x) { return damp::abs(x) < T{16} * eps<T>() * (v_dc + v.abs()); }));
                    if (out.clipped) {
                        ++cut;
                        CHECK(out.v_sat.abs() < v.abs());
                    } else {
                        CHECK(out.v_sat == v);
                    }
                    const auto with = blanked.modulate(v, {.i_abc = {T{10}, T{-4}, T{-6}}, .v_dc = v_dc}); // the dead time's share is the switches' own
                    CHECK((with.v_sat - out.v_sat).abs() < T{8} * eps<T>() * (v_dc + v.abs()));
                }
            }
        }
        CHECK(cut > 300);

        // Nothing applied: no bus, or a command that cannot be used
        for (const T bus : {T{0}, T{-600}, test::runtime_nan<T>()}) {
            CHECK(ThreePhaseVSI<T>{}.modulate({.alpha = T{100}, .beta = T{50}}, {.v_dc = bus}).v_sat == AlphaBeta<T>{});
        }
        const auto lost = ThreePhaseVSI<T>{}.modulate({.alpha = test::runtime_nan<T>(), .beta = T{0}}, {.v_dc = v_dc});
        CHECK(lost.clipped);
        CHECK(lost.v_sat == AlphaBeta<T>{});
        static_assert(ThreePhaseVSI<T>{}.modulate({.alpha = T{100}, .beta = T{0}}, {.v_dc = T{600}}).v_sat.alpha == T{100});
    }

    TEST_CASE("THIPWM stays linear up to the SVPWM limit Vdc/sqrt(3)") {
        const double Vdc = 100.0;
        const double Vpk = 0.57 * Vdc; // > Vdc/2 (SPWM limit), < Vdc/√3
        for (int deg = 0; deg < 360; ++deg) {
            const double            th = deg * std::numbers::pi / 180.0;
            const AlphaBeta<double> v = {.alpha = Vpk * std::cos(th), .beta = Vpk * std::sin(th)};
            CHECK_FALSE(modulation_duty_cycles<double>(v, Vdc, PWMScheme::THIPWM).clipped);
        }
    }

    TEST_CASE("DPWM3 clamps each phase in two 30-degree windows off its peak; DPWM0 leads, DPWM2 lags") {
        const double Vdc = 100.0;
        const double Vpk = 40.0;
        int          high_deg = 0;
        for (int deg = -180; deg < 180; ++deg) {
            const double            th = (deg + 0.5) * std::numbers::pi / 180.0;
            const AlphaBeta<double> v = {.alpha = Vpk * std::cos(th), .beta = Vpk * std::sin(th)};
            const auto              d = modulation_duty_cycles<double>(v, Vdc, PWMScheme::DPWM3);
            const bool              a_high = d.duties[0] > 1.0 - 1e-12;
            const bool              expected = (deg >= 30 && deg < 60) || (deg >= -60 && deg < -30);
            CHECK(a_high == expected);
            high_deg += a_high ? 1 : 0;
        }
        CHECK(high_deg == 60);

        auto a_high_at = [&](PWMScheme s, double deg) {
            const double            th = deg * std::numbers::pi / 180.0;
            const AlphaBeta<double> v = {.alpha = Vpk * std::cos(th), .beta = Vpk * std::sin(th)};
            return modulation_duty_cycles<double>(v, Vdc, s).duties[0] > 1.0 - 1e-12;
        };
        CHECK(a_high_at(PWMScheme::DPWM0, -30.0)); // window [-60, 0]: before the peak
        CHECK_FALSE(a_high_at(PWMScheme::DPWM0, 30.0));
        CHECK(a_high_at(PWMScheme::DPWM2, 30.0)); // window [0, 60]: after the peak
        CHECK_FALSE(a_high_at(PWMScheme::DPWM2, -30.0));
    }

    TEST_CASE("DPWM3 matches Hava 1999 intermediate-magnitude rule") {
        const double Vdc = 100.0;
        for (double m : {0.2, 0.6, 0.95}) {
            for (int k = 0; k < 360; ++k) {
                const double th = (2.0 * kPi * (k + 0.37)) / 360.0;
                const auto   v_ab = polar(m * Vdc / std::sqrt(3.0), th);
                const auto   v = inverse_clarke_transform(v_ab);
                const double v0 = modulation_zero_sequence(v, v_ab, Vdc, PWMScheme::DPWM3);
                CHECK(v0 == doctest::Approx(hava_dpwm3_v0(v, Vdc)).epsilon(1e-12));
            }
        }
    }

    TEST_CASE("DPWM0 windows lead DPWM1 by 30°, DPWM2 lag (Hava GDPWM ψ = 0, π/3)") {
        const double Vdc = 100.0;
        const double mag = 0.8 * Vdc / std::sqrt(3.0);
        for (int deg = -57; deg <= 57; deg += 3) {
            if (deg == 0 || deg == -30 || deg == 30) {
                continue;
            }
            const double th = deg * kPi / 180.0;
            const auto   d0 = modulation_duty_cycles(polar(mag, th), Vdc, PWMScheme::DPWM0);
            const auto   d1 = modulation_duty_cycles(polar(mag, th), Vdc, PWMScheme::DPWM1);
            const auto   d2 = modulation_duty_cycles(polar(mag, th), Vdc, PWMScheme::DPWM2);
            CHECK((d0.duties[0] == 1.0) == (deg < 0));
            CHECK((d1.duties[0] == 1.0) == (deg > -30 && deg < 30));
            CHECK((d2.duties[0] == 1.0) == (deg > 0));
        }
    }

    TEST_CASE("DPWM0/2 zero sequence depends only on the phase voltages") {
        const double Vdc = 100.0;
        const auto   v_ab = polar(30.0, 1.9); // θ ≈ 109°: DPWM2 clamps low there
        const auto   v = inverse_clarke_transform(v_ab);
        for (const auto s : {PWMScheme::DPWM0, PWMScheme::DPWM2}) {
            const double v0_full = modulation_zero_sequence(v, v_ab, Vdc, s);
            const double v0_no_ab = modulation_zero_sequence(v, AlphaBeta<double>{}, Vdc, s);
            CHECK(v0_full == doctest::Approx(v0_no_ab));
        }
    }

    TEST_CASE("clip flag stays false through the linear range for every scheme (float)") {
        const PWMScheme schemes[] = {
            PWMScheme::SPWM,
            PWMScheme::SVPWM,
            PWMScheme::THIPWM,
            PWMScheme::DPWMMAX,
            PWMScheme::DPWMMIN,
            PWMScheme::DPWM0,
            PWMScheme::DPWM1,
            PWMScheme::DPWM2,
            PWMScheme::DPWM3,
        };
        int false_clips = 0;
        for (const float Vdc : {12.0f, 48.3f, 400.0f, 731.7f}) {
            for (const auto s : schemes) {
                const float lim = linear_voltage_limit(Vdc, s);
                for (int k = 0; k < 720; ++k) {
                    const float th = (2.0f * std::numbers::pi_v<float> * static_cast<float>(k)) / 720.0f;
                    for (const float m : {0.13f, 0.5f, 0.77f, 0.999f}) {
                        const AlphaBeta<float> v{.alpha = m * lim * std::cos(th), .beta = m * lim * std::sin(th)};
                        if (modulation_duty_cycles(v, Vdc, s).clipped) {
                            ++false_clips;
                        }
                    }
                }
            }
        }
        CHECK(false_clips == 0);
    }

    TEST_CASE("clip flag still trips just outside the hexagon") {
        const float            Vdc = 48.0f;
        const float            lim = 1.001f * linear_voltage_limit(Vdc, PWMScheme::SVPWM);
        const float            th = std::numbers::pi_v<float> / 6.0f;
        const AlphaBeta<float> v{.alpha = lim * std::cos(th), .beta = lim * std::sin(th)};
        CHECK(modulation_duty_cycles<float>(v, Vdc).clipped);
        CHECK(modulation_duty_cycles<float>(v, Vdc, PWMScheme::DPWM1).clipped);
        CHECK(modulation_duty_cycles<float>(v, Vdc, PWMScheme::DPWM3).clipped);
    }

    TEST_CASE("duties_from_phase_voltages puts a duty within rounding of a rail on the rail") {
        const double ulp = 2.220446049250313e-16;
        const auto   r = duties_from_phase_voltages<double>(ColVec<3, double>{0.5, -0.5 + (2.0 * ulp), 0.0}, -ulp, 1.0);
        CHECK(r.duties[0] == 1.0);
        CHECK(r.duties[1] == 0.0);
        CHECK(r.duties[2] == doctest::Approx(0.5));
        CHECK_FALSE(r.clipped);
        const auto n = duties_from_phase_voltages<double>(ColVec<3, double>{0.1, 0.0, -0.1}, test::runtime_nan(), 1.0); // NOLINT
        CHECK(n.clipped);
        CHECK(n.duties[0] == 0.5);
    }
} // TEST_SUITE
