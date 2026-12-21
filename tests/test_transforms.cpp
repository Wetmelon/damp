// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <cmath>
#include <cstddef>
#include <numbers>

#include "damp/backend.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/math/transforms.hpp"
#include "damp/math/turns.hpp"
#include "damp/matrix/colvec.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "ulps.hpp"

using namespace damp;

namespace {
/** @brief @p v through a volatile, as a sensor's reading arrives: the compiler cannot fold it. */
template<typename T>
T handed_over(T v) {
    volatile T held = v;
    return held;
}

// Each transform that takes a sine and cosine taken once, called with bare braces and with a named SinCos.
template<typename T>
concept park_takes_braces = requires(AlphaBeta<T> ab, T c, T s) { park_transform(ab, {c, s}); };
template<typename T>
concept inverse_park_takes_braces = requires(DirectQuadrature<T> dq, T c, T s) { inverse_park_transform(dq, {c, s}); };
template<typename T>
concept clarke_park_takes_braces = requires(ColVec<3, T> abc, T c, T s) { clarke_park_transform(abc, {c, s}); };
template<typename T>
concept inverse_park_clarke_takes_braces = requires(DirectQuadrature<T> dq, T c, T s) { inverse_park_clarke_transform(dq, {c, s}); };
template<typename T>
concept park_takes_named = requires(AlphaBeta<T> ab, DirectQuadrature<T> dq, ColVec<3, T> abc, T c, T s) {
    park_transform(ab, SinCos<T>{.sin = s, .cos = c});
    inverse_park_transform(dq, SinCos<T>{.sin = s, .cos = c});
    clarke_park_transform(abc, SinCos<T>{.sin = s, .cos = c});
    inverse_park_clarke_transform(dq, SinCos<T>{.sin = s, .cos = c});
};
} // namespace

/**
 * @brief Tests for reference-frame transforms (Clarke/Park, zero sequence, Fortescue)
 */

TEST_SUITE("Transforms") {
    TEST_CASE("Clarke transform") {
        const ColVec abc = {1.0f, -0.5f, -0.5f};
        const auto [alpha, beta] = clarke_transform(abc);

        CHECK(alpha == doctest::Approx(1.0f));
        CHECK(beta == doctest::Approx(0.0f).epsilon(1e-6f));
    }

    TEST_CASE("Inverse Clarke transform (three-wire)") {
        const ColVec abc_orig = {1.0f, -0.5f, -0.5f};
        const auto   ab = clarke_transform(abc_orig);
        const auto   abc = inverse_clarke_transform(ab);

        CHECK(abc[0] == doctest::Approx(abc_orig[0]).epsilon(1e-6f));
        CHECK(abc[1] == doctest::Approx(abc_orig[1]).epsilon(1e-6f));
        CHECK(abc[2] == doctest::Approx(abc_orig[2]).epsilon(1e-6f));
    }

    TEST_CASE("Park transform identity at theta=0") {
        const AlphaBeta<float> ab = {.alpha = 1.0f, .beta = 0.5f};
        const auto [d, q] = park_transform(ab, 0.0f);

        CHECK(d == doctest::Approx(ab.alpha));
        CHECK(q == doctest::Approx(ab.beta));
    }

    TEST_CASE("Park d-axis convention: space vector at theta maps to (|v|, 0)") {
        const float            theta = std::numbers::pi_v<float> / 3.0f;
        const float            mag = 2.0f;
        const AlphaBeta<float> ab = {
            .alpha = mag * std::cos(theta),
            .beta = mag * std::sin(theta),
        };
        const auto [d, q] = park_transform(ab, theta);
        CHECK(d == doctest::Approx(mag).epsilon(1e-6f));
        CHECK(q == doctest::Approx(0.0f).epsilon(1e-6f));
    }

    TEST_CASE("Park round-trip") {
        const DirectQuadrature<float> dq_orig = {.d = 0.8f, .q = 0.3f};
        const float                   theta = std::numbers::pi_v<float> / 6.0f;
        const auto                    ab = inverse_park_transform(dq_orig, theta);
        const auto [d, q] = park_transform(ab, theta);

        CHECK(d == doctest::Approx(dq_orig.d).epsilon(1e-6f));
        CHECK(q == doctest::Approx(dq_orig.q).epsilon(1e-6f));
    }

    TEST_CASE("Fused Clarke-Park round-trip") {
        const DirectQuadrature<float> dq = {.d = 1.0f, .q = 0.5f};
        const float                   theta = std::numbers::pi_v<float> / 4.0f;
        const auto                    abc = inverse_park_clarke_transform(dq, theta);
        const auto [d2, q2] = clarke_park_transform(abc, theta);

        CHECK(d2 == doctest::Approx(dq.d).epsilon(1e-6f));
        CHECK(q2 == doctest::Approx(dq.q).epsilon(1e-6f));
    }

    TEST_CASE("Zero sequence: common-mode DC lands in zero, not αβ") {
        const float            d = 0.7f;
        const ColVec<3, float> abc = {d, d, d};
        const auto             ab = clarke_transform<float>(abc);

        CHECK(ab.alpha == doctest::Approx(0.0f).epsilon(1e-6f));
        CHECK(ab.beta == doctest::Approx(0.0f).epsilon(1e-6f));
        CHECK(zero_sequence<float>(abc) == doctest::Approx(d).epsilon(1e-6f));
    }

    TEST_CASE("Clarke round-trip with scalar zero") {
        const ColVec abc = {1.3f, -0.4f, 0.2f};
        const auto   ab = clarke_transform<float>(abc);
        const auto   z = zero_sequence<float>(abc);
        const auto   rt = inverse_clarke_transform(ab, z);

        for (size_t i = 0; i < 3; ++i) {
            CHECK(rt[i] == doctest::Approx(abc[i]).epsilon(1e-6f));
        }
    }

    TEST_CASE("Fused Park-Clarke round-trip with scalar zero passthrough") {
        const ColVec abc = {1.3f, -0.4f, 0.2f};
        const float  theta = 0.9f;
        const auto   dq = clarke_park_transform<float>(abc, theta);
        const auto   z = zero_sequence<float>(abc);
        const auto   rt = inverse_park_clarke_transform(dq, theta, z);

        for (size_t i = 0; i < 3; ++i) {
            CHECK(rt[i] == doctest::Approx(abc[i]).epsilon(1e-5f));
        }
        CHECK(z == doctest::Approx(zero_sequence<float>(rt)).epsilon(1e-5f));
    }

    TEST_CASE("Power-invariant Clarke scaling and round-trip") {
        using damp::Convention;
        const ColVec abc = {1.0f, -0.4f, 0.3f};
        const auto   amp = clarke_transform<float>(abc);
        const auto   pwr = clarke_transform<float, Convention::PowerInvariant>(abc);
        const float  ratio = std::sqrt(1.5f);

        CHECK(pwr.alpha == doctest::Approx(amp.alpha * ratio).epsilon(1e-6f));
        CHECK(pwr.beta == doctest::Approx(amp.beta * ratio).epsilon(1e-6f));

        const auto z = zero_sequence<float, Convention::PowerInvariant>(abc);
        const auto rt = inverse_clarke_transform(pwr, z);
        for (size_t i = 0; i < 3; ++i) {
            CHECK(rt[i] == doctest::Approx(abc[i]).epsilon(1e-6f));
        }
    }

    TEST_CASE("Symmetrical components: balanced set is pure positive sequence") {
        using Cplx = damp::complex<float>;
        const Cplx a = {1.0f, 0.0f};
        const Cplx b = {-0.5f, -std::numbers::sqrt3_v<float> / 2.0f};
        const Cplx c = {-0.5f, std::numbers::sqrt3_v<float> / 2.0f};
        const auto seq = symmetrical_components<float>({a, b, c});

        CHECK(seq.zero.abs() == doctest::Approx(0.0f).epsilon(1e-6f));
        CHECK(seq.negative.abs() == doctest::Approx(0.0f).epsilon(1e-6f));
        CHECK(seq.positive.real() == doctest::Approx(1.0f).epsilon(1e-6f));
        CHECK(seq.positive.imag() == doctest::Approx(0.0f).epsilon(1e-6f));
    }

    TEST_CASE("Instantaneous power: balanced load, αβ and dq agree") {
        const float            tp = 2.0f * std::numbers::pi_v<float> / 3.0f;
        const float            th = 0.37f;
        const ColVec<3, float> v = {std::cos(th), std::cos(th - tp), std::cos(th + tp)};
        const ColVec<3, float> i = v;

        const auto p_ab = instantaneous_power<float>(clarke_transform<float>(v), clarke_transform<float>(i));
        CHECK(p_ab.p == doctest::Approx(1.5f).epsilon(1e-5f));
        CHECK(p_ab.q == doctest::Approx(0.0f).epsilon(1e-5f));

        const auto p_dq = instantaneous_power<float>(clarke_park_transform<float>(v, th), clarke_park_transform<float>(i, th));
        CHECK(p_dq.p == doctest::Approx(p_ab.p).epsilon(1e-5f));
        CHECK(p_dq.q == doctest::Approx(p_ab.q).epsilon(1e-5f));
    }
}

TEST_SUITE("Transforms") {
    TEST_CASE_TEMPLATE("Park on a sine and cosine taken once, and on a TurnPhase, agrees with Park on θ", T, float, double) {
        const T                   alpha = handed_over(static_cast<T>(0.8));
        const T                   beta = handed_over(static_cast<T>(-0.3));
        const AlphaBeta<T>        ab{.alpha = alpha, .beta = beta};
        const DirectQuadrature<T> dq{.d = beta, .q = alpha};
        const ColVec<3, T>        abc{alpha, beta, -(alpha + beta)};
        for (const T turns : {static_cast<T>(0.1), static_cast<T>(-0.37), T{0.25}, static_cast<T>(0.49)}) {
            const auto phase = TurnPhase<T>{handed_over(turns)};
            const T    theta = phase.to_radians();
            const auto sc = sincos(theta);

            const auto by_angle = park_transform(ab, theta);
            const auto by_sc = park_transform(ab, sc);
            const auto by_phase = park_transform(ab, phase);
            CHECK(test::within_ulps(by_sc.d, by_angle.d, T{4}, T{1}));
            CHECK(test::within_ulps(by_sc.q, by_angle.q, T{4}, T{1}));
            CHECK(test::within_ulps(by_phase.d, by_angle.d, T{16}, T{1})); // sincos_turns against sincos of the rounded radians
            CHECK(test::within_ulps(by_phase.q, by_angle.q, T{16}, T{1}));

            const auto back = inverse_park_transform(dq, sc);
            const auto back_angle = inverse_park_transform(dq, theta);
            const auto back_phase = inverse_park_transform(dq, phase);
            CHECK(test::within_ulps(back.alpha, back_angle.alpha, T{4}, T{1}));
            CHECK(test::within_ulps(back_phase.beta, back_angle.beta, T{16}, T{1}));

            const auto fused = clarke_park_transform(abc, sincos_turns(phase));
            const auto fused_phase = clarke_park_transform(abc, phase);
            CHECK(test::within_ulps(fused.d, fused_phase.d, T{4}, T{1}));
            CHECK(test::within_ulps(fused.q, fused_phase.q, T{4}, T{1}));
            const auto abc_sc = inverse_park_clarke_transform(dq, sincos_turns(phase), T{0.5});
            const auto abc_phase = inverse_park_clarke_transform(dq, phase, T{0.5});
            const auto abc_angle = inverse_park_clarke_transform(dq, theta, T{0.5});
            for (size_t k = 0; k < 3; ++k) {
                CHECK(test::within_ulps(abc_sc[k], abc_phase[k], T{4}, T{2}));
                CHECK(test::within_ulps(abc_phase[k], abc_angle[k], T{16}, T{2}));
            }
        }
    }

    TEST_CASE_TEMPLATE("Park takes a named SinCos and refuses bare braces, whose order it cannot check", T, float, double) {
        static_assert(!park_takes_braces<T>);
        static_assert(!inverse_park_takes_braces<T>);
        static_assert(!clarke_park_takes_braces<T>);
        static_assert(!inverse_park_clarke_takes_braces<T>);
        static_assert(park_takes_named<T>);

        const T            theta = handed_over(static_cast<T>(0.3));
        const AlphaBeta<T> ab{.alpha = T{1}, .beta = T{0}};
        const T            s = std::sin(theta);
        const T            c = std::cos(theta);
        const auto         by_hand = park_transform(ab, SinCos<T>{.sin = s, .cos = c});
        const auto         by_angle = park_transform(ab, theta);
        CHECK(test::within_ulps(by_hand.d, by_angle.d, T{4}, T{1}));
        CHECK(test::within_ulps(by_hand.q, by_angle.q, T{4}, T{1}));
        CHECK(by_hand.q < T{0}); // -sin θ: the d axis leads α by θ
    }

    TEST_CASE("Park on a TurnPhase is exact at a quarter turn") {
        const AlphaBeta<float> ab{.alpha = 1.0f, .beta = 0.0f};
        const auto             dq = park_transform(ab, TurnPhase<float>{0.25f});
        CHECK(dq.d == 0.0f);
        CHECK(dq.q == -1.0f);
        constexpr auto sc = sincos_turns(TurnPhase<double>{0.5});
        static_assert(sc == SinCos<double>{.sin = 0.0, .cos = -1.0});
        static_assert(park_transform(AlphaBeta<double>{.alpha = 2.0, .beta = 0.0}, sc) == DirectQuadrature<double>{.d = -2.0, .q = 0.0});
    }
}
