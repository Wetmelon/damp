// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// sincos_turns and the integer angles of math/turns.hpp (#213). Built by the v3 runner too
// (-O3 -ffast-math with fused multiply-adds), so nothing here may depend on the flags.

#include <cmath>
#include <cstdint>
#include <limits>
#include <numbers>

#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/math/split_real.hpp"
#include "damp/math/turns.hpp"
#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;

namespace {

/// {sin, cos} of 2πt to far past T's precision: t less its whole turns is exact, then long double.
template<typename T>
std::pair<long double, long double> reference(T t) {
    const long double frac = static_cast<long double>(t) - std::round(static_cast<long double>(t));
    const long double q = std::round(4.0L * frac);
    const long double a = 2.0L * std::numbers::pi_v<long double> * (frac - (q / 4.0L));
    const long double s = std::sin(a);
    const long double c = std::cos(a);
    switch (static_cast<int>(q) & 3) {
        case 0: return {s, c};
        case 1: return {c, -s};
        case 2: return {-s, -c};
        default: return {-c, s};
    }
}

/// The largest absolute error of sincos_turns over @p n steps of [from, to].
template<typename T>
long double worst_error(T from, T to, int n) {
    long double worst = 0.0L;
    for (int i = 0; i <= n; ++i) {
        const T t = from + ((to - from) * (static_cast<T>(i) / static_cast<T>(n)));
        const auto [s, c] = damp::sincos_turns(t);
        const auto [rs, rc] = reference(t);
        worst = std::max({worst, std::fabs(static_cast<long double>(s) - rs), std::fabs(static_cast<long double>(c) - rc)});
    }
    return worst;
}

template<typename T>
constexpr bool quarter_turns_are_exact() {
    for (const T whole : {T{0}, T{1}, T{-3}, T{1000}, T{-1048576}, T{2097152}}) {
        const auto at = [whole](T t, T s, T c) {
            const auto [sn, cs] = damp::sincos_turns(whole + t);
            return sn == s && cs == c;
        };
        if (!at(T{0}, T{0}, T{1}) || !at(static_cast<T>(0.25), T{1}, T{0}) || !at(static_cast<T>(-0.25), T{-1}, T{0}) || !at(static_cast<T>(0.5), T{0}, T{-1})
            || !at(static_cast<T>(-0.5), T{0}, T{-1})) {
            return false;
        }
    }
    return true;
}

} // namespace

TEST_SUITE("Turns") {

    TEST_CASE("sincos_turns is exact at every quarter turn, at compile time and at run time") {
        static_assert(quarter_turns_are_exact<float>());
        static_assert(quarter_turns_are_exact<double>());
        CHECK(quarter_turns_are_exact<float>());
        CHECK(quarter_turns_are_exact<double>());
    }

    TEST_CASE("sincos_turns: absolute error on one turn and far from it") {
        CHECK(worst_error(-1.0f, 1.0f, 400000) < 7.4e-8L);
        CHECK(worst_error(-1.0, 1.0, 400000) < 1.7e-16L);
        // The reduction is exact at any angle: the same error at 10⁵ turns and past the hot path.
        CHECK(worst_error(1.0e5f, 1.00003e5f, 100000) < 7.4e-8L);
        CHECK(worst_error(2.0e6f, 2.0001e6f, 100000) < 7.4e-8L);
        CHECK(worst_error(1.0e15, 1.0e15 + 8.0, 1000) < 1.7e-16L);
    }

    TEST_CASE("sincos_turns keeps its relative accuracy next to 0") {
        for (const float t : {1e-30f, 1e-7f, 1e-4f, 3e-3f}) {
            const double s = 2.0 * std::numbers::pi * static_cast<double>(t);
            CHECK(std::fabs(static_cast<double>(damp::sincos_turns(t).sin) - std::sin(s)) <= 1.8e-7 * std::sin(s));
        }
    }

    TEST_CASE("sincos_turns of a value that is not finite is not finite") {
        CHECK_FALSE(damp::isfinite(damp::sincos_turns(test::runtime_nan<float>()).sin));
        CHECK_FALSE(damp::isfinite(damp::sincos_turns(test::runtime_nan<double>()).cos));
        CHECK_FALSE(damp::isfinite(damp::sincos_turns(test::runtime_inf<float>()).sin));
    }

    TEST_CASE("TurnStep rounds to the nearest 2^-32 turn over its whole range") {
        static_assert(TurnStep{0.25}.count == int64_t{1} << 30);
        static_assert(TurnStep{-0.5}.count == -(int64_t{1} << 31));
        static_assert(TurnStep{0.5}.count == int64_t{1} << 31);
        static_assert(TurnStep{2.75f}.count == 11 * (int64_t{1} << 30));
        static_assert(TurnStep{-1.5}.count == -3 * (int64_t{1} << 31));
        static_assert(TurnStep{1e-10}.count == 0);   // 0.43 counts
        static_assert(TurnStep{-2e-10}.count == -1); // −0.86 counts
        static_assert(TurnStep{0x1p30}.count == 0);  // no increment
        static_assert((-TurnStep{0.125}).count == -(int64_t{1} << 29));
        for (const double t : {1.0 / 3.0, -0.4999999999, 0.49999999999, 12345.678, -1.0e9 + 0.3}) {
            CHECK(std::fabs((static_cast<double>(TurnStep{t}.count) * 0x1p-32) - t) <= std::max(0x1p-33, std::fabs(t) * 0x1p-52));
        }
        CHECK(TurnStep{test::runtime_nan<float>()}.count == 0);
        CHECK(TurnStep{test::runtime_inf<double>()}.count == 0);
    }

    TEST_CASE("TurnStep adds, subtracts and scales by a whole number, exactly") {
        constexpr TurnStep kStep{0.3};
        static_assert(kStep + kStep == 2 * kStep);
        static_assert((3U * kStep) - kStep == kStep * 2);
        static_assert(kStep * -1 == -kStep);
        static_assert((kStep * 1000).count == kStep.count * 1000);
        static_assert(TurnPhase<float>{0.25f} + (TurnStep{0.5} + TurnStep{0.75}) == TurnPhase<float>{-0.5f});
    }

    TEST_CASE("a phase and a multi-turn angle read out in either precision") {
        constexpr auto phase = TurnPhase<float>::from_count(0x12345679U);
        static_assert(phase.as<double>().turns() == 0x12345679 * 0x1p-32); // past a float's digits
        static_assert(phase.as<double>() - TurnPhase<double>::from_count(0x12345678U) == 0x1p-32);
        static_assert(MultiTurn<float>::from_count(0x512345679).as<double>().turns() == 0x512345679 * 0x1p-32);
        CHECK(sincos_turns(phase.as<double>()).sin == sincos_turns(TurnPhase<double>::from_count(0x12345679U)).sin);
    }

    TEST_CASE_TEMPLATE("MultiTurn and SplitReal are one angle, both ways", T, float, double) {
        static_assert(MultiTurn<T>{SplitReal<T>{-3, T{0.25}}}.turns() == T{-2.75});
        static_assert(MultiTurn<T>{T{-2.75}}.split() == SplitReal<T>{-3, T{0.25}});
        static_assert(MultiTurn<T>{T{2.5}}.split() == SplitReal<T>{3, T{-0.5}}); // a half turn is −½ of the next on both sides
        for (const int64_t whole : {int64_t{0}, int64_t{-1}, int64_t{1'999'999'999}, int64_t{-2'000'000'000}}) {
            for (int k = -8; k < 8; ++k) {
                const SplitReal<T> position{whole, static_cast<T>(k) / T{16}};
                CHECK(MultiTurn<T>{position}.split() == position);
            }
        }
        // Just under a half, a float remainder rounds to ½: the next turn's −½
        constexpr auto near = MultiTurn<T>::from_count((int64_t{5} << 32) + 0x7fffffff).split();
        CHECK(near - SplitReal<T>{5, T{0.5}} == doctest::Approx(0.0));
        CHECK(near.frac < T{0.5});
    }

    TEST_CASE("TurnPhase wraps, subtracts the short way and reads out in turns") {
        static_assert(TurnPhase<double>{0.75}.turns() == -0.25);
        static_assert(TurnPhase<double>{-3.75}.turns() == 0.25);
        static_assert(TurnPhase<float>{0.5f}.count == uint32_t{1} << 31);
        static_assert((TurnPhase<double>{0.9} + TurnStep{0.2}).turns() < 0.1000001);
        static_assert(TurnPhase<float>{0.125f} - TurnPhase<float>{0.875f} == 0.25f);
        static_assert(TurnPhase<float>{0.875f} - TurnPhase<float>{0.125f} == -0.25f);
        static_assert(TurnPhase<float>{0.375f} - TurnStep{0.5} == TurnPhase<float>{-0.125f});
        // A 14-bit encoder's count, and a 7 pole-pair machine's electrical angle from it.
        constexpr auto mech = TurnPhase<float>::from_count(uint32_t{4096} << 18U);
        static_assert(mech == TurnPhase<float>{0.25f});
        static_assert(mech.electrical(7) == TurnPhase<float>{0.75f});
        CHECK(TurnPhase<float>{test::runtime_nan<float>()}.count == 0);
        CHECK(TurnPhase<double>{test::runtime_inf<double>()}.count == 0);
        static_assert(TurnPhase<float>{std::numeric_limits<float>::infinity()}.count == 0); // refused at compile time too
    }

    TEST_CASE("sincos_turns of a TurnPhase is that of its angle, and exact at each quarter turn") {
        static_assert(sincos_turns(TurnPhase<float>{0.25f}) == SinCos<float>{.sin = 1.0f, .cos = 0.0f});
        static_assert(sincos_turns(TurnPhase<float>{0.5f}) == SinCos<float>{.sin = 0.0f, .cos = -1.0f});
        static_assert(sincos_turns(TurnPhase<double>{-0.25}) == SinCos<double>{.sin = -1.0, .cos = 0.0});
        long double worst = 0.0L;
        for (uint32_t i = 0; i < 100000; ++i) {
            const auto phase = TurnPhase<float>::from_count(i * 2654435769U); // golden-ratio steps
            const auto [s, c] = sincos_turns(phase);
            const auto [rs, rc] = reference(static_cast<double>(phase.count) * 0x1p-32);
            worst = std::max({worst, std::fabs(static_cast<long double>(s) - rs), std::fabs(static_cast<long double>(c) - rc)});
        }
        CHECK(worst < 8.4e-8L); // the rest rounds once more on its way to float
    }

    TEST_CASE("an integrated phase does not drift: 10^6 revolutions at 10 kHz") {
        // 700 turns/s at 10 kHz: 0.07 turn per tick, which no float or count holds exactly.
        constexpr double   kSpeed = 700.0;
        constexpr double   kTs = 1e-4;
        constexpr TurnStep kStep{kSpeed * kTs};
        constexpr int      kTicks = 14285715; // 1 000 000.05 revolutions
        TurnPhase<float>   phase{};
        MultiTurn<float>   shaft{};
        float              naive = 0.0f; // the float accumulator it replaces, wrapped each tick
        for (int k = 0; k < kTicks; ++k) {
            phase += kStep;
            shaft += kStep;
            naive += 0.07f;
            naive = (naive >= 0.5f) ? naive - 1.0f : naive;
        }
        const double turns = static_cast<double>(kTicks) * kSpeed * kTs;
        const double exact = turns - std::round(turns);
        const double bound = static_cast<double>(kTicks) * 0x1p-33; // half a count per tick: 1.7e-3 turn
        CHECK(std::fabs(static_cast<double>(phase.turns()) - exact) <= bound + 1e-7);
        CHECK(std::fabs((static_cast<double>(shaft.count) * 0x1p-32) - turns) <= bound);
        CHECK(shaft.phase() == phase);
        CHECK(std::fabs(static_cast<double>(naive) - exact) > 10.0 * bound);
    }

    TEST_CASE("MultiTurn keeps 2^-32 turn at any number of turns") {
        constexpr auto out = MultiTurn<float>::from_count(int64_t{1000000000} * 4294967296);
        constexpr auto moved = out + TurnStep{1e-6};
        static_assert(moved - out > 0.9999e-6f && moved - out < 1.0001e-6f);
        static_assert(out - moved < -0.9999e-6f);
        static_assert(MultiTurn<double>{-2.75}.turns() == -2.75);
        static_assert(MultiTurn<double>{-2.75}.phase() == TurnPhase<double>{0.25});
        static_assert(MultiTurn<float>{3.5f} - MultiTurn<float>{-1.25f} == 4.75f);
        // Across the count's wrap the difference is still the step.
        constexpr auto last = MultiTurn<float>::from_count(std::numeric_limits<int64_t>::max());
        static_assert((last + TurnStep{0.25}) - last == 0.25f);
        static_assert((last - TurnStep{0.25}) - last == -0.25f);
    }

    TEST_CASE("MultiTurn reads out in turns up to both ends of its count") {
        constexpr int64_t kMax = std::numeric_limits<int64_t>::max();
        static_assert(MultiTurn<double>::from_count(kMax).turns() == 0x1p31);
        static_assert(MultiTurn<float>::from_count(kMax).turns() == 0x1p31f);
        static_assert(MultiTurn<double>::from_count(std::numeric_limits<int64_t>::min()).turns() == -0x1p31);
        static_assert(MultiTurn<double>::from_count(-3).turns() == -3 * 0x1p-32); // exact next to 0, both sides
        static_assert(MultiTurn<float>::from_count(-3).turns() == -3 * 0x1p-32f);
        static_assert(MultiTurn<float>::from_count(3).turns() == 3 * 0x1p-32f);
        for (const int64_t edge : {int64_t{0}, int64_t{1} << 31, -(int64_t{1} << 31), int64_t{1} << 32, -(int64_t{1} << 32), int64_t{5} << 60, kMax - (int64_t{1} << 31) - 8}) {
            for (int64_t k = -8; k <= 8; ++k) {
                volatile int64_t count = edge + k;
                CHECK(MultiTurn<double>::from_count(count).turns() == static_cast<double>(edge + k) * 0x1p-32);
                const double exact = static_cast<double>(edge + k) * 0x1p-32;
                CHECK(std::fabs(static_cast<double>(MultiTurn<float>::from_count(count).turns()) - exact) <= std::fabs(exact) * 0x1p-23);
            }
        }
    }

    TEST_CASE_TEMPLATE("radians() and from_radians convert a phase, an angle, and a step with 2π rounded once", T, float, double) {
        constexpr T kPi = std::numbers::pi_v<T>;
        static_assert(TurnPhase<T>{T{0.25}}.to_radians() == kPi / T{2});
        static_assert(TurnPhase<T>{T{-0.5}}.to_radians() == -kPi); // −½ turn reads as −π
        static_assert(TurnPhase<T>::from_radians(kPi / T{2}) == TurnPhase<T>{T{0.25}});
        static_assert(TurnPhase<T>::from_radians(T{5} * kPi).turns() == T{-0.5}); // whole turns dropped
        static_assert(MultiTurn<T>::from_radians(T{6} * kPi).turns() == T{3});
        static_assert(MultiTurn<T>::from_count(int64_t{3} << 31).to_radians() == T{3} * kPi);
        static_assert(TurnStep::from_radians(kPi) == TurnStep{T{0.5}});
        CHECK(TurnPhase<T>::from_radians(test::runtime_nan<T>()).count == 0);
        CHECK(TurnStep::from_radians(test::runtime_inf<T>()).count == 0);
        for (uint32_t i = 0; i < 1000; ++i) {
            const auto   phase = TurnPhase<T>::from_count(i * 2654435769U);
            const double exact = static_cast<double>(static_cast<int32_t>(phase.count)) * 0x1p-31 * std::numbers::pi;
            CHECK(std::fabs(static_cast<double>(phase.to_radians()) - exact) <= 4.0 * std::fabs(exact) * static_cast<double>(std::numeric_limits<T>::epsilon()));
            const auto back = TurnPhase<T>::from_radians(phase.to_radians());
            CHECK(std::fabs(static_cast<double>(back - phase)) <= 4.0 * static_cast<double>(std::numeric_limits<T>::epsilon()));
        }
    }
}
