// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include "damp/backend.hpp"
#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;

/**
 * @brief Tests for the backend-agnostic min/max/minmax value helpers.
 *
 * Guards the initializer_list overloads in particular: ETL's min/max/minmax are
 * binary-only and dangle (return references), so damp supplies by-value versions.
 * These must behave identically on both backends.
 */
TEST_SUITE("backend min/max/minmax") {
    TEST_CASE("minmax(a, b) orders the pair and is stable on ties") {
        CHECK(damp::minmax(3, 1) == damp::MinMax{1, 3});
        CHECK(damp::minmax(1, 3) == damp::MinMax{1, 3});
        CHECK(damp::minmax(2, 2) == damp::MinMax{2, 2});
    }

    TEST_CASE("minmax(initializer_list) finds the extremes") {
        const auto [lo, hi] = damp::minmax({3.0, 1.0, 2.0, 5.0, -1.0});
        CHECK(lo == doctest::Approx(-1.0));
        CHECK(hi == doctest::Approx(5.0));
        // constexpr-usable
        static_assert(damp::minmax({3, 1, 2}).first == 1);
        static_assert(damp::minmax({3, 1, 2}).second == 3);
    }

    TEST_CASE("min/max(initializer_list) match the std/etl-parity contract") {
        CHECK(damp::min({4, 2, 7, 1, 9}) == 1);
        CHECK(damp::max({4, 2, 7, 1, 9}) == 9);
        static_assert(damp::min({4, 2, 7}) == 2);
        static_assert(damp::max({4, 2, 7}) == 7);
    }

    TEST_CASE("single-element lists return that element") {
        CHECK(damp::min({42}) == 42);
        CHECK(damp::max({42}) == 42);
        CHECK(damp::minmax({42}) == damp::MinMax{42, 42});
    }

    TEST_CASE("min/max/clamp return by value, so a temporary argument cannot dangle") {
        //! std::clamp(x, -m, m) returned a reference to the temporary -m for x below it, and a
        //! const auto& bound to it dangled. Constant evaluation refuses a read past a lifetime.
        constexpr auto clamp_sym = [](const double& x, const double& m) {
            const auto& r = damp::clamp(x, -m, m);
            return r;
        };
        constexpr auto floor_at = [](const double& x, const double& m) {
            const auto& r = damp::max(x, -m);
            return r;
        };
        constexpr auto ceil_at = [](const double& x, const double& m) {
            const auto& r = damp::min(x, m + 1.0);
            return r;
        };
        static_assert(clamp_sym(-5.0, 1.0) == -1.0);
        static_assert(floor_at(-5.0, 1.0) == -1.0);
        static_assert(ceil_at(5.0, 1.0) == 2.0);
        static_assert(damp::clamp(0, 1, -1) == -1); // an inverted interval gives hi on every backend
    }
}

TEST_SUITE("backend clamp_with_side") {
    TEST_CASE_TEMPLATE("clamp_with_side: each side, the ends exactly, and ±0 at a zero end", T, float, double) {
        const T    lo = T{-2};
        const T    hi = T{3};
        const auto below = damp::clamp_with_side(T{-5}, lo, hi);
        CHECK(below.value == lo);
        CHECK(below.side == ClampSide::lower);
        const auto above = damp::clamp_with_side(T{7}, lo, hi);
        CHECK(above.value == hi);
        CHECK(above.side == ClampSide::upper);
        const auto inside = damp::clamp_with_side(T{1}, lo, hi);
        CHECK(inside.value == T{1});
        CHECK(inside.side == ClampSide::none);
        CHECK(damp::clamp_with_side(lo, lo, hi).side == ClampSide::none); // an end exactly is inside
        CHECK(damp::clamp_with_side(hi, lo, hi).side == ClampSide::none);
        CHECK(damp::clamp_with_side(T{-0.0}, T{0}, T{1}).side == ClampSide::none); // −0 at a +0 end: equal
        CHECK(damp::clamp_with_side(T{0}, T{-1}, T{-0.0}).side == ClampSide::none);
        CHECK(damp::clamp_with_side(T{-0.0}, T{0}, T{1}).value == T{0});
        static_assert(damp::clamp_with_side(T{-5}, T{-2}, T{3}).side == ClampSide::lower);                  // constexpr
        static_assert(static_cast<int>(ClampSide::lower) == -1 && static_cast<int>(ClampSide::upper) == 1); // the side's sign
    }

    TEST_CASE_TEMPLATE("clamp_with_side: lo > hi gives hi, as clamp does, and the way the value moved", T, float, double) {
        const T    lo = T{2};
        const T    hi = T{-1};
        const auto from_below = damp::clamp_with_side(T{-4}, lo, hi);
        CHECK(from_below.value == hi);
        CHECK(from_below.side == ClampSide::lower); // it came up to hi
        const auto from_above = damp::clamp_with_side(T{5}, lo, hi);
        CHECK(from_above.value == hi);
        CHECK(from_above.side == ClampSide::upper);
        const auto between = damp::clamp_with_side(T{0}, lo, hi);
        CHECK(between.value == hi);
        CHECK(between.side == ClampSide::upper);
        const auto at = damp::clamp_with_side(hi, lo, hi);
        CHECK(at.value == hi);
        CHECK(at.side == ClampSide::none); // back where it started
    }

    TEST_CASE_TEMPLATE("clamp_with_side: the value is clamp's, bit for bit, and the side the way it moved", T, float, double) {
        //! A sweep across both ends, run time values through a volatile so nothing folds.
        using Bits = damp::conditional_t<damp::is_same_v<T, float>, uint32_t, uint64_t>;
        volatile T lo_v = static_cast<T>(-1.5);
        volatile T hi_v = static_cast<T>(2.25);
        const T    lo = lo_v;
        const T    hi = hi_v;
        int        sides[3] = {0, 0, 0};
        for (int i = -400; i <= 400; ++i) {
            volatile T x_v = static_cast<T>(i) * static_cast<T>(0.01);
            const T    x = x_v;
            const auto c = damp::clamp_with_side(x, lo, hi);
            const T    v = damp::clamp(x, lo, hi);
            CHECK(damp::bit_cast<Bits>(c.value) == damp::bit_cast<Bits>(v));
            const ClampSide expect = (x < lo) ? ClampSide::lower : ((hi < x) ? ClampSide::upper : ClampSide::none);
            CHECK(c.side == expect);
            ++sides[static_cast<int>(c.side) + 1];
        }
        CHECK(sides[0] > 0);
        CHECK(sides[1] > 0);
        CHECK(sides[2] > 0);
    }

    TEST_CASE_TEMPLATE("clamp_with_side: a NaN gives one of the three sides, whichever the comparisons gave", T, float, double) {
        //! Under -ffast-math a comparison on a NaN may come out either way: the value is unspecified,
        //! as clamp's is, and the side is still one of the enumerators.
        const T    nan = damp::test::runtime_nan<T>();
        const auto c = damp::clamp_with_side(nan, T{-1}, T{1});
        const int  side = static_cast<int>(c.side);
        CHECK((side == -1 || side == 0 || side == 1));
    }
}
