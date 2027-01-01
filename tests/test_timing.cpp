// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <cstdint>
#include <limits>

#include "damp/toolbox/timing.hpp"
#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"

using namespace damp;

// Non-blocking software timers.

TEST_SUITE("Timing") {
    TEST_CASE("Stopwatch accumulates and resets") {
        Stopwatch<double> sw;
        CHECK(sw.elapsed() == doctest::Approx(0.0));
        sw.tick(0.1);
        sw.tick(0.2);
        CHECK(sw.elapsed() == doctest::Approx(0.3));
        sw.reset();
        CHECK(sw.elapsed() == doctest::Approx(0.0));
        sw.reset(5.0);
        CHECK(sw.elapsed() == doctest::Approx(5.0));
    }

    TEST_CASE("Timeout expires once and clamps its accumulator") {
        Timeout<double> to{0.25};
        CHECK_FALSE(to.tick(0.1)); // 0.1
        CHECK_FALSE(to.tick(0.1)); // 0.2
        CHECK(to.remaining() == doctest::Approx(0.05));
        CHECK(to.tick(0.1)); // 0.3 -> expired
        CHECK(to.expired());
        CHECK(to.remaining() == doctest::Approx(0.0));
        // Bounded: feeding more time doesn't grow the accumulator past duration.
        for (int i = 0; i < 1000; ++i) {
            to.tick(1.0);
        }
        CHECK(to.remaining() == doctest::Approx(0.0));
        to.reset();
        CHECK_FALSE(to.expired());
    }

    TEST_CASE("Periodic fires once per period without drift") {
        Periodic<double> p{0.30};
        const double     dt = 0.10;
        int              fires = 0;
        for (int i = 0; i < 30; ++i) { // 3.0 s total
            if (p(dt)) {
                ++fires;
            }
        }
        // 3.0 s / 0.3 s = 10 firings, no drift accumulation.
        CHECK(fires == 10);
    }

    TEST_CASE("Periodic catches up when dt spans multiple periods") {
        Periodic<double> p{0.01};
        // A single big step is one fire; remainder carries so the next small
        // ticks fire again.
        CHECK(p(0.025)); // phase 0.025 -> fire, phase 0.015
        CHECK(p(0.0));   // phase capped at one period -> fire, phase 0
        CHECK_FALSE(p(0.0));
    }

    TEST_CASE("Periodic carries at most one period of backlog and saturates an integral phase") {
        // Regression: each fire removed one period from an unbounded phase, so a stall
        // replayed one fire per lost period, and an integral add could wrap.
        Periodic<double> p{0.01};
        for (int i = 0; i < 1000; ++i) {
            (void)p(0.03); // 3 periods per call: 2 more than it fires
        }
        int replayed = 0;
        for (int i = 0; i < 5000; ++i) {
            replayed += p(0.0) ? 1 : 0;
        }
        CHECK(replayed == 1);

        Periodic<uint32_t> u{10u};
        CHECK(u(25u));                                       // phase capped at 10
        CHECK(u(std::numeric_limits<uint32_t>::max() - 3u)); // 10 + (max − 3) would wrap to 6
    }

    TEST_CASE("Periodic with period <= 0 never fires") {
        Periodic<double>   zero{0.0};
        Periodic<double>   neg{-1.0};
        Periodic<uint32_t> zero_u{0u};
        for (int i = 0; i < 100; ++i) {
            CHECK_FALSE(zero(0.1));
            CHECK_FALSE(neg(0.1));
            CHECK_FALSE(zero_u(1u));
        }
        // Default-constructed period is 0 — also never fires.
        Periodic<> def;
        CHECK_FALSE(def(1u));
        CHECK_FALSE(def(100u));
    }

    TEST_CASE("Timeout<uint32_t> expires when dt would wrap the accumulator") {
        Timeout<uint32_t> to{4'000'000'000u};
        CHECK_FALSE(to.tick(3'000'000'000u));
        CHECK(to.tick(2'000'000'000u));
    }

    TEST_CASE("every timing block ticks in a constant expression") {
        static_assert([] {
            Stopwatch<int> watch;
            watch.tick(2);
            watch.tick(3);
            Timeout<int>  timeout{2};
            Periodic<int> periodic{2};
            return watch.elapsed() == 5 && !timeout.tick(1) && timeout.tick(1) && !periodic(1) && periodic(1);
        }());
    }
}
