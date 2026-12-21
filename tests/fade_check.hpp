// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file fade_check.hpp
 * @brief A SISO law designed with a design::Handover against the same law without one: after a
 *        track the first command is the input tracked, then the mismatch decays by
 *        exp(−Ts/fade_time) a tick, and the law ends on its own command. The PID's, the PR's, and
 *        the lead-lag's tests share it.
 */

#include <cmath>

#include "damp/math/math.hpp"
#include "doctest.h"
#include "ulps.hpp"

namespace damp::test {

/**
 * @brief Track @p u_tracked at a fixed (r, y) on both laws, then check that @p faded's first step is
 *        @p u_first, its mismatch with @p plain decays by exp(−Ts/fade_time) a tick, and after 20
 *        fade times it is @p plain's own command
 */
template<typename T, typename Faded, typename Plain>
void check_fade(Faded& faded, Plain& plain, T u_tracked, T u_first, double Ts, double fade_time) {
    const T r = static_cast<T>(1.0);
    const T y = static_cast<T>(0.25);
    for (int k = 0; k < 5; ++k) {
        faded.track(u_tracked, r, y);
        plain.track(u_tracked, r, y);
    }
    const T own = plain.step(r, y);
    const T first = faded.step(r, y);
    CHECK(within_ulps(first, u_first, T{16}, damp::abs(own)));
    const T   decay = static_cast<T>(std::exp(-Ts / fade_time));
    T         e = u_first - own;
    const int ticks = static_cast<int>(std::ceil(20.0 * fade_time / Ts)); // 20 fade times
    for (int k = 1; k < ticks; ++k) {
        e = e * decay;
        const T law = plain.step(r, y);
        const T u = faded.step(r, y);
        CHECK(within_ulps(u, law + e, T{64}, damp::abs(law) + damp::abs(u_first)));
    }
    CHECK(damp::abs(faded.step(r, y) - plain.step(r, y)) < static_cast<T>(1e-6) * (T{1} + damp::abs(u_first))); // 20 fade times: its own
}

} // namespace damp::test
