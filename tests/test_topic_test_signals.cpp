// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The example on the site's page of the topic "Test signals": tools/gen_site.py shows the lines between
// the markers, and the checks after them hold what its comments say.

#include <cmath>
#include <complex>
#include <cstddef>

#include "damp/control.hpp"
#include "doctest.h"

using namespace damp;

namespace {

// [example]
// A motor's speed: τ ω̇ + ω = K u, with u in V and ω in rad/s, at rest on 0 V. Its response is to be
// measured at 6 V, where it runs, so two test signals run one after the other.
constexpr double kTs = 1e-3; // [s]

// A ramp takes the motor to its test level without a jolt: 0 to 6 V in 2 s, then held 0.5 s to settle
constexpr auto kRamp = design::ramp({.target = 6.0, .rate = 3.0, .hold_at_end = 0.5}, kTs);

// A stepped sine about that level: ±1 V at 2, 5, and 10 Hz, each 4 periods to settle, then 8 measured
// in 2 blocks, which gives each point its coherence
constexpr design::SteppedSineSpec kTable{
    .frequencies = {2.0, 5.0, 10.0},
    .amplitude = 1.0,
    .cycles_per_freq = 8,
    .settle_cycles = 4,
    .blocks = 2
};

// On the target, in float: the two generators, and the estimator that moves through the table with the sine
static constinit Ramp                       ramp{kRamp.as<float>()};
static constinit SteppedSine                sweep{design::stepped_sine(kTable, kTs).as<float>()};
static constinit FrequencyResponseEstimator frf{design::frequency_response_estimator(kTable, kTs).as<float>()};

// Each tick: the voltage to apply over the coming period, from the speed read now
float excite(float speed) {
    if (!ramp.done()) {
        return ramp.step(); // to the test level
    }
    const float u = ramp.step() + sweep.step(); // the sine on top of the level the ramp holds
    (void)frf.push(u, speed);                   // the level drops out: only the sine's frequency is read
    return u;
}
// Once frf.done(): each frf.table()[i] holds the speed's response to the voltage at the table's
// frequency, .magnitude in (rad/s)/V and .phase in degrees, and .coherence, near 1, says the reading is clean.
// [end]

} // namespace

TEST_CASE("Topic example: test signals") {
    // The motor, K = 2 (rad/s)/V and τ = 50 ms, sampled exactly: ω[k+1] = a·ω[k] + b·u[k]
    constexpr double K = 2.0, tau = 0.05;
    const double     a = std::exp(-kTs / tau);
    const double     b = K * (1.0 - a);
    double           w = 0.0;
    double           u = 0.0;
    int              ticks = 0;
    while (!frf.done() && ticks < 20000) {
        u = static_cast<double>(excite(static_cast<float>(w)));
        w = a * w + b * u;
        ++ticks;
    }
    REQUIRE(frf.done());
    // The ramp's 2.5 s, then (4 + 8) periods at each frequency: 6 s, 2.4 s, and 1.2 s
    CHECK(ticks == doctest::Approx(2500 + 6000 + 2400 + 1200).epsilon(1e-3));

    // Each point is the sampled motor's response, b/(e^{jωTs} − a), the speed read a tick after the
    // voltage it follows, though the voltage sat at 6 V and the speed at 12 rad/s
    for (size_t i = 0; i < frf.size(); ++i) {
        const FrfPoint<float>&     p = frf.table()[i];
        const double               omega = 2.0 * numbers::pi_v<double> * kTable.frequencies[i];
        const std::complex<double> G = b / (std::polar(1.0, omega * kTs) - a);
        REQUIRE(p.valid);
        CHECK(static_cast<double>(p.frequency) == doctest::Approx(kTable.frequencies[i]));
        CHECK(static_cast<double>(p.magnitude) == doctest::Approx(std::abs(G)).epsilon(1e-3));
        CHECK(static_cast<double>(p.phase) == doctest::Approx(rad2deg(std::arg(G))).epsilon(1e-3));
        CHECK(static_cast<double>(p.coherence) > 0.999);
    }
    CHECK(std::abs(u - 6.0) < 0.1); // the sine ends near 0, on the level the ramp still holds
}
