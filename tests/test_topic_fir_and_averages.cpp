// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The example on the site's page of the topic "FIR and averages": tools/gen_site.py shows the lines
// between the markers, and the checks after them hold what its comments say.

#include <cmath>

#include "damp/control.hpp"
#include "doctest.h"

using namespace damp;

namespace {

// [example]
// A phase current sampled at 10 kHz: 50 Hz, with switching noise at 2.5 kHz and an ADC glitch now and then
constexpr double kTs = 1e-4; // [s]

// A linear-phase low-pass at 500 Hz, 41 taps: it delays every frequency by (41 − 1)/2 = 20 samples
constexpr auto kFir = design::fir<64>({.taps = 41, .cutoff = 500.0}, kTs);

constinit MedianFilter<3>    despike;                                    // a glitch of one sample never passes; delays by 1 sample
constinit Law<kFir, float>   lowpass;                                    // the taps are constants of the type
constinit Delay<32>          align;                                      // the reference, delayed as the chain delays the current
constinit MovingAverage<128> mean_square{comb_notch_window(100.0, kTs)}; // i² ripples at 100 Hz: 100 samples null it

// At start-up: the median's delay and the FIR's, 1 + 20 samples
bool start() {
    return align.set_delay(1 + ((kFir.n_taps - 1) / 2));
}

struct Filtered {
    float current;   // [A] despiked and low-passed
    float reference; // [A] delayed by as much, to compare with it
    float rms;       // [A] over the last half cycle
};

// Once per sample: the current i and the reference r it should follow
Filtered tick(float i, float r) {
    const float clean = lowpass.step(despike.step(i));
    return {clean, align.step(r), damp::sqrt(mean_square.step(clean * clean))};
}
// [end]

} // namespace

TEST_CASE("Topic example: FIR and averages") {
    static_assert(kFir.success && kFir.n_taps == 41);
    CHECK(mean_square.window() == 100);
    REQUIRE(start());
    CHECK(align.delay_samples() == 21);

    constexpr double kPi = 3.141592653589793;
    double           worst_error = 0.0;      // [A] at every sample
    double           worst_away_error = 0.0; // [A] at the samples no glitch reaches, 42 after each
    double           worst_rms_error = 0.0;
    for (int n = 0; n < 2000; ++n) {
        const double   t = n * kTs;
        const double   reference = 10.0 * std::sin(2.0 * kPi * 50.0 * t);
        const double   noise = 1.0 * std::sin(2.0 * kPi * 2500.0 * t);
        const double   glitch = (n % 397 == 200) ? 50.0 : 0.0;
        const Filtered out = tick(static_cast<float>(reference + noise + glitch), static_cast<float>(reference));
        if (n >= 200) { // past the chain's start-up: 41 taps, then the 100 samples of the average
            const double error = std::abs(static_cast<double>(out.current - out.reference));
            worst_error = std::max(worst_error, error);
            worst_away_error = ((n - 200) % 397 > 42) ? std::max(worst_away_error, error) : worst_away_error;
            worst_rms_error = std::max(worst_rms_error, std::abs(static_cast<double>(out.rms) - (10.0 / std::sqrt(2.0))));
        }
    }
    // The current follows the delayed reference, in phase, and the noise is gone
    CHECK(worst_away_error < 0.05);
    // Of each 50 A glitch, only the median's choice of a noisy neighbor is left
    CHECK(worst_error < 0.3);
    // The RMS of a 10 A sine, 7.07 A, without a ripple at 100 Hz
    CHECK(worst_rms_error < 0.05);
}
