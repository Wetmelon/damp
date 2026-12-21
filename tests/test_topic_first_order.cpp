// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The example on the site's page of the topic "First order": tools/gen_site.py shows the lines between the
// markers, and the checks after them hold what its comments say.

#include <algorithm>
#include <cmath>

#include "damp/control.hpp"
#include "doctest.h"

using namespace damp;

namespace {

// [example]
// A 2 kHz loop reads a phase current through a shunt amplifier, which adds noise and an offset of its own
constexpr double kTs = 1.0 / 2000.0; // [s]

// Smoothing: a one-pole low-pass (an RC filter, an exponential moving average) with a time constant τ
constexpr double kTau = 5e-3;                                                // [s]
constexpr double kCutoff = 1.0 / (2.0 * damp::numbers::pi_v<double> * kTau); // [Hz] fc = 1/(2πτ), about 32 Hz
constexpr auto   kSmooth = design::lowpass_1st({.cutoff = kCutoff}, kTs);

// The same filter without Ts is 1/(τs + 1) in s, to analyze a loop with
constexpr auto kSmoothS = design::lowpass_1st({.cutoff = kCutoff});

// A DC blocker: a first-order high-pass (a washout) at 0.5 Hz removes the offset and passes the 50 Hz current
constexpr auto kDcBlock = design::highpass_1st({.cutoff = 0.5}, kTs);

// On the target, in float: the coefficients are constants of the type, and each tick is one step
constinit Law<kSmooth, float>  smooth;
constinit Law<kDcBlock, float> dc_block;

float smoothed(float raw) {
    return smooth.step(raw);
}
float ac_part(float raw) {
    return dc_block.step(raw);
}

// A cutoff chosen at run time: a design in float, whose coefficients set_gains installs in place
constinit FirstOrderSection<float> adjustable{design::lowpass_1st({.cutoff = 50.0f}, static_cast<float>(kTs))};

bool set_cutoff(float fc) {
    // false, nothing changed, at or past Nyquist
    return adjustable.set_gains(design::lowpass_1st({.cutoff = fc}, static_cast<float>(kTs)));
}
// [end]

} // namespace

TEST_CASE("Topic example: first order") {
    static_assert(kSmooth.success && kDcBlock.success && kSmoothS.success);

    // 1/(τs + 1): the denominator is τs + 1
    CHECK(kSmoothS.tf.den[0] == doctest::Approx(kTau));
    CHECK(kSmoothS.tf.den[1] == doctest::Approx(1.0));

    // A step of 1 A: 1 − 1/e of it after τ (10 samples), and all of it, to a few ulps, after 20τ
    float y = 0.0f;
    for (int n = 0; n < 10; ++n) {
        y = smoothed(1.0f);
    }
    CHECK(y == doctest::Approx(1.0 - std::exp(-1.0)).epsilon(0.02));
    for (int n = 10; n < 200; ++n) {
        y = smoothed(1.0f);
    }
    CHECK(std::abs(y - 1.0f) <= 4.0f * damp::numeric_limits<float>::epsilon());

    // An offset of 0.3 A under a 50 Hz current of 1 A: after 10 s the offset is gone and the current passes
    float peak = 0.0f;
    float lowest = 0.0f;
    for (int n = 0; n < 20000; ++n) {
        const double t = n * kTs;
        const float  out = ac_part(static_cast<float>(0.3 + std::sin(2.0 * damp::numbers::pi_v<double> * 50.0 * t)));
        if (n >= 20000 - 40) { // the last two periods
            peak = std::max(peak, out);
            lowest = std::min(lowest, out);
        }
    }
    CHECK(peak == doctest::Approx(1.0).epsilon(2e-3));
    CHECK(lowest == doctest::Approx(-1.0).epsilon(2e-3));

    // A cutoff set at run time: one inside (0, Nyquist) is installed, and one at Nyquist is refused
    CHECK(adjustable.valid());
    CHECK(set_cutoff(20.0f));
    CHECK(adjustable.gains().a1 == doctest::Approx(design::lowpass_1st({.cutoff = 20.0}, kTs).a1).epsilon(1e-5));
    CHECK_FALSE(set_cutoff(1000.0f));
    CHECK(adjustable.gains().a1 == doctest::Approx(design::lowpass_1st({.cutoff = 20.0}, kTs).a1).epsilon(1e-5));
}
