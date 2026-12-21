// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The example on the site's page of the topic "Biquads and cascades": tools/gen_site.py shows the lines between
// the markers, and the checks after them hold what its comments say.

#include <algorithm>
#include <cmath>

#include "damp/control.hpp"
#include "doctest.h"

using namespace damp;

namespace {

// [example]
// A drive's speed loop runs at 16 kHz. The machine's frame rocks at 14 Hz and its coupling twists at 320 Hz:
// a notch on each mode, in series on the torque command, keeps the loop from exciting them
constexpr double kTs = 1.0 / 16000.0;                                         // [s]
constexpr auto   kFrame = design::notch({.center = 14.0, .Q = 1.5}, kTs);     // 14 Hz, 9.3 Hz wide
constexpr auto   kCoupling = design::notch({.center = 320.0, .Q = 4.0}, kTs); // 320 Hz, 80 Hz wide

// Check a design before it runs: its section as a model in z, H(e^{jω}), is 0 at the frame's mode
constexpr double kAtFrame = 2.0 * damp::numbers::pi_v<double> * 14.0 * kTs; // ω [rad/sample]

constexpr auto kFrameGain = eval_frf(
    kFrame.to_state_space(), damp::complex<double>{damp::cos(kAtFrame), damp::sin(kAtFrame)}
);

// The two notches as one cascade, in float. Each passes DC with a gain of 1, so the loop's gain at DC stays
// as it was, though the frame's notch sits a thousandth of the sample rate above DC
constinit BiquadCascade<2, float> notches{damp::array{kFrame.as<float>(), kCoupling.as<float>()}};

float filtered(float torque_command) {
    return notches.step(torque_command); // once per tick: the frame's notch, then the coupling's
}

// The frame's mode moves with the load: retune its section alone, which keeps its delay line
bool follow_frame(float mode_hz) {
    // false, nothing changed, if refused
    return notches.set_section(0, design::notch({.center = mode_hz, .Q = 1.5f}, static_cast<float>(kTs)));
}
// [end]

/** @brief The largest |output| over the last @p tail samples of a sine at @p f [Hz] through a fresh cascade. */
float residual_amplitude(double f, int samples, int tail) {
    notches.reset();
    float peak = 0.0f;
    for (int n = 0; n < samples; ++n) {
        const float out = filtered(static_cast<float>(std::sin(2.0 * damp::numbers::pi_v<double> * f * n * kTs)));
        if (n >= samples - tail) {
            peak = std::max(peak, std::abs(out));
        }
    }
    return peak;
}

} // namespace

TEST_CASE("Topic example: biquads and cascades") {
    static_assert(kFrame.success && kCoupling.success);
    static_assert(kFrameGain.has_value());
    CHECK(damp::abs((*kFrameGain)(0, 0)) < 1e-9);
    CHECK(notches.valid());

    // A step of the command: the cascade settles on it, its gain at DC 1 to a few ulps in float
    notches.reset();
    float y = 0.0f;
    for (int n = 0; n < 32000; ++n) { // 2 s, about 60 time constants of the frame's notch
        y = filtered(1.0f);
    }
    CHECK(std::abs(y - 1.0f) <= 4.0f * damp::numeric_limits<float>::epsilon());

    // Each mode is notched out of a sine at its frequency; a sine between them passes
    CHECK(residual_amplitude(14.0, 32000, 1200) < 0.01f);
    CHECK(residual_amplitude(320.0, 16000, 100) < 0.01f);
    CHECK(residual_amplitude(80.0, 16000, 400) > 0.9f);

    // The mode moved to 12 Hz: the frame's section follows it, and a center past Nyquist is refused
    CHECK(follow_frame(12.0f));
    CHECK(residual_amplitude(12.0, 32000, 1400) < 0.01f);
    CHECK_FALSE(follow_frame(9000.0f));
    CHECK(residual_amplitude(12.0, 32000, 1400) < 0.01f);
}
