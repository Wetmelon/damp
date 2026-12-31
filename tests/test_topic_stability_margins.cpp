// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The example on the site's page of the topic "Stability margins": tools/gen_site.py shows the lines between
// the markers, and the checks after them hold what its comments say.

#include <cstdint>
#include <sstream>
#include <string>

#include "damp/workbench.hpp"
#include "doctest.h"

using namespace damp;

namespace {

// [example]
// A motor's position by its current, x = [angle rad, speed rad/s], with one period of delay from the reading to
// the current: a 1 kHz loop that writes its PWM a tick late.
constexpr double     kTs = 1e-3; // [s]
constexpr StateSpace kAxis{
    .A = Matrix{{0.0, 1.0}, {0.0, -2.0}},
    .B = Matrix{{0.0}, {50.0}},
    .C = Matrix{{1.0, 0.0}},
};

// The design carries the margins it asks for: with less than 45° of phase or 8 dB of gain on this plant, delay
// included, it fails, and so does the build where its law is declared.
constexpr auto kHold = design::state_feedback(
    kAxis, kTs, design::BrysonWeights{.x_max = {0.01, 1.0}, .u_max = {1.0}}, design::KalmanNoise{.Q = diag(0.0, 10.0), .R = 1e-8},
    design::InputDelay{kTs}, design::Require{.phase_margin = 45.0, .gain_margin_db = 8.0}
);
static constinit Law<kHold, float> hold;

// The same law on another plant: the next motor in the range, with twice the torque per ampere
constexpr StateSpace kStrong{.A = kAxis.A, .B = Matrix{{0.0}, {100.0}}, .C = kAxis.C};
constexpr auto       kOnStrong = design::loop_margins(kStrong, kHold, design::InputDelay{kTs}); // the delay is the plant's: give it with the plant
static_assert(kOnStrong.stable && kOnStrong.phase_margin > 30.0);

// The checksum of the gains as the target holds them, one constant in flash to log at boot
constexpr uint32_t kHoldCrc = law_crc<float>(kHold);

// On the host, the design's report for a review, which prints the same checksum
std::string report(bool& passed) {
    std::ostringstream text;
    passed = analysis::write_report<float>(text, "hold", kHold, kAxis, design::InputDelay{kTs}, design::Require{.phase_margin = 45.0, .gain_margin_db = 8.0});
    return text.str();
}
// [end]

} // namespace

TEST_CASE("Topic example: stability margins") {
    static_assert(kHold.success);
    CHECK(kHold.margins.phase_margin >= 45.0);
    CHECK(kHold.margins.gain_margin_db >= 8.0);
    // Twice the gain leaves less of both margins
    CHECK(kOnStrong.gain_margin_db < kHold.margins.gain_margin_db);

    // A design that asks for a margin it cannot have is refused, and says what it found
    constexpr auto kAsksTooMuch = design::state_feedback(
        kAxis, kTs, design::BrysonWeights{.x_max = {0.01, 1.0}, .u_max = {1.0}}, design::KalmanNoise{.Q = diag(0.0, 10.0), .R = 1e-8}, design::InputDelay{kTs}, design::Require{.phase_margin = 89.0}
    );
    CHECK(kAsksTooMuch.status == design::DesignStatus::margins_not_met);
    CHECK(kAsksTooMuch.margins.phase_margin == doctest::Approx(kHold.margins.phase_margin));

    // The report passes its checks, and prints the checksum
    bool              passed = false;
    const std::string text = report(passed);
    CHECK(passed);
    char crc[16];
    std::snprintf(crc, sizeof crc, "0x%08X", static_cast<unsigned>(kHoldCrc));
    CHECK(text.find(crc) != std::string::npos);
    CHECK(text.find("FAIL") == std::string::npos);

    // The law holds the axis at rest
    CHECK(hold.valid());
    CHECK(hold.step(ColVec{0.0F}) == 0.0F);
}
