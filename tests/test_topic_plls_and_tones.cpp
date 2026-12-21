// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The example on the site's page of the topic "PLLs and tones": tools/gen_site.py shows the lines
// between the markers, and the checks after them hold what its comments say.

#include <cmath>

#include "damp/control.hpp"
#include "doctest.h"

using namespace damp;

namespace {

// [example]
// A grid-tied converter's synchronization at 10 kHz, on a 50 Hz grid
constexpr double kTs = 1e-4; // [s]

// The phase loop: ωn = 2π·10 rad/s and ζ = 0.707 settle in about 4.6/(ζ·ωn) = 0.1 s, slow enough to pass over
// the grid's harmonics. The frequency is held in 45 to 55 Hz.
constexpr double kWn = 2.0 * damp::numbers::pi_v<double> * 10.0; // [rad/s]
constexpr auto   kPll = design::pll(
    {.frequency = 50.0, .natural_frequency = kWn, .damping = 0.707}, kTs,
    design::FrequencyLimits{.lower = 45.0, .upper = 55.0}
);

constinit Law<kPll, float> pll; // a ThreePhasePLL on the design's constants

struct GridFrame {
    DirectQuadrature<float> i_dq;      // [A] this sample's current in the grid's frame: d in phase with the voltage
    TurnPhase<float>        theta;     // the grid's phase at this sample, in turns: theta.to_radians() in [−π, π]
    TurnPhase<float>        command;   // its phase 1.5 periods on, where a voltage command computed now takes effect
    float                   frequency; // [Hz] the grid's frequency f̂
};

// Each tick: the phase voltages and the phase currents, sampled together
GridFrame grid_tick(const ColVec<3, float>& v_abc, const ColVec<3, float>& i_abc) {
    const TurnPhase<float> theta = pll.step(v_abc); // θ̂ advanced to this sample, then f̂ corrected from it
    return {clarke_park_transform(i_abc, theta), theta, pll.phase_after(1.5f * pll.sample_time()), pll.frequency()};
}
// [end]

constexpr double kPi = 3.141592653589793;

ColVec<3, float> phases(double amplitude, double angle) {
    return ColVec{static_cast<float>(amplitude * std::cos(angle)), static_cast<float>(amplitude * std::cos(angle - (2.0 * kPi / 3.0))), static_cast<float>(amplitude * std::cos(angle + (2.0 * kPi / 3.0)))};
}

double wrapped(double angle) {
    return std::remainder(angle, 2.0 * kPi);
}

} // namespace

TEST_CASE("Topic example: PLLs and tones") {
    // A 325 V grid at 50.5 Hz, 30° ahead of where the PLL starts, and 10 A of current 30° behind the voltage
    constexpr double kGridHz = 50.5;
    constexpr double kLag = kPi / 6.0;
    constexpr double kStep = 2.0 * kPi * kGridHz * kTs; // [rad] a period's turn
    double           angle = kPi / 6.0;
    GridFrame        out{};
    double           settled_after = -1.0; // [s] from when the phase stays within 0.01 rad
    for (int n = 0; n < 5000; ++n) {
        out = grid_tick(phases(325.0, angle), phases(10.0, angle - kLag));
        const bool locked = std::abs(wrapped(angle - static_cast<double>(out.theta.to_radians()))) < 0.01;
        settled_after = locked ? (settled_after < 0.0 ? n * kTs : settled_after) : -1.0;
        CHECK(std::abs(out.theta.to_radians()) <= static_cast<float>(kPi));
        angle += kStep;
    }
    // Locked, the phase is this sample's to 1e-3 rad, a thirtieth of a period's turn (0.032 rad), and the
    // command's is 1.5 periods on
    CHECK(std::abs(wrapped(angle - kStep - static_cast<double>(out.theta.to_radians()))) < 1e-3);
    CHECK(std::abs(wrapped(angle + (0.5 * kStep) - static_cast<double>(out.command.to_radians()))) < 1e-3);
    // It locks in about 0.1 s, and follows the frequency
    CHECK(settled_after > 0.0);
    CHECK(settled_after < 0.12);
    CHECK(out.frequency == doctest::Approx(kGridHz).epsilon(1e-4));
    // d is the current in phase with the voltage, 10·cos 30°; a current that lags gives a negative q
    CHECK(out.i_dq.d == doctest::Approx(10.0 * std::cos(kLag)).epsilon(1e-3));
    CHECK(out.i_dq.q == doctest::Approx(-10.0 * std::sin(kLag)).epsilon(1e-3));
}
