// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The example on the site's page of the topic "Losses and temperature": tools/gen_site.py shows the lines
// between the markers, and the checks after them hold what its comments say.

#include <cmath>

#include "damp/control.hpp"
#include "damp/power/fet_loss.hpp"
#include "damp/thermal/derating.hpp"
#include "damp/thermal/junction.hpp"
#include "damp/thermal/network.hpp"
#include "doctest.h"

using namespace damp;

namespace {

// [example]
// The junction temperature of an inverter's FETs, each millisecond, from the case's thermistor
constexpr double kTs = 1e-3; // [s]

// The datasheet's transient impedance, junction to case, as two Foster sections, R [K/W] and τ [s], sampled at kTs
constexpr auto kNetwork = thermal::foster_network(array{0.08, 0.05}, array{0.004, 0.05});
static_assert(kNetwork.has_value());
constexpr auto kSampled = *discretize(*kNetwork, kTs, DiscretizationMethod::ZOH);
static_assert(kSampled.is_discrete());

constexpr power::FETLossModel<float> kLoss{
    .rds_on = 2.4e-3f,
    .rds_on_tempco = 6e-3f, // the on-resistance at 25 °C, and its rise per °C
    .switching_energy = 180e-6f,
    .v_ref = 48.0f,
    .i_ref = 50.0f, // turn-on and turn-off together
    .pwm_frequency = 20e3f,
};

constinit thermal::JunctionEstimator junction{kLoss, kSampled.as<float>()};

// Full current up to 130 °C, none at 150 °C, and a fault above 160 °C
constexpr thermal::Derating<2, float> kDerating{thermal::derate_window(130.0f, 150.0f), 160.0f};

// Each tick: the largest phase current the drive may use, 0 on a fault or a broken thermistor
float current_limit(float i_rms, float v_dc, float t_case) {
    constexpr float kIMax = 120.0f; // [A]
    const auto      state = kDerating.evaluate(junction.step(i_rms, v_dc, t_case));
    return state.ok ? state.scale * kIMax : 0.0f;
}
// [end]

} // namespace

TEST_CASE("Topic example: Losses and temperature") {
    // At 100 A on an 80 °C case the rise settles on the loss times 0.13 K/W, the loss taken at the junction's temperature
    float limit = 0.0f;
    for (int n = 0; n < 1000; ++n) {
        limit = current_limit(100.0f, 48.0f, 80.0f);
    }
    double tj = 80.0;
    for (int n = 0; n < 100; ++n) {
        const double rds = 2.4e-3 * (1.0 + (6e-3 * (tj - 25.0)));
        tj = 80.0 + (0.13 * 3.0 * ((1e4 * rds) + (20e3 * 180e-6 * 2.0)));
    }
    CHECK(junction.junction_temperature() == doctest::Approx(tj).epsilon(1e-4));
    CHECK(limit == 120.0f); // 97 °C: no derating
    // A case at 125 °C derates, and a broken thermistor stops the drive
    for (int n = 0; n < 1000; ++n) {
        limit = current_limit(100.0f, 48.0f, 120.0f);
    }
    CHECK(limit > 0.0f);
    CHECK(limit < 120.0f);
    volatile uint32_t nan_bits = 0x7fc00000U;
    CHECK(current_limit(100.0f, 48.0f, bit_cast<float>(static_cast<uint32_t>(nan_bits))) == 0.0f);
}
