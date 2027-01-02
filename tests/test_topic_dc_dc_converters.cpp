// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The example on the site's page of the topic "DC-DC converters": tools/gen_site.py shows the lines
// between the markers, and the checks after them hold what its comments say, on a switched simulation.

#include "damp/control.hpp"
#include "damp/power/boost.hpp"
#include "doctest.h"
#include "switched_converter.hpp"

using namespace damp;

namespace {

// [example]
// A boost converter from 24 V to 48 V, 100 W at full load, switched and sampled at 200 kHz
constexpr double            kTs = 5e-6;
constexpr power::BoostModel kBoost{.L = 47e-6, .C = 220e-6, .R = 23.0, .v_in = 24.0};

// The plant about the point where the model rests at 48 V, and the output voltage as its output
constexpr auto kVoltage = [](const ColVec<2>& x, const ColVec<1>& /*u*/) { return ColVec{x[1]}; };
constexpr auto kPlant = design::linearize(kBoost, kVoltage, kBoost.rest_point(48.0));

// State feedback with integral action: the tick reads the inductor current and the output voltage, and returns the duty
static constexpr auto kLqi = design::state_feedback(
    kPlant, kTs,
    design::BrysonWeights{.x_max = {5.0, 1.0}, .u_max = {0.1}},
    design::IntegralAction{.integral_max = 1e-3},
    design::ActuatorLimits{.lower = 0.0, .upper = 0.9}
);
static_assert(kLqi.success);
static constinit Law<kLqi, float> voltage_law;

float voltage_tick(float v_ref, float i_l, float v_out) {
    return voltage_law.step(v_ref, ColVec{i_l, v_out});
}

// Or a current loop alone, for a battery charger or a power-factor corrector. Behind the map its plant is the inductor,
// di/dt = v/L, at every input and output voltage
static constexpr auto kCurrent = design::pid(TransferFunction{.num = {1.0}, .den = {47e-6, 0.0}}, kTs, design::PolePlacement{.omega_n = 2e4});
static_assert(kCurrent.success);
static constinit Law<kCurrent, float> current_law;
constexpr power::BoostMap<float>      kMap{.duty_limits = {.lower = 0.0f, .upper = 0.9f}};
static_assert(kMap.valid());

float current_tick(float i_ref, const power::DCDCFeedback<float>& y) {
    const auto pwm = kMap.modulate({.v = current_law.step(i_ref, y.i)}, y);
    current_law.back_calculate(pwm.v_sat); // the voltage that the duty's limit left
    return pwm.duties[0];
}
// [end]

} // namespace

TEST_CASE("Topic example: DC-DC converters") {
    // The voltage loop on the switched circuit: from no load to full load and back
    auto   plant = kBoost;
    auto   x = ColVec{0.5, 48.0};
    double low = 48.0;
    double high = 48.0;
    for (int k = 0; k < 12000; ++k) { // 60 ms
        plant.R = (k < 4000 || k >= 8000) ? 230.0 : 23.0;
        const auto d = static_cast<double>(voltage_tick(48.0f, static_cast<float>(x[0]), static_cast<float>(x[1])));
        x = test::switched_period<1>(test::boost_circuit(plant), x, ColVec{d}, kTs).x;
        if (k == 3999 || k == 7999 || k == 11999) {
            CHECK(x[1] == doctest::Approx(48.0).epsilon(1e-3));
        }
        low = min(low, x[1]);
        high = max(high, x[1]);
    }
    CHECK(low > 46.0);
    CHECK(high < 50.0);

    // The current loop: the same answer at 12 V in and at 36 V in, with the output held at 48 V
    plant.C = 10.0;
    for (const double v_in : {12.0, 36.0}) {
        plant.v_in = v_in;
        current_law.reset();
        x = ColVec{2.0, 48.0};
        for (int k = 0; k < 80; ++k) { // 400 µs
            const auto d = static_cast<double>(current_tick(4.0f, {.i = static_cast<float>(x[0]), .v_in = static_cast<float>(v_in), .v_out = static_cast<float>(x[1])}));
            x = test::switched_period<1>(test::boost_circuit(plant), x, ColVec{d}, kTs).x;
            if (k == 9) {
                CHECK(x[0] == doctest::Approx(4.0).epsilon(0.1)); // there in 50 µs
            }
        }
        CHECK(x[0] == doctest::Approx(4.0).epsilon(0.02));
    }
}
