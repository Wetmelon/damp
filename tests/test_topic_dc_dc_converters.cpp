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
// A boost converter from 24 V to 48 V, 100 W at full load, switched and sampled at 200 kHz. Its timer loads a duty
// at the start of the next period
constexpr double             kTs = 5e-6;
constexpr design::InputDelay kLoad{kTs};
constexpr power::BoostModel  kBoost{.L = 47e-6, .C = 220e-6, .R = 23.0, .v_in = 24.0};

// The plant about the point where the model rests at 48 V, and the output voltage as its output
constexpr auto kVoltage = [](const ColVec<2>& x, const ColVec<1>& /*u*/) { return ColVec{x[1]}; };
constexpr auto kPlant = design::linearize(kBoost, kVoltage, kBoost.rest_point(48.0));

// State feedback with integral action: the tick reads the inductor current and the output voltage, and returns the duty
static constexpr auto kLqi = design::state_feedback(
    kPlant, kTs,
    design::BrysonWeights{.x_max = {5.0, 1.0}, .u_max = {0.1}},
    design::IntegralAction{.integral_max = 1e-3}, kLoad,
    design::ActuatorLimits{.lower = 0.0, .upper = 0.9}
);
static_assert(kLqi.success);
static constinit Law<kLqi, float> voltage_law;

float voltage_tick(float v_ref, float i_l, float v_out) {
    return voltage_law.step(v_ref, ColVec{i_l, v_out});
}

// Or two loops, where the voltage loop commands a current and so limits it. The current loop runs behind a duty map: its
// plant is the inductor, di/dt = v/L, at every input and output voltage
constexpr power::BoostMap<float> kMap{.duty_limits = {.lower = 0.0f, .upper = 0.9f}};
constexpr auto                   kCurrent = design::pid(
    TransferFunction{.num = {1.0}, .den = {kBoost.L, 0.0}}, kTs,
    design::LoopShape{.crossover = 8e4, .phase_margin = 50.0, .mode = PIDMode::PI}, kLoad
);

// The converter with the map in front, from the voltage across the inductor to the current and the output voltage
constexpr auto kBehindMap = [](const ColVec<2>& x, const ColVec<1>& v) {
    return kBoost(x, kMap.as<double>().modulate({.v = v[0]}, {.i = x[0], .v_in = kBoost.v_in, .v_out = x[1]}).duties);
};
constexpr auto kInductor = design::linearize(kBehindMap, design::OperatingPoint{.x = kBoost.rest_point(48.0).x, .u = ColVec{0.0}});

// The voltage loop, on the closed current loop and inside 7 A, and the two as one law
constexpr auto kInner = design::close_loop(kInductor, kCurrent, design::InnerOutputs{0}, design::OuterOutputs{1}, kLoad);
constexpr auto kOuter = design::pid(
    kInner, design::LoopShape{.crossover = 6e3, .phase_margin = 60.0, .mode = PIDMode::PI},
    design::ActuatorLimits{.lower = -2.0, .upper = 7.0}
);
static constexpr auto kLoops = design::cascade(kOuter, kInner);
static_assert(kLoops.success);
static constinit Law<kLoops, float> loops;

float cascade_tick(float v_ref, const power::DCDCFeedback<float>& y) {
    const auto pwm = kMap.modulate({.v = loops.step(v_ref, y.v_out, y.i)}, y);
    loops.back_calculate(pwm.v_sat); // the voltage that the duty applies, so that neither loop winds up
    return pwm.duties[0];
}
// [end]

} // namespace

TEST_CASE("Topic example: DC-DC converters") {
    // Each on the switched circuit, a duty in the period after its sample: from no load to full load and back
    const auto runs = [](const auto& tick, double deviation) {
        auto   plant = kBoost;
        auto   x = ColVec{0.5, 48.0};
        auto   d = ColVec{0.5};
        double low = 48.0;
        double high = 48.0;
        double amps = 0.0;
        for (int k = 0; k < 12000; ++k) { // 60 ms
            plant.R = (k < 4000 || k >= 8000) ? 230.0 : 23.0;
            const auto next = static_cast<double>(tick(static_cast<float>(x[0]), static_cast<float>(x[1])));
            x = test::switched_period<1>(test::boost_circuit(plant), x, d, kTs).x;
            d[0] = next;
            if (k % 4000 == 3999) {
                CHECK(x[1] == doctest::Approx(48.0).epsilon(1e-3));
            }
            low = min(low, x[1]);
            high = max(high, x[1]);
            amps = max(amps, x[0]);
        }
        CHECK(low > 48.0 - deviation);
        CHECK(high < 48.0 + deviation);
        CHECK(amps < 7.0);
    };
    runs([](float i_l, float v_out) { return voltage_tick(48.0f, i_l, v_out); }, 2.0);
    runs([](float i_l, float v_out) { return cascade_tick(48.0f, {.i = i_l, .v_in = 24.0f, .v_out = v_out}); }, 2.0);

    // An overload of 300 W takes 7 A and no more, and the output is back after it
    auto   plant = kBoost;
    auto   x = ColVec{4.2, 48.0};
    auto   d = ColVec{0.5};
    double amps = 0.0;
    for (int k = 0; k < 4000; ++k) {
        plant.R = (k < 400) ? 7.7 : 23.0;
        const auto next = static_cast<double>(cascade_tick(48.0f, {.i = static_cast<float>(x[0]), .v_in = 24.0f, .v_out = static_cast<float>(x[1])}));
        x = test::switched_period<1>(test::boost_circuit(plant), x, d, kTs).x;
        d[0] = next;
        amps = max(amps, x[0]);
    }
    CHECK(amps > 6.9);
    CHECK(amps < 7.7);
    CHECK(x[1] == doctest::Approx(48.0).epsilon(1e-3));
}
