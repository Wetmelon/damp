// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The example on the site's page of the topic "State feedback (MIMO)": tools/gen_site.py shows the
// lines between the markers, and the checks after them hold what its comments say.

#include "damp/control.hpp"
#include "doctest.h"

using namespace damp;

namespace {

// [example]
// Two heated zones of one block, coupled through the wall between them:
// x = y = [T1, T2], each zone's temperature above ambient [K], u = [P1, P2], each heater's power [W]
constexpr double     kTs = 0.1;    // [s]
constexpr double     kC = 50.0;    // [J/K] heat capacity of each zone
constexpr double     kOut = 0.005; // [1/s] loss to ambient, 1/(C·R) with R = 4 K/W
constexpr double     kWall = 0.02; // [1/s] flow through the wall, 1/(C·R12) with R12 = 1 K/W
constexpr StateSpace plant{
    .A = Matrix{{-kOut - kWall, kWall}, {kWall, -kOut - kWall}},
    .B = Matrix{{1.0 / kC, 0.0}, {0.0, 1.0 / kC}},
    .C = Matrix{{1.0, 0.0}, {0.0, 1.0}},
};

// The cost by tolerances (Bryson's rule): 0.5 K on each zone, a heater's full 40 W
constexpr auto cost = design::BrysonWeights{.x_max = {0.5, 0.5}, .u_max = {40.0, 40.0}};

// An LQI on both zones from the continuous plant, sampled at kTs. An integrator on each temperature
// takes out what the model misses (a draft, a heater weaker than rated). The heaters only heat, 0 to
// 40 W, and the integrators hold while a heater is at a limit.
static constexpr auto kRes = design::state_feedback(
    plant,
    kTs,
    cost,
    design::IntegralAction{.integral_max = ColVec{20.0, 20.0}},
    design::ActuatorLimits{.lower = {0.0, 0.0}, .upper = {40.0, 40.0}}
);

// The law in float, its gains and limits constants of the type. A failed design does not compile.
static constinit Law<kRes, float> law;

// Each 100 ms: both temperatures in, both powers out, each inside 0 to 40 W
ColVec<2, float> heater_tick(const ColVec<2, float>& y_ref, const ColVec<2, float>& temperatures) {
    return law.step(y_ref, temperatures);
}
// [end]

} // namespace

TEST_CASE("Topic example: state feedback (MIMO)") {
    static_assert(kRes.success);
    static_assert(kRes.is_stable());

    // The block as the law meets it: the plant sampled at kTs, with a draft that takes 3 W from zone 2
    const auto   zones = discretize(plant, kTs).value();
    const ColVec y_ref{50.0f, 45.0f};
    const ColVec draft{0.0, -3.0}; // [W]
    ColVec       x{0.0, 0.0};
    bool         inside = true;
    for (int k = 0; k < 30000; ++k) { // 3000 s, about 15 of the slowest time constants
        const auto u = heater_tick(y_ref, x.as<float>());
        inside = inside && u[0] >= 0.0f && u[0] <= 40.0f && u[1] >= 0.0f && u[1] <= 40.0f;
        x = zones.A * x + zones.B * (u.as<double>() + draft);
    }
    CHECK(inside); // each power inside 0 to 40 W on every tick
    // Both zones at y_ref with the draft on: the integrators carry the 3 W the model does not have
    CHECK(x[0] == doctest::Approx(50.0).epsilon(1e-3));
    CHECK(x[1] == doctest::Approx(45.0).epsilon(1e-3));
}
