// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The example on the site's page of the topic "Nonlinear control": tools/gen_site.py shows the lines between
// the markers, and the checks after them hold what its comments say.

#include "damp/control.hpp"
#include "doctest.h"

using namespace damp;

namespace {

// [example]
// A cart on a rail: ÿ = −c·v + b₀·u + d, y the position [m], v = ẏ, u the motor's command, d a load
constexpr double kTs = 1e-3; // [s]
constexpr float  kB0 = 2.0f; // input gain b₀ [m/s² per unit of u]
constexpr float  kC = 0.5f;  // viscous friction c [1/s]

// Sliding mode on the position: the error decays at λ = 10 /s once on its surface, and k = 8 m/s²
// is above any |−c·v + d| the cart meets. The boundary layer φ keeps the command continuous.
constexpr design::ActuatorLimits kLimits{.lower = {-5.0}, .upper = {5.0}};

constexpr auto   kSmc = design::smc({.lambda = 10.0, .k = 8.0, .b0 = 2.0, .phi = 0.05}, kTs, kLimits);
Law<kSmc, float> smc;

// A safety filter after it keeps the speed under v_max, by the control barrier function
// h = v_max − v ≥ 0. On the model ḣ = c·v − b₀·u, so L_f h = c·v and L_g h = −b₀, and each tick's
// row is b₀·u ≤ c·v + α·h: far below v_max the command passes, near it the row cuts it.
constexpr float      kVmax = 0.5f;   // [m/s]
constexpr float      kAlpha = 50.0f; // how fast h may fall toward 0 [1/s]
ActionGovernor<1, 1> governor;       // one input, one row: the barrier's, formed each tick

float tick(float r, float y, float v) {
    const float u_des = smc.step(r, y);
    const auto  row = cbf_relative_degree_1(ColVec{-kB0}, kC * v, kVmax - v, kAlpha);
    const float u = governor.filter(ColVec{u_des}, row.A, row.b).u(0); // the last safe one if it fails

    // The law's next move starts from the command sent
    smc.back_calculate(u);
    return u;
}
// [end]

} // namespace

TEST_CASE("Topic example: nonlinear control") {
    static_assert(kSmc.success);

    // The cart, by Euler at kTs, under a load d = −1 m/s² against the motion: a 1 m move.
    double y = 0.0;
    double v = 0.0;
    double top_speed = 0.0;
    int    near_v_max = 0;
    for (int k = 0; k < 4000; ++k) { // 4 s
        const float u = tick(1.0f, static_cast<float>(y), static_cast<float>(v));
        CHECK(u <= 5.0f);
        const double a = (-static_cast<double>(kC) * v) + (static_cast<double>(kB0) * static_cast<double>(u)) - 1.0;
        y += v * kTs;
        v += a * kTs;
        top_speed = (v > top_speed) ? v : top_speed;
        near_v_max += (v > 0.45) ? 1 : 0;
    }
    // The barrier holds v ≤ v_max on its model; the load against the motion keeps it a little lower,
    // at v_max + d/α = 0.48 m/s.
    CHECK(top_speed <= 0.5);
    CHECK(top_speed > 0.47);
    CHECK(near_v_max > 1500); // most of the move at the barrier
    CHECK(y == doctest::Approx(1.0).epsilon(1e-3));
    CHECK(v == doctest::Approx(0.0).epsilon(1e-3));

    // The sliding mode alone, without the filter, makes the same move at about 3 m/s.
    Law<kSmc, float> alone;
    y = 0.0;
    v = 0.0;
    top_speed = 0.0;
    for (int k = 0; k < 4000; ++k) {
        const float  u = alone.step(1.0f, static_cast<float>(y));
        const double a = (-static_cast<double>(kC) * v) + (static_cast<double>(kB0) * static_cast<double>(u)) - 1.0;
        y += v * kTs;
        v += a * kTs;
        top_speed = (v > top_speed) ? v : top_speed;
    }
    CHECK(top_speed > 2.5);
    CHECK(y == doctest::Approx(1.0).epsilon(1e-3));
}
