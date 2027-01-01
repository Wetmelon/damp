// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The example on the site's page of the topic "Model predictive control": tools/gen_site.py shows the lines between the
// markers, and the checks after them hold what its comments say.

#include "damp/control.hpp"
#include "doctest.h"

using namespace damp;

namespace {

// [example]
// A DC motor turning a load: x = [angle θ, speed ω], u = voltage, y = [θ, ω]
constexpr double     kTs = 0.02; // [s]
constexpr StateSpace kMotor{
    .A = Matrix{{0.0, 1.0}, {0.0, -10.0}},
    .B = Matrix{{0.0}, {20.0}},
    .C = Matrix{{1.0, 0.0}, {0.0, 1.0}},
};

// Step one: the horizons, from the settling time wanted, 0.6 s: NP = 30 steps, NC = 6 moves
constexpr auto kH = design::suggest_mpc_horizon(0.6, kTs);

// The design, on the continuous plant: weights per second, the QP on its ZOH model at kTs.
// It holds θ at y_ref, weights θ alone, keeps |u| ≤ 6 V (hard), and keeps |ω| ≤ 4 rad/s (soft).
constexpr auto kRes = design::mpc<kH.prediction_horizon, kH.control_horizon>(
    kMotor, kTs, design::MPCCost{.Qy = diag(100.0, 0.0), .Rdu = 1e-4},
    design::ActuatorLimits{.lower = {-6.0}, .upper = {6.0}},
    design::OutputLimits{.outputs = {1}, .lower = {-4.0}, .upper = {4.0}},
    design::TrackedOutputs{{0}}
);

// On the target, in float: a QP each tick, the command inside its limits.
// On a 2 rad step, u sits at 6 V for two ticks, then ω rides its 4 rad/s limit at 2 V, and θ
// settles at 2 rad once the limit lets go.
Law<kRes, float> law;

float tick(float theta_ref, float theta, float omega) {
    return law.step(theta_ref, ColVec{theta, omega}); // the state is measured: no filter
}
// [end]

} // namespace

TEST_CASE("Topic example: model predictive control") {
    static_assert(kH.success && kH.prediction_horizon == 30 && kH.control_horizon == 6);
    static_assert(kRes.success);

    // The plant, sampled at kTs, ticked against the law: a 2 rad step in θ.
    const auto plant = discretize(kMotor, kTs).value();
    double     theta = 0.0;
    double     omega = 0.0;
    int        at_u_limit = 0;
    int        at_speed_limit = 0;
    double     top_speed = 0.0;
    for (int k = 0; k < 150; ++k) { // 3 s
        const float u = tick(2.0f, static_cast<float>(theta), static_cast<float>(omega));
        CHECK(u <= 6.0f);
        CHECK(u >= -6.0f);
        at_u_limit += (u > 5.999f) ? 1 : 0;
        const double th = theta;
        theta = (plant.A(0, 0) * th) + (plant.A(0, 1) * omega) + (plant.B(0, 0) * static_cast<double>(u));
        omega = (plant.A(1, 0) * th) + (plant.A(1, 1) * omega) + (plant.B(1, 0) * static_cast<double>(u));
        top_speed = (omega > top_speed) ? omega : top_speed;
        at_speed_limit += (omega > 3.99) ? 1 : 0;
    }
    CHECK(at_u_limit == 2);      // the voltage limit is active on the first two ticks
    CHECK(at_speed_limit >= 15); // then the speed limit, for about a third of a second
    CHECK(top_speed < 4.01);     // soft, but its slack weight leaves it all but hard
    CHECK(theta == doctest::Approx(2.0).epsilon(1e-3));
    CHECK(omega == doctest::Approx(0.0).epsilon(1e-3));
}
