// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The example on the site's page of the topic "Kalman filters and observers": tools/gen_site.py shows
// the lines between the markers, and the checks after them hold what its comments say.

#include <algorithm>
#include <cmath>

#include "damp/control.hpp"
#include "doctest.h"

using namespace damp;

namespace {

// [example]
// A motor's shaft read by an encoder: x = [angle, speed], u = current, y = angle
// J ω̇ = Kt i − b ω, with Kt/J = 250 rad/s² per A and b/J = 0.5 /s
constexpr double     kTs = 1e-3; // [s]: the tick, with a reading on each
constexpr StateSpace kMotor{.A = Matrix{{0.0, 1.0}, {0.0, -0.5}}, .B = Matrix{{0.0}, {250.0}}, .C = Matrix{{1.0, 0.0}}};

// The noise, from what you know of the hardware:
// Q, a density in continuous time: the load's jitter on ω̇, 50 (rad/s²)²·s, none on the angle.
//   The design integrates it over the period: never multiply it by kTs.
// R, each reading's variance: a 4096-count encoder's quantization, q²/12 with q one count in rad.
constexpr double              kCount = 2.0 * numbers::pi_v<double> / 4096.0;
constexpr design::KalmanNoise kNoise{.Q = diag(0.0, 50.0), .R = kCount * kCount / 12.0};

// The design: the plant sampled at kTs, its noise per step, and the gain of the filter's Riccati equation
constexpr auto kRes = design::kalman(kMotor, kTs, kNoise);

// On the target, in float: the observer with its model and gain constants of the type
constinit Law<kRes, float> observer;

// Each tick: correct with the reading taken now, use the estimate, then predict with the command
float speed_loop(float angle_read, float speed_ref) {
    observer.update(ColVec{angle_read});
    const float speed = observer.state()[1];          // [rad/s], with no derivative of the counts
    const float current = 0.2F * (speed_ref - speed); // [A], a proportional speed loop
    observer.predict(ColVec{current});                // the current held over the coming period
    return current;
}
// [end]

} // namespace

TEST_CASE("Topic example: Kalman filters and observers") {
    static_assert(kRes.success);
    // The design ran on the sampled model, with the density integrated over the period: the angle takes
    // noise through the speed, about 50·Ts³/3 per step, though Q gave it none
    CHECK(kRes.Q(0, 0) == doctest::Approx(50.0 * kTs * kTs * kTs / 3.0).epsilon(1e-2));
    CHECK(kRes.Q(1, 1) == doctest::Approx(50.0 * kTs).epsilon(1e-2));
    for (const auto& p : kRes.e) {
        CHECK(abs(p) < 1.0); // the error poles, inside the unit circle
    }

    // The plant, sampled exactly in double, its angle read to the count
    const auto plant = discretize(kMotor, kTs);
    REQUIRE(plant);
    ColVec x{0.0, 0.0};
    double last_read = 0.0;
    double worst = 0.0;      // the estimate's error, once the speed has settled
    double worst_diff = 0.0; // that of the counts differentiated, one count a tick being 1.5 rad/s
    for (int k = 0; k < 1000; ++k) {
        const double angle_read = std::round(x[0] / kCount) * kCount;
        const float  current = speed_loop(static_cast<float>(angle_read), 50.0F);
        const double speed_now = x[1];
        x = plant->A * x + plant->B * ColVec{static_cast<double>(current)};
        if (k >= 500) {
            worst = std::max(worst, std::abs(static_cast<double>(observer.state()[1]) - x[1]));
            worst_diff = std::max(worst_diff, std::abs((angle_read - last_read) / kTs - speed_now));
        }
        last_read = angle_read;
    }
    // The loop holds 50·50/50.5 rad/s against the friction, and the estimate follows the shaft's speed to
    // within 1 %, several times closer than the counts' difference
    CHECK(x[1] == doctest::Approx(50.0 * 50.0 / 50.5).epsilon(1e-3));
    CHECK(worst < 0.01 * x[1]);
    CHECK(worst_diff > 3.0 * worst);
}
