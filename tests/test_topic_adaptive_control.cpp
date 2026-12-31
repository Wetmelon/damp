// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The example on the site's page of the topic "Adaptive control": tools/gen_site.py shows the lines between
// the markers, and the checks after them hold what its comments say.

#include <cmath>
#include <numbers>

#include "damp/control.hpp"
#include "doctest.h"

using namespace damp;

namespace {

// [example]
// A motor's speed loop on a load whose inertia J [kg·m²] changes: u = the torque [N·m], y = the speed [rad/s],
// J·dω/dt = u − b·ω. One function gives the model of its parameters p = [J, b], in the scalar of p.
constexpr double kTs = 1e-3; // [s]
constexpr auto   kLoad = [](const auto& p) {
    using T = damp::remove_cvref_t<decltype(p)>::value_type;
    return StateSpace<1, 1, 1, T>{.A = {{-p[1] / p[0]}}, .B = {{T{1} / p[0]}}, .C = {{T{1}}}};
};

// And one gives the design: a PI that crosses at 50 rad/s whatever the load
constexpr design::ActuatorLimits kTorque{.lower = -2.0, .upper = 2.0};
constexpr auto                   kDesign = [](const auto& p) {
    using T = damp::remove_cvref_t<decltype(p)>::value_type;
    return design::pid(kLoad(p), static_cast<T>(kTs), design::LoopShape{.crossover = 50.0, .mode = PIDMode::PI}, kTorque);
};

// Where the change is measured, a table of designs. A reel's inertia follows from its radius, here from 0.1 to 0.3 m.
constexpr auto                     kReel = design::schedule({0.1, 0.2, 0.3}, [](double r) { return kDesign(ColVec{0.002 + 2.0 * r * r * r * r, 0.01}); });
static constinit Law<kReel, float> reel; // the table in flash

float reel_tick(float radius, float speed_ref, float speed) {
    return reel.set_schedule(radius) ? reel.step(speed_ref, speed) : 0.0F; // refused: a radius that is not finite
}

// Where it is not, the design again on an estimate. The estimator runs on the same model. Its walk lets J drift by
// 3e-4 kg·m² in 1 s, and b by 1e-3. The gate says when an estimate is worth a new design.
constexpr ColVec kEmpty{0.002, 0.01};
constexpr auto   kLoop = design::adaptive(kEmpty, kDesign);
constexpr auto   kFit = design::parameter_estimator(
    kLoad, kEmpty, kTs, design::KalmanNoise{.Q = 1e-2, .R = 1e-4}, design::ParameterWalk{.walk = {1e-7, 1e-6}}, design::ParameterLimits{.lower = {1e-3, 0.0}, .upper = {5e-2, 0.1}}
);
static constinit Law<kLoop, float>        axis;
static constinit Law<kFit, float>         fit;
static constinit AdaptationGate<2, float> gate{AdaptationGateSpec{.max_step = {0.05, 0.1}, .size = {0.002, 0.05}, .min_confidence = 0.5, .settled_count = 100, .worthwhile_share = 0.1}, kEmpty};

float axis_tick(float speed_ref, float speed) {
    fit.update(speed);
    const float u = axis.step(speed_ref, speed);
    fit.predict(u); // the torque held to the next reading
    if (gate.evaluate(fit.valid(), fit.confidence(), fit.parameters()).allow_update) {
        static_cast<void>(axis.set_plant(fit.parameters())); // refused: the last design runs on
    }
    return u;
}
// [end]

/** @brief The load's speed one period on, under the torque @p u held. */
double advance(double w, double u, double J, double b) {
    const double a = std::exp(-b / J * kTs);
    return a * w + (1.0 - a) / b * u;
}

} // namespace

TEST_CASE("Topic example: adaptive control") {
    static_assert(kReel.success && kLoop.success && kFit.success);

    // The reel at a radius between two points of the table settles on its reference
    constexpr double kRadius = 0.25;
    constexpr double kReelJ = 0.002 + 2.0 * kRadius * kRadius * kRadius * kRadius;
    double           w = 0.0;
    for (int k = 0; k < 2000; ++k) {
        w = advance(w, static_cast<double>(reel_tick(static_cast<float>(kRadius), 10.0F, static_cast<float>(w))), kReelJ, 0.01);
    }
    CHECK(w == doctest::Approx(10.0).epsilon(1e-3));

    // The axis picks up a load that makes its inertia five times as large, on a reference that steps: the estimate
    // finds it, and the law's gain follows
    constexpr double kLoaded = 0.01;
    const float      before = axis.gains().Kp;
    w = 0.0;
    for (int k = 0; k < 6000; ++k) {
        const float r = (k / 500) % 2 == 0 ? 20.0F : 10.0F;
        w = advance(w, static_cast<double>(axis_tick(r, static_cast<float>(w))), kLoaded, 0.01);
    }
    CHECK(static_cast<double>(fit.parameters()[0]) == doctest::Approx(kLoaded).epsilon(0.1));
    CHECK(static_cast<double>(axis.gains().Kp / before) == doctest::Approx(5.0).epsilon(0.15));
}
