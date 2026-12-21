// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The example on the site's page of the topic "Identification and adaptation": tools/gen_site.py shows
// the lines between the markers, and the checks after them hold what its comments say.

#include <algorithm>
#include <cmath>
#include <cstddef>

#include "damp/control.hpp"
#include "doctest.h"

using namespace damp;

namespace {

// [example]
// A heater whose model is unknown: the power u [%] holds the temperature y [°C] at rest on 20 %.
// A step test measures it, a fit gives its first-order-plus-dead-time model, and a PI is tuned on that.
constexpr double kTs = 0.2;      // [s]
constexpr size_t kRecord = 1200; // samples recorded: 4 min, well past the heater's settling
constexpr size_t kLead = 10;     // samples at rest before the step, which give the point it starts from
constexpr float  kHold = 20.0F;  // [%] the power that holds the heater at rest

// The test signal: 10 % above the hold, for the whole record
constexpr auto kStep = design::step({.amplitude = 10.0, .min_hold = 240.0, .max_hold = 240.0}, kTs);

// On the target, in float: the step, the record, and a PI with no gains until the fit gives them
static constinit Step                              excitation{kStep.as<float>()};
static constinit damp::array<float, kRecord>       t_rec{}; // [s]
static constinit damp::array<float, kRecord>       u_rec{}; // [%]
static constinit damp::array<float, kRecord>       y_rec{}; // [°C]
static constinit size_t                            k = 0;
static constinit PIController<float, Holds::point> pid{}; // about a point: its reading, setpoint, and power absolute

// Each tick of the test: record the reading, and return the power to apply over the coming period
float test_tick(float y) {
    const float u = k < kLead ? kHold : kHold + excitation.step(); // the step on top of the hold
    t_rec[k] = static_cast<float>(kTs) * static_cast<float>(k);
    u_rec[k] = u;
    y_rec[k] = y;
    ++k;
    return u;
}

// Once the record is full: K, L, and τ from the step, and SIMC's PI on them, about the point the test
// started from, within the heater's range
bool tune() {
    const auto                   fit = design::fit_fopdt(t_rec, u_rec, y_rec);
    const design::SIMC           rule{.tau_c = fit.model.L};
    const design::ActuatorLimits heater{.lower = {0.0F}, .upper = {100.0F}};
    return fit && pid.set_gains(design::pid(fit.model, static_cast<float>(kTs), rule, heater, fit.point));
}

// Then each tick: the PI on the heater
float control(float setpoint, float y) {
    return pid.step(setpoint, y);
}
// [end]

// The heater the test runs on: 1.5 °C per %, a 20 s lag, and a 2 s dead time, sampled exactly
struct Heater {
    static constexpr double     K = 1.5, tau = 20.0;
    static constexpr size_t     kDelay = 10; // 2 s
    double                      a = std::exp(-kTs / tau);
    double                      y = K * static_cast<double>(kHold);
    damp::array<double, kDelay> pipe{};

    Heater() { pipe.fill(static_cast<double>(kHold)); }

    // The power held over one period, the temperature at the period's end
    double advance(double u) {
        const double late = pipe[0];
        std::rotate(pipe.begin(), pipe.begin() + 1, pipe.end());
        pipe[kDelay - 1] = u;
        y = a * y + (1.0 - a) * K * late;
        return y;
    }
};

} // namespace

TEST_CASE("Topic example: identification and adaptation") {
    Heater heater;
    double y = heater.y;
    for (size_t i = 0; i < kRecord; ++i) {
        y = heater.advance(static_cast<double>(test_tick(static_cast<float>(y))));
    }

    // The fit finds the heater, in float, from the record alone
    const auto fit = design::fit_fopdt(t_rec, u_rec, y_rec);
    REQUIRE(fit.success);
    CHECK(fit.model.K == doctest::Approx(Heater::K).epsilon(0.01));
    CHECK(fit.model.tau == doctest::Approx(Heater::tau).epsilon(0.03));
    CHECK(fit.model.L == doctest::Approx(2.0).epsilon(0.1));
    CHECK(fit.point.u[0] == doctest::Approx(kHold));
    CHECK(fit.point.y[0] == doctest::Approx(Heater::K * static_cast<double>(kHold)).epsilon(1e-4));

    REQUIRE(tune());
    REQUIRE(pid.valid());

    // The PI takes the heater from where the test left it (45 °C) to 35 °C, and holds it there with the
    // power inside its range
    constexpr float kSetpoint = 35.0F;
    double          worst_under = 0.0;
    float           u = 0.0F;
    for (int i = 0; i < 600; ++i) {
        u = control(kSetpoint, static_cast<float>(y));
        CHECK(u >= 0.0F);
        CHECK(u <= 100.0F);
        y = heater.advance(static_cast<double>(u));
        worst_under = std::max(worst_under, static_cast<double>(kSetpoint) - y);
    }
    CHECK(y == doctest::Approx(kSetpoint).epsilon(1e-3));
    CHECK(u == doctest::Approx(static_cast<double>(kSetpoint) / Heater::K).epsilon(1e-3)); // the power that holds 35 °C
    CHECK(worst_under < 2.0);                                                              // less than 2 °C below on the way down, with the power at 0 for most of it
}
