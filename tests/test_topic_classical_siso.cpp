// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The example on the site's page of the topic "Classical SISO": tools/gen_site.py shows the lines
// between the markers, and the checks after them hold what its comments say.

#include <algorithm>
#include <cmath>
#include <cstddef>

#include "damp/control.hpp"
#include "doctest.h"

using namespace damp;

namespace {

// [example]
// An oven, ticked each second: the heater's power u [%] in, its temperature y [°C] out.
constexpr float  kTs = 1.0f; // [s]
constexpr size_t kLog = 400; // samples of the step test

// The step test, logged on the target: the heater held at 20 % until the oven rests, then stepped
// to 35 %, and the time, the power, and the temperature logged each tick until it settles again.
struct StepLog {
    damp::array<float, kLog> t{};
    damp::array<float, kLog> u{};
    damp::array<float, kLog> y{};
};

// The law, made at start-up from the log. The fit gives K, L, and τ, and the point the test started
// from: 20 % and the temperature the oven rested at. Designed about that point, the PI reads the
// temperature and returns the power as they are, absolute, and at the point it commands 20 %.
// SIMC's τc = L is its tight setting, and the power is clamped to 0–100 %. A fit that failed has
// K = 0, which the design refuses: the law is then not valid(), and returns 0, the heater off.
PIController<float, Holds::point> oven_law(const StepLog& log) { // a PI about the step test's point
    const auto fit = design::fit_fopdt(log.t, log.u, log.y);
    return design::pid(
        fit.model, kTs, design::SIMC{.tau_c = fit.model.L}, design::ActuatorLimits{.lower = {0.0f}, .upper = {100.0f}},
        fit.point
    );
}

// Each tick: the temperature in, the power out, inside 0–100 %. Asked for 70 °C from 32 °C, the
// heater runs flat out for about 40 s, and the integral holds against the clamp: the oven reaches
// 70 °C without overshoot. The same PI clamped after the law, where it cannot see the clamp, winds
// up and overshoots by 7 °C: report such a clamp with back_calculate(u_sat).
float tick(PIController<float, Holds::point>& law, float setpoint, float temperature) {
    return law.step(setpoint, temperature);
}
// [end]

// The oven the test runs on: 0.6 °C per %, lags of 60 s and 10 s, a dead time of 4 s, and 20 °C
// around it. Not a first-order model, so the fit is an approximation, as on a real oven.
class Oven {
public:
    explicit Oven(double u0) : x1_(0.6 * u0), x2_(0.6 * u0) { pipe_.fill(u0); }

    [[nodiscard]] double read() const { return 20.0 + x2_; }

    void write(double u) {
        const double arrived = pipe_[head_];
        pipe_[head_] = u;
        head_ = (head_ + 1) % pipe_.size();
        x1_ = (a1_ * x1_) + ((1.0 - a1_) * 0.6 * arrived);
        x2_ = (a2_ * x2_) + ((1.0 - a2_) * x1_);
    }

private:
    double                 a1_ = std::exp(-1.0 / 60.0);
    double                 a2_ = std::exp(-1.0 / 10.0);
    double                 x1_ = 0.0;
    double                 x2_ = 0.0;
    damp::array<double, 4> pipe_{};
    size_t                 head_ = 0;
};

StepLog step_test(double u0, double u1) {
    Oven    oven{u0};
    StepLog log;
    for (size_t k = 0; k < kLog; ++k) {
        log.t[k] = static_cast<float>(k) * kTs;
        log.u[k] = static_cast<float>((k < 20) ? u0 : u1);
        log.y[k] = static_cast<float>(oven.read());
        oven.write(static_cast<double>(log.u[k]));
    }
    return log;
}

struct Run {
    int    flat_out = 0;  // ticks at 100 %
    double peak = 0.0;    // the highest temperature [°C]
    double settled = 0.0; // the last time outside 70 ± 0.5 °C [s]
    double last = 0.0;    // the temperature at the end [°C]
    bool   in_limits = true;
};

// 20 minutes asked for 70 °C, the plant's input clamped to 0–100 % whatever the law asks.
Run run(PIController<float, Holds::point>& law) {
    Oven   oven{20.0};
    Run    out;
    double y = oven.read();
    for (int k = 0; k < 1200; ++k) {
        const float u = tick(law, 70.0f, static_cast<float>(y));
        out.in_limits = out.in_limits && u >= 0.0f && u <= 100.0f;
        const double applied = std::clamp(static_cast<double>(u), 0.0, 100.0);
        out.flat_out += (applied > 99.999) ? 1 : 0;
        oven.write(applied);
        y = oven.read();
        out.peak = std::max(out.peak, y);
        out.settled = (std::abs(y - 70.0) > 0.5) ? (k + 1) * static_cast<double>(kTs) : out.settled;
    }
    out.last = y;
    return out;
}

} // namespace

TEST_CASE("Topic example: classical SISO") {
    const StepLog log = step_test(20.0, 35.0);
    const auto    fit = design::fit_fopdt(log.t, log.u, log.y);
    REQUIRE(fit.success);
    CHECK(fit.model.K == doctest::Approx(0.6).epsilon(0.02));
    CHECK(fit.model.L > 4.0f); // the dead time, and the 10 s lag it stands in for
    CHECK(fit.model.L < 20.0f);
    CHECK(fit.model.tau == doctest::Approx(60.0).epsilon(0.05));
    CHECK(fit.point.u(0) == doctest::Approx(20.0));
    CHECK(fit.point.y(0) == doctest::Approx(32.0));

    // At the point the test started from, the PI commands the power there.
    auto law = oven_law(log);
    REQUIRE(law.valid());
    CHECK(tick(law, 32.0f, 32.0f) == doctest::Approx(20.0));
    law.reset();

    // 70 °C from 32 °C: flat out for about 40 s, no overshoot, and settled within 0.5 °C in 4 minutes.
    const Run held = run(law);
    CHECK(held.in_limits);
    CHECK(held.flat_out >= 30);
    CHECK(held.flat_out <= 50);
    CHECK(held.peak < 70.05);
    CHECK(held.settled < 250.0);
    CHECK(held.last == doctest::Approx(70.0).epsilon(1e-4));

    // The same PI without its limits, clamped after it where it cannot see the clamp: it winds up.
    PIController unclamped{design::pid(fit.model, kTs, design::SIMC{.tau_c = fit.model.L}, fit.point)};
    const Run    wound = run(unclamped);
    CHECK(wound.flat_out > 3 * held.flat_out);
    CHECK(wound.peak > 76.0); // 7 °C over
    CHECK(wound.peak < 78.0);

    // A log with no step fails the fit: the law is not valid(), and its command is 0, the heater off.
    auto failed = oven_law(step_test(20.0, 20.0));
    CHECK_FALSE(failed.valid());
    CHECK(tick(failed, 70.0f, 32.0f) == 0.0f);
}
