// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The example on the site's page of the topic "Cascade control": tools/gen_site.py shows the lines between
// the markers, and the checks after them hold what its comments say.

#include <algorithm>
#include <cmath>

#include "damp/control.hpp"
#include "doctest.h"

using namespace damp;

namespace {

// [example]
// A DC motor's drive: a current loop at 10 kHz inside a speed loop at 1 kHz.
// x = y = [current A, speed rad/s], u = the voltage. The current loop sees the winding alone.
constexpr double     kTs = 1e-4; // [s] the current loop's period
constexpr StateSpace kMotor{
    .A = Matrix{{-1000.0, -50.0}, {500.0, -0.1}},
    .B = Matrix{{1000.0}, {0.0}},
    .C = Matrix{{1.0, 0.0}, {0.0, 1.0}},
};
constexpr StateSpace kWinding{.A = Matrix{{-1000.0}}, .B = Matrix{{1000.0}}, .C = Matrix{{1.0}}};

// The inner law, and its loop closed on the motor: the plant that the speed law is designed on, one tick in 10
constexpr auto kCurrent = design::pid(kWinding, kTs, design::PolePlacement{.omega_n = 3000.0}, design::ActuatorLimits{.lower = -24.0, .upper = 24.0});
constexpr auto kInner = design::close_loop(kMotor, kCurrent, design::InnerOutputs{0}, design::OuterOutputs{1}, design::InnerTicks{10});

// The outer law commands a current, inside ±5 A
constexpr auto kSpeed = design::pid(kInner, design::LoopShape{.crossover = 200.0, .mode = PIDMode::PI}, design::ActuatorLimits{.lower = -5.0, .upper = 5.0});

// The two as one law, refused where the current loop is not 5 times faster than the speed loop. A filter on
// its reference takes the overshoot out of a step, and leaves the answer to a load as it is.
constexpr auto                      kLoops = design::cascade(kSpeed, kInner, design::Separation{.min_ratio = 5.0});
constexpr auto                      kDrive = design::prefilter(kLoops, design::lowpass_1st({.cutoff = 10.0}, kTs));
static constinit Law<kDrive, float> drive;

// Each tick of the current loop. The speed loop runs on one in 10, and holds while the voltage or the current is at a limit.
float tick(float speed_ref, float speed, float current) { return drive.step(speed_ref, speed, current); }
// [end]

/** @brief The largest speed and current of a step to @p speed_ref over 0.2 s, and the speed it ends at, with @p law on the motor. */
struct Run {
    double top{0.0};
    double amps{0.0};
    double end{0.0};
};
template<typename Tick>
Run run(double speed_ref, const Tick& law) {
    const auto held = discretize(kMotor, kTs).value();
    ColVec<2>  x{};
    Run        out{};
    for (int k = 0; k < 2000; ++k) {
        const float u = law(static_cast<float>(speed_ref), static_cast<float>(x(1)), static_cast<float>(x(0)));
        CHECK(std::abs(u) <= 24.0F);
        x = held.A * x + held.B * ColVec{static_cast<double>(u)};
        out.top = std::max(out.top, x(1));
        out.amps = std::max(out.amps, std::abs(x(0)));
    }
    out.end = x(1);
    return out;
}

} // namespace

TEST_CASE("Topic example: cascade control") {
    static_assert(kCurrent.success && kInner.success && kSpeed.success && kLoops.success && kDrive.success);
    static_assert(kLoops.separation >= 5.0);

    const Run smooth = run(100.0, tick);
    CHECK(smooth.end == doctest::Approx(100.0).epsilon(1e-3));
    CHECK(smooth.amps < 5.2); // the speed law's clamp, and the current loop's own overshoot

    // Without the filter, the same step overshoots further
    static Law<kLoops, float> bare;
    const Run                 sharp = run(100.0, [](float r, float w, float i) { return bare.step(r, w, i); });
    CHECK(sharp.end == doctest::Approx(100.0).epsilon(1e-3));
    CHECK(smooth.top < 101.0);
    CHECK(sharp.top > smooth.top);
}
