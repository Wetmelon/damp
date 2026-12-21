// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The example on the site's page of the topic "LTI models": tools/gen_site.py shows the lines between
// the markers, and the checks after them hold what its comments say.

#include <cmath>
#include <cstddef>

#include "damp/control.hpp"
#include "doctest.h"

using namespace damp;

namespace {

// [example]
// A small DC motor's speed ω [rad/s] from its voltage [V], from the values on its datasheet
constexpr double kTs = 1e-4;  // [s] 10 kHz
constexpr double kR = 2.0;    // [Ω] winding resistance
constexpr double kL = 0.5e-3; // [H] winding inductance
constexpr double kKt = 0.05;  // [N·m/A] torque constant, equal to the back-EMF constant [V·s/rad]
constexpr double kJ = 5e-6;   // [kg·m²] rotor inertia
constexpr double kB = 1e-6;   // [N·m·s/rad] viscous friction

// ω/V = kt / ((L·s + R)(J·s + b) + kt²), from the winding's and the rotor's equations
constexpr TransferFunction motor{.num = {kKt}, .den = {kL * kJ, (kL * kB) + (kR * kJ), (kR * kB) + (kKt * kKt)}};

// Its zeros, poles, and gain: an electrical pole near −3730 rad/s and a mechanical one near −268
constexpr auto factored = to_zpk(motor);

// A StateSpace, the form the designs take, and that model sampled at kTs, exact for a voltage held
// over each period
constexpr auto plant = motor.to_state_space();
constexpr auto sampled = discretize(*plant, kTs);

// A proportional speed loop whose speed reading is 0.2 ms late: the delay as a first-order Padé model
// in the feedback path H, and the loop closed, ω/ω_ref = Kp·G / (1 + Kp·G·H)
constexpr double kKp = 0.5; // [V per rad/s]
constexpr auto   late = design::pade_delay_1st(design::DelaySpec{.delay = 2e-4});
constexpr auto   loop = feedback(TransferFunction{.num = {kKp}, .den = {1.0}} * motor, late.tf);

// Its poles, near −901 ± 2865j and −12200, are all in the left half plane: the loop is stable with
// that delay. A gain of 2 is not, as the delay's phase lag takes two poles across.
constexpr auto closed = to_zpk(loop);

// In a SIL, in float: the sampled motor carried over one period, x[k+1] = Φ·x[k] + Γ·u[k]
constexpr auto kMotor = sampled->as<float>();

ColVec<2, float> motor_tick(const ColVec<2, float>& x, float volts) {
    return (kMotor.A * x) + (kMotor.B * ColVec{volts});
}
// [end]

// True when every pole is in the left half plane
template<size_t N>
bool all_left(const damp::array<damp::complex<double>, N>& poles) {
    bool left = true;
    for (const auto& p : poles) {
        left = left && p.real() < 0.0;
    }
    return left;
}

} // namespace

TEST_CASE("Topic example: LTI models") {
    // The denominator over L·J is s² + (b/J + R/L)·s + (R·b + kt²)/(L·J): its roots, by the formula
    const double a1 = (kB / kJ) + (kR / kL);
    const double a0 = ((kR * kB) + (kKt * kKt)) / (kL * kJ);
    const double root = std::sqrt((a1 * a1) - (4.0 * a0));
    static_assert(factored.success);
    const double p0 = factored.zpk.poles[0].real();
    const double p1 = factored.zpk.poles[1].real();
    CHECK(damp::min(p0, p1) == doctest::Approx((-a1 - root) / 2.0));
    CHECK(damp::max(p0, p1) == doctest::Approx((-a1 + root) / 2.0));
    CHECK(damp::min(p0, p1) == doctest::Approx(-3730.0).epsilon(1e-3));
    CHECK(damp::max(p0, p1) == doctest::Approx(-268.0).epsilon(1e-3));
    CHECK(factored.zpk.gain == doctest::Approx(kKt / (kL * kJ)));

    // The DC gain, kt/(R·b + kt²), the same in every form
    const double dc = kKt / ((kR * kB) + (kKt * kKt));
    CHECK(*factored.zpk.dcgain() == doctest::Approx(dc));
    static_assert(plant.has_value() && sampled.success);
    CHECK(sampled->Ts == kTs);

    // 12 V for 0.2 s, about 50 of the mechanical time constants: the sampled motor settles at 12·dc
    ColVec<2, float> x{};
    for (int k = 0; k < 2000; ++k) {
        x = motor_tick(x, 12.0f);
    }
    CHECK((kMotor.C * x)(0, 0) == doctest::Approx(12.0 * dc).epsilon(1e-4));

    // The closed loop: stable, near the poles the comment gives, with the DC gain of Kp·G0/(1 + Kp·G0)
    static_assert(late.success && closed.success);
    CHECK(all_left(closed.zpk.poles));
    double fast = 0.0;
    double pair_re = 0.0;
    double pair_im = 0.0;
    for (const auto& p : closed.zpk.poles) {
        if (p.imag() == 0.0) {
            fast = p.real();
        } else {
            pair_re = p.real();
            pair_im = std::abs(p.imag());
        }
    }
    CHECK(fast == doctest::Approx(-12200.0).epsilon(1e-3));
    CHECK(pair_re == doctest::Approx(-901.0).epsilon(1e-3));
    CHECK(pair_im == doctest::Approx(2865.0).epsilon(1e-3));
    CHECK(*closed.zpk.dcgain() == doctest::Approx(kKp * dc / (1.0 + (kKp * dc))));

    // A gain of 2 through the same delay: two poles in the right half plane
    constexpr auto high = to_zpk(feedback(TransferFunction{.num = {2.0}, .den = {1.0}} * motor, late.tf));
    static_assert(high.success);
    int right = 0;
    for (const auto& p : high.zpk.poles) {
        right += p.real() > 0.0 ? 1 : 0;
    }
    CHECK(right == 2);
}
