// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The example on the site's page of the topic "Nonlinear models": tools/gen_site.py shows the lines
// between the markers, and the checks after them hold what its comments say.

#include <cmath>

#include "damp/control.hpp"
#include "doctest.h"

using namespace damp;

namespace {

// [example]
// A control valve's stem: an actuator's force u [N] against a return spring that stiffens as it
// compresses, through the friction of the packing around the stem. x = [position [m], speed [m/s]].
constexpr double kTs = 1e-3;       // [s]
constexpr double kMass = 2.0;      // [kg] the stem and the plug
constexpr double kSpring = 2e4;    // [N/m] the spring's rate at rest
constexpr double kHardening = 5e7; // [N/m³] its force is k·x + k₃·x³

// The packing: 40 N while it slides, 60 N to break it away, and its bristles' stiffness and damping
constexpr FrictionParams kPacking{.Fc = 40.0, .Fs = 60.0, .vs = 1e-3, .Fv = 500.0, .sigma0 = 1e6, .sigma1 = 1000.0};

// The stem as a struct, ẋ = f(x, u), with its Jacobians, which every design and filter then uses in
// place of finite differences. The model holds the packing's viscous part, the part that is linear.
struct Stem {
    constexpr ColVec<2> operator()(const ColVec<2>& x, const ColVec<1>& u) const {
        const double spring = (kSpring * x[0]) + (kHardening * x[0] * x[0] * x[0]);
        return ColVec{x[1], (u[0] - spring - (kPacking.Fv * x[1])) / kMass};
    }
    constexpr DynamicsJacobian<2, 1> jacobian(const ColVec<2>& x, const ColVec<1>&) const {
        const double stiffness = kSpring + (3.0 * kHardening * x[0] * x[0]);
        return {.A = {{0.0, 1.0}, {-stiffness / kMass, -kPacking.Fv / kMass}}, .B = {{0.0}, {1.0 / kMass}}};
    }
};

// Trim: the force that holds the stem still at 12 mm. FixedStates{0} holds the position at the
// point's value; the trim finds the speed and the force, from a guess of 0 N.
constexpr auto held = design::trim(
    Stem{}, design::OperatingPoint{.x = {0.012, 0.0}, .u = {0.0}}, design::FixedStates{0}
);

// Linearize there. The spring is twice as stiff at 12 mm as at rest, so the linear stem's natural
// frequency, √(stiffness/m), is 144 rad/s there and 100 rad/s at rest: a linear model holds near its point.
constexpr auto lin = design::linearize(Stem{}, held.operating_point);
constexpr auto modes = mat::compute_eigenvalues(lin.A);

// The whole packing, breakaway included, which no linear model holds: LuGre, in float on the target
static constinit LuGre packing{kPacking.as<float>()};

// Each 1 ms, as feedforward for a position loop: the force that holds the stem at 12 mm, and the force
// the packing takes when the stem moves at v_ref
float stem_feedforward(float v_ref) {
    return static_cast<float>(held.operating_point.u[0]) + packing.step(v_ref, static_cast<float>(kTs));
}
// [end]

// The same stem as a lambda without Jacobians, which linearize differentiates itself
constexpr auto stem_lambda = [](const ColVec<2>& x, const ColVec<1>& u) { return Stem{}(x, u); };

} // namespace

TEST_CASE("Topic example: nonlinear models") {
    static_assert(AnalyticDynamics<Stem, 2, 1, double>);

    // At rest the force is the spring's alone: k·x + k₃·x³ at 12 mm
    static_assert(held.success);
    CHECK(held.operating_point.x[0] == 0.012); // held
    CHECK(std::abs(held.operating_point.x[1]) < 1e-9);
    CHECK(held.operating_point.u[0] == doctest::Approx((kSpring * 0.012) + (kHardening * 0.012 * 0.012 * 0.012)));

    // The Jacobians at the point: −(k + 3·k₃·x²)/m and 1/m, at rest
    static_assert(lin.success && lin.at_rest());
    const double stiffness = kSpring + (3.0 * kHardening * 0.012 * 0.012);
    CHECK(stiffness == doctest::Approx(2.08 * kSpring));
    CHECK(lin.A(1, 0) == doctest::Approx(-stiffness / kMass));
    CHECK(lin.B(1, 0) == doctest::Approx(1.0 / kMass));

    // The same Jacobians by central differences, from the lambda
    constexpr auto numeric = design::linearize(stem_lambda, held.operating_point);
    static_assert(numeric.success);
    CHECK(numeric.A(1, 0) == doctest::Approx(lin.A(1, 0)).epsilon(1e-6));
    CHECK(numeric.A(1, 1) == doctest::Approx(lin.A(1, 1)).epsilon(1e-6));

    // The natural frequency, |λ| = √det(A): 144 rad/s at 12 mm, 100 rad/s at rest
    static_assert(modes.success);
    CHECK(damp::abs(modes.values[0]) == doctest::Approx(144.0).epsilon(2e-3));
    CHECK(damp::abs(modes.values[1]) == doctest::Approx(144.0).epsilon(2e-3));
    CHECK(std::sqrt(kSpring / kMass) == doctest::Approx(100.0));

    // Held still, the packing takes nothing; at a steady 10 mm/s it takes the Stribeck curve's force
    CHECK(stem_feedforward(0.0f) == doctest::Approx(held.operating_point.u[0]).epsilon(1e-6));
    float u = 0.0f;
    for (int k = 0; k < 200; ++k) { // 0.2 s: the bristles settle within about 20 ms at that speed
        u = stem_feedforward(0.01f);
    }
    const double sliding = stribeck_force(kPacking, 0.01);
    CHECK(u == doctest::Approx(held.operating_point.u[0] + sliding).epsilon(1e-4));
    CHECK(sliding == doctest::Approx(40.0 + 500.0 * 0.01).epsilon(1e-6)); // 10 mm/s is ten Stribeck speeds: Coulomb and viscous alone
}
