// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The example on the site's page of the group "Plant models", which walks its three topics: tools/gen_site.py
// shows the lines between the markers, and the checks after them hold what its comments say.

#include <cmath>

#include "damp/control.hpp"
#include "doctest.h"

using namespace damp;

namespace {

// [example]
// Two tanks in a cascade: a pump fills the upper one, which drains through an orifice into the lower
// one, which drains in turn. x = [h1, h2], the levels [cm], u = the pump's flow [cm³/s], y = h2.
// An outflow grows as √h (Torricelli), so the model is nonlinear.
constexpr double kTs = 0.1;       // [s]
constexpr double kArea = 100.0;   // [cm²] each tank's cross-section
constexpr double kOrifice1 = 0.5; // [cm²] the upper tank's outlet
constexpr double kOrifice2 = 0.4; // [cm²] the lower tank's outlet
constexpr double kG = 981.0;      // [cm/s²]

constexpr auto tanks = [](const ColVec<2>& x, const ColVec<1>& u) {
    const double q1 = kOrifice1 * damp::sqrt(2.0 * kG * damp::max(x[0], 0.0)); // upper to lower [cm³/s]
    const double q2 = kOrifice2 * damp::sqrt(2.0 * kG * damp::max(x[1], 0.0)); // lower to the drain
    return ColVec{(u[0] - q1) / kArea, (q1 - q2) / kArea};
};
constexpr auto lower_level = [](const ColVec<2>& x, const ColVec<1>&) { return ColVec{x[1]}; };

// Trim: the flow and the upper level that hold the lower tank at 30 cm, from a rough guess
constexpr auto held = design::trim(
    tanks, lower_level, design::OperatingPoint{.x = {20.0, 20.0}, .u = {100.0}, .y = {30.0}}
);

static_assert(held.success); // certified: ẋ = 0 and h2 = 30 cm, to rounding

// Linearize there: the Jacobians A, B, C, and D, and the point a law designed on them runs about
constexpr auto lin = design::linearize(tanks, lower_level, held.operating_point);

// Check the linear model: sampled at kTs its poles are inside the unit circle, and the pump reaches both levels
constexpr auto sampled = discretize(lin.to_state_space(), kTs);
constexpr auto poles = mat::compute_eigenvalues(sampled->A);
static_assert(stability::is_stable(*sampled));
static_assert(stability::is_controllable(lin.to_state_space()));

// An LQI on the lower level, from the continuous linearization and kTs. The pump only fills, 0 to
// 250 cm³/s, and the integrator takes out what the linear model misses away from 30 cm.
static constexpr auto kRes = design::state_feedback(
    lin,
    kTs,
    design::BrysonWeights{.x_max = {5.0, 2.0}, .u_max = {100.0}},
    design::IntegralAction{.integral_max = 20.0},
    design::ActuatorLimits{.lower = {0.0}, .upper = {250.0}}
);

// The law in float, about the trim point: the levels, the reference, and the flow are absolute
static constinit Law<kRes, float> law;

// Each 100 ms: both levels in, the pump's flow out
float pump_tick(float h2_ref, const ColVec<2, float>& levels) {
    return law.step(h2_ref, levels);
}
// [end]

} // namespace

TEST_CASE("Topic example: models") {
    // At rest the two outflows match: a1·√h1 = a2·√h2, so h1 = (a2/a1)²·h2, and the pump makes up q2
    const double q_trim = kOrifice2 * std::sqrt(2.0 * kG * 30.0);
    CHECK(held.operating_point.x[0] == doctest::Approx(0.64 * 30.0));
    CHECK(held.operating_point.x[1] == doctest::Approx(30.0));
    CHECK(held.operating_point.u[0] == doctest::Approx(q_trim));
    static_assert(lin.success && lin.at_rest());

    // A = [−k1 0; k1 −k2], kᵢ = aᵢ·√(2g) / (2·A·√hᵢ): the sampled poles are e^(−k1·Ts) and e^(−k2·Ts)
    const double k1 = kOrifice1 * std::sqrt(2.0 * kG) / (2.0 * kArea * std::sqrt(0.64 * 30.0));
    const double k2 = kOrifice2 * std::sqrt(2.0 * kG) / (2.0 * kArea * std::sqrt(30.0));
    static_assert(poles.success);
    const double p0 = poles.values[0].real();
    const double p1 = poles.values[1].real();
    CHECK(damp::min(p0, p1) == doctest::Approx(std::exp(-k1 * kTs)));
    CHECK(damp::max(p0, p1) == doctest::Approx(std::exp(-k2 * kTs)));
    CHECK(poles.values[0].imag() == 0.0);

    static_assert(kRes.success);
    static_assert(kRes.is_stable());

    // The nonlinear tanks, from the trim point, with the lower level's reference raised to 35 cm: the
    // flow held over each period, ten Euler steps inside it
    ColVec x{0.64 * 30.0, 30.0};
    bool   inside = true;
    for (int k = 0; k < 15000; ++k) { // 1500 s, about 30 of the slower time constants
        const float u = pump_tick(35.0f, x.as<float>());
        inside = inside && u >= 0.0f && u <= 250.0f;
        for (int i = 0; i < 10; ++i) {
            x = x + (kTs / 10.0) * tanks(x, ColVec{static_cast<double>(u)});
        }
    }
    CHECK(inside); // the flow inside 0 to 250 cm³/s on every tick
    // The lower tank at 35 cm, though the linear model is of 30 cm: the integrator carries the difference
    CHECK(x[1] == doctest::Approx(35.0).epsilon(1e-3));
    CHECK(x[0] == doctest::Approx(0.64 * 35.0).epsilon(1e-3));
}
