// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The example on the site's page of the topic "Model checks and reduction": tools/gen_site.py shows
// the lines between the markers, and the checks after them hold what its comments say.

#include <cmath>
#include <cstddef>

#include "damp/control.hpp"
#include "damp/workbench.hpp"
#include "doctest.h"

using namespace damp;

namespace {

// [example]
// A two-mass drive: a motor turns a load through a flexible shaft. x = [current [A], motor speed
// [rad/s], shaft twist [rad], load speed [rad/s]], u = voltage [V], y = load speed.
constexpr double kTs = 1e-3;    // [s]
constexpr double kR = 1.0;      // [Ω] winding resistance
constexpr double kL = 0.2e-3;   // [H] winding inductance: the current's pole is at −R/L = −5000 rad/s
constexpr double kKt = 0.1;     // [N·m/A] torque constant, equal to the back-EMF constant [V·s/rad]
constexpr double kJm = 1e-3;    // [kg·m²] motor inertia
constexpr double kJl = 4e-3;    // [kg·m²] load inertia
constexpr double kShaft = 50.0; // [N·m/rad] shaft stiffness
constexpr double kC = 0.02;     // [N·m·s/rad] shaft damping
constexpr double kB = 1e-3;     // [N·m·s/rad] load friction

constexpr StateSpace drive{
    .A = {
        {-kR / kL, -kKt / kL, 0.0, 0.0},
        {kKt / kJm, -kC / kJm, -kShaft / kJm, kC / kJm},
        {0.0, 1.0, 0.0, -1.0},
        {0.0, kC / kJl, kShaft / kJl, -(kC + kB) / kJl},
    },
    .B = {{1.0 / kL}, {0.0}, {0.0}, {0.0}},
    .C = {{0.0, 0.0, 0.0, 1.0}},
};

// Check: stable, the voltage reaches every state, and the load speed shows every state
static_assert(stability::is_stable(drive));
static_assert(stability::is_controllable(drive) && stability::is_observable(drive));

// How much each balanced state carries from the voltage to the load speed: about 4.5, 0.30, 0.30,
// and 5e-6. The last is a millionth of the first, so three states are enough.
constexpr auto sigma = design::hankel_singular_values(drive);

// Three balanced states, the weakest dropped, with an error bound of 2·σ₄. MatchDC keeps the DC
// gain exact; the states are mixtures of the drive's own.
constexpr auto balanced = design::balanced_reduction<3>(drive, design::ModelReductionMethod::MatchDC);

// Or drop the current itself, state 0, held at its steady state: the other three stay the motor
// speed, the twist, and the load speed, in their own units, with the DC gain exact
constexpr auto no_current = design::eliminate_states<0>(drive);

// A law on those three states, which a motor encoder and a load encoder give, designed without the
// current's pole
constexpr auto kRes = design::state_feedback(
    *no_current, kTs, design::BrysonWeights{.x_max = {50.0, 0.01, 50.0}, .u_max = {24.0}}
);

static constinit Law<kRes, float> law;

// Each 1 ms: the speeds and the twist in, the voltage out
float drive_tick(const ColVec<3, float>& x) {
    return law.step(x);
}
// [end]

} // namespace

TEST_CASE("Topic example: model checks and reduction") {
    static_assert(sigma.has_value());
    CHECK((*sigma)(0) == doctest::Approx(4.5).epsilon(0.02));
    CHECK((*sigma)(1) == doctest::Approx(0.30).epsilon(0.02));
    CHECK((*sigma)(2) == doctest::Approx(0.30).epsilon(0.02));
    CHECK((*sigma)(3) == doctest::Approx(5e-6).epsilon(0.05));
    CHECK((*sigma)(3) < 2e-6 * (*sigma)(0));

    // The drive's DC gain, kt/(R·b + kt²) from the motor's equations at rest, kept by both reductions
    const double dc = kKt / ((kR * kB) + (kKt * kKt));
    const auto   full = analysis::dcgain(drive);
    REQUIRE(full.has_value());
    CHECK((*full)(0, 0) == doctest::Approx(dc));
    static_assert(balanced.success);
    CHECK(balanced.error_bound == doctest::Approx(2.0 * (*sigma)(3)));
    CHECK((*analysis::dcgain(balanced.reduced))(0, 0) == doctest::Approx(dc));
    static_assert(no_current.has_value());
    CHECK((*analysis::dcgain(*no_current))(0, 0) == doctest::Approx(dc));

    // Eliminating the current leaves the slow pole and the shaft's resonance where they were
    constexpr auto kept = mat::compute_eigenvalues(no_current->A);
    constexpr auto all = mat::compute_eigenvalues(drive.A);
    static_assert(kept.success && all.success);
    double slow_kept = 0.0;
    double slow_all = -1e9;
    double ring_kept = 0.0;
    double ring_all = 0.0;
    for (const auto& p : kept.values) {
        slow_kept = p.imag() == 0.0 ? p.real() : slow_kept;
        ring_kept = damp::max(ring_kept, p.imag());
    }
    for (const auto& p : all.values) {
        slow_all = p.imag() == 0.0 ? damp::max(slow_all, p.real()) : slow_all;
        ring_all = damp::max(ring_all, p.imag());
    }
    CHECK(slow_kept == doctest::Approx(slow_all).epsilon(1e-3));
    CHECK(ring_kept == doctest::Approx(ring_all).epsilon(1e-3));

    // The law, designed without the current, holds the whole drive: the sampled four-state model with
    // u = −K·[ω_m, twist, ω_l] has every pole inside the unit circle
    static_assert(kRes.success && kRes.is_stable());
    constexpr auto sampled = discretize(drive, kTs);
    static_assert(sampled.success);
    Matrix<4, 4> closed = sampled->A;
    for (size_t j = 0; j < 3; ++j) {
        for (size_t i = 0; i < 4; ++i) {
            closed(i, j + 1) -= sampled->B(i, 0) * kRes.K(0, j);
        }
    }
    const auto loop = mat::compute_eigenvalues(closed);
    REQUIRE(loop.success);
    for (const auto& p : loop.values) {
        CHECK(damp::abs(p) < 1.0);
    }

    // And the tick: a drive running 20 rad/s from rest is driven back, by a negative voltage
    const float u = drive_tick(ColVec{20.0f, 0.0f, 20.0f});
    CHECK(u < 0.0f);
}
