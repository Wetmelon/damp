// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_pwm_period.cpp
 * @brief The simulation of a switched circuit over one PWM period: its edges, its dead time, and its integration, against exact solutions.
 */

#include <cmath>
#include <cstddef>
#include <utility>

#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/simulation/hybrid.hpp"
#include "damp/simulation/pwm_period.hpp"
#include "damp/systems/state_space.hpp"
#include "doctest.h"

using namespace damp;

namespace {

constexpr double kTs = 10e-6;

/// How long each output of N channels is on in a period, and how long neither is: [main, complement, neither] of each.
template<size_t N>
ColVec<3 * N> times_on(const ColVec<N>& duties, double dead_time) {
    const auto clock = [](const ColVec<3 * N>& /*x*/, const sim::PWMOutputs<N>& on) {
        ColVec<3 * N> rate{};
        for (size_t k = 0; k < N; ++k) {
            CHECK_FALSE((on.main[k] && on.complement[k]));
            rate[3 * k] = on.main[k] ? 1.0 : 0.0;
            rate[(3 * k) + 1] = on.complement[k] ? 1.0 : 0.0;
            rate[(3 * k) + 2] = on.off(k) ? 1.0 : 0.0;
        }
        return rate;
    };
    return sim::simulate_pwm_period(clock, ColVec<3 * N>{}, duties, kTs, {.dead_time = dead_time}).x;
}

} // namespace

TEST_SUITE("A PWM period") {

    TEST_CASE("each output is on for its share of the period, less the dead time") {
        const double Td = 200e-9;
        const auto   t = times_on(ColVec{0.3, 0.97, 0.5}, Td);
        for (const auto& [k, d] : {std::pair{0, 0.3}, {1, 0.97}, {2, 0.5}}) { // 0.97 leaves the complement 100 ns, across the period's end
            const size_t at = 3 * static_cast<size_t>(k);
            CHECK(t[at] == doctest::Approx((d * kTs) - Td));
            CHECK(t[at + 1] == doctest::Approx(((1.0 - d) * kTs) - Td));
            CHECK(t[at + 2] == doctest::Approx(2.0 * Td));
        }
        // A pulse shorter than the dead time never starts, on either side
        CHECK(times_on(ColVec{0.01}, Td)[0] == 0.0);
        CHECK(times_on(ColVec{0.99}, Td)[1] == 0.0);
        // A channel at 0 or 1 does not switch
        for (const double d : {0.0, 1.0}) {
            const auto rail = times_on(ColVec{d}, Td);
            CHECK(rail[0] == doctest::Approx(d * kTs));
            CHECK(rail[1] == doctest::Approx((1.0 - d) * kTs));
            CHECK(rail[2] == 0.0);
        }
    }

    TEST_CASE("a buck's period is the exact one, its average too") {
        constexpr double L = 10e-6;
        constexpr double C = 47e-6;
        constexpr double R = 1.2;
        constexpr double d = 0.37;
        const auto       buck = [](const ColVec<2>& x, const sim::PWMOutputs<1>& on) { return ColVec{((on.main[0] ? 24.0 : 0.0) - x[1]) / L, (x[0] - (x[1] / R)) / C}; };
        const ColVec     x0{3.0, 9.0};
        const auto       run = sim::simulate_pwm_period(buck, x0, ColVec{d}, kTs);

        // Off, on, and off again, by the matrix exponential; the last two states are the integrals of the first two
        const StateSpace lc{
            .A = Matrix{{0.0, -1.0 / L, 0.0, 0.0}, {1.0 / C, -1.0 / (R * C), 0.0, 0.0}, {1.0, 0.0, 0.0, 0.0}, {0.0, 1.0, 0.0, 0.0}},
            .B = Matrix{{1.0 / L}, {0.0}, {0.0}, {0.0}},
            .C = Matrix{{1.0, 0.0, 0.0, 0.0}},
        };
        ColVec x{x0[0], x0[1], 0.0, 0.0};
        x = sim::exact_lti_step(lc, x, ColVec{0.0}, 0.5 * (1.0 - d) * kTs);
        x = sim::exact_lti_step(lc, x, ColVec{24.0}, d * kTs);
        x = sim::exact_lti_step(lc, x, ColVec{0.0}, 0.5 * (1.0 - d) * kTs);
        for (size_t i = 0; i < 2; ++i) {
            CHECK(run.x[i] == doctest::Approx(x[i]).epsilon(1e-9));
            CHECK(run.average[i] == doctest::Approx(x[2 + i] / kTs).epsilon(1e-9));
        }
    }

    TEST_CASE("after_step sees every step in order, and a diode set there stops a current at 0") {
        // A coil at 2 A, discharged into 100 V with both switches off: empty after 2 µs, where the diode blocks
        constexpr double L = 100e-6;
        const auto       freewheel = [](const ColVec<1>& i, const sim::PWMOutputs<1>& /*on*/) { return ColVec{i[0] > 0.0 ? -100.0 / L : 0.0}; };
        double           last = 0.0;
        int              steps = 0;
        const auto       run = sim::simulate_pwm_period(freewheel, ColVec{2.0}, ColVec{0.5}, kTs, {.steps = 100}, [&](double t, ColVec<1>& i, const sim::PWMOutputs<1>& /*on*/) {
            CHECK(t > last);
            last = t;
            ++steps;
            i[0] = damp::max(i[0], 0.0);
        });
        CHECK(last == doctest::Approx(kTs));
        CHECK(steps >= 100);
        CHECK(run.x[0] == 0.0);
        CHECK(run.average[0] == doctest::Approx(0.5 * 2.0 * 2e-6 / kTs).epsilon(0.03));
    }
}
