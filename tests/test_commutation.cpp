// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_commutation.cpp
 * @brief The Hall decoder and six-step commutation (#472), on sensors simulated at 120° around a turning rotor, and each step's
 *        torque against the five others.
 */

#include <cmath>

#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/math/turns.hpp"
#include "damp/motor/commutation.hpp"
#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"
#include "phase_motor.hpp"

using namespace damp;
using namespace damp::motor;
using test::kPi;

namespace {

/// The level of the sensor k at the electrical angle @p turns: high while the magnets' flux is within 90° of k·120°
constexpr bool level(int k, double turns) {
    const double from = turns - (k / 3.0);
    const double wrapped = from - damp::floor(from + 0.5);
    return wrapped > -0.25 && wrapped < 0.25;
}

/// A decoder fed the sensors of a rotor at @p turns
template<typename T>
constexpr HallReading<T> read(HallDecoder<T>& hall, double turns, T dt) {
    return hall.update(level(0, turns), level(1, turns), level(2, turns), dt);
}

/// The torque of 1 A through the two phases of a step, over p·λ, at the electrical angle @p theta [rad]: the sum of each current and the slope of its flux
double step_torque(const SixStep& step, double theta) {
    const auto slope = [&](int k) { return -std::sin(theta - (2 * kPi / 3 * k)); };
    return step.high < 0 ? 0.0 : slope(step.high) - slope(step.low);
}

constexpr double turned_at_compile_time() {
    HallDecoder<double> hall{};
    HallReading<double> last{};
    for (int k = 0; k < 400; ++k) { // 12.5 Hz at 1 kHz
        last = read(hall, 0.01 + (k * 0.0125), 1e-3);
    }
    return last.frequency;
}
static_assert(turned_at_compile_time() > 12.0 && turned_at_compile_time() < 13.0);
static_assert(six_step(0).high == 1 && six_step(0).low == 2 && six_step(0, true).high == 2 && six_step(-1).high == -1);

} // namespace

TEST_SUITE("Six-step commutation") {

    TEST_CASE_TEMPLATE("the decoded angle is the rotor's, to 30°, and the frequency its own, both ways", T, float, double) {
        for (const double frequency : {40.0, -40.0}) {
            HallDecoder<T> hall{};
            double         turns = 0.02;
            for (int k = 0; k < 20000; ++k) { // 20 kHz
                turns += frequency * 5e-5;
                const auto rotor = read(hall, turns, static_cast<T>(5e-5));
                REQUIRE(rotor.valid);
                const double off = damp::as<double>(rotor.angle) - TurnPhase<double>{turns};
                CHECK(std::abs(off) < (1.0 / 12) + 1e-6);
                if (k > 2000) { // a sector is 83 ticks
                    CHECK(static_cast<double>(rotor.frequency) == doctest::Approx(frequency).epsilon(0.015));
                }
            }
        }
    }

    TEST_CASE("the frequency falls to 0 as the rotor stops, and a turn back is not a fast sector") {
        HallDecoder<float> hall{};
        double             turns = 0.0;
        for (int k = 0; k < 2000; ++k) {
            turns += 20.0 * 1e-4;
            static_cast<void>(read(hall, turns, 1e-4F));
        }
        for (int k = 0; k < 10000; ++k) { // 1 s at rest: at most a sixth of a turn a second
            static_cast<void>(read(hall, turns, 1e-4F));
        }
        CHECK(read(hall, turns, 1e-4F).frequency == doctest::Approx(1.0 / 6).epsilon(0.02));
        // Rocking about a sector's end, a tenth of a sector each way: no full sector is crossed
        const double edge = 1.0 / 12;
        hall.reset();
        for (int k = 0; k < 400; ++k) {
            CHECK(read(hall, edge + (0.016 * std::sin(0.3 * k)), 1e-4F).frequency == 0.0F);
        }
    }

    TEST_CASE("a code no sound sensor gives is not valid, holds the last sector, and the sector after it is not timed") {
        HallDecoder<float> hall{};
        CHECK(hall.update(true, true, true, 1e-3F).sector == -1);
        CHECK(read(hall, 0.0, 1e-3F).sector == 0);
        for (const bool level_all : {false, true}) {
            const auto broken = hall.update(level_all, level_all, level_all, 1e-3F);
            CHECK_FALSE(broken.valid);
            CHECK(broken.sector == 0);
        }
        CHECK(read(hall, 1.0 / 6, 1e-3F).frequency == 0.0F);
        CHECK(read(hall, 2.0 / 6, 1e-3F).frequency == 0.0F); // the sector entered after the fault, from wherever
        CHECK(read(hall, 3.0 / 6, 1e-3F).frequency == doctest::Approx(1000.0 / 6));
        // A period that is not finite moves no time
        CHECK(damp::isfinite(read(hall, 3.0 / 6, test::runtime_nan<float>()).frequency));
        CHECK(read(hall, 4.0 / 6, 1e-3F).frequency == doctest::Approx(1000.0 / 6));
    }

    TEST_CASE("a table and an offset place other sensors") {
        // The first two sensors' wires swapped: codes 1 and 2, and 5 and 6, change places
        HallDecoder<double> hall{{-1, 2, 0, 1, 4, 3, 5, -1}, TurnPhase{0.02}};
        for (int k = 0; k < 6; ++k) {
            const double turns = k / 6.0;
            const auto   rotor = hall.update(level(1, turns), level(0, turns), level(2, turns), 1e-3);
            CHECK(rotor.sector == k);
            CHECK(std::abs(rotor.angle - TurnPhase{turns + 0.02}) < 1e-8);
        }
    }

    TEST_CASE("six_step drives the two phases of the most torque at every angle, and of the least in reverse") {
        HallDecoder<double> hall{};
        double              sum = 0;
        double              lowest = 1e9;
        constexpr int       kSteps = 3600;
        for (int k = 0; k < kSteps; ++k) {
            const double turns = (k + 0.5) / kSteps;
            const int    sector = read(hall, turns, 1e-3).sector;
            const double torque = step_torque(six_step(sector), 2 * kPi * turns);
            CHECK(step_torque(six_step(sector, true), 2 * kPi * turns) == doctest::Approx(-torque));
            for (int other = 0; other < 6; ++other) {
                CHECK(step_torque(six_step(other), 2 * kPi * turns) <= torque + 1e-12);
            }
            sum += torque / kSteps;
            lowest = damp::min(lowest, torque);
        }
        CHECK(sum / std::sqrt(3.0) == doctest::Approx(0.955).epsilon(1e-3)); // √3 is the step's peak
        CHECK(lowest / std::sqrt(3.0) == doctest::Approx(std::cos(kPi / 6)).epsilon(1e-3));
        CHECK(six_step(6).high == -1);
    }
}
