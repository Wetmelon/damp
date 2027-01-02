// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_cogging.cpp
 * @brief The cogging table and its calibration (#472), on a shaft with a known cogging torque, dry friction, and a load, held by a speed loop.
 */

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

#include "damp/control.hpp"
#include "damp/motor/cogging.hpp"
#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"
#include "phase_motor.hpp"

using namespace damp;
using namespace damp::motor;
using test::kPi;

namespace {

constexpr size_t kBins = 360;
constexpr double kFriction = 0.01; // [N·m]
constexpr double kLoad = 0.015;    // [N·m]
constexpr double kJ = 1e-4;        // [kg·m²]

/// What the magnets take from the shaft's torque at a position [turns]: 24 and 48 periods a turn
double cogging_at(double position) { return (0.03 * std::sin((2 * kPi * 24 * position) + 0.5)) + (0.006 * std::sin(2 * kPi * 48 * position)); }

/// The shaft under a speed loop: one run at a speed, the torque of each tick seen by @p each
struct Shaft {
    std::array<double, 2> x{0.123, 0.0}; ///< [turns], [turns/s]

    template<typename Law, typename Each>
    void run(Law& law, const CoggingTable<kBins>& feedforward, float speed, double span, const Each& each) {
        constexpr double kTs = 1e-3;
        for (int k = 0; k < static_cast<int>(span / kTs); ++k) {
            const auto  angle = TurnPhase{static_cast<float>(x[0] - std::floor(x[0]))};
            const float torque = law.step(speed, static_cast<float>(x[1])) + feedforward(angle);
            const auto  f = [&](double /*t*/, const std::array<double, 2>& z) {
                const double friction = kFriction * std::tanh(z[1] / 1e-3);
                return std::array<double, 2>{z[1], (static_cast<double>(torque) - cogging_at(z[0]) - friction - kLoad) / (2 * kPi * kJ)};
            };
            for (int j = 0; j < 10; ++j) {
                x = test::rk4(f, 0.0, x, kTs / 10);
            }
            each(angle, torque);
        }
    }
};

constexpr bool measured_at_compile_time() {
    CoggingCalibration<4, double> calibration{};
    for (uint32_t k = 0; k < 4; ++k) { // 1 in the first bin, −1 in the third, a load of 2, and a friction of 0.5
        const auto   angle = TurnPhase<double>::from_count((k << 30U) + 5U);
        const double torque = (k == 0 ? 1.0 : (k == 2 ? -1.0 : 0.0)) + 2.0;
        calibration.record(angle, 0.5, torque + 0.5);
        calibration.record(angle, -0.5, torque - 0.5);
    }
    const auto found = calibration.result();
    return found && found.friction == 0.5 && found.table.torque[0] == 1.0 && found.table.torque[1] == 0.0 && found.table.torque[2] == -1.0
        && found.table(TurnPhase{0.125}) == 1.0 && found.table(TurnPhase{0.25}) == 0.5 && found.table(TurnPhase{0.0}) == 0.5;
}
static_assert(measured_at_compile_time());

} // namespace

TEST_SUITE("Cogging") {

    TEST_CASE("the calibration finds the cogging beside a friction and a load, and its table takes the ripple out of the speed") {
        static constexpr auto kLoop = design::pid(
            TransferFunction{.num = {1.0 / (2 * 3.14159265358979323846 * kJ)}, .den = {1.0, 0.0}}, 1e-3, design::LoopShape{.crossover = 150.0, .mode = PIDMode::PI}
        );
        static_assert(kLoop.success);
        PIController              law{kLoop.as<float>()};
        Shaft                     shaft{};
        CoggingCalibration<kBins> calibration{};
        const CoggingTable<kBins> off{};
        const auto                nothing = [](TurnPhase<float> /*angle*/, float /*torque*/) {};
        CHECK_FALSE(calibration.result().success);
        for (const float speed : {0.1F, -0.1F}) {
            shaft.run(law, off, speed, 1.0, nothing);                                                                                  // settles
            shaft.run(law, off, speed, 30.0, [&](TurnPhase<float> angle, float torque) { calibration.record(angle, speed, torque); }); // 3 turns
        }
        const auto found = calibration.result();
        REQUIRE(found.success);
        CHECK(found.friction == doctest::Approx(kFriction).epsilon(0.03));
        double error = 0;
        double size = 0;
        for (int k = 0; k < 5000; ++k) {
            const double position = k / 5000.0;
            error += std::pow(static_cast<double>(found.table(TurnPhase{static_cast<float>(position)})) - cogging_at(position), 2);
            size += std::pow(cogging_at(position), 2);
        }
        CHECK(std::sqrt(error / size) < 0.06);

        // The speed's ripple at 1 turn/s, with the feedforward and without
        const auto ripple = [&](const CoggingTable<kBins>& table) {
            shaft.run(law, table, 1.0F, 1.0, nothing);
            double worst = 0;
            shaft.run(law, table, 1.0F, 2.0, [&](TurnPhase<float> /*angle*/, float /*torque*/) { worst = damp::max(worst, std::abs(shaft.x[1] - 1.0)); });
            return worst;
        };
        const double without = ripple(off);
        const double with = ripple(found.table);
        CAPTURE(without);
        CHECK(with < without / 8);
    }

    TEST_CASE_TEMPLATE("the table is its bins' middles, joined by lines, and across the turn's end", T, float, double) {
        CoggingTable<5, T> table{.torque = {T{1}, T{2}, T{4}, T{2}, T{-3}}};
        for (size_t k = 0; k < 5; ++k) {
            const double middle = (static_cast<double>(k) + 0.5) / 5;
            const double next = static_cast<double>(table.torque[(k + 1) % 5]);
            const double here = static_cast<double>(table.torque[k]);
            CHECK(static_cast<double>(table(TurnPhase{static_cast<T>(middle)})) == doctest::Approx(here).epsilon(1e-5));
            CHECK(static_cast<double>(table(TurnPhase{static_cast<T>(middle + 0.05)})) == doctest::Approx(here + (0.25 * (next - here))).epsilon(1e-5));
        }
        CHECK(table.template as<double>().torque[2] == 4.0);
        CHECK(CoggingTable<5, T>{}(TurnPhase{static_cast<T>(0.3)}) == T{0});
    }

    TEST_CASE("a torque that is not finite, and a shaft at rest, are not taken") {
        CoggingCalibration<2, float> calibration{};
        const auto                   low = TurnPhase{0.1F};
        const auto                   high = TurnPhase{0.6F};
        calibration.record(low, 1.0F, test::runtime_nan<float>());
        calibration.record(low, 0.0F, 1.0F);
        calibration.record(low, -1.0F, 1.0F);
        calibration.record(high, 1.0F, 3.0F);
        calibration.record(high, -1.0F, 3.0F);
        CHECK(calibration.result().status == design::DesignStatus::not_converged); // no reading of the first bin, forward
        calibration.record(low, 1.0F, 1.0F);
        const auto found = calibration.result();
        CHECK(found.status == design::DesignStatus::ok);
        CHECK(found.table.torque[0] == -1.0F);
        calibration.reset();
        CHECK_FALSE(calibration.result().success);
    }
}
