// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The tests of a motor run on its windings in their own coordinates (phase_motor.hpp), behind three legs that switch and blank.

#include <array>
#include <cmath>
#include <cstddef>

#include "damp/control.hpp"
#include "damp/motor_pack.hpp"
#include "damp/power/modulation.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"
#include "phase_motor.hpp"

using namespace damp;
using motor::EncoderTest;
using motor::FluxTest;
using motor::PMSMModel;
using motor::TestStatus;
using motor::WindingTest;
using test::kPi;

namespace {

constexpr double kTs = 1e-4;
constexpr double kVdc = 24.0;

// Magnets inside the rotor: L_q > L_d
constexpr test::SynchronousCoils<3> kCoils{.R = 0.2, .leakage = 5e-5, .even = 3e-4, .second = -8e-5, .flux = 0.01};

using Machine = test::PhaseMotor<3, test::SynchronousCoils<3>>;

/// The motor, the inverter, and the sensors: one period for each voltage asked for
struct Bench {
    Machine                     motor{.coils = kCoils, .pole_pairs = 7, .J = 2e-5, .B = 2e-5};
    std::array<double, 5>       x{};
    double                      dead_time{0.0};
    double                      friction{0.0}; ///< [N·m], against the shaft's motion
    double                      bias{0.0};     ///< [A] of phase a's sensor
    bool                        open_phase{false};
    bool                        reversed{false};
    double                      encoder_zero{0.0}; ///< [turns] the encoder's reading at the rotor's electrical angle 0
    power::ThreePhaseVSI<float> vsi{};

    explicit Bench(double angle) : x(motor.with_currents({0, 0, 0}, angle, 0.0)) {}

    [[nodiscard]] ColVec<3, float> currents() const {
        const auto i = motor.currents(x);
        return open_phase ? ColVec{0.0F, static_cast<float>(i[1]), static_cast<float>(-i[1])}
                          : ColVec{static_cast<float>(i[0] + bias), static_cast<float>(i[1]), static_cast<float>(i[2])};
    }
    [[nodiscard]] TurnPhase<float> encoder() const {
        const double turns = x[3] / (2 * kPi);
        return TurnPhase<double>{(reversed ? -turns : turns) + encoder_zero}.as<float>();
    }
    [[nodiscard]] float v_max() const { return vsi.vmax(static_cast<float>(kVdc)); }

    void apply(const AlphaBeta<float>& v) {
        const auto d = vsi.modulate(v, {.v_dc = static_cast<float>(kVdc)}).duties;
        motor.load = friction * std::tanh(x[4] / 0.5);
        x = test::pwm_period(motor, x, {static_cast<double>(d[0]), static_cast<double>(d[1]), static_cast<double>(d[2])}, kVdc, dead_time, kTs);
    }
};

constexpr motor::WindingTestSpec<float> kWinding{.current = 4.0F, .ripple = 1.0F, .voltage = 3.0F};

motor::WindingTestResult<float> measure_winding(Bench& bench, const motor::WindingTestSpec<float>& spec = kWinding) {
    WindingTest<float> winding{spec, static_cast<float>(kTs)};
    for (int k = 0; k < 20000 && !winding.done(); ++k) {
        bench.apply(winding.step(clarke_transform(bench.currents()), bench.v_max()));
    }
    return winding.result();
}

// What the winding's test found, near enough: the encoder's test starts from it
constexpr PMSMModel<float> kFound{.R = 0.2F, .Ld = 3.8e-4F, .Lq = 6.2e-4F, .lambda = 0.0F, .pole_pairs = 1};

motor::EncoderTestResult<float> measure_encoder(Bench& bench, const motor::EncoderTestSpec<float>& spec = {.current = 4.0F, .frequency = 2.0F}) {
    EncoderTest<float> encoder{kFound, spec, static_cast<float>(kTs)};
    for (int k = 0; k < 200000 && !encoder.done(); ++k) {
        bench.apply(encoder.step(clarke_transform(bench.currents()), bench.encoder(), bench.v_max()));
    }
    return encoder.result();
}

double apart(TurnPhase<float> a, double turns) { return std::abs(a.as<double>() - TurnPhase<double>{turns}); }

} // namespace

TEST_SUITE("Motor commissioning") {
    TEST_CASE("the winding's test finds R, L_d, and L_q from any angle, past a dead time and a sensor's offset") {
        for (const double angle : {0.0, 0.2, 0.43, -0.3}) { // of the shaft [rad]: the rotor first turns onto phase a
            for (const bool errors : {false, true}) {
                CAPTURE(angle);
                CAPTURE(errors);
                Bench bench{angle};
                bench.dead_time = errors ? 1e-6 : 0.0;
                bench.bias = errors ? 0.05 : 0.0;
                const auto found = measure_winding(bench);
                REQUIRE(found.status == TestStatus::ok);
                CHECK(static_cast<double>(found.R) == doctest::Approx(kCoils.R).epsilon(0.03));
                CHECK(static_cast<double>(found.Ld) == doctest::Approx(kCoils.Ld()).epsilon(0.02));
                CHECK(static_cast<double>(found.Lq) == doctest::Approx(kCoils.Lq()).epsilon(0.02));
                CHECK(found.fit > 0.95F);
                CHECK(std::abs(bench.x[4]) < 2.0); // the shaft is still
            }
        }
    }

    TEST_CASE("the winding's test says why it stopped") {
        Bench open{0.0};
        open.open_phase = true;
        CHECK(measure_winding(open).status != TestStatus::ok);

        Bench too_much{0.0};
        CHECK(measure_winding(too_much, {.current = 4.0F, .ripple = 0.2F, .voltage = 12.0F}).status == TestStatus::overcurrent); // 2 A a tick, into a band of 0.2 A

        Bench too_little{0.0};
        CHECK(measure_winding(too_little, {.current = 4.0F, .ripple = 1.0F, .voltage = 0.3F}).status == TestStatus::no_response); // R·i is 0.8 V

        WindingTest<float> lost{kWinding, static_cast<float>(kTs)};
        CHECK(lost.step({test::runtime_nan<float>(), 0.0F}, 10.0F).alpha == 0.0F);
        CHECK(lost.result().status == TestStatus::no_response);
        lost.reset();
        CHECK(lost.result().status == TestStatus::running);

        for (const auto& bad : {motor::WindingTestSpec<float>{}, motor::WindingTestSpec<float>{.current = 1.0F, .ripple = 2.0F, .voltage = 3.0F}}) {
            WindingTest<float> refused{bad, static_cast<float>(kTs)};
            CHECK(refused.done());
            CHECK(refused.result().status == TestStatus::refused);
        }
        CHECK(WindingTest<float>{kWinding, 0.0F}.result().status == TestStatus::refused);
    }

    TEST_CASE("the encoder's test finds its direction, the pole pairs, and the offset, and friction cancels") {
        for (const bool reversed : {false, true}) {
            for (const double zero : {0.0, 0.37, -0.61}) {
                CAPTURE(reversed);
                CAPTURE(zero);
                Bench bench{0.3};
                bench.reversed = reversed;
                bench.encoder_zero = zero;
                bench.friction = 0.02; // a fifth of what the current holds with
                const auto found = measure_encoder(bench);
                REQUIRE(found.status == TestStatus::ok);
                CHECK(found.reversed == reversed);
                CHECK(found.pole_pairs == 7);
                // The angle from a reading is the rotor's, anywhere
                for (const double shaft : {0.0, 0.21, 0.77}) {
                    const double reading = (reversed ? -shaft : shaft) + zero;
                    CHECK(360.0 * apart(found.electrical(TurnPhase<double>{reading}.as<float>()), 7.0 * shaft) < 1.0);
                }
            }
        }
    }

    TEST_CASE("the encoder's test says why it stopped") {
        struct Stuck : Bench {
            using Bench::Bench;
        } stuck{0.0};
        stuck.motor.J = 1e6; // the rotor does not move
        CHECK(measure_encoder(stuck).status == TestStatus::no_response);

        Bench few{0.3};
        CHECK(measure_encoder(few, {.current = 4.0F, .frequency = 2.0F, .max_pole_pairs = 5}).status != TestStatus::ok);

        EncoderTest<float> refused{kFound, {.current = 4.0F, .turns = 0.5F}, static_cast<float>(kTs)};
        CHECK(refused.result().status == TestStatus::refused);
        EncoderTest<float> no_motor{PMSMModel<float>{}, {.current = 4.0F}, static_cast<float>(kTs)};
        CHECK(no_motor.result().status == TestStatus::refused);
    }

    TEST_CASE("the flux comes from a spin under a speed loop, and the three results make a drive") {
        Bench bench{0.3};
        bench.dead_time = 1e-6;
        bench.friction = 0.01;
        bench.encoder_zero = 0.2;
        const auto winding = measure_winding(bench);
        const auto encoder = measure_encoder(bench);
        REQUIRE(winding.success);
        REQUIRE(encoder.success);
        PMSMModel<float> found{.R = winding.R, .Ld = winding.Ld, .Lq = winding.Lq, .lambda = 0.0F, .pole_pairs = encoder.pole_pairs};

        motor::FOController foc{design::foc(found, static_cast<float>(kTs), {.bandwidth = 1500.0F})};
        PIController        speed_loop{design::pid(design::Parallel{.Kp = 0.5F, .Ki = 5.0F}, static_cast<float>(kTs), design::ActuatorLimits{.lower = -8.0F, .upper = 8.0F})};
        FluxTest<float>     test{found, {.speed = 20.0F}, static_cast<float>(kTs)};
        REQUIRE_FALSE(test.done());
        float speed_ref = 0.0F;
        for (int k = 0; k < 100000 && !test.done(); ++k) {
            const auto  i_abc = bench.currents();
            const auto  at = sincos_turns(encoder.electrical(bench.encoder()));
            const auto  i = clarke_park_transform(i_abc, at);
            const float speed = static_cast<float>(bench.x[4] / (2 * kPi));
            speed_ref = test.step(foc.last_command(), i, speed);
            const auto v = foc.step({.d = 0.0F, .q = speed_loop.step(speed_ref, speed)}, i, speed, bench.v_max());
            bench.apply(inverse_park_transform(v, at));
        }
        const auto flux = test.result();
        REQUIRE(flux.status == TestStatus::ok);
        CHECK(static_cast<double>(flux.lambda) == doctest::Approx(kCoils.flux).epsilon(0.03));
        CHECK(flux.fit > 0.95F);
        CHECK(test.step({}, {}, 0.0F) == 0.0F);

        // A speed that is never reached
        FluxTest<float> stalled{found, {.speed = 20.0F}, static_cast<float>(kTs)};
        for (int k = 0; k < 100000 && !stalled.done(); ++k) {
            (void)stalled.step({}, {}, 0.0F);
        }
        CHECK(stalled.result().status == TestStatus::no_response);
        CHECK(FluxTest<float>{found, {}, static_cast<float>(kTs)}.result().status == TestStatus::refused);
    }

    TEST_CASE("a test's ticks constant-evaluate") {
        static_assert([] {
            WindingTest<double> winding{{.current = 4.0, .ripple = 1.0, .voltage = 3.0}, 1e-4};
            const auto          v = winding.step({0.0, 0.0}, 12.0);
            return v.alpha == 3.0 && v.beta == 0.0 && !winding.done();
        }());
    }
}
