// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The example on the site's page of the topic "Motor currents": tools/gen_site.py shows the lines
// between the markers, and the checks after them hold what its comments say, on the motor's own equations.

#include <array>

#include "damp/control.hpp"
#include "damp/motor/foc.hpp"
#include "damp/motor/pmsm.hpp"
#include "damp/power/modulation.hpp"
#include "doctest.h"
#include "phase_motor.hpp"

using namespace damp;

namespace {

// [example]
// The torque of an interior-magnet motor on a 48 V battery, at every speed
constexpr double           kTs = 1e-4; // [s]
constexpr motor::PMSMModel kMotor{.R = 0.02, .Ld = 0.2e-3, .Lq = 0.5e-3, .lambda = 0.03, .pole_pairs = 4};
constexpr auto             kMotorF = kMotor.as<float>();

constexpr float            kIMax = 120.0f;                            // [A] of the inverter
constexpr Bounds<1, float> kBattery{.lower = -20.0f, .upper = 60.0f}; // [A] taken back, and given

// The current loops, at 1500 rad/s
constinit motor::FOController<float> foc{
    {kMotorF.Ld, kMotorF.Lq},
    kMotorF.R,
    kMotorF.lambda,
    motor::current_loop_pi(kMotor.Ld, kMotor.R, 1500.0, kTs),
    motor::current_loop_pi(kMotor.Lq, kMotor.R, 1500.0, kTs)
};

// Takes up what the model has wrong above the base speed: plans with less voltage while the current loop asks for too much
static constexpr auto              kTrim = design::pid(design::Parallel{.Kp = 0.0, .Ki = 200.0}, kTs, design::ActuatorLimits{.lower = -5.0, .upper = 0.0});
static constinit Law<kTrim, float> trim;

constexpr power::ThreePhaseVSI<float> kInverter{};
constinit DirectQuadrature<float>     v{}; // the last voltage

// Each tick: the torque asked for [N·m], the phase currents, the shaft's angle, and its speed in turns/s. The torque made comes back.
float torque_tick(float torque, const ColVec<3, float>& i_abc, TurnPhase<float> shaft, float speed, float v_dc, ColVec<3, float>& duties) {
    const auto  at = sincos_turns(shaft.electrical(kMotorF.pole_pairs));
    const auto  i = clarke_park_transform(i_abc, at);
    const float v_max = kInverter.vmax(v_dc);

    const float v_plan = 0.95f * v_max;
    const float i_bus = motor::bus_current_ceiling(i.abs(), kMotorF.power(v, i), kMotorF.copper_loss(i), v_dc, kBattery);
    const auto  ref = kMotorF.current_reference(torque, speed, {.v_max = v_plan + trim.step(v_plan, v.abs()), .i_max = min(kIMax, i_bus)});

    v = foc.step(ref.i, i, kMotorF.omega_e(speed), static_cast<float>(kTs), v_max).Vdq;
    duties = kInverter.modulate(inverse_park_transform(v, at), {.v_dc = v_dc}).duties;
    return ref.torque; // for the back_calculate of a speed loop
}

// At design time: the speed up to which the motor has all of its torque
constexpr double kBaseSpeed = kMotor.base_speed(kMotor.mtpa_at_current(120.0), 0.95 * 48.0 / numbers::sqrt3_v<double>); // [turns/s]
// [end]

} // namespace

TEST_CASE("Topic example: Motor currents") {
    CHECK(kBaseSpeed == doctest::Approx(17.5).epsilon(0.05));
    // On a motor with 5 % more flux than the model's, at a held speed, the duties averaged over each period
    auto real = kMotor;
    real.lambda *= 1.05;
    real.J = 1.0;
    struct Case {
        double speed;
        float  torque;
        double made;  ///< [N·m], of the model's: the torque asked for, or what the battery leaves
        double i_bus; ///< [A], 0 where it does not bind
    };
    for (const Case& at : {Case{10.0, 15.0F, 15.0, 0.0}, Case{40.0, 5.0F, 5.0, 0.0}, Case{30.0, 30.0F, 0.0, 60.0}, Case{30.0, -30.0F, 0.0, -20.0}}) {
        CAPTURE(at.speed);
        CAPTURE(at.torque);
        foc.reset();
        trim.reset();
        v = {};
        std::array<double, 2> i{};
        double                position = 0.0;
        double                bus = 0.0;
        float                 made = 0.0F;
        for (int k = 0; k < 5000; ++k) { // 0.5 s
            const auto       theta = TurnPhase{position}.electrical(4);
            const auto       phases = inverse_park_clarke_transform(DirectQuadrature<double>{i[0], i[1]}, theta);
            ColVec<3, float> duties{};
            made = torque_tick(at.torque, damp::as<float>(phases), TurnPhase{static_cast<float>(position)}, static_cast<float>(at.speed), 48.0F, duties);
            // The phases' voltages from the duties, in the rotor's frame as it was when the tick read it
            const auto applied = clarke_park_transform(ColVec<3>{damp::as<double>(duties) * 48.0}, theta);
            i = test::rk4([&](double /*t*/, const std::array<double, 2>& z) {
                const auto dx = real(ColVec{z[0], z[1], at.speed}, ColVec{applied.d, applied.q});
                return std::array<double, 2>{dx[0], dx[1]};
            }, 0.0, i, kTs);
            position += at.speed * kTs;
            position -= damp::floor(position);
            bus = real.power(applied, {i[0], i[1]}) / 48.0;
        }
        const double torque = real.torque({i[0], i[1]});
        if (at.i_bus == 0.0) {
            CHECK(static_cast<double>(made) == doctest::Approx(at.made));
            CHECK(torque == doctest::Approx(at.made).epsilon(0.06)); // the flux's 5 %
        } else {
            CHECK(bus == doctest::Approx(at.i_bus).epsilon(0.03));
        }
        CHECK(v.abs() <= kInverter.vmax(48.0F) * 1.0001F);
    }
}
