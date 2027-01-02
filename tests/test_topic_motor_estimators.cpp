// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The example on the site's page of the topic "Motor estimators": tools/gen_site.py shows the lines
// between the markers, and the checks after them hold what its comments say, on the motor's own windings.

#include <algorithm>
#include <cmath>

#include "damp/control.hpp"
#include "damp/motor/flux_observer.hpp"
#include "damp/motor/foc.hpp"
#include "damp/motor/mechanical_load.hpp"
#include "damp/motor/pmsm.hpp"
#include "damp/power/modulation.hpp"
#include "doctest.h"
#include "phase_motor.hpp"

using namespace damp;

namespace {

// [example]
// A drive without a sensor, above 12 turns/s: there the electrical speed is the observer's bandwidth, 300 rad/s
constexpr double           kTs = 1e-4; // [s]
constexpr motor::PMSMModel kMotor{.R = 0.1, .Ld = 0.2e-3, .Lq = 0.2e-3, .lambda = 0.01, .pole_pairs = 4};
constexpr auto             kMotorF = kMotor.as<float>();

static constexpr auto                  kObserver = design::flux_observer(kMotor, kTs, {.flux_bandwidth = 300.0, .omega_n = 400.0});
static constinit Law<kObserver, float> observer;

constexpr power::ThreePhaseVSI<float> kInverter{.dead_time = {.duration = 1e-6f, .pwm_frequency = 1e4f, .current_band = 1.0f}};
constexpr auto                        kLoop = motor::current_loop_pi(kMotor.Ld, kMotor.R, 2000.0, kTs);
constinit motor::FOController<float>  foc{{kMotorF.Ld, kMotorF.Lq}, kMotorF.R, kMotorF.lambda, kLoop, kLoop};
constinit AlphaBeta<float>            v_applied{}; // over the period that ends at the tick

// Each tick: the current asked for, the phase currents, and the bus. The duties for the period that starts now come back.
ColVec<3, float> current_tick(const DirectQuadrature<float>& i_ref, const ColVec<3, float>& i_abc, float v_dc) {
    const auto  theta = observer.step(v_applied, clarke_transform(i_abc));
    const float omega = kMotorF.omega_e(observer.speed());
    const auto  v = foc.step(i_ref, clarke_park_transform(i_abc, theta), omega, static_cast<float>(kTs), kInverter.vmax(v_dc)).Vdq;

    // The voltage is the mean of the coming period, so it points to where the rotor is in the middle of it
    const auto middle = observer.phase_after(static_cast<float>(0.5 * kTs));
    const auto pwm = kInverter.modulate(inverse_park_transform(v, middle), {.i_abc = i_abc, .v_dc = v_dc});
    v_applied = pwm.v_sat;
    return pwm.duties;
}

// The shaft's position, speed, and load torque from an encoder, for a speed or a position loop
constexpr motor::RigidLoad kShaft{.J = 2e-4, .B = 1e-4};
static constexpr auto      kFilter = design::kalman(
    kShaft.to_state_space(), kTs, design::KalmanNoise{.Q = diag(0.0, 1e-2), .R = 1e-9}, design::InputDisturbance{.walk = 0.1}
);
static constinit Law<kFilter, float> filter;
constinit MultiTurn<float>           position{};

// Each tick: the torque that the currents make [N·m], and the encoder's reading
void shaft_tick(float torque, TurnPhase<float> encoder) {
    filter.predict(ColVec{torque});
    filter.update(ColVec{encoder - position.phase()});
    position += motor::take_position(filter);
}
// [end]

} // namespace

TEST_SUITE("Topic: motor estimators") {
    TEST_CASE("the drive holds its current on the observer's angle, and the filter finds the load torque") {
        test::PhaseMotor<3, test::SynchronousCoils<3>> plant{
            .coils = {.R = 0.1, .leakage = 2e-5, .even = 1.2e-4, .second = 0.0, .flux = 0.01},
            .pole_pairs = 4,
            .J = 2e-4,
            .B = 1e-4,
            .load = 0.25
        };
        auto x = plant.with_currents({0, 0, 0}, 0.0, 2 * test::kPi * 20);
        REQUIRE(observer.reset(TurnPhase<float>{}, 20.0F)); // from an open-loop start
        REQUIRE(filter.set_state(ColVec{0.0F, 20.0F, 0.0F}));
        double angle = 0;
        double apart = 0;
        double current = 0;
        for (int k = 0; k < 5000; ++k) {
            const auto   i = plant.currents(x);
            const ColVec i_abc{static_cast<float>(i[0]), static_cast<float>(i[1]), static_cast<float>(i[2])};
            const double turns = x[3] / (2 * test::kPi);
            const auto   duties = current_tick({.d = 0.0F, .q = 5.0F}, i_abc, 24.0F);
            const auto   i_dq = clarke_park_transform(i_abc, TurnPhase<double>{4 * turns}.as<float>());
            shaft_tick(kMotorF.torque(i_dq), TurnPhase<double>{turns}.as<float>());
            angle = (k < 1000) ? 0 : std::max(angle, std::abs(observer.phase().as<double>() - TurnPhase<double>{4 * turns}));
            current = static_cast<double>(i_dq.q);
            apart = (k < 1000) ? 0 : std::max(apart, std::abs(position.as<double>().turns() - turns));
            x = test::pwm_period(plant, x, {static_cast<double>(duties[0]), static_cast<double>(duties[1]), static_cast<double>(duties[2])}, 24.0, 1e-6, kTs);
        }
        CHECK(360 * angle < 0.5);
        CHECK(apart < 1e-5);
        CHECK(current == doctest::Approx(5.0).epsilon(0.01));
        CHECK(static_cast<double>(observer.speed()) == doctest::Approx(x[4] / (2 * test::kPi)).epsilon(2e-3));
        CHECK(static_cast<double>(filter.disturbance_estimate()) == doctest::Approx(-0.25).epsilon(0.01));
    }
}
