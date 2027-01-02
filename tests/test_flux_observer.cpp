// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_flux_observer.cpp
 * @brief The flux observer on a synchronous motor in the coordinates of its windings (phase_motor.hpp), whose equations it does not
 *        share, with field-oriented control on its angle and switched legs that blank
 *
 * Its contract as an estimator is here too, with the numbers of test_estimator_contract.cpp. It takes no operating point (4).
 */

#include <algorithm>
#include <array>
#include <cmath>

#include "damp/design/status.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/math/transforms.hpp"
#include "damp/math/turns.hpp"
#include "damp/motor/flux_observer.hpp"
#include "damp/motor/foc.hpp"
#include "damp/motor/mechanical_load.hpp"
#include "damp/motor/pmsm.hpp"
#include "damp/power/modulation.hpp"
#include "nonfinite.hpp"
#include "phase_motor.hpp"
#include "ulps.hpp"

// clang-format off
#include "doctest.h"
// clang-format on

using namespace damp;
using test::kPi;

namespace {

constexpr double kTs = 1e-4;

// A motor of 4 pole pairs by its windings, and what a dq model calls it
constexpr test::SynchronousCoils<3> kSurface{.R = 0.1, .leakage = 2e-5, .even = 1.2e-4, .second = 0.0, .flux = 0.01};
constexpr test::SynchronousCoils<3> kInterior{.R = 0.1, .leakage = 2e-5, .even = 2.2e-4, .second = -1.0e-4, .flux = 0.01};

constexpr motor::PMSMModel<double> model_of(const test::SynchronousCoils<3>& c) {
    return {.R = c.R, .Ld = c.Ld(), .Lq = c.Lq(), .lambda = c.flux, .pole_pairs = 4};
}

constexpr auto kSurfaceObserver = design::flux_observer(model_of(kSurface), kTs, {.flux_bandwidth = 300.0, .omega_n = 400.0});
constexpr auto kInteriorObserver = design::flux_observer(model_of(kInterior), kTs, {.flux_bandwidth = 300.0, .omega_n = 400.0});
static_assert(kSurfaceObserver.success && kInteriorObserver.success);

// The largest error of the angle [degrees] over the last 0.1 s of 0.2 s, from an electrical angle the observer does not know. The
// speed [turns/s] is held, and the voltage is the one that keeps the current i, with its step over a period taken at the middle
template<typename Observer>
double locked_error(Observer observer, const test::SynchronousCoils<3>& coils, double speed, double start, DirectQuadrature<double> i) {
    test::PhaseMotor<3, test::SynchronousCoils<3>> motor{.coils = coils, .pole_pairs = 4, .J = 1e9};
    const auto                                     model = model_of(coils);
    const auto                                     v = model.voltage(i, speed);
    const auto                                     abc = inverse_clarke_transform(inverse_park_transform(i, 2 * kPi * start));
    auto                                           x = motor.with_currents({abc[0], abc[1], abc[2]}, 2 * kPi * start / 4, 2 * kPi * speed);
    double                                         worst = 0;
    for (int k = 0; k < 2000; ++k) {
        const auto v_ab = inverse_park_transform(v, (4 * x[3]) + (model.omega_e(speed) * kTs / 2));
        const auto v_abc = inverse_clarke_transform(v_ab);
        for (int j = 0; j < 10; ++j) {
            x = test::rk4([&](double /*t*/, const auto& z) { return motor.derivative(z, {v_abc[0], v_abc[1], v_abc[2]}); }, 0.0, x, kTs / 10);
        }
        const auto i_abc = motor.currents(x);
        const auto i_ab = clarke_transform(ColVec{i_abc[0], i_abc[1], i_abc[2]});
        const auto theta = observer.step(
            {static_cast<float>(v_ab.alpha), static_cast<float>(v_ab.beta)}, {static_cast<float>(i_ab.alpha), static_cast<float>(i_ab.beta)}
        );
        const double error = theta.template as<double>() - TurnPhase<double>{4 * x[3] / (2 * kPi)};
        worst = std::max(worst, (k > 1000) ? std::abs(360 * error) : 0.0);
    }
    CHECK(static_cast<double>(observer.speed()) == doctest::Approx(speed).epsilon(2e-3));
    return worst;
}

double turned(const TurnPhase<double>& a, double electrical) { return 360 * (a - TurnPhase<double>{electrical / (2 * kPi)}); } // degrees, the short way

constexpr double kVdc = 24.0;
constexpr double kDeadTime = 1e-6; // takes 0.24 V of each leg

// A drive without a sensor: field-oriented control on the observer's angle and speed, and legs that blank
struct Drive {
    test::PhaseMotor<3, test::SynchronousCoils<3>> motor{.coils = kSurface, .pole_pairs = 4, .J = 1e9}; // the shaft's speed is held, but for a J
    std::array<double, 5>                          x{};
    motor::FluxObserver<float>                     observer{};
    motor::FOController<float>                     foc{};
    power::ThreePhaseVSI<float>                    vsi{};
    double                                         dead_time{0};
    bool                                           late{false}; // the PWM applies a command a period after its tick
    DirectQuadrature<float>                        i_ref{};
    double                                         error{0}; // of the angle [degrees], at the last tick

    Drive(const motor::PMSMModel<double>& told, double flux_bandwidth, double speed, DirectQuadrature<float> i, const test::SynchronousCoils<3>& coils = kSurface)
        : observer(damp::as<float>(design::flux_observer(told, kTs, {.flux_bandwidth = flux_bandwidth, .omega_n = 400.0}))), i_ref(i) {
        const auto m = model_of(coils);
        motor.coils = coils;
        foc = {{static_cast<float>(m.Ld), static_cast<float>(m.Lq)}, static_cast<float>(m.R), static_cast<float>(m.lambda), motor::current_loop_pi(m.Ld, m.R, 2000.0, kTs), motor::current_loop_pi(m.Lq, m.R, 2000.0, kTs)};
        x = motor.with_currents({0, 0, 0}, 0.0, 2 * kPi * speed);
        REQUIRE(observer.reset(TurnPhase<float>{}, static_cast<float>(speed)));
    }

    [[nodiscard]] double speed() const { return x[4] / (2 * kPi); }

    void tick() {
        const auto   i = motor.currents(x);
        const ColVec i_abc{static_cast<float>(i[0]), static_cast<float>(i[1]), static_cast<float>(i[2])};
        const auto   theta = observer.step(late ? before_.v_sat : last_.v_sat, clarke_transform(i_abc));
        error = turned(theta.as<double>(), 4 * x[3]);
        const float omega = static_cast<float>(2 * kPi * 4) * observer.speed();
        const auto  v = foc.step(i_ref, clarke_park_transform(i_abc, theta), omega, static_cast<float>(kTs), vsi.vmax(static_cast<float>(kVdc))).Vdq;
        before_ = last_;
        last_ = vsi.modulate(inverse_park_transform(v, observer.phase_after(static_cast<float>(late ? 1.5 * kTs : 0.5 * kTs))), {.i_abc = i_abc, .v_dc = static_cast<float>(kVdc)});
        const auto& d = (late ? before_ : last_).duties;
        x = test::pwm_period(motor, x, {static_cast<double>(d[0]), static_cast<double>(d[1]), static_cast<double>(d[2])}, kVdc, dead_time, kTs);
    }

    // The angle's least and largest error over the last half of n ticks
    struct Range {
        double lower{1e9};
        double upper{-1e9};

        [[nodiscard]] double mean() const { return (lower + upper) / 2; }
        [[nodiscard]] double worst() const { return std::max(-lower, upper); }
    };
    Range settled(int n) {
        Range out{};
        for (int k = 0; k < n; ++k) {
            tick();
            out = (k < n / 2) ? out : Range{std::min(out.lower, error), std::max(out.upper, error)};
        }
        return out;
    }

private:
    power::ThreePhaseVSI<float>::Output before_{.duties = {0.5F, 0.5F, 0.5F}};
    power::ThreePhaseVSI<float>::Output last_{.duties = {0.5F, 0.5F, 0.5F}};
};

// A motor as it is, but for a resistance and a flux that are off by a factor
constexpr motor::PMSMModel<double> told(double R, double lambda, const test::SynchronousCoils<3>& coils = kSurface) {
    auto model = model_of(coils);
    model.R *= R;
    model.lambda *= lambda;
    return model;
}

// What a run from 10 to -10 turns/s under a speed loop does to the angle, the load's torque against a positive speed
struct Reversal {
    double worst{0};     // error of the angle [degrees]
    double at_end{0};    // the same, over the last 0.1 s
    double end_speed{0}; // of the shaft [turns/s]
};
Reversal reverse(Drive drive, double rate, double load) {
    drive.motor.J = 2e-4;
    drive.motor.load = load;
    double    integral = load / 0.06; // the current that carries the load
    const int ticks = static_cast<int>((0.1 + (20 / rate) + 0.5) / kTs);
    Reversal  out{};
    for (int k = 0; k < ticks; ++k) {
        const double wanted = std::clamp(10 - (rate * ((k * kTs) - 0.1)), -10.0, 10.0) - static_cast<double>(drive.observer.speed());
        integral = std::clamp(integral + (6.0 * wanted * kTs), -20.0, 20.0);
        drive.i_ref.q = static_cast<float>(std::clamp((0.3 * wanted) + integral, -20.0, 20.0));
        drive.tick();
        out.worst = std::max(out.worst, std::abs(drive.error));
        out.at_end = (k < ticks - 1000) ? 0 : std::max(out.at_end, std::abs(drive.error));
    }
    out.end_speed = drive.speed();
    return out;
}

// The published observer, x' = v - R i + (gamma/2) (lambda^2 - |eta|^2) eta with eta = x - L i, run finely beside the motor from a start
// 100 degrees off. Returns the largest distance of the runtime's flux from eta, over lambda, and eta's angle from the rotor at the end
struct Beside {
    double apart{0};
    double angle{0};
};
Beside beside_published(const test::SynchronousCoils<3>& coils, double L, DirectQuadrature<double> i, double Ts) {
    constexpr double                               g = 300.0;
    constexpr double                               speed = 20.0;
    test::PhaseMotor<3, test::SynchronousCoils<3>> motor{.coils = coils, .pole_pairs = 4, .J = 1e9};
    const auto                                     model = model_of(coils);
    const double                                   gamma = g / (model.lambda * model.lambda);
    const auto                                     abc = inverse_clarke_transform(AlphaBeta<double>{i.d, i.q});
    const auto                                     at_start = motor.with_currents({abc[0], abc[1], abc[2]}, 0.0, 2 * kPi * speed);
    const double                                   off = 100.0 / 360;
    motor::FluxObserver<double>                    observer{design::flux_observer(model, Ts, {.flux_bandwidth = g, .omega_n = 400.0})};
    REQUIRE(observer.reset(TurnPhase<double>{off}, speed, {i.d, i.q}));
    const AlphaBeta<double> flux = observer.flux();
    std::array<double, 7>   z{at_start[0], at_start[1], at_start[2], at_start[3], at_start[4], flux.alpha + (L * i.d), flux.beta + (L * i.q)};
    const auto              motor_of = [](const auto& s) { return std::array<double, 5>{s[0], s[1], s[2], s[3], s[4]}; };
    const auto              current = [&](const auto& s) { const auto c = motor.currents(motor_of(s)); return clarke_transform(ColVec{c[0], c[1], c[2]}); };
    Beside                  out{};
    for (int k = 0; k < static_cast<int>(0.1 / Ts); ++k) {
        const auto v_ab = inverse_park_transform(model.voltage(i, speed), (4 * z[3]) + (model.omega_e(speed) * Ts / 2));
        const auto v_abc = inverse_clarke_transform(v_ab);
        for (int j = 0; j < 20; ++j) {
            z = test::rk4([&](double /*t*/, const auto& s) {
                const auto   dx = motor.derivative(motor_of(s), {v_abc[0], v_abc[1], v_abc[2]});
                const auto   c = current(s);
                const double ea = s[5] - (L * c.alpha);
                const double eb = s[6] - (L * c.beta);
                const double pull = gamma / 2 * ((model.lambda * model.lambda) - (ea * ea) - (eb * eb));
                return std::array<double, 7>{dx[0], dx[1], dx[2], dx[3], dx[4], v_ab.alpha - (model.R * c.alpha) + (pull * ea), v_ab.beta - (model.R * c.beta) + (pull * eb)};
            }, 0.0, z, Ts / 20);
        }
        const auto c = current(z);
        observer.step(v_ab, c);
        const AlphaBeta<double> eta{z[5] - (L * c.alpha), z[6] - (L * c.beta)};
        out.apart = std::max(out.apart, std::hypot(observer.flux().alpha - eta.alpha, observer.flux().beta - eta.beta) / model.lambda);
        out.angle = turned(TurnPhase<double>{std::atan2(eta.beta, eta.alpha) / (2 * kPi)}, 4 * z[3]);
    }
    return out;
}

} // namespace

TEST_SUITE("Motor: flux observer") {
    TEST_CASE("it finds the angle and the speed from any start, either way, with and without saliency") {
        for (const double speed : {20.0, 50.0, -50.0}) {
            for (const double start : {0.0, 0.2, 0.45, 0.7}) {
                CHECK(locked_error(Law<kSurfaceObserver, float>{}, kSurface, speed, start, {.d = 0.0, .q = 10.0}) < 0.1);
                CHECK(locked_error(Law<kInteriorObserver, float>{}, kInterior, speed, start, {.d = -8.0, .q = 10.0}) < 0.1);
            }
        }
    }

    TEST_CASE("on a surface-magnet motor it is the observer of Lee et al., which a salient motor needs the active flux for") {
        // The runtime's step splits the correction from the model, so the two part by O(Ts) while the start's 100 degrees go
        for (const double i_d : {0.0, -8.0}) {
            const auto at_10_khz = beside_published(kSurface, model_of(kSurface).Ld, {.d = i_d, .q = 10.0}, 1e-4);
            const auto at_20_khz = beside_published(kSurface, model_of(kSurface).Ld, {.d = i_d, .q = 10.0}, 5e-5);
            CHECK(at_10_khz.apart < 0.02);
            CHECK(at_20_khz.apart < 0.55 * at_10_khz.apart);
            CHECK(std::abs(at_20_khz.angle) < 0.01);
        }
        // Its equations with either inductance of a salient motor miss the angle, which the runtime finds (the next case)
        CHECK(beside_published(kInterior, model_of(kInterior).Lq, {.d = -8.0, .q = 10.0}, 1e-4).angle > 8.0);
        CHECK(beside_published(kInterior, model_of(kInterior).Ld, {.d = -8.0, .q = 10.0}, 1e-4).angle > 17.0);
    }

    TEST_CASE("field-oriented control runs on its angle, with the voltage of the tick before or, a PWM period late, of the one before that") {
        for (const bool late : {false, true}) {
            Drive surface{model_of(kSurface), 300.0, 50.0, {.d = 0.0F, .q = 10.0F}};
            Drive interior{model_of(kInterior), 300.0, 50.0, {.d = -8.0F, .q = 10.0F}, kInterior};
            surface.late = interior.late = late;
            CHECK(surface.settled(3000).worst() < 0.05);
            CHECK(interior.settled(3000).worst() < 0.05);
        }
    }

    TEST_CASE("an error of the model moves the angle by what the design's page says") {
        // At 20 turns/s, omega = 503 rad/s, with g = 300 rad/s and 10 A: the page's table in degrees
        const double omega = 2 * kPi * 4 * 20;
        const auto   rule = [&](double share_of_back_emf) { return 180 / kPi * (300 / omega) * share_of_back_emf; };
        const double drop = 0.2 * kSurface.R * 10 / (omega * kSurface.flux);
        CHECK(Drive{told(1.2, 1.0), 300.0, 20.0, {.d = 0.0F, .q = 10.0F}}.settled(3000).mean() == doctest::Approx(-rule(drop)).epsilon(0.1));
        CHECK(Drive{told(0.8, 1.0), 300.0, 20.0, {.d = 0.0F, .q = 10.0F}}.settled(3000).mean() == doctest::Approx(rule(drop)).epsilon(0.1));
        CHECK(Drive{told(1.0, 1.2), 300.0, 20.0, {.d = 0.0F, .q = 10.0F}}.settled(3000).mean() == doctest::Approx(-rule(0.2)).epsilon(0.35));
        CHECK(Drive{told(1.0, 0.8), 300.0, 20.0, {.d = 0.0F, .q = 10.0F}}.settled(3000).mean() == doctest::Approx(rule(0.2)).epsilon(0.35));

        // Three legs that each lose 0.24 V against their current's sign lose 4/pi of it along the current
        Drive blanking{model_of(kSurface), 300.0, 20.0, {.d = 0.0F, .q = 10.0F}};
        blanking.dead_time = kDeadTime;
        Drive compensated = blanking;
        compensated.vsi.dead_time = {.duration = 1e-6F, .pwm_frequency = 1e4F, .current_band = 1.0F};
        const double lost = 4 / kPi * kVdc * kDeadTime / kTs / (omega * kSurface.flux);
        CHECK(blanking.settled(3000).mean() == doctest::Approx(rule(lost)).epsilon(0.15));
        CHECK(std::abs(compensated.settled(3000).mean()) < 0.1 * rule(lost));
    }

    TEST_CASE("at the speed omega = g it holds the angle against a fifth of the back-EMF, or a flux 30 % off, and not against half") {
        const double speed = 300.0 / (2 * kPi * 4);
        const double fifth = 0.2 * 300.0 * kSurface.flux / (10 * kSurface.R); // of the back-EMF, as a share of R at 10 A
        const auto   spread = [&](double R, double lambda) {
            const auto range = Drive{told(R, lambda), 300.0, speed, {.d = 0.0F, .q = 10.0F}}.settled(8000);
            return range.upper - range.lower;
        };
        for (const double lambda : {0.7, 1.3}) {
            CHECK(spread(1.0, lambda) < 3.0);
        }
        CHECK(spread(1 + fifth, 1.0) < 3.0);
        CHECK(spread(1 - fifth, 1.0) < 3.0);
        CHECK(spread(1 + (2.5 * fifth), 1.0) > 90.0);
        CHECK(spread(1.0, 1.5) > 60.0);
    }

    TEST_CASE("at standstill an error of the voltage turns the angle away at dV / lambda") {
        for (const double R : {0.8, 1.2}) {
            Drive  drive{told(R, 1.0), 100.0, 0.0, {.d = 0.0F, .q = 10.0F}};
            double turns = 0;
            double before = 0;
            for (int k = 0; k < 5000; ++k) {
                drive.tick();
                turns += TurnPhase<double>{drive.error / 360} - TurnPhase<double>{before / 360};
                before = drive.error;
            }
            CHECK(2 * kPi * turns / (5000 * kTs) == doctest::Approx((1 - R) * kSurface.R * 10 / kSurface.flux).epsilon(0.02));
            CHECK(std::abs(static_cast<double>(drive.observer.speed())) > 0.5); // and it takes the drift for a speed
        }
        CHECK(Drive{model_of(kSurface), 100.0, 0.0, {.d = 0.0F, .q = 10.0F}}.settled(3000).worst() < 0.1);
    }

    TEST_CASE("a slow reversal under load keeps the angle only where the voltage is known") {
        Drive known{model_of(kSurface), 100.0, 10.0, {}};
        known.dead_time = kDeadTime;
        Drive blanking = known;
        known.vsi.dead_time = {.duration = 1e-6F, .pwm_frequency = 1e4F, .current_band = 1.0F};
        for (const double load : {0.4, -0.4}) { // 6.7 A
            CHECK(reverse(known, 30.0, load).worst < 2.0);
        }
        // Without the compensation the angle slips by half a turn, and comes back with the speed
        const auto slipped = reverse(blanking, 30.0, 0.4);
        CHECK(slipped.worst > 90.0);
        CHECK(slipped.at_end < 5.0);
        CHECK(slipped.end_speed == doctest::Approx(-10.0).epsilon(0.03));
        // A resistance 20 % too high holds a shaft that its load drives at a crawl, with the angle off for good
        Drive stuck{told(1.2, 1.0), 100.0, 10.0, {}};
        stuck.dead_time = kDeadTime;
        stuck.vsi.dead_time = known.vsi.dead_time;
        const auto crawl = reverse(stuck, 30.0, -0.4);
        CHECK(crawl.at_end > 45.0);
        CHECK(crawl.end_speed > 0.0);
    }

    TEST_CASE("its angle is the reading of a Kalman filter on the shaft, which finds the position, the speed, and the load torque") {
        constexpr motor::RigidLoad kLoad{.J = 2e-4, .B = 0.0};
        constexpr auto             kFilter = design::kalman(
            kLoad.to_state_space(), kTs, design::KalmanNoise{.Q = diag(0.0, 1.0), .R = 1e-7}, design::InputDisturbance{.walk = 1.0}
        );
        static_assert(kFilter.success);
        KalmanFilter     filter{damp::as<float>(kFilter)};
        MultiTurn<float> shaft{};
        Drive            drive{model_of(kSurface), 300.0, 20.0, {.d = 0.0F, .q = 5.0F}};
        drive.motor.J = kLoad.J;
        drive.motor.load = 0.25; // of the 0.3 N m that 5 A make, so the shaft speeds up by 40 turns/s2
        REQUIRE(filter.set_state(ColVec{0.0F, 20.0F, 0.0F}));
        double turns = 0;
        for (int k = 0; k < 4000; ++k) {
            turns = drive.x[3] / (2 * kPi);
            drive.tick();
            filter.predict(ColVec{0.3F});
            filter.update(ColVec{(drive.observer.phase() - shaft.phase().electrical(4)) / 4});
            shaft += motor::take_position(filter);
        }
        CHECK(turns > 8.0);
        CHECK(std::abs(shaft.as<double>().turns() - turns) < 1e-3);
        CHECK(static_cast<double>(filter.state()[1]) == doctest::Approx(drive.speed()).epsilon(0.005));
        CHECK(static_cast<double>(filter.disturbance_estimate()) == doctest::Approx(-0.25).epsilon(0.03));
    }

    TEST_CASE_TEMPLATE("it keeps the estimators' contract on every store", T, float, double) {
        const auto ticked = [](auto observer, int from, int to) {
            for (int k = from; k < to; ++k) {
                const volatile T turn = static_cast<T>(0.008 * k); // 20 turns/s, handed over as a converter would
                const auto       at = sincos_turns(TurnPhase<T>{static_cast<T>(turn)});
                observer.step({.alpha = T{-5} * at.sin, .beta = T{5} * at.cos}, {.alpha = T{-2} * at.sin, .beta = T{2} * at.cos});
            }
            return observer;
        };
        // Within n ulps of a turn, of lambda, and of the speed, or exactly for 0
        const auto agree = [](const auto& a, const auto& b, T ulps) {
            return damp::abs(a.phase() - b.phase()) <= ulps * damp::eps<T>() && test::within_ulps(a.flux().alpha, b.flux().alpha, ulps, static_cast<T>(0.01))
                && test::within_ulps(a.flux().beta, b.flux().beta, ulps, static_cast<T>(0.01)) && test::within_ulps(a.speed(), b.speed(), ulps, T{50}) && a.last_status() == b.last_status();
        };
        const auto checks = [&](auto fresh) {
            REQUIRE(fresh.valid());
            CHECK(fresh.phase() == TurnPhase<T>{}); // 1
            CHECK(fresh.speed() == T{0});
            CHECK(fresh.flux().alpha == static_cast<T>(0.01));
            CHECK(fresh.sample_time() == static_cast<T>(kTs));
            auto run = ticked(fresh, 0, 200);
            CHECK_FALSE(agree(run, fresh, T{1000}));
            auto again = run;
            again.reset(); // 2
            CHECK(agree(again, fresh, T{0}));
            CHECK(agree(ticked(again, 0, 200), run, T{0}));
            REQUIRE(again.reset(TurnPhase<T>{static_cast<T>(0.3)}, T{20}, {.alpha = T{1}, .beta = T{2}})); // 3
            CHECK(again.phase() == TurnPhase<T>{static_cast<T>(0.3)});
            CHECK(again.speed() == doctest::Approx(20.0));
            again.reset();
            CHECK(agree(ticked(again, 0, 200), run, T{0}));
            for (const T bad : {test::runtime_nan<T>(), test::runtime_inf<T>()}) { // 7 and 10
                auto refused = run;
                CHECK_FALSE(refused.reset(TurnPhase<T>{}, bad));
                CHECK_FALSE(refused.reset(TurnPhase<T>{}, T{0}, {.alpha = bad, .beta = T{0}}));
                CHECK_FALSE(refused.reset(TurnPhase<T>{}, T{1300})); // past half the sample rate
                CHECK(agree(ticked(refused, 200, 210), ticked(run, 200, 210), T{0}));
                refused.step({.alpha = T{0}, .beta = T{0}}, {.alpha = T{0}, .beta = bad});
                CHECK(refused.last_status() == UpdateStatus::refused);
                CHECK(refused.valid());
                CHECK(damp::isfinite(ticked(refused, 201, 230).phase().turns()));
            }
            return run;
        };
        const auto of_constants = checks(Law<kInteriorObserver, T>{});
        const auto of_members = checks(typename Law<kInteriorObserver, T>::Tunable{});
        const auto of_design = checks(motor::FluxObserver<T>{kInteriorObserver}); // 6, from a design in double
        CHECK(agree(of_constants, of_members, T{64}));                            // 8
        CHECK(agree(of_design, of_members, T{64}));
        static_assert(sizeof(Law<kInteriorObserver, T>) < sizeof(typename Law<kInteriorObserver, T>::Tunable)); // 9

        // 5: the spec and the motor change with the estimate kept, and what is refused changes nothing
        auto       observer = ticked(motor::FluxObserver<T>{kInteriorObserver}, 0, 200);
        const auto before = observer;
        for (const T bad : {T{0}, T{-1}, test::runtime_nan<T>(), test::runtime_inf<T>()}) {
            CHECK_FALSE(observer.set_gains({.flux_bandwidth = bad, .omega_n = T{400}}));
            CHECK_FALSE(observer.set_gains({.flux_bandwidth = T{300}, .omega_n = bad}));
            CHECK_FALSE(observer.set_gains({.flux_bandwidth = T{300}, .omega_n = T{400}, .damping_ratio = bad}));
        }
        CHECK_FALSE(observer.set_gains(design::flux_observer(model_of(kInterior), 2 * kTs, {.flux_bandwidth = 300.0, .omega_n = 400.0})));
        CHECK_FALSE(observer.set_gains(design::flux_observer(model_of(kInterior), kTs, {.flux_bandwidth = 0.0, .omega_n = 400.0})));
        CHECK(agree(ticked(observer, 200, 300), ticked(before, 200, 300), T{0}));
        REQUIRE(observer.set_gains({.flux_bandwidth = T{100}, .omega_n = T{200}}));
        CHECK(observer.gains().flux_bandwidth == T{100});
        CHECK(agree(observer, before, T{0}));
        CHECK_FALSE(agree(ticked(observer, 200, 300), ticked(before, 200, 300), T{64}));
        REQUIRE(observer.set_gains(kInteriorObserver));
        CHECK(agree(ticked(observer, 200, 300), ticked(before, 200, 300), T{0}));
        motor::FluxObserver<T> none{};
        CHECK_FALSE(none.valid());
        CHECK(none.step({.alpha = T{1}, .beta = T{0}}, {}) == TurnPhase<T>{});
        CHECK_FALSE(none.set_gains({.flux_bandwidth = T{100}, .omega_n = T{200}}));
        REQUIRE(none.set_gains(kInteriorObserver)); // one without a design starts on it
        CHECK(agree(ticked(none, 0, 200), of_design, T{0}));
    }

    TEST_CASE("its three stores tick at compile time, and alike") { // 11
        constexpr auto ticked = [](auto observer) {
            for (int k = 0; k < 5; ++k) {
                observer.step({.alpha = 1.0, .beta = 2.0}, {.alpha = 3.0, .beta = -1.0});
            }
            return observer.phase().turns();
        };
        constexpr double theta = ticked(Law<kSurfaceObserver, double>{});
        static_assert(theta != 0.0);
        static_assert(damp::abs(ticked(Law<kSurfaceObserver, double>::Tunable{}) - theta) < 1e-9);
        static_assert(damp::abs(ticked(motor::FluxObserver{kSurfaceObserver}) - theta) < 1e-9);
    }

    TEST_CASE_TEMPLATE("a design it cannot run is refused, and a reading that is not finite lets the angle go on", T, float, double) {
        using design::DesignStatus;
        const auto motor = damp::as<T>(model_of(kSurface));
        const auto spec = design::FluxObserverSpec<T>{.flux_bandwidth = T{300}, .omega_n = T{400}};
        const T    Ts = static_cast<T>(kTs);
        CHECK(design::flux_observer(motor, T{0}, spec).status == DesignStatus::invalid_sample_time);
        for (const T bad : {T{0}, T{-1}, test::runtime_nan<T>(), test::runtime_inf<T>()}) {
            CHECK(design::flux_observer(motor, Ts, {.flux_bandwidth = bad, .omega_n = T{400}}).status == DesignStatus::invalid_parameter);
            CHECK(design::flux_observer(motor, Ts, {.flux_bandwidth = T{300}, .omega_n = bad}).status == DesignStatus::invalid_parameter);
            auto wrong = motor;
            wrong.lambda = bad;
            CHECK(design::flux_observer(wrong, Ts, spec).status == DesignStatus::invalid_parameter);
        }
        motor::FluxObserver<T> observer{design::flux_observer(motor, Ts, spec)};
        REQUIRE(observer.valid());
        REQUIRE(observer.reset(TurnPhase<T>{static_cast<T>(0.1)}, T{50}));
        const auto next = observer.phase_after(Ts);
        observer.step({.alpha = test::runtime_nan<T>(), .beta = T{0}}, {});
        CHECK(observer.last_status() == UpdateStatus::refused);
        CHECK(observer.phase() == next);
        CHECK(static_cast<double>(observer.speed()) == doctest::Approx(50.0).epsilon(1e-4));
    }
}
