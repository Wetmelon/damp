// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <numbers>

#include "damp/controllers/pid.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/design/status.hpp"
#include "damp/math/transforms.hpp"
#include "damp/motor/foc.hpp"
#include "damp/systems/transfer_function.hpp"
#include "damp/toolbox/bounds.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "loop_poles.hpp"
#include "nonfinite.hpp"
#include "ulps.hpp"

namespace {

using damp::DirectQuadrature;
using damp::design::DesignStatus;
using damp::motor::FOController;
using damp::motor::PMSMModel;

constexpr double kTs = 1.0 / 8000.0;
constexpr double kBandwidth = 2.0 * damp::numbers::pi_v<double> * 800.0;

// An interior-magnet motor: L_q > L_d, so the two axes have gains and cross voltages of their own
constexpr PMSMModel kMotor{.R = 0.5, .Ld = 200e-6, .Lq = 350e-6, .lambda = 0.01, .pole_pairs = 4};
constexpr auto      kLoops = damp::design::foc(kMotor, kTs, {.bandwidth = kBandwidth});
static_assert(kLoops.success);

constexpr double kPerSpeed = 2.0 * damp::numbers::pi_v<double> * 4.0; // electrical rad/s per turn/s of the shaft

} // namespace

TEST_SUITE("FOC Controller") {
    constexpr float Ts = 1.0f / 8000.0f;

    TEST_CASE_TEMPLATE("current_loop_pi cancels the axis's pole and puts the loop's at −ω, on the axis held over Ts", T, float, double) {
        const T Ld = T(200e-6);
        const T Lq = T(350e-6); // salient: Lq != Ld -> distinct gains
        const T R = T(0.5);
        const T Ts_ = T(1) / T(8000);

        for (const T omega : {T(2) * std::numbers::pi_v<T> * T(1000), T(10)}) { // above R/Ld = 2500 rad/s, and below it
            INFO("omega = ", omega);
            const auto d = damp::motor::current_loop_pi(Ld, R, omega, Ts_);
            const auto q = damp::motor::current_loop_pi(Lq, R, omega, Ts_);
            REQUIRE(d.success);
            REQUIRE(q.success);
            CHECK(d.Ts == Ts_);
            const auto on = [&](T L, const auto& res) {
                const damp::StateSpace axis{.A = damp::Matrix{{-static_cast<double>(R / L)}}, .B = damp::Matrix{{1.0 / static_cast<double>(L)}}, .C = damp::Matrix{{1.0}}};
                return damp::test::loop_poles_miss(axis, res.template as<double>(), {-static_cast<double>(omega), -static_cast<double>(R / L)});
            };
            CHECK(on(Ld, d) < (std::is_same_v<T, float> ? 1e-4 : 1e-9));
            CHECK(on(Lq, q) < (std::is_same_v<T, float> ? 1e-4 : 1e-9));
            // Kp = ω·L, Ki = ω·R as Ts → 0, ODrive's formula
            const auto fast = damp::motor::current_loop_pi(Ld, R, omega, T(1e-8));
            CHECK(static_cast<double>(fast.gains.Kp) == doctest::Approx(static_cast<double>(omega * Ld)).epsilon(1e-3));
            CHECK(static_cast<double>(fast.gains.Ki) == doctest::Approx(static_cast<double>(omega * R)).epsilon(1e-3));
            CHECK(d.gains.Kd == T(0));
            CHECK(d.gains.tracking_time == T(0)); // the integral holds against the voltage circle
        }

        // The same gains as design::pid places the two poles with.
        const T    omega = T(6000);
        const auto placed = damp::design::pid(damp::TransferFunction<1, 2, T>{.num = {T(1)}, .den = {Ld, R}}, Ts_, damp::design::Poles<2, T>{{-omega, -R / Ld}});
        const auto d = damp::motor::current_loop_pi(Ld, R, omega, Ts_);
        CHECK(damp::test::within_ulps(d.gains.Kp, placed.gains.Kp, T(32)));
        CHECK(damp::test::within_ulps(d.gains.Ki, placed.gains.Ki, T(32)));

        // Its options are design::pid's: an I-P keeps the gains and moves b.
        const auto ip = damp::motor::current_loop_pi(Ld, R, omega, Ts_, damp::design::SetpointWeights<T>{.b = T(0)});
        CHECK(ip.gains.b == T(0));
        CHECK(damp::test::within_ulps(ip.gains.Kp, d.gains.Kp));
        CHECK(damp::test::within_ulps(ip.gains.Ki, d.gains.Ki));

        // A pure inductance: Ki = 0, the loop ω/s.
        const auto bare = damp::motor::current_loop_pi(Ld, T(0), omega, Ts_);
        REQUIRE(bare.success);
        CHECK(bare.gains.Ki == T(0));

        // Refused as design::pid refuses: a gain that is not finite, a Ts that is not a period.
        CHECK(damp::motor::current_loop_pi(damp::test::runtime_nan<T>(), R, omega, Ts_).status == damp::design::DesignStatus::invalid_parameter);
        CHECK(damp::motor::current_loop_pi(Ld, R, omega, T(0)).status == damp::design::DesignStatus::invalid_sample_time);
    }

    TEST_CASE("the design has each axis's PI, and the voltages that the speed adds") {
        const auto d = damp::motor::current_loop_pi(kMotor.Ld, kMotor.R, kBandwidth, kTs);
        const auto q = damp::motor::current_loop_pi(kMotor.Lq, kMotor.R, kBandwidth, kTs);
        CHECK(kLoops.d.gains.Kp == d.gains.Kp);
        CHECK(kLoops.q.gains.Ki == q.gains.Ki);
        CHECK(kLoops.cross_d == doctest::Approx(kPerSpeed * kMotor.Lq));
        CHECK(kLoops.cross_q == doctest::Approx(kPerSpeed * kMotor.Ld));
        CHECK(kLoops.back_emf == doctest::Approx(kPerSpeed * kMotor.lambda));
        CHECK(kLoops.Ts == kTs);

        // An induction motor's loops see its leakage, and its q axis the back-EMF of all of L_s·i_d
        constexpr damp::motor::InductionMotorModel kInduction{.Rs = 0.5, .Rr = 0.4, .Ls = 0.06, .Lr = 0.06, .Lm = 0.057, .pole_pairs = 2};
        constexpr auto                             kField = damp::design::foc(kInduction, 1e-4, {.bandwidth = 1000.0});
        static_assert(kField.success);
        CHECK(kField.d.gains.Kp == doctest::Approx(damp::motor::current_loop_pi(kInduction.transient_inductance(), kInduction.transient_resistance(), 1000.0, 1e-4).gains.Kp).epsilon(1e-12));
        CHECK(kField.cross_q == doctest::Approx(4.0 * damp::numbers::pi_v<double> * 0.06));
        CHECK(kField.cross_d == doctest::Approx(4.0 * damp::numbers::pi_v<double> * kInduction.transient_inductance()));
        CHECK(kField.back_emf == 0.0);
        // At a speed and a current held, the feedforward and the resistance are the model's own voltage, but for the slip's share
        const DirectQuadrature<double> i{.d = 8.0, .q = 5.0};
        const auto                     v = kInduction.voltage(i, 20.0);
        CHECK(20.0 * kField.cross_q * i.d == doctest::Approx(v.q - (kInduction.Rs * i.q)).epsilon(0.06));

        // What it refuses
        const auto with = [](auto change) {
            auto m = kMotor;
            change(m);
            return damp::design::foc(m, kTs, {.bandwidth = kBandwidth}).status;
        };
        CHECK(with([](auto& m) { m.Lq = 0.0; }) == DesignStatus::invalid_parameter);
        CHECK(with([](auto& m) { m.R = -0.1; }) == DesignStatus::invalid_parameter);
        CHECK(with([](auto& m) { m.pole_pairs = 0; }) == DesignStatus::invalid_parameter);
        CHECK(with([](auto& m) { m.lambda = damp::test::runtime_nan<double>(); }) == DesignStatus::invalid_parameter);
        CHECK(with([](auto& m) { m.lambda = 0.0; }) == DesignStatus::ok); // a reluctance motor
        CHECK(damp::design::foc(kMotor, kTs, {.bandwidth = 0.0}).status == DesignStatus::invalid_parameter);
        CHECK(damp::design::foc(kMotor, 0.0, {.bandwidth = kBandwidth}).status == DesignStatus::invalid_sample_time);
    }

    TEST_CASE_TEMPLATE("at any speed a step of the current is the lag ω/(s + ω), on the windings held over each period", T, float, double) {
        // The windings are integrated finely under a voltage held in the rotor's frame, as the design takes it
        for (const double speed : {0.0, 30.0, -30.0}) {
            CAPTURE(speed);
            FOController<T>  foc{kLoops};
            double           i_d = 0.0;
            double           i_q = 0.0;
            constexpr double kTarget = 10.0;
            double           off = 0.0;
            for (int k = 0; k < 24; ++k) {
                const double lag = kTarget * (1.0 - std::exp(-kBandwidth * kTs * k));
                off = std::max({off, std::abs(i_q - lag), std::abs(i_d)});
                const auto v = foc.step({.d = T(0), .q = T(kTarget)}, {.d = static_cast<T>(i_d), .q = static_cast<T>(i_q)}, static_cast<T>(speed), T(1000));
                for (int j = 0; j < 200; ++j) {
                    const auto dx = kMotor(damp::ColVec{i_d, i_q, speed}, damp::ColVec{static_cast<double>(v.d), static_cast<double>(v.q)});
                    i_d += dx[0] * kTs / 200;
                    i_q += dx[1] * kTs / 200;
                }
            }
            // Moving, the feedforward is the reference's while the current still rises, which moves both axes by up to 0.75·ω/ω_c of the step
            CHECK(off < 0.02 + (0.75 * kPerSpeed * std::abs(speed) / kBandwidth * kTarget));
            CHECK(std::abs(i_q - kTarget) < 0.05);
            CHECK(std::abs(i_d) < 0.05);
        }
    }

    TEST_CASE("the damped pair of the old tuning is design::pid's PolePlacement on 1/(L s + R)") {
        constexpr float L = 200e-6f;
        constexpr float R = 0.5f;
        constexpr float omega = 6000.0f;
        constexpr auto  pair = damp::design::pid(damp::TransferFunction<1, 2, float>{.num = {1.0F}, .den = {L, R}}, Ts, damp::design::PolePlacement{.omega_n = omega, .damping_ratio = 0.8f}, damp::design::SetpointWeights{.b = 0.0f});
        static_assert(pair.success);
        const std::complex<double> root = 6000.0 * std::complex<double>{-0.8, 0.6};
        CHECK(damp::test::loop_poles_miss(damp::StateSpace{.A = damp::Matrix{{-2500.0}}, .B = damp::Matrix{{5000.0}}, .C = damp::Matrix{{1.0}}}, pair.as<double>(), {root, std::conj(root)}) < 1e-4);
        CHECK(pair.gains.b == 0.0f);
    }

    TEST_CASE("past the longest voltage the d axis keeps its part, the q axis gets the rest, and neither integral winds up") {
        damp::Law<kLoops, float>      foc{};
        const DirectQuadrature<float> out_of_reach{.d = -3.0F, .q = 50.0F};
        constexpr float               kVMax = 10.0F;
        DirectQuadrature<float>       v{};
        for (int k = 0; k < 200; ++k) {
            v = foc.step(out_of_reach, {}, 0.0F, kVMax);
            CHECK(v.abs() <= kVMax * 1.000001F);
            CHECK(foc.saturated());
        }
        const float held_d = foc.d_axis().i_term();
        const float held_q = foc.q_axis().i_term();
        for (int k = 0; k < 200; ++k) {
            v = foc.step(out_of_reach, {}, 0.0F, kVMax);
        }
        CHECK(std::abs(foc.d_axis().i_term() - held_d) < 0.1F);
        CHECK(std::abs(foc.q_axis().i_term() - held_q) < 0.1F);
        CHECK(foc.last_command().q == v.q);

        // Less than the circle: d as asked, and q cut
        foc.reset();
        v = foc.step({.d = -3.0F, .q = 50.0F}, {}, 0.0F, kVMax);
        const float d_alone = static_cast<float>((kLoops.d.gains.Kp + (kLoops.d.gains.Ki * kTs)) * -3.0);
        CHECK(v.d == doctest::Approx(d_alone));
        CHECK(v.q == doctest::Approx(std::sqrt((kVMax * kVMax) - (d_alone * d_alone))));

        // With room nothing is cut, and the command is the PIs' and the feedforward's own
        foc.reset();
        v = foc.step({.d = 0.0F, .q = 1.0F}, {}, 0.0F, 48.0F);
        CHECK_FALSE(foc.saturated());

        // No voltage at all: none comes out, the integrals stay, and the next tick runs
        for (const float none : {0.0F, -1.0F}) {
            foc.reset();
            v = foc.step({.d = 0.0F, .q = 5.0F}, {}, 0.0F, none);
            CHECK(v.d == 0.0F);
            CHECK(v.q == 0.0F);
            CHECK(foc.saturated());
            CHECK(foc.q_axis().i_term() == doctest::Approx(0.0F));
        }
    }

    TEST_CASE("a back-EMF above the longest voltage does not charge the integrals") {
        damp::Law<kLoops, float> foc{};
        for (int k = 0; k < 50; ++k) {
            const auto v = foc.step({}, {}, 400.0F, 10.0F); // 100 V of back-EMF
            CHECK(v.abs() == doctest::Approx(10.0F));
            CHECK(foc.saturated());
        }
        CHECK(std::abs(foc.q_axis().i_term()) < 1.0F);
        CHECK(std::abs(foc.d_axis().i_term()) < 1.0F);
    }

    TEST_CASE("without an error the command is the voltage that the speed adds, of the current asked for") {
        FOController<double>           foc{kLoops};
        const DirectQuadrature<double> i{.d = 5.0, .q = 2.0};
        const auto                     v = foc.step(i, i, 30.0, 1000.0);
        const auto                     steady = kMotor.voltage(i, 30.0);
        CHECK(v.d == doctest::Approx(steady.d - (kMotor.R * i.d)));
        CHECK(v.q == doctest::Approx(steady.q - (kMotor.R * i.q)));
    }

    TEST_CASE("PolePlacement on an R–L axis returns a clean 2-DOF design") {
        const double L = 250e-6;
        const double R = 0.35;
        const double wbw = 1500.0;
        const auto   placed = damp::design::pid(damp::TransferFunction<1, 2>{.num = {1.0}, .den = {L, R}}, 1e-4, damp::design::PolePlacement{.omega_n = wbw}); // zeta=1, b=1 defaults
        REQUIRE(placed.success);
        const auto& res = placed.gains;

        CHECK(damp::test::loop_poles_miss(damp::StateSpace{.A = damp::Matrix{{-R / L}}, .B = damp::Matrix{{1.0 / L}}, .C = damp::Matrix{{1.0}}}, placed, {-wbw, -wbw}) < 1e-7);
        CHECK(res.Kd == doctest::Approx(0.0));
        CHECK(res.tracking_time == 0.0); // no seed: the integral holds against a clamp
        CHECK(res.b == doctest::Approx(1.0));

        // Regression: output/integrator limits must stay unbounded. A positional
        // brace-init slip {Kp, Ki, Kd, Ts} once landed Ts in the output-limit slot, which
        // would silently clamp any PIDController built straight from the result. The limits
        // are the options', unbounded unless given.
        constexpr double inf = std::numeric_limits<double>::max();
        CHECK(placed.limits.actuator.lower(0) == -inf);
        CHECK(placed.limits.actuator.upper(0) == inf);
        CHECK(placed.limits.integral.lower(0) == -inf);
        CHECK(placed.limits.integral.upper(0) == inf);

        // The setpoint weight propagates for the I-P structure.
        CHECK(damp::design::pid(damp::TransferFunction<1, 2>{.num = {1.0}, .den = {L, R}}, 1e-4, damp::design::PolePlacement{.omega_n = wbw}, damp::design::SetpointWeights{.b = 0.0}).gains.b == doctest::Approx(0.0));
    }

    TEST_CASE("a SetpointWeights moves the proportional part onto the reading: the same gains, and no kick from a step") {
        static constexpr auto kSoft = damp::design::foc(kMotor, kTs, {.bandwidth = kBandwidth}, damp::design::SetpointWeights{.b = 0.0});
        static_assert(kSoft.success);
        damp::Law<kLoops, float>      pi{};
        damp::Law<kSoft, float>       ip{};
        const DirectQuadrature<float> ref{.d = 0.0F, .q = 1.0F};
        const float                   v_pi = pi.step(ref, {}, 0.0F, 48.0F).q;
        const float                   v_ip = ip.step(ref, {}, 0.0F, 48.0F).q;
        CHECK(v_pi - v_ip == doctest::Approx(kLoops.q.gains.Kp));
        CHECK(v_ip == doctest::Approx(kLoops.q.gains.Ki * kTs)); // the integral alone
        CHECK(ip.q_axis().gains().Ki == pi.q_axis().gains().Ki);
    }

    TEST_CASE("track goes on from the voltage that another source applied") {
        damp::Law<kLoops, float>      foc{};
        const DirectQuadrature<float> ref{.d = 0.0F, .q = 4.0F};
        const DirectQuadrature<float> read{.d = 0.3F, .q = 2.5F};
        const DirectQuadrature<float> applied{.d = -1.5F, .q = 3.0F};
        for (int k = 0; k < 5; ++k) {
            foc.track(applied, ref, read, 20.0F);
        }
        CHECK(foc.last_command().d == applied.d);
        const auto v = foc.step(ref, read, 20.0F, 48.0F);
        CHECK(v.d == doctest::Approx(applied.d).epsilon(1e-4));
        CHECK(v.q == doctest::Approx(applied.q).epsilon(1e-4));
    }

    TEST_CASE("Law, ::Tunable, and ::Dense run the same loops, a tick constant-evaluates, and the Law's gains take no RAM") {
        static_assert([] {
            damp::Law<kLoops, float> foc{};
            return foc.step({.d = 0.0F, .q = 1.0F}, {}, 10.0F, 48.0F).q > 1.0F;
        }());
        damp::Law<kLoops, float>          constant{};
        damp::Law<kLoops, float>::Tunable tunable{};
        damp::Law<kLoops, float>::Dense   dense{kLoops};
        for (int k = 0; k < 20; ++k) {
            const DirectQuadrature<float> ref{.d = -1.0F, .q = 8.0F};
            const DirectQuadrature<float> read{.d = -0.05F * static_cast<float>(k), .q = 0.4F * static_cast<float>(k)};
            const auto                    a = constant.step(ref, read, 15.0F, 12.0F);
            const auto                    b = tunable.step(ref, read, 15.0F, 12.0F);
            const auto                    c = dense.step(ref, read, 15.0F, 12.0F);
            CHECK(damp::test::within_ulps(a.q, b.q, 32.0F, 12.0F));
            CHECK(damp::test::within_ulps(a.d, c.d, 32.0F, 12.0F));
        }
        static_assert(sizeof(constant) < sizeof(tunable));
        static_assert(![](auto law) { return requires { law.set_gains(kLoops); }; }(damp::Law<kLoops, float>{}));
    }

    TEST_CASE("another design is installed on both axes or on neither, and keeps the integrals") {
        FOController foc{kLoops.as<float>()};
        for (int k = 0; k < 10; ++k) {
            (void)foc.step({.d = 0.0F, .q = 2.0F}, {}, 0.0F, 48.0F);
        }
        const float charged = foc.q_axis().i_term();
        auto        warm = kMotor; // the magnets weaker and the copper hotter
        warm.lambda = 0.0085;
        warm.R = 0.7;
        const auto slower = damp::design::foc(warm, kTs, {.bandwidth = 0.5 * kBandwidth});
        CHECK(foc.set_gains(slower));
        CHECK(static_cast<double>(foc.d_axis().gains().Kp) == doctest::Approx(slower.d.gains.Kp));
        CHECK(foc.q_axis().i_term() == doctest::Approx(charged));
        const DirectQuadrature<float> none{};
        foc.reset();
        CHECK(static_cast<double>(foc.step(none, none, 10.0F, 48.0F).q) == doctest::Approx(10.0 * kPerSpeed * 0.0085));

        const float Kp = foc.q_axis().gains().Kp;
        CHECK_FALSE(foc.set_gains(damp::design::foc(kMotor, kTs, {.bandwidth = -1.0})));             // failed
        CHECK_FALSE(foc.set_gains(damp::design::foc(kMotor, 2.0 * kTs, {.bandwidth = kBandwidth}))); // another period
        CHECK(foc.q_axis().gains().Kp == Kp);

        FOController<float> empty{};
        CHECK_FALSE(empty.valid());
        CHECK(empty.step({.d = 0.0F, .q = 5.0F}, {}, 0.0F, 48.0F).q == 0.0F);
        CHECK(empty.set_gains(kLoops));
        CHECK(empty.valid());
        CHECK(empty.sample_time() == doctest::Approx(kTs));
    }
}
