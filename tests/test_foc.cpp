// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <cmath>
#include <complex>
#include <limits>
#include <numbers>

#include "damp/controllers/pid.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/design/status.hpp"
#include "damp/math/transforms.hpp"
#include "damp/motor/foc.hpp"
#include "damp/motor/spm.hpp"
#include "damp/systems/transfer_function.hpp"
#include "damp/toolbox/bounds.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "loop_poles.hpp"
#include "nonfinite.hpp"
#include "ulps.hpp"

namespace {

/** An FOController whose axes are current_loop_pi at @p omega and @p Ts, with the setpoint weight @p b. */
template<typename T>
damp::motor::FOController<T> tuned_foc(damp::DirectQuadrature<T> Ldq, T R, T lambda, T omega, T Ts, T b = T{1}) {
    const damp::design::SetpointWeights<T> w{.b = b};
    return {Ldq, R, lambda, damp::motor::current_loop_pi(Ldq.d, R, omega, Ts, w), damp::motor::current_loop_pi(Ldq.q, R, omega, Ts, w)};
}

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

    TEST_CASE("FOController takes each axis's design, and set_gains retunes both or neither") {
        const float Ld = 200e-6f;
        const float Lq = 350e-6f;
        const float R = 0.5f;
        const float omega = 2.0f * std::numbers::pi_v<float> * 1000.0f;
        auto        foc = tuned_foc<float>({.d = Ld, .q = Lq}, R, 0.0f, omega, Ts);
        const auto  d = damp::motor::current_loop_pi(Ld, R, omega, Ts);
        CHECK(foc.d_axis().valid());
        CHECK(damp::test::within_ulps(foc.d_axis().gains().Kp, d.gains.Kp));
        CHECK(foc.d_axis().sample_time() == Ts);

        // A slower loop on re-identified inductances: each PI takes its new gains.
        const auto d2 = damp::motor::current_loop_pi(1.1f * Ld, R, 0.5f * omega, Ts);
        const auto q2 = damp::motor::current_loop_pi(1.1f * Lq, R, 0.5f * omega, Ts);
        CHECK(foc.set_gains(d2, q2));
        CHECK(foc.d_axis().gains().Kp == d2.gains.Kp);
        CHECK(foc.q_axis().gains().Ki == q2.gains.Ki);

        // A refused design changes neither axis.
        const float Kp_d = foc.d_axis().gains().Kp;
        const float Kp_q = foc.q_axis().gains().Kp;
        CHECK_FALSE(foc.set_gains(d2, damp::motor::current_loop_pi(Lq, R, damp::test::runtime_nan<float>(), Ts)));
        CHECK(foc.d_axis().gains().Kp == Kp_d);
        CHECK(foc.q_axis().gains().Kp == Kp_q);

        // set_limits moves both PIs' limits, or neither when one refuses its box.
        damp::design::PIDLimits<float> tight{};
        tight.integral = damp::Bounds<1, float>{.lower = {-2.0f}, .upper = {2.0f}};
        CHECK(foc.set_limits(tight, tight));
        CHECK(foc.q_axis().limits().integral.upper(0) == 2.0f);
        damp::design::PIDLimits<float> inverted{};
        inverted.integral = damp::Bounds<1, float>{.lower = {1.0f}, .upper = {-1.0f}};
        CHECK_FALSE(foc.set_limits(damp::design::PIDLimits<float>{}, inverted));
        CHECK(foc.d_axis().limits().integral.upper(0) == 2.0f);
    }

    TEST_CASE_TEMPLATE("the current loop is ω/(s + ω): a step reaches 1 − e^(−1) at t = 1/ω", T, float, double) {
        // L di/dt = v − R i under the PI on the measured period, sub-stepped: the closed loop is first order.
        const T    L = T(200e-6);
        const T    R = T(0.5);
        const T    omega = T(6000); // above R/L = 2500 rad/s
        const T    dt = T(1e-7);
        auto       foc = tuned_foc<T>({.d = L, .q = L}, R, T(0), omega, dt);
        T          iq = T(0);
        const auto n = static_cast<int>(std::lround(1.0 / static_cast<double>(omega * dt)));
        for (int k = 0; k < n; ++k) {
            const auto cmd = foc.step({.d = T(0), .q = T(1)}, {.d = T(0), .q = iq}, T(0), dt);
            iq += dt * (cmd.Vdq.q - (R * iq)) / L;
        }
        CHECK(static_cast<double>(iq) == doctest::Approx(1.0 - std::exp(-1.0)).epsilon(2e-3));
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
        auto foc = tuned_foc<float>({.d = L, .q = L}, R, 0.0f, omega, Ts);
        CHECK(foc.set_gains(pair, pair)); // a placed pair runs on the FOC's PIs
        CHECK(foc.d_axis().gains().Kp == pair.gains.Kp);
    }

    TEST_CASE("Voltage-circle limit and anti-windup") {
        const float Vmax = 10.0f;
        auto        foc = tuned_foc<float>({.d = 200e-6f, .q = 200e-6f}, 0.5f, 0.05f, 2.0f * std::numbers::pi_v<float> * 800.0f, Ts);

        damp::DirectQuadrature<float> Idq_ref = {.d = 0.0f, .q = 50.0f}; // unreachable -> saturates
        damp::DirectQuadrature<float> Idq = {.d = 0.0f, .q = 0.0f};

        // Output magnitude must stay on/inside the voltage circle throughout.
        for (int k = 0; k < 200; ++k) {
            const auto  cmd = foc.step(Idq_ref, Idq, 0.0f, Ts, Vmax);
            const float Vmag = std::sqrt((cmd.Vdq.d * cmd.Vdq.d) + (cmd.Vdq.q * cmd.Vdq.q));
            CHECK(Vmag <= doctest::Approx(Vmax).epsilon(1e-4f));
            CHECK(cmd.is_saturated); // unreachable ref -> always saturated here
        }

        // Anti-windup: the integrator must stop growing once saturated. Without
        // back-calculation it would ramp by Ki*e*Ts every step; with it, the
        // value over a further 200 saturated steps is essentially unchanged.
        const float i_settled = foc.q_axis().i_term();
        for (int k = 0; k < 200; ++k) {
            (void)foc.step(Idq_ref, Idq, 0.0f, Ts, Vmax);
        }
        CHECK(std::abs(foc.q_axis().i_term() - i_settled) * foc.q_axis().gains().Ki < 1.0f);
    }

    TEST_CASE("step returns a clamped voltage command") {
        auto foc = tuned_foc<float>({.d = 200e-6f, .q = 200e-6f}, 0.5f, 0.05f, 2.0f * std::numbers::pi_v<float> * 800.0f, Ts);

        // Modest reference, ample voltage limit -> no saturation.
        const auto ok = foc.step({.d = 0.0f, .q = 1.0f}, {}, 0.0f, Ts, 48.0f);
        CHECK_FALSE(ok.is_saturated);
        CHECK(ok.v_excess < 1.0f);

        // Huge reference on a tiny voltage limit -> command is clamped and flagged.
        foc.reset();
        damp::DirectQuadrature<float> big_ref = {.d = 0.0f, .q = 80.0f};
        damp::motor::DqCommand<float> st;
        for (int k = 0; k < 50; ++k) {
            st = foc.step(big_ref, {}, 0.0f, Ts, 2.0f);
        }
        CHECK(st.is_saturated);
        CHECK(st.v_excess > 1.0f);
        CHECK(st.Vdq.abs() <= doctest::Approx(2.0f).epsilon(1e-4f));
    }

    TEST_CASE("Cross-axis decoupling feedforward is always applied") {
        // omega != 0, Id != 0 -> the q-axis sees an omega*Ld*Id decoupling term
        // even with PI gains and plant-inversion FF off.
        const float omega = 3000.0f;
        auto        foc = tuned_foc<float>({.d = 200e-6f, .q = 350e-6f}, 0.5f, 0.1f, 1000.0f, Ts);

        damp::DirectQuadrature<float> Idq = {.d = 5.0f, .q = 0.0f};
        const auto                    cmd = foc.step(Idq, Idq, omega, Ts); // zero error -> PI contributes 0

        // Vq = omega*Ld*Id + omega*lambda ; Vd = -omega*Lq*Iq = 0
        CHECK(cmd.Vdq.q == doctest::Approx((omega * 200e-6f * 5.0f) + (omega * 0.1f)));
        CHECK(cmd.Vdq.d == doctest::Approx(-(omega * 350e-6f * 0.0f)));
    }

    TEST_CASE("set_model moves the L, R and λ the feedforward reads, and refuses a value that is not finite") {
        const float                   omega = 3000.0f;
        auto                          foc = tuned_foc<float>({.d = 200e-6f, .q = 350e-6f}, 0.5f, 0.1f, 1000.0f, Ts);
        damp::DirectQuadrature<float> Idq = {.d = 5.0f, .q = 0.0f};
        REQUIRE(foc.set_model({.d = 250e-6f, .q = 350e-6f}, 0.6f, 0.12f)); // a re-identified motor
        CHECK(foc.step(Idq, Idq, omega, Ts).Vdq.q == doctest::Approx((omega * 250e-6f * 5.0f) + (omega * 0.12f)));
        CHECK_FALSE(foc.set_model({.d = damp::test::runtime_nan<float>(), .q = 350e-6f}, 0.6f, 0.12f));
        CHECK_FALSE(foc.set_model({.d = 250e-6f, .q = 350e-6f}, 0.6f, damp::test::runtime_inf<float>()));
        CHECK(foc.step(Idq, Idq, omega, Ts).Vdq.q == doctest::Approx((omega * 250e-6f * 5.0f) + (omega * 0.12f))); // nothing changed
    }

    TEST_CASE("set_plant_inversion toggles the R*I + L*dI/dt term") {
        // Isolate the feedforward term: PIs from failed designs command 0, so only the
        // model-inversion FF contributes to the command.
        const damp::design::PIDResult<float> none{};
        damp::motor::FOController<float>     foc{{.d = 200e-6f, .q = 200e-6f}, 0.5f, 0.0f, none, none};
        CHECK_FALSE(foc.d_axis().valid());

        damp::DirectQuadrature<float> Idq_ref = {.d = 0.0f, .q = 2.0f};
        damp::DirectQuadrature<float> Idq = {.d = 0.0f, .q = 0.0f};

        // Off (default): no FF and PI gains zeroed above -> zero command.
        CHECK(foc.step(Idq_ref, Idq, 0.0f, Ts).Vdq.q == doctest::Approx(0.0f));

        // On: deadbeat L*dI/dt + R*I appears (R*Iq = 0 since Iq = 0).
        foc.set_plant_inversion(true);
        const float expected_q = 200e-6f * ((2.0f - 0.0f) / Ts); // L * dIq/dt
        CHECK(foc.step(Idq_ref, Idq, 0.0f, Ts).Vdq.q == doctest::Approx(expected_q));

        // R·I_meas term with nonzero measured current (L term zero when I_ref == I).
        Idq.q = 2.0f;
        CHECK(foc.step(Idq_ref, Idq, 0.0f, Ts).Vdq.q == doctest::Approx(0.5f * 2.0f));

        // Ts ≤ 0: skip L·ΔI/Ts, still apply R·I (no /0).
        Idq.q = 0.0f;
        CHECK(foc.step(Idq_ref, Idq, 0.0f, 0.0f).Vdq.q == doctest::Approx(0.0f));
        Idq.q = 1.0f;
        CHECK(foc.step(Idq_ref, Idq, 0.0f, 0.0f).Vdq.q == doctest::Approx(0.5f));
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

    TEST_CASE("a SetpointWeights among current_loop_pi's options selects PI vs I-P") {
        const float wbw = 2.0f * std::numbers::pi_v<float> * 800.0f;

        const auto pi = tuned_foc<float>({.d = 200e-6f, .q = 200e-6f}, 0.5f, 0.1f, wbw, Ts); // b = 1: standard PI on both axes
        CHECK(pi.d_axis().gains().b == doctest::Approx(1.0f));
        CHECK(pi.q_axis().gains().b == doctest::Approx(1.0f));

        const auto ip = tuned_foc<float>({.d = 200e-6f, .q = 200e-6f}, 0.5f, 0.1f, wbw, Ts, 0.0f); // b = 0: I-P, the same poles
        CHECK(ip.d_axis().gains().b == doctest::Approx(0.0f));
        CHECK(ip.q_axis().gains().b == doctest::Approx(0.0f));
        CHECK(ip.q_axis().gains().Kp == pi.q_axis().gains().Kp);
    }

    TEST_CASE("I-P removes the proportional step-kick") {
        // omega_e = 0, lambda = 0 -> all feedforward terms vanish, isolating the PI/I-P.
        const float wbw = 2.0f * std::numbers::pi_v<float> * 800.0f;

        auto make_foc = [&](float b) { return tuned_foc<float>({.d = 200e-6f, .q = 200e-6f}, 0.5f, 0.0f, wbw, Ts, b); };

        damp::DirectQuadrature<float> ref = {.d = 0.0f, .q = 1.0f};
        damp::DirectQuadrature<float> meas = {.d = 0.0f, .q = 0.0f};

        auto pi = make_foc(1.0f);
        auto ip = make_foc(0.0f);

        const float vq_pi = pi.step(ref, meas, 0.0f, Ts).Vdq.q;
        const float vq_ip = ip.step(ref, meas, 0.0f, Ts).Vdq.q;

        // Backward-Euler: on the first tick the integrator is seeded by e*Ts, so both
        // structures share the same integral term (Ki*e*Ts). The structural difference
        // is purely the proportional path: PI feeds Kp*(r - y), I-P feeds Kp*(0 - y),
        // so the step-kick PI carries over I-P is exactly Kp*r.
        CHECK((vq_pi - vq_ip) == doctest::Approx(pi.q_axis().gains().Kp * 1.0f)); // proportional step-kick
        CHECK(vq_ip == doctest::Approx(ip.q_axis().gains().Ki * Ts));             // I-P: only the integral acts
    }

    TEST_CASE("back-EMF saturation does not charge the current integrator") {
        auto                          foc = tuned_foc<float>({.d = 200e-6f, .q = 200e-6f}, 0.5f, 0.1f, 1000.0f, Ts);
        damp::DirectQuadrature<float> idq{};
        const auto                    cmd = foc.step(idq, idq, 8000.0f, Ts, 10.0f);
        CHECK(cmd.is_saturated);
        CHECK(cmd.Vdq.abs() == doctest::Approx(10.0f).epsilon(1e-4f));
        CHECK(std::abs(foc.q_axis().i_term()) < 1.0f);
        CHECK(std::abs(foc.d_axis().i_term()) < 1.0f);
    }

    TEST_CASE("non-positive Vmax forces zero voltage") {
        auto                          foc = tuned_foc<float>({.d = 200e-6f, .q = 200e-6f}, 0.5f, 0.0f, 1000.0f, Ts);
        damp::DirectQuadrature<float> ref{.d = 0.0f, .q = 5.0f};
        const auto                    cmd = foc.step(ref, {}, 0.0f, Ts, 0.0f);
        CHECK(cmd.is_saturated);
        CHECK(cmd.Vdq.d == doctest::Approx(0.0f));
        CHECK(cmd.Vdq.q == doctest::Approx(0.0f));
    }

    TEST_CASE("track hands the current loops over from the applied voltage, feedforward included") {
        auto                                foc = tuned_foc<float>({.d = 200e-6f, .q = 300e-6f}, 0.5f, 0.01f, 2.0f * std::numbers::pi_v<float> * 800.0f, Ts);
        const damp::DirectQuadrature<float> ref{.d = 0.0f, .q = 4.0f};
        const damp::DirectQuadrature<float> meas{.d = 0.3f, .q = 2.5f};
        const damp::DirectQuadrature<float> applied{.d = -1.5f, .q = 3.0f}; // what another source drove
        constexpr float                     omega_e = 900.0f;
        for (int k = 0; k < 5; ++k) {
            foc.track(applied, ref, meas, omega_e, Ts);
        }
        const auto cmd = foc.step(ref, meas, omega_e, Ts);
        CHECK(cmd.Vdq.d == doctest::Approx(applied.d).epsilon(1e-4f));
        CHECK(cmd.Vdq.q == doctest::Approx(applied.q).epsilon(1e-4f));
    }

    TEST_CASE("SPM datasheet constant conversions") {
        using namespace damp::motor;
        using damp::motor::spm::flux_from_Kv;
        using damp::motor::spm::flux_from_torque_constant;
        using damp::motor::spm::iq_from_torque;
        using damp::motor::spm::motor_constant;
        using damp::motor::spm::torque_constant_from_flux;
        using damp::motor::spm::torque_constant_from_Kv;

        const double p = 7.0;
        const double lambda = 0.00295;

        const double Kt = torque_constant_from_flux(p, lambda);
        CHECK(Kt == doctest::Approx(1.5 * p * lambda));
        CHECK(flux_from_torque_constant(p, Kt) == doctest::Approx(lambda));
        CHECK(iq_from_torque(2.0, p, lambda) == doctest::Approx(2.0 / Kt));

        const double Kv = 270.0;
        CHECK(torque_constant_from_Kv(Kv) * Kv == doctest::Approx(8.2699).epsilon(1e-3));
        CHECK(flux_from_Kv(p, Kv) == doctest::Approx(flux_from_torque_constant(p, torque_constant_from_Kv(Kv))));
        CHECK(motor_constant(Kt, 0.039) == doctest::Approx(Kt / std::sqrt(0.039)));

        CHECK(voltage_circle_radius(24.0) == doctest::Approx(24.0 / std::sqrt(3.0)));
        CHECK(voltage_circle_radius(24.0, 0.9) == doctest::Approx(0.9 * 24.0 / std::sqrt(3.0)));

        // Unloaded SPMSM (Id = Iq = 0): ω_base = Vmax / λ
        const double Vmax = voltage_circle_radius(24.0);
        CHECK(Vmax / lambda == doctest::Approx(24.0 / std::sqrt(3.0) / lambda));
    }
}
