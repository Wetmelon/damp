// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <array>
#include <cmath>
#include <limits>

#include "damp/backend.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/dob.hpp"
#include "damp/estimation/update_status.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "ulps.hpp"

using namespace damp;
using design::DesignStatus;

// The innovation DOB is a lightweight SISO estimator:
//   innovation = y_measured − y_predicted
//   d_hat[k+1] = (1 − leak)·d_hat[k] + innovation_weight·innovation
// with innovation_weight = 1 − e^(−ω_b·Ts) and leak = 1 − e^(−Ts/τ), an optional innovation deadband and a box
// on d̂. These tests cover the design, the recursion's tracking and steady state, the deadband,
// the box and the runtime's gains and limits.
//
// @see Li et al., "Disturbance Observer-Based Control" (CRC Press, 2016).

TEST_SUITE("Innovation DOB") {
    TEST_CASE_TEMPLATE("design::innovation_dob turns a bandwidth and a leak time into the per-sample innovation weight and leak", T, float, double) {
        const T    Ts = static_cast<T>(1e-3);
        const auto res = design::innovation_dob<T>({.bandwidth = T{50}, .leak_time = T{2}}, Ts);
        REQUIRE(res.success);
        CHECK(damp::test::within_ulps(res.innovation_weight, static_cast<T>(-std::expm1(-50.0 * 1e-3)), T{16}));
        CHECK(damp::test::within_ulps(res.leak, static_cast<T>(-std::expm1(-1e-3 / 2.0)), T{16}));
        CHECK(damp::test::within_ulps(res.steady_state_gain, res.innovation_weight / res.leak));
        CHECK(res.Ts == Ts);

        // A slow observer at a fast rate keeps its digits in float: 1 − e^(−x) without the cancellation.
        const auto slow = design::innovation_dob<T>({.bandwidth = static_cast<T>(0.01)}, static_cast<T>(1e-5));
        REQUIRE(slow.success);
        CHECK(damp::test::within_ulps(slow.innovation_weight, static_cast<T>(-std::expm1(-1e-7)), T{16}));

        // No leak: 0 (the default) or unbounded; an integrator has no steady-state gain.
        CHECK(design::innovation_dob<T>({.bandwidth = T{50}}, Ts).leak == T{0});
        CHECK(design::innovation_dob<T>({.bandwidth = T{50}, .leak_time = std::numeric_limits<T>::max()}, Ts).leak == T{0});
        CHECK(design::innovation_dob<T>({.bandwidth = T{50}}, Ts).steady_state_gain == T{0});
    }

    TEST_CASE("design::innovation_dob refuses what does not run") {
        CHECK(design::innovation_dob({.bandwidth = 50.0}, 0.0).status == DesignStatus::invalid_sample_time);
        CHECK(design::innovation_dob({.bandwidth = 0.0}, 1e-3).status == DesignStatus::invalid_parameter);
        CHECK(design::innovation_dob({.bandwidth = -1.0}, 1e-3).status == DesignStatus::invalid_parameter);
        CHECK(design::innovation_dob({.bandwidth = 50.0, .leak_time = -1.0}, 1e-3).status == DesignStatus::invalid_parameter);
        CHECK(design::innovation_dob({.bandwidth = 50.0}, 1e-3, design::InnovationDeadband{.threshold = -0.1}).status == DesignStatus::invalid_parameter);
        CHECK(design::innovation_dob({.bandwidth = 50.0}, 1e-3, design::DisturbanceLimits{.lower = {1.0}, .upper = {-1.0}}).status == DesignStatus::invalid_parameter);
        constexpr auto bad = design::innovation_dob({.bandwidth = -1.0}, 1e-3);
        static_assert(!bad.success && bad.status == DesignStatus::invalid_parameter);
        CHECK_FALSE(InnovationDOB<double>{}.valid()); // default-constructed: no design to run
    }

    TEST_CASE_TEMPLATE("with the prediction carrying d̂, d̂ follows d at the bandwidth: d(1 − e^(−ω·k·Ts))", T, float, double) {
        const T          Ts = static_cast<T>(1e-3);
        const T          omega = T{50};
        InnovationDOB<T> dob{design::innovation_dob<T>({.bandwidth = omega}, Ts)};
        const T          d = T{3};
        T                worst = T{0};
        for (int k = 1; k <= 200; ++k) {
            dob.update(dob.disturbance_estimate(), d); // ŷ = d̂ on a model whose output is the disturbance
            REQUIRE(dob.last_status() == UpdateStatus::ok);
            const T expected = static_cast<T>(-3.0 * std::expm1(-50.0 * 1e-3 * k));
            worst = std::max(worst, std::abs(dob.disturbance_estimate() - expected));
        }
        CHECK(worst <= T{64} * std::numeric_limits<T>::epsilon() * d);
    }

    TEST_CASE("a leaky integrator settles at (innovation_weight/leak)·innovation") {
        // With a constant innovation not fed back, d̂ settles at innovation_weight/leak times it.
        const auto            res = design::innovation_dob({.bandwidth = 20.0, .leak_time = 0.05}, 1e-3);
        InnovationDOB<double> dob{res};
        for (int k = 0; k < 2000; ++k) {
            dob.update(0.0, 1.0);
            REQUIRE(dob.last_status() == UpdateStatus::ok);
        }
        CHECK(dob.disturbance_estimate() == doctest::Approx(res.steady_state_gain).epsilon(1e-6));
    }

    TEST_CASE("InnovationDOB ticks under constant evaluation: d̂ follows d at the bandwidth") {
        constexpr double d_hat = [] {
            InnovationDOB<double> dob{design::innovation_dob({.bandwidth = 200.0}, 1e-3)};
            for (int k = 0; k < 5; ++k) {
                dob.update(dob.disturbance_estimate(), 2.0);
            }
            return dob.disturbance_estimate();
        }();
        static_assert(damp::abs(d_hat - (2.0 * (1.0 - damp::exp(-1.0)))) < 1e-12); // ω·k·Ts = 1
    }

    TEST_CASE("compensate subtracts the disturbance estimate from the command") {
        InnovationDOB<double> dob{design::innovation_dob({.bandwidth = 200.0}, 1e-3)};
        for (int k = 0; k < 200; ++k) {
            dob.update(dob.disturbance_estimate(), 2.0);
            REQUIRE(dob.last_status() == UpdateStatus::ok);
        }
        CHECK(dob.compensate(10.0) == doctest::Approx(8.0).epsilon(1e-6));
    }

    TEST_CASE("an innovation inside the deadband leaves the estimate") {
        InnovationDOB<double> dob{design::innovation_dob({.bandwidth = 200.0}, 1e-3, design::InnovationDeadband{.threshold = 0.1})};
        CHECK(dob.deadband() == 0.1);
        for (int k = 0; k < 50; ++k) {
            dob.update(0.0, 0.05);
            REQUIRE(dob.last_status() == UpdateStatus::ok);
        }
        CHECK(dob.disturbance_estimate() == 0.0);
        dob.update(0.0, 1.0);
        REQUIRE(dob.last_status() == UpdateStatus::ok);
        CHECK(dob.disturbance_estimate() > 0.0);
    }

    TEST_CASE_TEMPLATE("DisturbanceLimits clamp the estimate, and set_limits moves the box", T, float, double) {
        InnovationDOB<T> dob{design::innovation_dob<T>({.bandwidth = T{200}}, static_cast<T>(1e-3), design::DisturbanceLimits<1, T>{.lower = {T{-1}}, .upper = {T{1}}})};
        for (int k = 0; k < 200; ++k) {
            dob.update(T{0}, T{100});
            REQUIRE(dob.last_status() == UpdateStatus::ok);
        }
        CHECK(dob.disturbance_estimate() == T{1});
        CHECK(dob.disturbance_limits().upper[0] == T{1});

        auto lim = dob.disturbance_limits();
        lim.upper = static_cast<T>(0.5);
        REQUIRE(dob.set_limits(lim));
        CHECK(dob.disturbance_estimate() == static_cast<T>(0.5)); // clamped at once

        lim.lower = T{2}; // not a box
        CHECK_FALSE(dob.set_limits(lim));
        CHECK(dob.disturbance_limits().upper[0] == static_cast<T>(0.5));
    }

    TEST_CASE("gains() and set_gains() retune the bandwidth at the design's Ts, all or none") {
        InnovationDOB<double> dob{design::innovation_dob({.bandwidth = 50.0, .leak_time = 2.0}, 1e-3)};
        dob.update(0.0, 1.0);
        REQUIRE(dob.last_status() == UpdateStatus::ok);
        const double held = dob.disturbance_estimate();
        CHECK(dob.gains().bandwidth == 50.0);
        REQUIRE(dob.set_gains({.bandwidth = 100.0, .leak_time = 2.0}));
        CHECK(dob.innovation_weight() == doctest::Approx(-std::expm1(-0.1)).epsilon(1e-15));
        CHECK(dob.disturbance_estimate() == held); // d̂ kept
        CHECK_FALSE(dob.set_gains({.bandwidth = -1.0}));
        CHECK(dob.gains().bandwidth == 100.0);
        CHECK(dob.sample_time() == 1e-3);
    }

    TEST_CASE("reset clears state; a failed design stays inert") {
        InnovationDOB<double> dob{design::innovation_dob({.bandwidth = 500.0}, 1e-3)};
        dob.update(0.0, 5.0);
        REQUIRE(dob.last_status() == UpdateStatus::ok);
        REQUIRE(dob.disturbance_estimate() != 0.0);
        dob.reset();
        CHECK(dob.disturbance_estimate() == 0.0);
        CHECK(dob.innovation() == 0.0);

        InnovationDOB<double> bad{design::innovation_dob({.bandwidth = -1.0}, 1e-3)};
        CHECK_FALSE(bad.valid());
        bad.update(0.0, 1.0);
        CHECK(bad.last_status() == UpdateStatus::refused);
        bad.reset();
        bad.update(0.0, 1.0);
        CHECK(bad.last_status() == UpdateStatus::refused);
    }

    TEST_CASE("as<float>() converts the design result, an unbounded leak time staying unbounded") {
        const auto res = design::innovation_dob({.bandwidth = 50.0, .leak_time = std::numeric_limits<double>::max()}, 1e-3, design::InnovationDeadband{.threshold = 0.01}, design::DisturbanceLimits{.upper = {5.0}});
        const auto rf = res.as<float>();
        CHECK(rf.success);
        CHECK(rf.innovation_weight == doctest::Approx(res.innovation_weight));
        CHECK(rf.deadband == doctest::Approx(0.01f));
        CHECK(rf.limits.disturbance.upper(0) == doctest::Approx(5.0f));
        CHECK(rf.gains.leak_time >= std::numeric_limits<float>::max() / 4.0f);
        static constinit InnovationDOB<float> deployed{design::innovation_dob({.bandwidth = 50.0}, 1e-3).as<float>()};
        CHECK(deployed.valid());
    }
}

// ---------------------------------------------------------------------------
// Ohnishi's Pn^-1 * Q disturbance observer
// ---------------------------------------------------------------------------

namespace {
// First-order discrete plant y[k] = alpha*y[k-1] + beta*(u[k] + d[k]).
// As a z^-1 transfer function from (u+d) to y:  Pn = beta / (1 - alpha z^-1).
constexpr double alpha = 0.9;
constexpr double beta = 0.1;
// 1st-order low-pass Q = (1 - rho) / (1 - rho z^-1)  (unity DC gain), rho = e^(−ω_q·Ts).
constexpr double rho = 0.85;

/** The discrete plant x⁺ = αx + βu, y = x, at Ts = 1 s. */
constexpr StateSpace<1, 1, 1> discrete_plant() {
    return StateSpace{.A = Matrix{{alpha}}, .B = Matrix{{beta}}, .C = Matrix{{1.0}}, .Ts = 1.0};
}

auto make_dob() {
    return design::dob(discrete_plant(), design::DOBSpec{.bandwidth = -std::log(rho)});
}
} // namespace

TEST_SUITE("DOB") {
    TEST_CASE("the discrete form forms Q*Pn^-1 from the plant and Q's bandwidth") {
        const auto d = make_dob();
        REQUIRE(d.success);
        CHECK(d.Ts == 1.0);
        // Fy = Q*Pn^-1 = (Qn * An)/(Qd * Bn). Numerator = (1-rho)*[1,-alpha].
        CHECK(d.fy_num[0] == doctest::Approx((1.0 - rho)));
        CHECK(d.fy_num[1] == doctest::Approx(-(1.0 - rho) * alpha));
        CHECK(d.fy_den[0] == doctest::Approx(beta));        // Qd[0]*Bn[0] = 1*beta
        CHECK(d.fy_den[1] == doctest::Approx(-rho * beta)); // Qd[1]*Bn[0]
        CHECK(d.fu_num[0] == doctest::Approx(1.0 - rho));   // Fu = Q
        CHECK(d.fu_den[1] == doctest::Approx(-rho));
        CHECK(d.q_tf().num[0] == doctest::Approx(d.fu_num[0]));
        CHECK(d.fy_tf().den[0] == doctest::Approx(d.fy_den[0]));
    }

    TEST_CASE_TEMPLATE("the sampled form is the discrete form on discretize(plant, Ts)", T, float, double) {
        const T                      Ts = static_cast<T>(1e-3);
        const StateSpace<2, 1, 1, T> plant{.A = Matrix<2, 2, T>{{T{0}, T{1}}, {T{-100}, T{-20}}}, .B = Matrix<2, 1, T>{{T{0}}, {T{100}}}, .C = Matrix<1, 2, T>{{T{1}, T{0}}}};
        const auto                   sampled = design::dob<2>(plant, Ts, design::DOBSpec{.bandwidth = T{200}});
        const auto                   discrete = design::dob<2>(*discretize(plant, Ts), design::DOBSpec{.bandwidth = T{200}});
        REQUIRE(sampled.success);
        REQUIRE(discrete.success);
        for (size_t i = 0; i < sampled.fy_num.size(); ++i) {
            CHECK(damp::test::within_ulps(sampled.fy_num[i], discrete.fy_num[i], T{64}));
        }
        // Q has unity DC gain: Qn = Σ Qd.
        T sum = T{0};
        for (const T c : sampled.fu_den) {
            sum += c;
        }
        CHECK(damp::test::within_ulps(sampled.fu_num[0], sum, T{64}));
    }

    TEST_CASE("rejects a step load disturbance (nominal model matches plant)") {
        DOB dob{make_dob()};
        REQUIRE(dob.valid());
        double       y = 0.0;
        const double d = 1.0;
        for (int k = 0; k < 400; ++k) {
            const double u = dob.step(y, 0.0); // u = -d_hat
            y = alpha * y + beta * (u + d);
        }
        CHECK(std::abs(y) < 1e-3);
        CHECK(dob.disturbance_estimate() == doctest::Approx(1.0).epsilon(1e-2));
    }

    TEST_CASE("still rejects a DC disturbance under model mismatch") {
        DOB          dob{make_dob()};
        const double alpha_act = 0.88;
        const double beta_act = 0.12;
        double       y = 0.0;
        for (int k = 0; k < 1500; ++k) {
            const double u = dob.step(y, 0.0);
            y = alpha_act * y + beta_act * (u + 1.0);
        }
        CHECK(std::abs(y) < 5e-2);
    }

    TEST_CASE("step() estimates the disturbance under a varying command") {
        DOB          dob{make_dob()};
        const double d = 0.5;
        double       y = 0.0;
        for (int k = 0; k < 400; ++k) {
            const double u = dob.step(y, std::sin(0.2 * k));
            y = alpha * y + beta * (u + d);
        }
        CHECK(dob.disturbance_estimate() == doctest::Approx(d).epsilon(1e-9));
    }

    TEST_CASE("DisturbanceLimits clamp the estimate, and set_limits moves the box") {
        DOB    dob{design::dob(discrete_plant(), design::DOBSpec{.bandwidth = -std::log(rho)}, design::DisturbanceLimits{.lower = {-0.3}, .upper = {0.3}})};
        double y = 0.0;
        for (int k = 0; k < 400; ++k) {
            const double u = dob.step(y, 0.0);
            y = alpha * y + beta * (u + 1.0);
        }
        CHECK(dob.disturbance_estimate() == 0.3);
        auto lim = dob.disturbance_limits();
        lim.upper = 0.2;
        REQUIRE(dob.set_limits(lim));
        CHECK(dob.disturbance_estimate() == 0.2);
        lim.lower = 1.0;
        CHECK_FALSE(dob.set_limits(lim));
    }

    TEST_CASE("dob refuses a sampled plant whose inverse is unstable, and what does not run") {
        constexpr double Ts = 1e-3;
        // ZOH double integrator, delay removed: Bn = Ts²/2·(1 + z⁻¹), a zero at z = −1.
        const StateSpace<2, 1, 1> di{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
        CHECK_FALSE(design::dob(di, Ts, design::DOBSpec{.bandwidth = 100.0}).success);
        // ZOH triple integrator: a zero at z ≈ −3.73.
        const StateSpace<3, 1, 1> ti{.A = Matrix{{0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}, {0.0, 0.0, 0.0}}, .B = Matrix{{0.0}, {0.0}, {1.0}}, .C = Matrix{{1.0, 0.0, 0.0}}};
        CHECK(design::dob(ti, Ts, design::DOBSpec{.bandwidth = 100.0}).status == DesignStatus::not_stabilizable);
        // 1/(s(s+1)) at Ts = 0.01: the sampling zero sits just inside, at z ≈ −0.997, and passes.
        const StateSpace<2, 1, 1> rd2{.A = Matrix{{0.0, 1.0}, {0.0, -1.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
        CHECK(design::dob<2>(rd2, 0.01, design::DOBSpec{.bandwidth = 20.0}).success);
        // The domain: a Ts, a continuous plant on the discrete form, a feedthrough, a Q bandwidth.
        CHECK(design::dob(rd2, 0.0, design::DOBSpec{.bandwidth = 20.0}).status == DesignStatus::invalid_sample_time);
        CHECK(design::dob(rd2, design::DOBSpec{.bandwidth = 20.0}).status == DesignStatus::invalid_sample_time);
        CHECK(design::dob(rd2, 0.01, design::DOBSpec{.bandwidth = 0.0}).status == DesignStatus::invalid_parameter);
        auto through = rd2;
        through.D(0, 0) = 1.0;
        CHECK(design::dob(through, 0.01, design::DOBSpec{.bandwidth = 20.0}).status == DesignStatus::invalid_parameter);
    }

    TEST_CASE("the coefficient kernel refuses an unstable inverse or Q, and reads realizability scale-free") {
        const damp::array<double, 1> Qn{0.1};
        const damp::array<double, 2> Qd{1.0, -0.9};
        // A zero inside the unit circle (z = −0.5) is invertible.
        CHECK(design::detail::dob_from(damp::array<double, 2>{0.1, 0.05}, damp::array<double, 2>{1.0, -0.9}, Qn, Qd).success);
        // Complex zeros at radius √0.8 pass; on the unit circle they are refused.
        CHECK(design::detail::dob_from(damp::array<double, 3>{1.0, -1.6, 0.8}, damp::array<double, 2>{1.0, -0.9}, Qn, Qd).success);
        CHECK_FALSE(design::detail::dob_from(damp::array<double, 3>{1.0, -1.6, 1.0}, damp::array<double, 2>{1.0, -0.9}, Qn, Qd).success);
        // An unstable Q-filter is refused.
        CHECK_FALSE(design::detail::dob_from(damp::array<double, 1>{0.1}, damp::array<double, 2>{1.0, -0.9}, Qn, damp::array<double, 2>{1.0, -1.1}).success);
        // Same plant, input in different units: Bn[0] ≠ 0 either way; a true input delay is refused.
        CHECK(design::detail::dob_from(damp::array<double, 1>{1e-13}, damp::array<double, 2>{1.0, -0.9}, Qn, Qd).success);
        CHECK_FALSE(design::detail::dob_from(damp::array<double, 2>{0.0, 1e-13}, damp::array<double, 2>{1.0, -0.9}, Qn, Qd).success);
    }

    TEST_CASE("the inverse filter is held monic: divided through by its leading coefficient once, refused when it cannot be") {
        constexpr auto f = detail::MonicIir<2, 2, double>::of({1.0, 0.5}, {4.0, -2.0});
        static_assert(f.has_value());
        static_assert(f->den[0] == 1.0 && f->den[1] == -0.5 && f->num[0] == 0.25 && f->num[1] == 0.125);
        static_assert(!detail::MonicIir<2, 2, double>::of({1.0, 0.5}, {0.0, 1.0}).has_value());
        static_assert(!detail::MonicIir<2, 2, float>::of({1.0f, 0.5f}, {1e-39f, 1.0f}).has_value()); // subnormal: 1/d₀ overflows
        // The monic filter is the same filter: y[k] = (x[k] − d₁·w[k−1])/d₀ through num, to rounding.
        detail::IirDF2<2, 2, double> g{};
        const auto                   ref = [](double x, double& w) {
            const double w0 = (x + 2.0 * w) / 4.0;
            const double y = (1.0 * w0) + (0.5 * w);
            w = w0;
            return y;
        };
        double w = 0.0;
        for (const double x : {1.0, -3.0, 0.25, 7.0, 0.0}) {
            CHECK(g.step(*f, x) == doctest::Approx(ref(x, w)).epsilon(1e-14));
        }
    }

    TEST_CASE("DOB deploys with static constinit") {
        static constinit DOB<1, 2, 1, 2, double> cdob{design::dob(discrete_plant(), design::DOBSpec{.bandwidth = 0.1625})};
        CHECK(cdob.valid());
    }

    TEST_CASE("invalid design is inert; reset clears filter state") {
        DOB bad{design::dob(discrete_plant(), design::DOBSpec{.bandwidth = -1.0})};
        CHECK_FALSE(bad.valid());
        CHECK(bad.step(1.0, 3.0) == doctest::Approx(3.0)); // pass-through

        DOB dob{make_dob()};
        (void)dob.step(1.0, 0.0);
        dob.reset();
        CHECK(dob.disturbance_estimate() == doctest::Approx(0.0));
    }

    TEST_CASE("float deployment via as<float>() of a sampled design") {
        // 10/(s + 10) at Ts = 0.01: a = e^(−0.1), the DOB on its ZOH model, in float.
        const StateSpace<1, 1, 1> plant{.A = Matrix{{-10.0}}, .B = Matrix{{10.0}}, .C = Matrix{{1.0}}};
        DOB                       dob{design::dob(plant, 0.01, design::DOBSpec{.bandwidth = 30.0}).as<float>()};
        REQUIRE(dob.valid());
        const float a = std::exp(-0.1f);
        float       y = 0.0f;
        for (int k = 0; k < 600; ++k) {
            const float u = dob.step(y, 0.0f);
            y = (a * y) + ((1.0f - a) * (u + 1.0f));
        }
        CHECK(std::abs(y) < 1e-3f);
        CHECK(dob.disturbance_estimate() == doctest::Approx(1.0f).epsilon(1e-3));
    }

    TEST_CASE_TEMPLATE("a slow Q of two or three sections keeps float's accuracy (ω_q·Ts < 1e-2)", T, float, double) {
        //! 2/(0.5·s + 1) at Ts = 1 ms, Q's corner at 5 rad/s: each section's pole is e^(−0.005). Q as an
        //! expanded z⁻¹ polynomial, (1 − p·z⁻¹)^NQ, cannot hold its repeated pole in float: its
        //! coefficients round, the poles split and Q's DC gain leaves 1, by percent at three sections.
        //! Run as NQ first-order sections, each s ← s + (1 − p)·(x − s), d̂ settles on the load.
        const StateSpace<1, 1, 1> plant{.A = Matrix{{-2.0}}, .B = Matrix{{4.0}}, .C = Matrix{{1.0}}};
        constexpr double          Ts = 1e-3;
        constexpr double          load = 0.3;
        const auto                sampled = *discretize(plant, Ts);
        const auto                check = [&](auto dob) {
            REQUIRE(dob.valid());
            double y = 0.0;
            for (int k = 0; k < 6000; ++k) {
                const double command = 0.2 * std::sin(0.003 * k); // a slow command the plant follows
                const double u = static_cast<double>(dob.step(static_cast<T>(y), static_cast<T>(command)));
                y = (sampled.A(0, 0) * y) + (sampled.B(0, 0) * (u + load));
            }
            CHECK(static_cast<double>(dob.disturbance_estimate()) == doctest::Approx(load).epsilon(2e-3));
        };
        check(DOB{damp::as<T>(design::dob<2>(plant, Ts, design::DOBSpec{.bandwidth = 5.0}))});
        check(DOB{damp::as<T>(design::dob<3>(plant, Ts, design::DOBSpec{.bandwidth = 5.0}))});
    }

    TEST_CASE("DOB is constexpr-evaluable") {
        constexpr double y_final = []() consteval {
            DOB    dob{design::dob(discrete_plant(), design::DOBSpec{.bandwidth = 0.1625})};
            double y = 0.0;
            for (int k = 0; k < 400; ++k) {
                const double u = dob.step(y, 0.0);
                y = 0.9 * y + 0.1 * (u + 1.0);
            }
            return y;
        }();
        static_assert(y_final < 1e-3 && y_final > -1e-3, "DOB must reject the DC load at compile time");
        CHECK(y_final == doctest::Approx(0.0).epsilon(1e-3));
    }

    TEST_CASE("back_calculate: the estimate does not absorb what a clamp cut off") {
        DOB          told{make_dob()};
        DOB          untold{make_dob()};
        const double d = 1.0; // a load the ±0.5 actuator cannot cancel
        const double rail = 0.5;
        double       y_t = 0.0;
        double       y_u = 0.0;
        for (int k = 0; k < 400; ++k) {
            const double u_t = damp::clamp(told.step(y_t, 0.0), -rail, rail);
            told.back_calculate(u_t);
            const double u_u = damp::clamp(untold.step(y_u, 0.0), -rail, rail);
            y_t = (alpha * y_t) + (beta * (u_t + d));
            y_u = (alpha * y_u) + (beta * (u_u + d));
        }
        CHECK(told.disturbance_estimate() == doctest::Approx(d).epsilon(1e-3));
        CHECK(untold.disturbance_estimate() > 5.0 * d);
    }
}
