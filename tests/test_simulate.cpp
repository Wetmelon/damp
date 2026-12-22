// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <ios>
#include <sstream>
#include <string>
#include <vector>

#include "damp/analysis/run_metrics.hpp"
#include "damp/analysis/time_response.hpp"
#include "damp/backend.hpp"
#include "damp/controllers/lqr.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/simulation/integrator.hpp"
#include "damp/simulation/noise.hpp"
#include "damp/simulation/recorder.hpp"
#include "damp/simulation/sampled_options.hpp"
#include "damp/simulation/simulate.hpp"
#include "damp/simulation/solver.hpp"
#include "damp/simulation/sweep.hpp"
#include "damp/simulation/trace_export.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;
using namespace damp::sim;

namespace {
struct ConstController {
    double u{2.0};
    double step(double, double) { return u; }
    void   reset() {}
};

/// A solver that fails before its first sample
struct Failing {
    template<typename F>
    SolveResult<2, double> solve(const F& /*f*/, const ColVec<2>& /*x0*/, const damp::pair<double, double>& /*t_span*/) const {
        SolveResult<2, double> none;
        none.success = false;
        return none;
    }
};

} // namespace

// Pendulum parameters for simulation tests
constexpr double g_pend = 9.81;
constexpr double L_pend = 1.0;
constexpr double m_pend = 1.0;
constexpr double b_pend = 0.1;

TEST_CASE("simulate_state_feedback - pendulum converges under LQR") {
    // Linearize at upright equilibrium
    Matrix<2, 2> A{{0.0, 1.0}, {g_pend / L_pend, -b_pend / (m_pend * L_pend * L_pend)}};
    Matrix<2, 1> B{{0.0}, {1.0 / (m_pend * L_pend * L_pend)}};

    auto Q = Matrix<2, 2>::identity() * 10.0;
    auto R = Matrix{{1.0}};
    auto Ts = 0.01;

    auto lqr_result = design::state_feedback(StateSpace{.A = A, .B = B, .C = Matrix{{1.0, 0.0}}}, Ts, design::LQRCost{.Q = Q, .R = R});
    CHECK(lqr_result.success);
    auto controller = LQR{lqr_result};

    // Nonlinear plant
    auto plant = [](double /*t*/, const ColVec<2>& x, const ColVec<1>& u) -> ColVec<2> {
        double theta = x(0, 0);
        double theta_dot = x(1, 0);
        double torque = u(0, 0);

        double theta_ddot = ((g_pend / L_pend) * damp::sin(theta))
                          - ((b_pend / (m_pend * L_pend * L_pend)) * theta_dot)
                          + ((1.0 / (m_pend * L_pend * L_pend)) * torque);

        return ColVec<2>{theta_dot, theta_ddot};
    };

    auto output = [](const ColVec<2>& x) -> ColVec<2> { return x; };
    auto ctrl = [&](const ColVec<2>& x) -> ColVec<1> { return controller.step(x); };

    RK4<2>          rk4;
    FixedStepSolver solver(rk4, 0.001);

    // Start at 15 degrees
    ColVec x0{0.2618, 0.0};
    auto   sim = simulate_state_feedback(plant, output, ctrl, solver, x0, {0.0, 5.0});

    // Should converge to near zero by 5 seconds
    CHECK(sim.x.back()(0, 0) == doctest::Approx(0.0).epsilon(0.01));
    CHECK(sim.x.back()(1, 0) == doctest::Approx(0.0).epsilon(0.01));

    // Check that we recorded everything
    CHECK(sim.t.size() == sim.x.size());
    CHECK(sim.t.size() == sim.y.size());
    CHECK(sim.t.size() == sim.u.size());
}

TEST_CASE("simulate_lti - matches step_response for zero-input") {
    // Simple 1st-order system: dx/dt = -x, y = x
    Matrix     A{{-1.0}};
    Matrix     B{{1.0}};
    Matrix     C{{1.0}};
    StateSpace sys{.A = A, .B = B, .C = C, .Ts = 0.0};

    // Zero control (free response)
    auto controller = [](const ColVec<1>& /*y*/) -> ColVec<1> {
        return ColVec{0.0};
    };

    RK4<1>          rk4;
    FixedStepSolver solver(rk4, 0.01);

    ColVec x0{1.0};
    auto   sim = simulate_lti(sys, controller, solver, x0, {0.0, 3.0});

    // x(t) = exp(-t), so x(3) ≈ 0.0498
    CHECK(sim.x.back()(0, 0) == doctest::Approx(std::exp(-3.0)).epsilon(1e-6));
}

TEST_CASE("SIL: PIDController tracks a step on a first-order plant (simulate_lti_siso)") {
    // Plant G(s) = 1/(s+1):  ẋ = -x + u, y = x.  PI designed for ~unit DC gain tracking.
    constexpr double Ts = 0.01;
    StateSpace       sys{
        .A = Matrix{{-1.0}},
        .B = Matrix{{1.0}},
        .C = Matrix{{1.0}},
        .Ts = 0.0,
    };

    // design::… → discretize → controller (same shape as on target; double for SIL).
    auto pid = PIController<double>{design::pid(design::Parallel{.Kp = 4.0, .Ki = 8.0}, Ts)};

    RK4<1>          rk4;
    FixedStepSolver fine{rk4, Ts / 10.0}; // 10× plant substeps per control tick

    ColVec       x0{0.0};
    const double r = 1.0;
    auto         sil = simulate_lti_siso(sys, pid, r, fine, Ts, x0, {0.0, 3.0});

    CHECK(sil.t.size() > 10);
    CHECK(sil.y.back()[0] == doctest::Approx(r).epsilon(0.05)); // settled near the step
    CHECK(sil.u.back()[0] == doctest::Approx(r).epsilon(0.15)); // DC: u_ss = r for this plant
}

TEST_CASE("simulate_discrete - basic feedback") {
    // Discrete integrator: x_{k+1} = x_k + Ts * u_k
    double       Ts = 0.1;
    Matrix       A_d{{1.0}};
    Matrix<1, 1> B_d{{Ts}};
    Matrix       C_d{{1.0}};
    StateSpace   sys{.A = A_d, .B = B_d, .C = C_d, .Ts = Ts};

    // Simple proportional controller: u = -10 * y (drives x to 0)
    auto controller = [](const ColVec<1>& y) -> ColVec<1> {
        return ColVec<1>{-10.0 * y(0, 0)};
    };

    ColVec x0{1.0};
    auto   sim = simulate_discrete(sys, controller, x0, 100);

    CHECK(sim.t.size() == 101);
    CHECK(sim.t.front() == 0.0);
    CHECK(sim.t.back() == doctest::Approx(10.0).epsilon(1e-10));

    // State should converge to zero
    CHECK(sim.x.back()(0, 0) == doctest::Approx(0.0).epsilon(1e-6));
}

TEST_CASE("simulate - output feedback with D matrix") {
    // Controller: u = 0 (open loop, step input via plant)
    auto plant = [](double /*t*/, const ColVec<1>& x, const ColVec<1>& u) -> ColVec<1> {
        return ColVec<1>{(-2.0 * x(0, 0)) + u(0, 0)};
    };
    auto output = [](const ColVec<1>& x) -> ColVec<1> { return x; };
    auto ctrl = [](const ColVec<1>& /*y*/) -> ColVec<1> { return ColVec{1.0}; }; // Constant input

    RK4<1>          rk4;
    FixedStepSolver solver(rk4, 0.01);

    ColVec x0{0.0};
    auto   sim = simulate(plant, output, ctrl, solver, x0, {0.0, 5.0});

    // Steady state: dx/dt=0 => x = u/2 = 0.5
    CHECK(sim.x.back()(0, 0) == doctest::Approx(0.5).epsilon(0.01));
}

TEST_CASE("simulate_discrete_nonlinear - logistic-style nonlinear map") {
    // Natively-discrete nonlinear plant with no continuous-time analogue:
    //   x[k+1] = x[k] + Ts*(-x[k]^3 + u[k])
    // A cubic restoring term — not expressible as Ax+Bu, so this must use the
    // discrete nonlinear path, not simulate_discrete (linear) or the ODE solver.
    const double Ts = 0.01;

    auto plant = [&](std::size_t /*k*/, const ColVec<1>& x, const ColVec<1>& u) -> ColVec<1> {
        const double xv = x(0, 0);
        return ColVec<1>{xv + (Ts * (-(xv * xv * xv) + u(0, 0)))};
    };
    auto output = [](const ColVec<1>& x) -> ColVec<1> { return x; };
    // Constant input u = 8 → equilibrium where x^3 = 8 → x = 2.
    auto ctrl = [](const ColVec<1>& /*y*/) -> ColVec<1> { return ColVec{8.0}; };

    auto sim = simulate_discrete_nonlinear(plant, output, ctrl, ColVec{0.0}, Ts, 5000);

    CHECK(sim.t.size() == 5001);
    CHECK(sim.t.front() == 0.0);
    CHECK(sim.t.back() == doctest::Approx(50.0).epsilon(1e-9));
    CHECK(sim.x.back()(0, 0) == doctest::Approx(2.0).epsilon(1e-3)); // settles at cube root of 8
}

TEST_CASE("simulate_discrete_nonlinear - matches simulate_discrete on a linear plant") {
    // When f(k,x,u) = Ax + Bu, the nonlinear path must reproduce the linear one.
    const double Ts = 0.1;
    Matrix       A{{1.0}};
    Matrix<1, 1> B{{Ts}};
    Matrix       C{{1.0}};
    StateSpace   sys{.A = A, .B = B, .C = C, .Ts = Ts};

    auto ctrl = [](const ColVec<1>& y) -> ColVec<1> { return ColVec<1>{-10.0 * y(0, 0)}; };

    auto lin = simulate_discrete(sys, ctrl, ColVec{1.0}, 100);

    auto plant = [&](std::size_t, const ColVec<1>& x, const ColVec<1>& u) -> ColVec<1> {
        return A * x + B * u;
    };
    auto output = [&](const ColVec<1>& x) -> ColVec<1> { return C * x; };
    auto nl = simulate_discrete_nonlinear(plant, output, ctrl, ColVec{1.0}, Ts, 100);

    REQUIRE(lin.x.size() == nl.x.size());
    for (std::size_t k = 0; k < lin.x.size(); ++k) {
        CHECK(nl.x[k](0, 0) == doctest::Approx(lin.x[k](0, 0)));
        CHECK(nl.t[k] == doctest::Approx(lin.t[k]));
    }
}

TEST_CASE("SimulationResult has consistent sizes") {
    auto plant = [](double, const ColVec<1>& x, const ColVec<1>& u) -> ColVec<1> { return -x + u; };
    auto output = [](const ColVec<1>& x) -> ColVec<1> { return x; };
    auto ctrl = [](const ColVec<1>&) -> ColVec<1> { return ColVec{0.0}; };

    RK4<1>          rk4;
    FixedStepSolver solver(rk4, 0.1);

    auto sim = simulate(plant, output, ctrl, solver, ColVec{1.0}, {0.0, 1.0});

    CHECK(sim.t.size() == sim.x.size());
    CHECK(sim.t.size() == sim.y.size());
    CHECK(sim.t.size() == sim.u.size());
    CHECK(sim.t.front() == 0.0);
    CHECK(sim.t.back() == doctest::Approx(1.0).epsilon(0.01));
}

TEST_CASE("simulate_discrete - biproper plant includes D*u in y") {
    // Pure feedthrough biproper: A=B=C=0, D=2 → y = 2u for every sample.
    const double Ts = 0.1;
    StateSpace   sys{
        .A = Matrix{{0.0}},
        .B = Matrix{{0.0}},
        .C = Matrix{{0.0}},
        .D = Matrix{{2.0}},
        .Ts = Ts,
    };
    auto ctrl = [](const ColVec<1>& /*y*/) -> ColVec<1> { return ColVec{1.5}; };

    auto sim = simulate_discrete(sys, ctrl, ColVec{0.0}, 5);
    REQUIRE(sim.y.size() == 6);
    for (const auto& y : sim.y) {
        CHECK(y(0, 0) == doctest::Approx(3.0)); // 2 * 1.5
    }
    CHECK(sim.u.back()(0, 0) == doctest::Approx(1.5));
}

TEST_CASE("simulate_lti - biproper plant includes D*u in y") {
    // Continuous biproper: ẋ = -x + u, y = x + 0.5·u (D ≠ 0).
    StateSpace sys{
        .A = Matrix{{-1.0}},
        .B = Matrix{{1.0}},
        .C = Matrix{{1.0}},
        .D = Matrix{{0.5}},
        .Ts = 0.0,
    };
    auto ctrl = [](const ColVec<1>& /*y*/) -> ColVec<1> { return ColVec{2.0}; };

    RK4<1>          rk4;
    FixedStepSolver solver(rk4, 0.01);
    auto            sim = simulate_lti(sys, ctrl, solver, ColVec{0.0}, {0.0, 5.0});

    // Steady state: x_ss = u = 2, y_ss = x + 0.5·u = 3
    CHECK(sim.x.back()(0, 0) == doctest::Approx(2.0).epsilon(0.01));
    CHECK(sim.y.back()(0, 0) == doctest::Approx(3.0).epsilon(0.01));
    // Initial sample after control update: x=0, u=2 → y = 0 + 0.5*2 = 1
    CHECK(sim.y.front()(0, 0) == doctest::Approx(1.0).epsilon(1e-12));
}

TEST_CASE("simulate_lti_siso records y = Cx + Du") {
    const StateSpace sys{
        .A = Matrix{{-1.0}},
        .B = Matrix{{1.0}},
        .C = Matrix{{0.0}},
        .D = Matrix{{1.0}},
        .Ts = 0.0,
    };
    ConstController c;
    FixedStepSolver solver(RK4<1>{}, 0.01);
    const auto      sim = simulate_lti_siso(sys, c, 1.0, solver, 0.1, ColVec{0.0}, {0.0, 0.5});
    for (std::size_t j = 0; j < sim.t.size(); ++j) { // the initial sample too: y after u₀ is applied
        CHECK(sim.y[j](0) == doctest::Approx(sim.u[j](0)));
    }
}

// ---------------------------------------------------------------------------
// The sampled simulations' shared arguments: a law in its own precision (#277),
// InputDelay (#365), noise and TickJitter (#367), LogStride and the recorder (#366)
// ---------------------------------------------------------------------------

namespace {

constexpr double kPeriod = 0.01;

// A second-order plant, lightly damped, with feedthrough: ẍ = −4x − 0.4ẋ + u, y = x + 0.1u
constexpr StateSpace kOscillator{.A = Matrix{{0.0, 1.0}, {-4.0, -0.4}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}, .D = Matrix{{0.1}}};

constexpr auto kOscillatorRhs = [](const ColVec<2>& x, const ColVec<1>& u) -> ColVec<2> { return (kOscillator.A * x) + (kOscillator.B * u); };
constexpr auto kPosition = [](const ColVec<2>& x) -> ColVec<1> { return ColVec{x(0)}; };
constexpr auto kSwept = [](double t) { return damp::sin(7.0 * t) + (0.3 * t); };

constexpr auto kFloatPi = design::pid(design::Parallel{.Kp = 4.0, .Ki = 8.0}, kPeriod, design::ActuatorLimits{.lower = {-3.0}, .upper = {3.0}});

} // namespace

TEST_CASE("simulate_lti_siso steps a float law in float on a double plant") {
    const StateSpace      sys{.A = Matrix{{-1.0}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}};
    const FixedStepSolver fine(RK4<1>{}, 0.001);
    Law<kFloatPi, float>  law;
    Law<kFloatPi, float>  by_hand;
    const auto            sim = simulate_lti_siso(sys, law, 1.0, fine, kPeriod, ColVec{0.0}, {0.0, 3.0});
    const auto            cast = [&](double, const ColVec<1>& y) -> ColVec<1> { return ColVec{static_cast<double>(by_hand.step(1.0f, static_cast<float>(y(0))))}; };
    const auto            plant = [&](const ColVec<1>& x, const ColVec<1>& u) -> ColVec<1> { return (sys.A * x) + (sys.B * u); };
    const auto            hand = simulate_sampled(plant, [](const ColVec<1>& x) { return x; }, cast, fine, kPeriod, ColVec{0.0}, {0.0, 3.0});
    REQUIRE(sim.success);
    REQUIRE(sim.command.size() == 300);
    REQUIRE(hand.command.size() == 300);
    for (std::size_t k = 0; k < sim.command.size(); ++k) {
        CHECK(sim.command[k](0) == doctest::Approx(hand.command[k](0)).epsilon(1e-5));
        CHECK(static_cast<double>(static_cast<float>(sim.command[k](0))) == sim.command[k](0)); // a float's value
    }
    CHECK(sim.y.back()(0) == doctest::Approx(1.0).epsilon(0.01));
}

TEST_CASE("a tick takes the reading and returns the command in the law's precision, as a number or a column") {
    const FixedStepSolver fine(RK4<2>{}, 0.002);
    const auto            in_double = [](double, const ColVec<2>& x) -> ColVec<1> { return ColVec{-x(0)}; };
    const auto            in_float = [](double, const ColVec<2, float>& x) { return -x(0); };
    const auto            both = [](const ColVec<2>& x) { return x; };
    const auto            a = simulate_sampled(kOscillatorRhs, both, in_double, fine, kPeriod, ColVec{1.0, 0.0}, {0.0, 1.0});
    const auto            b = simulate_sampled(kOscillatorRhs, both, in_float, fine, kPeriod, ColVec{1.0, 0.0}, {0.0, 1.0});
    const auto            column = [](const ColVec<2, float>& x) { return ColVec<1, float>{-x(0)}; };
    const auto            c = simulate_state_feedback(kOscillatorRhs, both, column, fine, ColVec{1.0, 0.0}, {0.0, 1.0});
    REQUIRE(a.x.size() == b.x.size());
    CHECK(b.x.back()(0) == doctest::Approx(a.x.back()(0)).epsilon(1e-5));
    CHECK(c.success);

    // A double law on a float plant
    const auto plant = [](const ColVec<1, float>& x, const ColVec<1, float>& u) -> ColVec<1, float> { return u - x; };
    const auto law = [](float, const ColVec<1, double>& y) { return 1.0 - y(0); };
    const auto f = simulate_sampled(plant, [](const ColVec<1, float>& x) { return x; }, law, FixedStepSolver(RK4<1, float>{}, 0.001f), 0.01f, ColVec{0.0f}, {0.0f, 4.0f});
    CHECK(f.x.back()(0) == doctest::Approx(0.5f).epsilon(1e-2));
}

TEST_CASE("an InputDelay simulates the plant discretize models with it, at any part of a period") {
    const auto            tick = [](std::size_t, double t, const ColVec<1>&) { return kSwept(t); };
    const auto            output = [](const ColVec<2>& x, const ColVec<1>& u) -> ColVec<1> { return (kOscillator.C * x) + (kOscillator.D * u); };
    const FixedStepSolver fine(RK4<2>{}, 0.001);

    for (const double periods : {0.0, 0.3, 1.0, 1.5, 2.0}) {
        CAPTURE(periods);
        const design::InputDelay<2> delay{periods * kPeriod};
        const auto                  model = discretize(kOscillator, kPeriod, delay);
        REQUIRE(model);
        SimulationResult<2, 1, 1> sim;
        sim::detail::run_sampled(sim, kOscillatorRhs, output, [&](std::size_t k, double t, const ColVec<1>& y) -> ColVec<1> { return ColVec{tick(k, t, y)}; }, fine, kPeriod, ColVec{1.0, 0.0}, {0.0, 2.0}, [] {}, delay);
        REQUIRE(sim.success);
        REQUIRE(sim.t_tick.size() == 200);

        auto state = decltype(model->B * ColVec{0.0}){};
        state(0) = 1.0;
        for (std::size_t k = 0; k < sim.t_tick.size(); ++k) {
            const ColVec u{kSwept(sim.t_tick[k])};
            CHECK(sim.command[k](0) == doctest::Approx(u(0)));
            if (periods > 0.0) { // without a delay, the reading is taken before the command it gives
                const ColVec<1> y = (model->C * state) + (model->D * u);
                CHECK(sim.reading[k](0) == doctest::Approx(y(0)).epsilon(1e-9));
            }
            state = (model->A * state) + (model->B * u);
        }
        CHECK(sim.x.back()(0) == doctest::Approx(state(0)).epsilon(1e-9));
        CHECK(sim.x.back()(1) == doctest::Approx(state(1)).epsilon(1e-9));
    }
}

TEST_CASE("an InputDelay keeps the command and the input apart, per input, and refuses a delay past its states") {
    const FixedStepSolver fine(RK4<2>{}, 0.001);
    const auto            plant = [](const ColVec<2>&, const ColVec<2>& u) -> ColVec<2> { return u; }; // x integrates what arrived
    const auto            tick = [](double, const ColVec<2>&) { return ColVec{1.0, 1.0}; };
    const auto            read = [](const ColVec<2>& x) { return x; };
    const auto            sim = simulate_sampled(plant, read, tick, fine, kPeriod, ColVec{0.0, 0.0}, {0.0, 0.1}, design::InputDelay<2, ColVec<2>>{{0.004, 0.015}});
    REQUIRE(sim.success);
    CHECK(sim.u.front()(0) == 0.0);
    CHECK(sim.command.front()(0) == 1.0);
    CHECK(sim.x.back()(0) == doctest::Approx(0.096));
    CHECK(sim.x.back()(1) == doctest::Approx(0.085));

    CHECK_FALSE(simulate_sampled(plant, read, tick, fine, kPeriod, ColVec{0.0, 0.0}, {0.0, 0.1}, design::InputDelay{0.011}).success);
    CHECK_FALSE(simulate_sampled(plant, read, tick, fine, kPeriod, ColVec{0.0, 0.0}, {0.0, 0.1}, design::InputDelay{-0.001}).success);
}

TEST_CASE_TEMPLATE("an InputDelay's command arrives its fraction of a period after its tick, late in a long run too", T, float, double) {
    const T               Ts = static_cast<T>(1e-3);
    const FixedStepSolver fine(RK4<1, T>{}, static_cast<T>(1e-4));
    const auto            plant = [](const ColVec<1, T>&, const ColVec<1, T>& u) -> ColVec<1, T> { return u; };
    for (const T end : {T{10}, T{60}}) {
        const T rounding = T{2} * eps<T>() * end; // of the time labels
        for (const double periods : {0.1, 0.25, 0.6, 0.95, 1.0, 1.6}) {
            CAPTURE(end);
            CAPTURE(periods);
            const T    theta = static_cast<T>(periods) * Ts;
            auto       tick = [k = 0](T, const ColVec<1, T>&) mutable { return static_cast<T>(++k); }; // tick k commands k + 1
            const auto sim = simulate_sampled(plant, [](const ColVec<1, T>& x) { return x; }, tick, fine, Ts, ColVec<1, T>{}, {T{0}, end}, design::InputDelay<2, T>{theta});
            REQUIRE(sim.success);
            // The last sample with a command is at the arrival of the next one
            T           worst{};
            std::size_t arrivals = 0;
            for (std::size_t j = 1; j < sim.t.size(); ++j) {
                if (sim.u[j](0) > sim.u[j - 1](0)) {
                    const auto k = static_cast<std::size_t>(sim.u[j](0)) - 1;
                    worst = damp::max(worst, damp::abs(sim.t[j - 1] - sim.t_tick[k] - theta));
                    ++arrivals;
                }
            }
            CHECK(worst <= rounding);
            CHECK(arrivals + 2 >= sim.t_tick.size()); // none skipped, but the last, still on their way at the end
        }
    }
}

TEST_CASE_TEMPLATE("a plant at its rest point under a law about it holds the point's u through an InputDelay, where 0 kicks it (#483)", T, float, double) {
    // ẋ = −x + u, at rest at x = u = 40, under an LQR about that point that models the 1.5 periods
    const T                      Ts = static_cast<T>(kPeriod);
    const T                      theta = T{1.5} * Ts;
    const T                      at = T{40};
    const StateSpace             lag{.A = Matrix{{-1.0}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}};
    const design::LQRCost        cost{.Q = Matrix{{10.0}}, .R = 1.0};
    const design::OperatingPoint point{.x = {static_cast<double>(at)}, .u = {static_cast<double>(at)}};
    const auto                   res = design::state_feedback(lag, kPeriod, cost, design::InputDelay<2>{1.5 * kPeriod}, point);
    REQUIRE(res.success);
    const auto plant = [](const ColVec<1, T>& x, const ColVec<1, T>& u) -> ColVec<1, T> { return u - x; };
    const auto read = [](const ColVec<1, T>& x) { return x; };
    const auto run = [&](const auto&... held) {
        LQR  law{damp::as<T>(res)};
        auto tick = [&law](T, const ColVec<1, T>& x) { return law.step(x); };
        return simulate_sampled(plant, read, tick, FixedStepSolver(RK4<1, T>{}, Ts / T{10}), Ts, ColVec<1, T>{at}, {T{0}, T{20} * Ts}, design::InputDelay<2, T>{theta}, held...);
    };
    const auto worst = [&](const auto& sim) {
        T off{};
        for (const auto& x : sim.x) {
            off = damp::max(off, damp::abs(x(0) - at));
        }
        return off;
    };

    const auto held = run(design::OperatingPoint{.x = {}, .u = {at}});
    REQUIRE(held.success);
    CHECK(held.u.front()(0) == at);
    CHECK(worst(held) <= T{4} * eps<T>() * at);

    const auto kicked = run(); // as before the option: u = 0 until the first command arrives
    REQUIRE(kicked.success);
    CHECK(kicked.u.front()(0) == T{0});
    CHECK(worst(kicked) > static_cast<T>(0.01) * at); // e^(−1.5·Ts) of the point lost before the first command

    // simulate_lti_siso takes it too, and a u that is not finite fails the run
    const StateSpace<1, 1, 1, T> sys{.A = Matrix<1, 1, T>{{T{-1}}}, .B = Matrix<1, 1, T>{{T{1}}}, .C = Matrix<1, 1, T>{{T{1}}}};
    struct {
        T u;
        T step(T, T) const { return u; }
    } hold{at};
    const auto lti = simulate_lti_siso(sys, hold, at, FixedStepSolver(RK4<1, T>{}, Ts / T{10}), Ts, ColVec<1, T>{at}, {T{0}, T{5} * Ts}, design::InputDelay<2, T>{theta}, design::OperatingPoint{.x = {}, .u = {at}});
    REQUIRE(lti.success);
    CHECK(worst(lti) <= T{4} * eps<T>() * at);
    CHECK_FALSE(run(design::OperatingPoint{.x = {}, .u = {test::runtime_nan<T>()}}).success);
}

TEST_CASE("LogStride counts the steps of a period across a command's arrival") {
    const FixedStepSolver fine(RK4<2>{}, 0.0005); // 20 steps a period
    const auto            tick = [](double t, const ColVec<1>&) { return kSwept(t); };
    const auto            run = [&](double delay) {
        return simulate_sampled(kOscillatorRhs, kPosition, tick, fine, kPeriod, ColVec{1.0, 0.0}, {0.0, 0.1}, design::InputDelay{delay}, design::LogStride{10});
    };
    const auto without = run(0.0);
    const auto with = run(0.25 * kPeriod);
    REQUIRE(without.t.size() == 21);
    REQUIRE(with.t.size() == 21);
    for (std::size_t j = 0; j < with.t.size(); ++j) {
        CHECK(with.t[j] == doctest::Approx(0.005 * static_cast<double>(j)));
        CHECK(without.t[j] == doctest::Approx(with.t[j]));
    }
}

TEST_CASE("LogStride refuses a stride of 0, as every count option refuses a 0 it cannot run") {
    const FixedStepSolver fine(RK4<2>{}, 0.0005);
    const auto            tick = [](double t, const ColVec<1>&) { return kSwept(t); };
    const auto            run = [&](design::LogStride stride) {
        return simulate_sampled(kOscillatorRhs, kPosition, tick, fine, kPeriod, ColVec{1.0, 0.0}, {0.0, 0.1}, stride);
    };
    CHECK(run(design::LogStride{1}).success);
    const auto refused = run(design::LogStride{0});
    CHECK_FALSE(refused.success);
    CHECK(refused.t.empty());
}

TEST_CASE("TickJitter fires each tick late inside its peak, the same for a seed") {
    const FixedStepSolver fine(RK4<2>{}, 0.001);
    const auto            tick = [](double t, const ColVec<1>&) { return kSwept(t); };
    const auto            run = [&](double peak, std::uint64_t seed) {
        return simulate_sampled(kOscillatorRhs, kPosition, tick, fine, kPeriod, ColVec{1.0, 0.0}, {0.0, 2.0}, design::TickJitter{.peak = peak, .seed = seed}, design::LogStride{5});
    };
    const auto a = run(0.003, 7);
    const auto b = run(0.003, 7);
    const auto c = run(0.003, 8);
    REQUIRE(a.success);
    REQUIRE(a.t_tick.size() == 200);
    double latest = 0.0;
    bool   other = false;
    for (std::size_t k = 0; k < a.t_tick.size(); ++k) {
        const double late = a.t_tick[k] - (static_cast<double>(k) * kPeriod);
        CHECK(late >= -1e-12);
        CHECK(late < 0.003 + 1e-12);
        latest = damp::max(latest, late);
        CHECK(a.t_tick[k] == b.t_tick[k]);
        other = other || a.t_tick[k] != c.t_tick[k];
    }
    CHECK(latest > 0.0025);
    CHECK(other);
    for (std::size_t i = 1; i < a.t.size(); ++i) {
        CHECK(a.t[i] > a.t[i - 1]);
    }
    CHECK(a.t.front() == 0.0);
    CHECK(a.u.front()(0) == 0.0); // nothing has ticked yet
    CHECK(a.t.back() == 2.0);
    CHECK_FALSE(run(kPeriod, 7).success); // a whole period late
}

TEST_CASE("RandomSource is SplitMix64 and a standard Gaussian") {
    constexpr std::uint64_t first = [] { RandomSource rng{1234567}; return rng.bits(); }();
    static_assert(first == 6457827717110365317U); // the generator's published test vector
    RandomSource  rng{2026};
    constexpr int n = 200000;
    double        sum = 0.0;
    double        squares = 0.0;
    int           past_two = 0;
    for (int i = 0; i < n; ++i) {
        const double v = rng.normal();
        sum += v;
        squares += v * v;
        past_two += (damp::abs(v) > 2.0) ? 1 : 0;
    }
    CHECK(damp::abs(sum / n) < 5.0 / damp::sqrt(static_cast<double>(n)));
    CHECK(squares / n == doctest::Approx(1.0).epsilon(0.02));
    CHECK(static_cast<double>(past_two) / n == doctest::Approx(0.0455).epsilon(0.05));
}

TEST_CASE("a noisy map gives the law its noise and the trace the plant's output") {
    const auto tick = [](double, const ColVec<2, float>& y) { return -y(0); };
    const auto both = [](const ColVec<2>& x) { return x; };
    const auto run = [&](double h, design::LogStride stride) {
        return simulate_sampled(kOscillatorRhs, noisy(both, ColVec{0.1, 0.0}, 3), tick, FixedStepSolver(RK4<2>{}, h), kPeriod, ColVec{0.0, 0.0}, {0.0, 10.0}, stride);
    };
    const auto sim = run(0.001, design::LogStride{});
    const auto coarse = run(0.005, design::LogStride{2}); // the draws are the ticks', whatever is recorded
    REQUIRE(sim.reading.size() == 1000);
    REQUIRE(coarse.reading.size() == 1000);
    double squares = 0.0;
    for (std::size_t k = 0; k < sim.reading.size(); ++k) {
        const double noise = sim.reading[k](0) - sim.y[10 * k](0);
        squares += noise * noise;
        CHECK(sim.reading[k](1) == doctest::Approx(sim.y[10 * k](1)));
        CHECK(coarse.reading[k](0) == doctest::Approx(sim.reading[k](0)).epsilon(1e-6));
    }
    CHECK(damp::sqrt(squares / 1000.0) == doctest::Approx(0.1).epsilon(0.1));
    for (std::size_t i = 0; i < sim.y.size(); ++i) {
        CHECK(sim.y[i](0) == sim.x[i](0));
    }
}

TEST_CASE("an output map of your own with a map and a sigma is measured whole") {
    struct Scaled {
        double    map{2.0};
        double    sigma{3.0};
        ColVec<1> operator()(const ColVec<2>& x) const { return ColVec{map * sigma * x(0)}; }
    };
    const auto tick = [](double, const ColVec<1>&) { return 0.0; };
    const auto sim = simulate_sampled(kOscillatorRhs, Scaled{}, tick, FixedStepSolver(RK4<2>{}, 0.001), kPeriod, ColVec{1.0, 0.0}, {0.0, 0.1});
    CHECK(sim.y.back()(0) == 6.0 * sim.x.back()(0));
}

TEST_CASE("a run's window is a type of its own, kept and handed to each measure") {
    //! x' = u − x under u = 1 − x settles to 0.5. The reading is the state, so an output and a state measure alike.
    const auto plant = [](const ColVec<1>& x, const ColVec<1>& u) { return ColVec<1>{u(0) - x(0)}; };
    const auto tick = [](double, const ColVec<1>& y) { return 1.0 - y(0); };
    const auto run = simulate_sampled(plant, [](const ColVec<1>& x) { return x; }, tick, FixedStepSolver(RK4<1>{}, 0.01), 0.1, ColVec{0.0}, {0.0, 4.0});
    using Run = damp::remove_cvref_t<decltype(run)>;
    static_assert(analysis::OutputRun<Run> && analysis::RunChannel<analysis::StateIndex> && analysis::RunChannel<int>);
    static_assert(damp::is_same_v<analysis::run_scalar_t<Run>, double>);

    const analysis::run_window_t<Run> tail{2.0, 4.0};
    const auto                        by_output = analysis::error_info(run, 0, tail, 0.5);
    CHECK(by_output.worst == analysis::error_info(run, analysis::StateIndex{0}, tail, 0.5).worst);
    CHECK(by_output.worst < 0.5 * damp::exp(-3.0)); // e^(−2t) from 0.5, at t = 2 and on
}

TEST_CASE("a plant that escapes fails its run, and measures as the worst there is") {
    //! x' = x² from 1 leaves every range at 1 s. The run ended in NaN as a success, and a NaN passes every comparison.
    const auto escape = [](const ColVec<1>& x, const ColVec<1>&) { return ColVec<1>{x(0) * x(0)}; };
    const auto tick = [](double, const ColVec<1>&) { return 0.0; };
    const auto run = simulate_sampled(escape, [](const ColVec<1>& x) { return x; }, tick, FixedStepSolver(RK4<1>{}, 0.01), 0.1, ColVec{1.0}, {0.0, 4.0});
    CHECK_FALSE(run.success);
    CHECK(damp::isfinite(run.x.back()(0))); // it ends at the last good state
    CHECK(run.t.back() < 1.5);

    constexpr double worst = damp::numeric_limits<double>::max();
    const auto       step = analysis::step_info(run, 0, {0.0, 4.0}, 1.0);
    CHECK_FALSE(step.risen);
    CHECK(step.overshoot == worst);
    CHECK(step.settling_time == 4.0);
    const auto error = analysis::error_info(run, 0, {0.0, 4.0}, 1.0, {.error = 0.1});
    CHECK_FALSE(error.recovered);
    CHECK(error.worst == worst);
    CHECK(error.recovery_time == 4.0);
    CHECK(analysis::response_info(run, 0, {0.0, 4.0}, 1.0).max == worst);
    CHECK(analysis::error_info(run, 0, {0.0, 0.5}, 1.0).worst == doctest::Approx(1.0).epsilon(1e-3)); // before the escape: 1/(1 − t) − 1

    //! A signal of your own with a NaN in it reads the same.
    const std::vector<double> t{0.0, 1.0, 2.0, 3.0};
    const std::vector<double> y{0.0, 1.0, damp::test::runtime_nan<double>(), 1.0};
    CHECK(analysis::step_info(y, t, 1.0).overshoot == worst);
    CHECK(analysis::step_info(y, t, 1.0).peak_time == 2.0);
    CHECK(analysis::response_info(y, t, 1.0).max_time == 2.0);
}

TEST_CASE("a solver of your own that fails with no samples ends the run, not in undefined behavior") {
    const auto tick = [](double, const ColVec<1>& y) { return -y(0); };
    const auto sim = simulate_sampled(kOscillatorRhs, kPosition, tick, Failing{}, kPeriod, ColVec{1.0, 0.0}, {0.0, 0.1});
    CHECK_FALSE(sim.success);
    CHECK(sim.t.size() == 1);
}

TEST_CASE("a tick records named signals, kept with the run") {
    const FixedStepSolver fine(RK4<2>{}, 0.001);
    int                   calls = 0;
    const auto            tick = [&](double, const ColVec<1, float>& y, Recorder& record) {
        record("error", 1.0f - y(0));
        if (calls++ % 2 == 0) {
            record("every other", calls);
        }
        return 1.0f - y(0);
    };
    const auto sim = simulate_sampled(kOscillatorRhs, kPosition, tick, fine, kPeriod, ColVec{0.0, 0.0}, {0.0, 0.1});
    REQUIRE(sim.signals.size() == 2);
    CHECK(sim.signals[0].name == "error");
    CHECK(sim.signals[0].t == sim.t_tick);
    REQUIRE(sim.signals[1].value.size() == 5);
    CHECK(sim.signals[1].value[1] == 3.0);
    CHECK(sim.signals[1].t[1] == sim.t_tick[2]);
    CHECK(sim.signals[0].value[4] == sim.command[4](0));

    // A float run records in double through the same Recorder, and its CSV has the signal
    const auto plant = [](const ColVec<1, float>& x, const ColVec<1, float>& u) -> ColVec<1, float> { return u - x; };
    const auto law = [](float, const ColVec<1, float>& y, Recorder& record) {
        record("a third", 1.0 / 3.0);
        return -y(0);
    };
    const auto run = simulate_sampled(plant, [](const ColVec<1, float>& x) { return x; }, law, FixedStepSolver(RK4<1, float>{}, 0.005f), 0.01f, ColVec{1.0f}, {0.0f, 0.1f});
    REQUIRE(run.signals.size() == 1);
    CHECK(run.signals[0].value.back() == 1.0 / 3.0);
    CHECK(run.signals[0].t.back() == static_cast<double>(run.t_tick.back()));
    CHECK(sim::detail::trace_columns(run, {}).back().value.back() == static_cast<float>(1.0 / 3.0));
}

// ---------------------------------------------------------------------------
// A run's trace out in one call (#366), and a sweep over plants (#368)
// ---------------------------------------------------------------------------

namespace {

/// The lines of a CSV, each split at its commas (no quoted comma in these files).
std::vector<std::vector<std::string>> read_csv(const char* path) {
    std::ifstream                         in(path);
    std::vector<std::vector<std::string>> rows;
    for (std::string line; std::getline(in, line);) {
        std::istringstream       fields(line);
        std::vector<std::string> row;
        for (std::string field; std::getline(fields, field, ',');) {
            row.push_back(field);
        }
        rows.push_back(row);
    }
    return rows;
}

struct Motor {
    double gain{1.0};
    double tau{0.1};
};

} // namespace

TEST_CASE("write_csv writes a run's signals, which read back as the same values") {
    const auto tick = [](double t, const ColVec<1, float>& y, Recorder& record) {
        record("error", 1.0f - y(0));
        return static_cast<float>(t) - y(0);
    };
    const auto  sim = simulate_sampled(kOscillatorRhs, noisy(kPosition, 0.01, 5), tick, FixedStepSolver(RK4<2>{}, 0.002), kPeriod, ColVec{0.1, 0.0}, {0.0, 0.1}, design::InputDelay{0.004});
    const char* path = "tests/build/test_trace.csv";
    REQUIRE(write_csv(path, sim, {.y = {"position"}}));
    const auto rows = read_csv(path);
    REQUIRE(rows.size() == sim.t.size() + 1);
    CHECK(rows[0] == std::vector<std::string>{"t", "x0", "x1", "position", "u0", "position (reading)", "u0 (command)", "error"});
    for (std::size_t i = 0; i < sim.t.size(); ++i) {
        REQUIRE(rows[i + 1].size() == 8);
        CHECK(std::stod(rows[i + 1][0]) == sim.t[i]);
        CHECK(std::stod(rows[i + 1][1]) == sim.x[i](0));
        CHECK(std::stod(rows[i + 1][4]) == sim.u[i](0));
    }
    // A tick's values hold from just after it to the next, as an input without a delay does
    const auto undelayed = simulate_sampled(kOscillatorRhs, kPosition, tick, FixedStepSolver(RK4<2>{}, 0.002), kPeriod, ColVec{0.1, 0.0}, {0.0, 0.1});
    for (const auto& c : sim::detail::trace_columns(undelayed, {})) {
        REQUIRE(c.value.size() == undelayed.t.size());
        if (c.name == "u0 (command)") {
            for (std::size_t i = 0; i < c.value.size(); ++i) {
                CHECK(c.value[i] == undelayed.u[i](0));
            }
        }
    }
    CHECK(sim::detail::csv_field("a \"b\", c") == "\"a \"\"b\"\", c\"");
    CHECK_FALSE(write_csv("tests/build/no_such_folder/x.csv", sim));
}

TEST_CASE("the heater SIL's CSV, which make writes, reads back whole") {
    const auto rows = read_csv("examples/plots/control/heater_lqg.csv");
    if (rows.empty()) {
        MESSAGE("examples/plots/control/heater_lqg.csv is not there: make examples writes it");
        return;
    }
    REQUIRE(rows.size() > 2);
    CHECK(rows[0].front() == "t");
    for (const auto& row : rows) {
        CHECK(row.size() == rows[0].size());
    }
    CHECK(std::stod(rows.back().front()) == doctest::Approx(480.0));
}

TEST_CASE("write_npy writes a run as (samples, signals)") {
    const auto  tick = [](double, const ColVec<1>& y) { return -y(0); };
    const auto  sim = simulate_sampled(kOscillatorRhs, kPosition, tick, FixedStepSolver(RK4<2>{}, 0.005), kPeriod, ColVec{0.1, 0.0}, {0.0, 0.1});
    const char* path = "tests/build/test_run.npy";
    REQUIRE(write_npy(path, sim));
    std::ifstream      in(path, std::ios::binary);
    std::ostringstream bytes;
    bytes << in.rdbuf();
    const std::string text = bytes.str();
    CHECK(text.find("'shape': (21, 7)") != std::string::npos); // t, x0, x1, y0, u0, the reading and the command
    CHECK(text.size() % 64 == (21 * 7 * sizeof(double)) % 64);
}

TEST_CASE("corners are every end of a tolerance table, and a sweep names its worst") {
    const Motor            nominal{.gain = 2.0, .tau = 0.1};
    const Tolerance<Motor> table[]{{.name = "K", .field = &Motor::gain, .lower = -0.2, .upper = 0.2}, {.name = "tau", .field = &Motor::tau, .lower = -0.305, .upper = 0.1}};
    const auto             plants = corners(nominal, table);
    REQUIRE(plants.size() == 4);
    CHECK(plants[0].name == "K -20 %, tau -30.5 %");
    CHECK(plants[3].name == "K +20 %, tau +10 %");
    CHECK(plants[1].value.gain == doctest::Approx(2.4));
    CHECK(plants[1].value.tau == doctest::Approx(0.0695));

    struct Measures {
        double ratio{0.0};
    };
    const auto result = sweep(plants, [](const Motor& m) { return Measures{m.gain / m.tau}; });
    REQUIRE(result.cases.size() == 4);
    const auto worst = result.worst(&Measures::ratio);
    REQUIRE(worst);
    CHECK(worst->name == "K +20 %, tau -30.5 %");
    CHECK(worst->value.ratio == doctest::Approx(2.4 / 0.0695));

    // A run that blew up is the worst, whatever the others measure
    const auto broken = sweep(plants, [](const Motor& m) { return Measures{(m.gain < 2.0 && m.tau > 0.1) ? damp::test::runtime_nan<double>() : m.gain}; });
    CHECK(broken.worst(&Measures::ratio)->name == "K -20 %, tau +10 %");
    CHECK_FALSE(Sweep<Measures>{}.worst(&Measures::ratio)); // nothing ran: no case to pass a check

    const auto drawn = samples(nominal, table, 50, 9);
    const auto again = samples(nominal, table, 50, 9);
    REQUIRE(drawn.size() == 50);
    for (std::size_t i = 0; i < drawn.size(); ++i) {
        CHECK(drawn[i].value.gain >= 1.6);
        CHECK(drawn[i].value.gain <= 2.4);
        CHECK(drawn[i].value.tau == again[i].value.tau);
    }
}

TEST_CASE("a simulation on DP45 holds each new command from its own step on") {
    //! x' = u − x under u = 3(1 − x) held over 0.1 s: x⁺ = u + (x − u)e^(−0.1). A first stage kept from the step before is f under the old command.
    const auto plant = [](const ColVec<1>& x, const ColVec<1>& u) { return ColVec<1>{u(0) - x(0)}; };
    const auto read = [](const ColVec<1>& x) { return x; };
    const auto held_exactly = [](const auto& run) {
        REQUIRE(run.success);
        REQUIRE(run.t.size() == 21);
        for (std::size_t j = 1; j < run.t.size(); ++j) {
            const double u = 3.0 * (1.0 - run.x[j - 1](0));
            CHECK(run.x[j](0) == doctest::Approx(u + ((run.x[j - 1](0) - u) * damp::exp(-0.1))).epsilon(1e-7));
        }
    };
    const FixedStepSolver solver(DP45<1>{}, 0.1);
    held_exactly(simulate(plant, read, [](const ColVec<1>& y) { return ColVec{3.0 * (1.0 - y(0))}; }, solver, ColVec{0.0}, {0.0, 2.0}));
    held_exactly(simulate_sampled(plant, read, [](double, const ColVec<1>& y) { return 3.0 * (1.0 - y(0)); }, solver, 0.1, ColVec{0.0}, {0.0, 2.0}));
}

TEST_CASE("a simulation refuses a solver with a t_eval, whose steps it records") {
    const auto plant = [](const ColVec<1>& x, const ColVec<1>& u) { return ColVec<1>{u(0) - x(0)}; };
    const auto read = [](const ColVec<1>& x) { return x; };
    const auto law = [](const ColVec<1>& y) { return ColVec{1.0 - y(0)}; };
    const auto tick = [](double, const ColVec<1>& y) { return 1.0 - y(0); };
    const auto lti = StateSpace{.A = Matrix{{-1.0}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}};

    AdaptiveStepSolver solver(DP45<1>{}, AdaptiveOptions<1>{});
    const auto         all_run = [&](bool expected) {
        CHECK(simulate(plant, read, law, solver, ColVec{0.0}, {0.0, 0.2}).success == expected);
        CHECK(simulate_state_feedback(plant, read, law, solver, ColVec{0.0}, {0.0, 0.2}).success == expected);
        CHECK(simulate_lti(lti, law, solver, ColVec{0.0}, {0.0, 0.2}).success == expected);
        CHECK(simulate_sampled(plant, read, tick, solver, 0.1, ColVec{0.0}, {0.0, 0.2}).success == expected);
    };
    all_run(true);
    solver.set_options({.t_eval = {0.1}});
    all_run(false);
}
