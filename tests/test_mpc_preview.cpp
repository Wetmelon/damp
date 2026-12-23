// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_mpc_preview.cpp
 * @brief Reference preview: a held preview is the single-reference tick exactly; a step known
 *        ahead is acted on before it happens; per-move input targets reach the cost.
 */

#include <cmath>
#include <cstddef>

#include "damp/backend.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/matrix_traits.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"
#include "doctest.h"
#include "ulps.hpp"

using namespace damp;
using damp::test::within_ulps;

namespace {

/// First-order heater block, K = 6, τ = 30 s, Ts = 2 s (no delay: the preview is the point here).
constexpr auto        kModel = discretize(StateSpace{.A = {{-1.0 / 30.0}}, .B = {{6.0 / 30.0}}, .C = {{1.0}}}, 2.0);
constexpr std::size_t NP = 20;
constexpr std::size_t NC = 4;

constexpr double kPerPower = 1.0 / (40.0 * 40.0); // a weight of 1 on the power as a fraction of its 40 W

auto plain_design(double ru = 0.0) {
    design::MPCCost           w{.Qy = 1.0, .Rdu = kPerPower, .Ru = ru * kPerPower};
    design::ActuatorLimits<1> c{.lower = {0.0}, .upper = {40.0}};
    const auto                art = design::mpc<NP, NC>(*kModel, w, c, design::TrackedOutputs{});
    REQUIRE(art.success);
    return art;
}

using PlainMpc = MPC<MpcShape{.nx = 1, .nu = 1, .ny = 1, .np = NP, .nc = NC, .nz = 1}, double>; // plain_design()'s law

/// The setpoint profile: 100 until step kStep, then 80.
constexpr int kStep = 60;
double        setpoint_at(int k) {
    return (k < kStep) ? 100.0 : 80.0;
}

/// NP copies of the reference @p r: the held setpoint written as a preview.
damp::array<ColVec<1>, NP> held_preview(double r) {
    damp::array<ColVec<1>, NP> preview{};
    for (std::size_t j = 0; j < NP; ++j) {
        preview[j] = ColVec<1>{r};
    }
    return preview;
}

} // namespace

TEST_SUITE("MPC reference preview") {
    TEST_CASE("a held preview is the single-reference tick, to rounding") {
        const auto art = plain_design();
        PlainMpc   a{art};
        PlainMpc   b{art};
        double     xa = 0.0;
        double     xb = 0.0;
        for (int k = 0; k < 120; ++k) {
            const double r = setpoint_at(k);
            const double ua = a.step(ColVec<1>{r}, ColVec<1>{xa});
            const double ub = b.step(held_preview(r), ColVec<1>{xb});
            CHECK(within_ulps(ua, ub, 256.0, r)); // two paths to one tick: to the rounding of its terms, which the loop carries
            xa = kModel->A(0, 0) * xa + kModel->B(0, 0) * ua;
            xb = kModel->A(0, 0) * xb + kModel->B(0, 0) * ub;
        }
    }

    TEST_CASE("a step known over the horizon is acted on before it happens") {
        const auto art = plain_design();
        PlainMpc   with{art};
        PlainMpc   without{art};
        double     x_with = 0.0;
        double     x_without = 0.0;
        double     err_with = 0.0;
        double     err_without = 0.0;
        double     u_with_before = 0.0;    // the move two steps before the step, told
        double     u_without_before = 0.0; // and not told
        for (int k = 0; k < 120; ++k) {
            PlainMpc::Preview ahead{};
            for (std::size_t j = 0; j < NP; ++j) {
                ahead[j] = ColVec<1>{setpoint_at(k + 1 + static_cast<int>(j))}; // the next NP setpoints
            }
            const double u_a = with.step(ahead, ColVec<1>{x_with});
            const double u_b = without.step(ColVec<1>{setpoint_at(k)}, ColVec<1>{x_without});
            if (k == kStep - 2) {
                u_with_before = u_a;
                u_without_before = u_b;
            }
            x_with = kModel->A(0, 0) * x_with + kModel->B(0, 0) * u_a;
            x_without = kModel->A(0, 0) * x_without + kModel->B(0, 0) * u_b;
            if (k >= kStep - static_cast<int>(NP) && k < 120) {
                err_with += std::abs(x_with - setpoint_at(k + 1));
                err_without += std::abs(x_without - setpoint_at(k + 1));
            }
        }
        CHECK(u_with_before < u_without_before - 1.0); // power already coming down before the step; the held law has not moved
        CHECK(err_with < 0.5 * err_without);           // and the error over the transition is less than half
        CHECK(std::abs(x_with - 80.0) < 1e-6);
        CHECK(std::abs(x_without - 80.0) < 1e-6);
    }

    TEST_CASE("an input delay does not shift the preview: the plan reads r at the step it names, and moves the delay ahead") {
        //! control()'s doc said the preview the plan reads is r shifted by the delay; nothing shifts
        //! it, and that is right: r[j] is the reference of step j + 1, the moves reach the outputs d
        //! steps late, so the plan starts d periods earlier. A preview shifted by d makes the output lag.
        constexpr StateSpace heater{.A = {{-1.0 / 30.0}}, .B = {{6.0 / 30.0}}, .C = {{1.0}}};
        constexpr double     Ts = 2.0;
        constexpr int        d = 3;
        const auto           ref = [](int k) { return (k < kStep) ? 100.0 : 110.0; }; // a step the heater can follow unclamped
        design::MPCCost      w{.Qy = 1.0, .Rdu = 1e-3};
        const auto           art = design::mpc<NP, NC>(heater, Ts, w, design::ActuatorLimits{.lower = {-100.0}, .upper = {200.0}}, design::TrackedOutputs{}, design::InputDelay<3>{d * Ts});
        REQUIRE(art.success);
        const auto truth = discretize(heater, Ts, design::InputDelay<3>{d * Ts}).value(); // [x; v(k−1); v(k−2); v(k−3)]
        const auto run = [&](int shift) {
            constexpr double u_rest = 100.0 / 6.0; // the input that holds 100
            MPC              law{art};
            ColVec<4>        z{100.0, u_rest, u_rest, u_rest}; // at rest at 100, the inputs on their way too
            for (int i = 0; i < d; ++i) {
                law.back_calculate(ColVec<1>{u_rest}); // the law's delay states fill with the input applied
                law.predict();
            }
            law.back_calculate(ColVec<1>{u_rest});
            double err = 0.0;
            for (int k = 0; k < 120; ++k) {
                decltype(law)::Preview ahead{};
                for (std::size_t j = 0; j < NP; ++j) {
                    ahead[j] = ColVec<1>{ref(k + 1 + static_cast<int>(j) - shift)};
                }
                const double u = law.step(ahead, ColVec<1>{z(0)});
                z = (truth.A * z) + (truth.B * ColVec<1>{u});
                if (k >= kStep - static_cast<int>(NP)) {
                    err += std::abs(z(0) - ref(k + 1));
                }
            }
            CHECK(std::abs(z(0) - 110.0) < 1e-3);
            return err;
        };
        const double as_given = run(0);
        const double shifted = run(d);
        CAPTURE(as_given);
        CAPTURE(shifted);
        CHECK(as_given < 0.5 * shifted); // about 11 against 29: the shifted run lags the step by d periods
    }

    TEST_CASE("the terminal cost is about the last reference: the plan of a horizon twice as long") {
        // with a move at every period, the command does not depend on where the horizon ends once the reference holds:
        // the cost-to-go stands for the rest. One output of two is held, on a filter with a disturbance model.
        constexpr StateSpace plant{.A = Matrix{{0.0, 1.0}, {-2.0, -0.6}}, .B = Matrix{{0.0}, {1.5}}, .C = Matrix{{0.0, 1.0}, {1.0, 0.0}}};
        const auto           check = [&](const auto& design_at) {
            const auto once = design_at(damp::integral_constant<std::size_t, 6>{});
            const auto twice = design_at(damp::integral_constant<std::size_t, 12>{});
            REQUIRE(once.success);
            REQUIRE(twice.success);
            MPC                           a{once};
            MPC                           b{twice};
            typename decltype(a)::Preview ra{};
            typename decltype(b)::Preview rb{};
            for (int k = 0; k < 25; ++k) {
                CAPTURE(k);
                for (std::size_t j = 0; j < 12; ++j) {
                    const double r = 0.3 * std::sin(0.9 * (k + static_cast<double>(damp::min(j, std::size_t{5}))));
                    ra[damp::min(j, std::size_t{5})](0) = r;
                    rb[j](0) = r;
                }
                const ColVec y{0.2 * std::cos(0.4 * k), 0.1 * k};
                const double u = a.step(ra, y);
                CHECK(std::abs(u - b.step(rb, y)) < 1e-9);
                b.back_calculate(u);
            }
        };
        for (const double ru : {0.0, 0.3}) {
            CAPTURE(ru);
            const design::MPCCost          cost{.Qy = diag(0.1, 1.0), .Rdu = 0.02, .Ru = ru};
            const design::KalmanNoise      noise{.Q = diag(1e-3, 1e-3), .R = diag(1e-3, 1e-3)};
            const design::InputDisturbance load{.outputs = {1}, .walk = 0.1};
            check([&]<std::size_t N>(damp::integral_constant<std::size_t, N>) { return design::mpc<N, N>(plant, 0.1, cost, design::TrackedOutputs{{1}}); });
            check([&]<std::size_t N>(damp::integral_constant<std::size_t, N>) {
                return design::mpc<N, N>(
                    discretize(plant, 0.1).value(), cost, noise, load
                );
            });
        }
    }

    TEST_CASE("a short horizon follows a reference it sees as well as a long one") {
        constexpr StateSpace  cart{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
        const auto            model = discretize(cart, 0.1).value();
        const design::MPCCost cost{.Qy = 10.0, .Rdu = 0.01}; // outside the template, where clang deduces its fields
        const auto            error = [&]<std::size_t N>(damp::integral_constant<std::size_t, N>) {
            const auto res = design::mpc<N, N>(cart, 0.1, cost, design::TrackedOutputs{});
            REQUIRE(res.success);
            MPC       law{res};
            ColVec<2> x{};
            double    sum = 0.0;
            for (int k = 0; k < 100; ++k) {
                typename decltype(law)::Preview ahead{};
                for (std::size_t j = 0; j < N; ++j) {
                    ahead[j](0) = (k + static_cast<int>(j) >= 30) ? 1.0 : 0.0; // a step at sample 30
                }
                x = (model.A * x) + (model.B * ColVec{law.step(ahead, x)});
                const double e = x(0) - ((k >= 30) ? 1.0 : 0.0);
                sum += e * e;
            }
            return sum;
        };
        const double six = error(damp::integral_constant<std::size_t, 6>{});
        const double sixteen = error(damp::integral_constant<std::size_t, 16>{});
        CHECK(six < 1.15 * sixteen); // 0.97 against 0.89, where it was 2.84 against 1.08 about the first reference
    }

    TEST_CASE("an InvariantSet's rows are about the last reference: a preview is feasible where that reference held is") {
        // the limits do not read the reference, so the feasible set of a tick is the terminal target's alone
        constexpr StateSpace plant{.A = Matrix{{1.0, 0.5}, {0.0, 1.0}}, .B = Matrix{{0.125}, {0.5}}, .C = Matrix{{1.0, 0.0}}, .Ts = 0.5};
        const auto           res = design::mpc<3, 3>(
            plant, design::MPCCost{.Qy = 1.0, .Rdu = 0.1}, design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}},
            design::OutputLimits{.outputs = {0}, .lower = {-3.0}, .upper = {3.0}}, design::InvariantSet<96>{}, design::TrackedOutputs{}
        );
        REQUIRE(res.success);
        int feasible = 0;
        int infeasible = 0;
        for (int i = -5; i <= 5; ++i) {
            for (int j = -5; j <= 5; ++j) {
                const ColVec x{0.5 * i, 0.35 * j};
                const double last = -1.2;
                CAPTURE(i);
                CAPTURE(j);
                MPC                     told{res};
                MPC                     held{res};
                decltype(told)::Preview ahead{ColVec{1.5}, ColVec{0.3}, ColVec{last}};
                static_cast<void>(told.step(ahead, x));
                static_cast<void>(held.step(last, x));
                CHECK((told.last_qp_status() == QPStatus::Success) == (held.last_qp_status() == QPStatus::Success));
                (held.last_qp_status() == QPStatus::Success ? feasible : infeasible) += 1;
            }
        }
        CHECK(feasible > 20);
        CHECK(infeasible > 20);
    }

    TEST_CASE("per-move input targets: a constant preview equals the single target, and a ramp differs") {
        const auto art = plain_design(0.5);
        PlainMpc   one{art};
        PlainMpc   same{art};
        PlainMpc   ramp{art};
        CHECK(one.set_input_target(ColVec{10.0}));
        PlainMpc::InputPreview flat{};
        PlainMpc::InputPreview rising{};
        for (std::size_t j = 0; j < NC; ++j) {
            flat[j] = ColVec{10.0};
            rising[j] = ColVec<1>{10.0 + (5.0 * static_cast<double>(j))};
        }
        CHECK(same.set_input_target(flat));
        CHECK(ramp.set_input_target(rising));
        CHECK(same.input_target() == 10.0);
        const ColVec x{50.0};
        one.update(x);
        same.update(x);
        ramp.update(x);
        const double u_one = one.control(ColVec{60.0});
        const double u_same = same.control(ColVec{60.0});
        const double u_ramp = ramp.control(ColVec{60.0});
        CHECK(within_ulps(u_one, u_same, 64.0, 60.0)); // two paths to one target: to the rounding of the terms
        CHECK(u_ramp != u_one);                        // the later targets reach the first move through the shared Δu
        // The map itself, on the scaled input: move i's column collects 2·Ru·40² from every move j ≥ i, for each period it is held.
        for (std::size_t i = 0; i < NC; ++i) {
            for (std::size_t j = 0; j < NC; ++j) {
                const auto periods = static_cast<double>((j + 1 < NC) ? 1 : NP - NC + 1);
                CHECK(within_ulps(art.mpc.F_ut(i, j), (j >= i) ? 2.0 * 0.5 * periods : 0.0));
            }
        }
    }

    TEST_CASE("offset-free: a held preview is the single-reference tick through the estimator") {
        design::MPCCost                   w{.Qy = 1.0, .Rdu = 1.0};
        constexpr double                  u_max = 40.0;
        design::ActuatorLimits<1>         c{.lower = {0.0}, .upper = {u_max}};
        StateSpace<1, 1, 1, double, 1, 1> plant{.A = kModel->A, .B = kModel->B, .C = kModel->C, .Ts = kModel->Ts}; // process noise on the state
        const auto                        art = design::mpc<NP, NC>(plant, w, c, design::KalmanNoise{.Q = Matrix{{0.01}}, .R = Matrix{{0.01}}}, design::InputDisturbance{.walk = 0.05});
        REQUIRE(art.success);
        MPC    a{art};
        MPC    b{art};
        double xa = 0.0;
        double xb = 0.0;
        for (int k = 0; k < 120; ++k) {
            const double r = setpoint_at(k);
            const double w_in = (k >= 90) ? 1.0 : 0.0;
            const double ua = a.step(ColVec<1>{r}, ColVec<1>{xa});
            const double ub = b.step(held_preview(r), ColVec<1>{xb});
            // The same tick on the same numbers, compiled twice: the held reference is built inside
            // the call, the preview read from memory, and FMA contraction may round the two apart.
            // The estimator and the QP amplify that by their conditioning (measured up to ~1200
            // ulps of u_max); a preview read one step off would differ by whole setpoint steps.
            CHECK(damp::abs(ua - ub) <= 1e4 * damp::eps<double>() * u_max);
            xa = kModel->A(0, 0) * xa + kModel->B(0, 0) * (ua + w_in);
            xb = kModel->A(0, 0) * xb + kModel->B(0, 0) * (ub + w_in);
        }
        CHECK(std::abs(xa - 80.0) < 1e-6);
    }
}
