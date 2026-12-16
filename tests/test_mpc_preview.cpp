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
        const auto                      art = plain_design();
        MPC<1, 1, 1, NP, NC, 0, double> a{art};
        MPC<1, 1, 1, NP, NC, 0, double> b{art};
        double                          xa = 0.0;
        double                          xb = 0.0;
        for (int k = 0; k < 120; ++k) {
            const double r = setpoint_at(k);
            const double ua = a.step(ColVec<1>{r}, ColVec<1>{xa});
            const double ub = b.step(held_preview(r), ColVec<1>{xb});
            CHECK(within_ulps(ua, ub, 64.0, r)); // two paths to one tick: to the rounding of its terms, which the loop carries
            xa = kModel->A(0, 0) * xa + kModel->B(0, 0) * ua;
            xb = kModel->A(0, 0) * xb + kModel->B(0, 0) * ub;
        }
    }

    TEST_CASE("a step known over the horizon is acted on before it happens") {
        const auto                      art = plain_design();
        MPC<1, 1, 1, NP, NC, 0, double> with{art};
        MPC<1, 1, 1, NP, NC, 0, double> without{art};
        double                          x_with = 0.0;
        double                          x_without = 0.0;
        double                          err_with = 0.0;
        double                          err_without = 0.0;
        double                          u_with_before = 0.0;    // the move two steps before the step, told
        double                          u_without_before = 0.0; // and not told
        for (int k = 0; k < 120; ++k) {
            MPC<1, 1, 1, NP, NC, 0, double>::Preview ahead{};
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

    TEST_CASE("per-move input targets: a constant preview equals the single target, and a ramp differs") {
        const auto                      art = plain_design(0.5);
        MPC<1, 1, 1, NP, NC, 0, double> one{art};
        MPC<1, 1, 1, NP, NC, 0, double> same{art};
        MPC<1, 1, 1, NP, NC, 0, double> ramp{art};
        CHECK(one.set_input_target(ColVec{10.0}));
        MPC<1, 1, 1, NP, NC, 0, double>::InputPreview flat{};
        MPC<1, 1, 1, NP, NC, 0, double>::InputPreview rising{};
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
        // The map itself, on the scaled input: move i's column collects 2·Ru·40² from every move j ≥ i.
        for (std::size_t i = 0; i < NC; ++i) {
            for (std::size_t j = 0; j < NC; ++j) {
                CHECK(within_ulps(art.mpc.F_ut(i, j), (j >= i) ? 2.0 * 0.5 : 0.0));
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
