// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <cmath>
#include <cstddef>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/state_feedback_types.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/qp.hpp"
#include "damp/design/riccati.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_inf;
using damp::test::runtime_nan;
using damp::test::within_ulps;

namespace {

constexpr double Ts = 0.1;

// Double integrator, ZOH-discretized at Ts = 0.1, the state measured, the position the controlled output.
constexpr StateSpace double_integrator{
    .A = {{1.0, Ts}, {0.0, 1.0}},
    .B = {{0.5 * Ts * Ts}, {Ts}},
    .C = {{1.0, 0.0}},
    .Ts = Ts,
};

// Same plant with every state a controlled output (C = I), for the LQR-equivalence tests.
constexpr StateSpace double_integrator_full{
    .A = {{1.0, Ts}, {0.0, 1.0}},
    .B = {{0.5 * Ts * Ts}, {Ts}},
    .C = {{1.0, 0.0}, {0.0, 1.0}},
    .Ts = Ts,
};

//! Each weight's type is its value's, so a 1 × 1 weight is a scalar, named or inline, and the cost names no size (#343).
constexpr design::MPCCost kScalarCost{.Qy = 2.0, .Rdu = 1.6, .Ru = 0.1};
static_assert(damp::is_same_v<decltype(kScalarCost), const design::MPCCost<double, double, double>>);
static_assert(
    design::mpc<10, 4>(double_integrator, design::MPCCost{.Qy = Matrix{{2.0}}, .Rdu = Matrix{{1.6}}, .Ru = Matrix{{0.1}}}).mpc.H
    == design::mpc<10, 4>(double_integrator, kScalarCost).mpc.H
);

/// The move weight @p rdu, the position weighted by the default Qy = 1.
auto move_weight(double rdu) {
    design::MPCCost w{.Qy = {}, .Rdu = rdu};
    return w;
}

constexpr ColVec<2> plant_step(const ColVec<2>& x, double u) {
    return ColVec<2>{
        x(0) + (Ts * x(1)) + (0.5 * Ts * Ts * u),
        x(1) + (Ts * u),
    };
}

/// The soft-bounded loop of the float regression: |u| ≤ 1 (soft_box), |Δu| ≤ 0.2 a tick (soft_moves, 2 a second), soft |y| ≤ 0.5 (soft_y), r = 0.
constexpr design::ActuatorLimits<1> soft_box{.lower = {-1.0}, .upper = {1.0}};
/// Its soft |y| ≤ 0.5 on the position.
constexpr design::OutputLimits soft_y{.outputs = {0}, .lower = {-0.5}, .upper = {0.5}};

} // namespace

TEST_CASE("unconstrained MPC with a DARE terminal weight reproduces the LQR law") {
    // Finite-horizon LQ with terminal cost S (the DARE solution) gives
    // u0 = -K x for any horizon; the MPC must match move for move.
    const Matrix Q{{1.0, 0.0}, {0.0, 0.1}};
    const Matrix R{{0.5}};

    const auto lqr = design::detail::discrete_lqr(double_integrator_full.A, double_integrator_full.B, Q, R);
    REQUIRE(lqr.success);

    design::MPCCost weights{.Qy = Q, .Rdu = Matrix<1, 1>{}, .Ru = R}; // no move penalty: pure LQ cost

    //! The last output weighed by S on C = I, by hand; and the default, the cost-to-go of the same
    //! stage cost on the Δu form, which is that LQR's: both a free move every step, both the LQR.
    //! No TrackedOutputs: regulators.
    const auto by_hand = design::mpc<8, 8>(double_integrator_full, weights, design::TerminalCost{.Qy = lqr.S});
    const auto by_default = design::mpc<8, 8>(double_integrator_full, weights);
    const auto short_plan = design::mpc<3, 3>(double_integrator_full, weights);
    REQUIRE(by_hand.success);
    REQUIRE(by_default.success);
    REQUIRE(short_plan.success);

    const auto matches_lqr = [&](const auto& art) {
        MPC    controller{art};
        ColVec x{1.0, -0.5};
        for (size_t k = 0; k < 30; ++k) {
            const auto   u_mpc = controller.step(x);
            const double u_lqr = -((lqr.K(0, 0) * x(0)) + (lqr.K(0, 1) * x(1)));
            CHECK(u_mpc == doctest::Approx(u_lqr).epsilon(1e-6));
            CHECK(controller.last_qp_status() == QPStatus::Success);
            CHECK(controller.last_slack() == doctest::Approx(0.0));
            x = plant_step(x, u_mpc);
        }
    };
    matches_lqr(by_hand);
    matches_lqr(by_default);
    matches_lqr(short_plan);
}

TEST_CASE("constrained MPC tracks a step within u and du limits") {
    auto weights = move_weight(0.05);

    constexpr design::ActuatorLimits<1>     limits{.lower = {-0.5}, .upper = {0.5}};
    constexpr design::ActuatorRateLimits<1> moves{.lower = {-0.2 / Ts}, .upper = {0.2 / Ts}}; // 0.2 a tick

    const auto art = design::mpc<20, 8>(double_integrator, weights, limits, moves, design::TrackedOutputs{});
    REQUIRE(art.success);

    MPC          controller{art};
    ColVec<2>    x{};
    const ColVec r{1.0};

    double u_last = 0.0;
    double u_peak = 0.0;
    for (size_t k = 0; k < 200; ++k) {
        const auto u = controller.step(r, x);
        CHECK(controller.last_qp_status() == QPStatus::Success);
        CHECK(controller.last_iterations() <= art.mpc.max_iterations);

        // Hard limits hold at every tick.
        CHECK(u <= 0.5 + 1e-9);
        CHECK(u >= -0.5 - 1e-9);
        CHECK(u - u_last <= 0.2 + 1e-9);
        CHECK(u - u_last >= -0.2 - 1e-9);

        u_peak = (damp::abs(u) > u_peak) ? damp::abs(u) : u_peak;
        u_last = u;
        x = plant_step(x, u);
    }

    // The step was aggressive enough that the actuator limit actually bound...
    CHECK(u_peak == doctest::Approx(0.5));
    // ...and the loop still converged to the reference.
    CHECK(x(0) == doctest::Approx(1.0).epsilon(0.02));
    CHECK(x(1) == doctest::Approx(0.0).epsilon(0.02));
}

TEST_CASE("ActuatorLimits and ActuatorRateLimits are the QP and the commands MPCConstraints gave; left out, the inputs are unbounded") {
    //! Recorded with the positional MPCConstraints<1>{.u_lim, .du_lim} before ActuatorLimits replaced
    //! it, and again with ActuatorLimits{.u_lim, .du_lim} before ActuatorRateLimits took the move limit.
    const design::ActuatorLimits     limits{.lower = {-0.5}, .upper = {0.5}};
    const design::ActuatorRateLimits moves{.lower = {-0.2 / Ts}, .upper = {0.2 / Ts}}; // 0.2 a tick, as recorded
    const auto                       w = move_weight(0.05);
    const auto                       art = design::mpc<10, 4>(double_integrator, w, limits, moves, design::TrackedOutputs{}, design::TerminalCost{}); // the plain cost they were recorded on
    REQUIRE(art.success);
    const auto& a = art.mpc;
    CHECK(a.H(0, 0) == doctest::Approx(1.3666500000000006).epsilon(1e-12));
    CHECK(a.H(0, 1) == doctest::Approx(0.9834000000000005).epsilon(1e-12));
    CHECK(a.H(3, 3) == doctest::Approx(0.3338000000000001).epsilon(1e-12));
    CHECK(a.F_x(0, 0) == doctest::Approx(3.8500000000000005).epsilon(1e-12));
    CHECK(a.F_x(0, 1) == doctest::Approx(3.0250000000000004).epsilon(1e-12));
    CHECK(a.F_x(0, 2) == doctest::Approx(1.2666500000000005).epsilon(1e-12));
    //! The first rows of Δu (0) and of u (NMOVES = 4), each both limits, on the input's scale, its range 1.
    CHECK(a.scale_u(0) == 1.0);
    CHECK(a.b_bound.upper(0) == doctest::Approx(0.2).epsilon(1e-15));
    CHECK(a.b_bound.lower(0) == doctest::Approx(-0.2).epsilon(1e-15));
    CHECK(a.b_bound.upper(4) == doctest::Approx(0.5).epsilon(1e-15));
    CHECK(a.b_bound.lower(4) == doctest::Approx(-0.5).epsilon(1e-15));
    static_assert(std::remove_cvref_t<decltype(a)>::NIX == 0); // the u rows' state term, −u_prev, is the runtime's
    CHECK(a.A_con.A(4, 0) == 1.0);
    CHECK(a.A_con.A(5, 0) == 1.0);
    CHECK(a.max_iterations == 200); // ten times 4 moves and the two ends of 8 rows
    //! The commands at ticks 0, 1, 2, 5, 10, 20 and 39 of a step, then the state at the end.
    const auto run = [](const auto& res) {
        MPC                    law{res};
        ColVec<2>              x{};
        damp::array<double, 9> out{};
        size_t                 next = 0;
        for (int k = 0; k < 40; ++k) {
            const auto u = law.step(ColVec{1.0}, x);
            if (k == 0 || k == 1 || k == 2 || k == 5 || k == 10 || k == 20 || k == 39) {
                out[next++] = u;
            }
            x = plant_step(x, u);
        }
        out[next++] = x(0);
        out[next] = x(1);
        return out;
    };
    const auto got = run(art);
    CHECK(got[0] == doctest::Approx(0.2).epsilon(1e-12)); // the move limit
    CHECK(got[1] == doctest::Approx(0.4).epsilon(1e-12));
    CHECK(got[2] == doctest::Approx(0.5).epsilon(1e-12)); // the actuator limit
    CHECK(got[3] == doctest::Approx(0.5).epsilon(1e-12));
    CHECK(got[4] == doctest::Approx(0.5).epsilon(1e-12));
    CHECK(got[5] == doctest::Approx(-0.5).epsilon(1e-12));
    CHECK(got[6] == doctest::Approx(-0.30805135702196029).epsilon(1e-8));
    CHECK(got[7] == doctest::Approx(1.1791913358321511).epsilon(1e-8));
    CHECK(got[8] == doctest::Approx(-0.32435392995393764).epsilon(1e-8));

    //! The same design with the limits after another option.
    const auto same = [&](const auto& other) {
        REQUIRE(other.success);
        const auto& b = other.mpc;
        CHECK((b.H - a.H).norm() <= 4.0 * eps<double>() * a.H.norm());
        CHECK((b.F_x - a.F_x).norm() <= 4.0 * eps<double>() * a.F_x.norm());
        CHECK((b.A_con.A - a.A_con.A).norm() <= 4.0 * eps<double>() * a.A_con.A.norm());
        for (size_t i = 0; i < 8; ++i) {
            CHECK(b.b_bound.upper(i) == doctest::Approx(a.b_bound.upper(i)).epsilon(1e-15));
            CHECK(b.b_bound.lower(i) == doctest::Approx(a.b_bound.lower(i)).epsilon(1e-15));
        }
        const auto commands = run(other);
        for (size_t i = 0; i < commands.size(); ++i) {
            CHECK(commands[i] == doctest::Approx(got[i]).epsilon(1e-9));
        }
    };
    same(design::mpc<10, 4>(double_integrator, w, design::QPIterations{220}, moves, limits, design::TrackedOutputs{}, design::TerminalCost{}));

    //! Limits in another scalar are read in the plant's.
    const auto in_float = design::mpc<10, 4>(double_integrator, w, design::ActuatorLimits<1, float>{.lower = {-0.5f}, .upper = {0.5f}}, design::ActuatorRateLimits<1, float>{.lower = {-2.5f}, .upper = {2.5f}}, design::TrackedOutputs{});
    REQUIRE(in_float.success);
    CHECK(in_float.mpc.constraints.limits.actuator_rate.upper(0) == 2.5); // per second, as given
    CHECK(within_ulps(in_float.mpc.b_bound.upper(0), 0.25));              // its row: 2.5 times Ts
    CHECK(in_float.mpc.b_bound.upper(4) == 0.5);

    //! Left out, u is unbounded, sentinel rows, and Δu has no rows: the cost of the bounded design (its scale is 1 too).
    const auto free = design::mpc<10, 4>(double_integrator, w, design::TrackedOutputs{}, design::TerminalCost{});
    REQUIRE(free.success);
    static_assert(std::is_same_v<decltype(free.mpc.constraints.limits.actuator_rate), Bounds<0>> && decltype(free.mpc)::NI == 4);
    CHECK(free.mpc.constraints.limits.actuator.upper(0) == damp::numeric_limits<double>::max());
    for (size_t i = 0; i < 4; ++i) {
        CHECK(free.mpc.b_bound.upper(i) >= unbounded_bound<double>() / 4.0);
        CHECK(free.mpc.b_bound.lower(i) <= -unbounded_bound<double>() / 4.0);
    }
    CHECK((free.mpc.H - a.H).norm() <= 4.0 * eps<double>() * a.H.norm());
    const auto spelled = design::mpc<10, 4>(double_integrator, w, design::ActuatorLimits<1>{}, design::ActuatorRateLimits<1>{}, design::TrackedOutputs{});
    REQUIRE(spelled.success);
    for (size_t i = 0; i < 8; ++i) {
        CHECK(spelled.mpc.b_bound.upper(i) >= unbounded_bound<double>() / 4.0);
    }
}

TEST_CASE("an MPC with a disturbance model on the sampled form with ActuatorLimits is the QP and the commands MPCConstraints gave") {
    //! Recorded with MPCConstraints<1>{.u_lim = ±1.05, .du_lim = ±0.1} before ActuatorLimits replaced it: a
    //! mass on a spring sampled at 0.05 s, its reading filtered, offset-free under a load at the input.
    constexpr StateSpace<2, 1, 1, double, 2, 1> spring{
        .A = Matrix{{0.0, 1.0}, {-1.0, -0.5}},
        .B = Matrix{{0.0}, {1.0}},
        .C = Matrix{{1.0, 0.0}},
        .G = Matrix<2, 2>::identity(),
        .H = Matrix<1, 1>::identity(),
    };
    const design::KalmanNoise<2, 1>  noise{.Q = Matrix{{0.01, 0.0}, {0.0, 0.1}}, .R = Matrix{{1e-4}}};
    const design::ActuatorLimits     limits{.lower = {-1.05}, .upper = {1.05}};
    const design::ActuatorRateLimits moves{.lower = {-0.1 / 0.05}, .upper = {0.1 / 0.05}};                                                                                                       // 0.1 a tick
    const auto                       of = design::mpc<20, 5>(spring, 0.05, move_weight(0.1 / (2.1 * 2.1)), limits, moves, noise, design::InputDisturbance{.walk = 1.0}, design::TerminalCost{}); // the plain cost it was recorded on, its 0.1 on the move over the input's range
    REQUIRE(of.success);
    CHECK(of.mpc.H(0, 0) == doctest::Approx(4.3012663890329419).epsilon(1e-10));
    CHECK(of.mpc.b_bound.upper(0) == doctest::Approx(0.047619047619047616).epsilon(1e-14)); // 0.1 over the range 2.1
    CHECK(of.mpc.b_bound.upper(5) == doctest::Approx(0.5).epsilon(1e-14));
    const auto d = discretize(spring, 0.05).value();
    MPC        law{of};
    ColVec<2>  z{};
    for (int k = 0; k < 120; ++k) {
        const auto u = law.step(ColVec{1.0}, ColVec<1>{z(0)});
        if (k == 0) {
            CHECK(u == doctest::Approx(0.1).epsilon(1e-12));
        }
        if (k == 1) {
            CHECK(u == doctest::Approx(0.2).epsilon(1e-12));
        }
        if (k == 5) {
            CHECK(u == doctest::Approx(0.6).epsilon(1e-12));
        }
        if (k == 20) {
            CHECK(u == doctest::Approx(1.0430532763888376).epsilon(1e-8));
        }
        if (k == 119) {
            CHECK(u == doctest::Approx(0.39438686032214743).epsilon(1e-8));
        }
        z = (d.A * z) + (d.B * (u + 0.3));
    }
    CHECK(z(0) == doctest::Approx(1.0915662238798631).epsilon(1e-8));
}

TEST_CASE("set_limits changes the actuator limit at run time; a bad limit is refused") {
    design::ActuatorLimits<1> limits{.lower = {-0.5}, .upper = {0.5}};
    const auto                art = design::mpc<20, 8>(double_integrator, move_weight(0.05), limits, design::TrackedOutputs{});
    REQUIRE(art.success);

    MPC  controller{art};
    auto lim = controller.actuator_limits();
    CHECK(lim.upper[0] == 0.5);
    static_assert(!detail::limits_held<decltype(controller), design::ActuatorRateLimits<>>); // no ActuatorRateLimits: no move limit to set

    lim.upper[0] = 0.2;
    REQUIRE(controller.set_limits(lim));
    CHECK(controller.actuator_limits().upper[0] == 0.2);

    ColVec<2>    x{};
    const ColVec r{1.0};
    double       u_peak = 0.0;
    for (size_t k = 0; k < 400; ++k) {
        const auto u = controller.step(r, x);
        REQUIRE(controller.last_qp_status() == QPStatus::Success);
        CHECK(u <= 0.2 + 1e-9); // the new limit, not the design's 0.5
        u_peak = (u > u_peak) ? u : u_peak;
        x = plant_step(x, u);
    }
    CHECK(u_peak == doctest::Approx(0.2));
    CHECK(x(0) == doctest::Approx(1.0).epsilon(0.02));

    auto bad = controller.actuator_limits();
    bad.lower[0] = 0.3; // above u.upper
    CHECK_FALSE(controller.set_limits(bad));
    CHECK(controller.actuator_limits().lower[0] == -0.5); // unchanged
}

TEST_CASE("MPCResult::limits: the limits the law starts with, as every result holds them") {
    //! The limits were only at res.mpc.constraints.limits, while every other result holds .limits.
    const design::OutputLimits cap{.outputs = {0}, .upper = {1.5}};
    const auto                 art = design::mpc<20, 8>(double_integrator, move_weight(0.05), design::ActuatorLimits{.lower = {-0.5}, .upper = {0.5}}, cap, design::TrackedOutputs{});
    REQUIRE(art.success);
    static_assert(std::is_same_v<decltype(art.limits), detail::MPCLimits<MPCShape{.nu = 1, .nyc = 1}, double>>);
    CHECK(art.limits.actuator.upper(0) == 0.5);
    CHECK(art.limits.output.upper(0) == 1.5);
    CHECK(MPC{art}.actuator_limits().upper[0] == 0.5);
    CHECK(art.as<float>().limits.actuator.lower(0) == -0.5f);

    //! Edited on the result before it is deployed, the law starts from them, as set_limits would set them.
    auto edited = art;
    edited.limits.actuator.upper(0) = 0.2;
    MPC        from_result{edited};
    MPC        set{art};
    const auto lim = [&] {
        auto l = set.actuator_limits();
        l.upper[0] = 0.2;
        return l;
    }();
    REQUIRE(set.set_limits(lim));
    CHECK(from_result.actuator_limits().upper[0] == 0.2);
    ColVec<2> xa{};
    ColVec<2> xb{};
    for (size_t k = 0; k < 100; ++k) {
        const auto ua = from_result.step(ColVec{1.0}, xa);
        const auto ub = set.step(ColVec{1.0}, xb);
        CHECK(std::abs(ua - ub) <= 1e-12); // the same QP, the same data: the same command, to a few ulps
        xa = plant_step(xa, ua);
        xb = plant_step(xb, ub);
    }

    //! Limits that are not a box leave the law invalid, as a failed design does.
    auto inverted = art;
    inverted.limits.actuator.lower(0) = 0.6; // above its upper end
    const MPC refused{inverted};
    CHECK_FALSE(refused.valid());

    //! A refused design ships none.
    const auto failed = design::mpc<20, 8>(double_integrator, move_weight(-1.0), design::ActuatorLimits{.lower = {-0.5}, .upper = {0.5}}, design::TrackedOutputs{});
    REQUIRE_FALSE(failed.success);
    CHECK(failed.limits.actuator.upper(0) == damp::numeric_limits<double>::max());
}

TEST_CASE("hard output constraint caps the predicted response") {
    auto weights = move_weight(0.01);

    design::ActuatorLimits<1> limits{.lower = {-1.0}, .upper = {1.0}};
    // An overshoot limiter on the position, hard: no slack allowed.
    const design::OutputLimits cap{.outputs = {0}, .upper = {1.02}, .softness = {.upper = {0.0}}};

    const auto art = design::mpc<20, 8>(double_integrator, weights, limits, cap, design::TrackedOutputs{});
    REQUIRE(art.success);

    MPC          controller{art};
    ColVec<2>    x{};
    const ColVec r{1.0};

    for (size_t k = 0; k < 300; ++k) {
        const auto u = controller.step(r, x);
        x = plant_step(x, u);
        CHECK(x(0) <= 1.02 + 1e-6); // plant == model, so the predicted cap holds exactly
    }
    CHECK(x(0) == doctest::Approx(1.0).epsilon(0.02));
}

TEST_CASE_TEMPLATE("StateLimits bound a state the MPC does not track, hard or soft, and move at run time", T, double, float) {
    // The position is tracked, the speed only bounded: a step of 1 at full input would run past 0.3.
    const design::ActuatorLimits<1> limits{.lower = {-1.0}, .upper = {1.0}};
    design::StateLimits             speed{.states = {1}, .lower = {-0.3}, .upper = {0.3}};
    speed.softness.upper(0) = 0.0; // hard above
    const auto art = design::mpc<20, 8>(double_integrator, move_weight(0.01), limits, speed, design::TrackedOutputs{});
    REQUIRE(art.success);
    const auto free_art = design::mpc<20, 8>(double_integrator, move_weight(0.01), limits, design::TrackedOutputs{});
    REQUIRE(free_art.success);

    MPC        bounded{damp::as<T>(art)};
    MPC        free{damp::as<T>(free_art)};
    const auto run = [](auto& law, double& peak) {
        ColVec<2> x{};
        peak = 0.0;
        for (size_t k = 0; k < 300; ++k) {
            const auto u = law.step(ColVec<1, T>{T{1}}, damp::as<T>(x));
            CHECK(law.last_qp_status() == QPStatus::Success);
            x = plant_step(x, static_cast<double>(u));
            peak = std::fmax(peak, x(1));
        }
        return x;
    };
    double peak_free = 0.0;
    double peak = 0.0;
    static_cast<void>(run(free, peak_free));
    const auto x = run(bounded, peak);
    CHECK(peak_free > 0.4);                                        // without the bound the speed runs past it
    CHECK(peak <= 0.3 + (std::is_same_v<T, float> ? 1e-5 : 1e-9)); // hard: plant == model, so the predicted cap holds
    CHECK(x(0) == doctest::Approx(1.0).epsilon(0.02));             // and the position still settles

    auto lim = bounded.state_limits();
    CHECK(lim.upper[0] == T(0.3));
    lim.upper[0] = T(0.15);
    REQUIRE(bounded.set_limits(lim));
    bounded.reset();
    static_cast<void>(run(bounded, peak));
    CHECK(peak <= 0.15 + (std::is_same_v<T, float> ? 1e-5 : 1e-9));
    lim.lower[0] = T(1.0); // above its upper end
    CHECK_FALSE(bounded.set_limits(lim));

    // Soft (the default): started past the bound, every tick solves and the speed comes back inside.
    const auto soft_art = design::mpc<20, 8>(double_integrator, move_weight(0.01), limits, design::StateLimits{.states = {1}, .lower = {-0.3}, .upper = {0.3}}, design::TrackedOutputs{});
    REQUIRE(soft_art.success);
    MPC    recovering{damp::as<T>(soft_art)};
    ColVec xs{0.0, 0.8};
    for (size_t k = 0; k < 100; ++k) {
        const auto u = recovering.step(ColVec<1, T>{T{0}}, damp::as<T>(xs));
        CHECK(recovering.last_qp_status() == QPStatus::Success);
        xs = plant_step(xs, static_cast<double>(u));
    }
    CHECK(std::fabs(xs(1)) <= 0.3);
}

TEST_CASE("StateLimits refusals: a state past the model's, one listed twice, a bad box, a negative softness") {
    static_assert(damp::is_same_v<decltype(design::StateLimits{.states = {0, 2}}), design::StateLimits<2>>); // NXC from the list
    CHECK(design::mpc<10, 4>(double_integrator, move_weight(0.05), design::StateLimits{.states = {2}}, design::TrackedOutputs{}).status == design::DesignStatus::bad_index_lists);
    CHECK(design::mpc<10, 4>(double_integrator, move_weight(0.05), design::StateLimits{.states = {1, 1}}, design::TrackedOutputs{}).status == design::DesignStatus::bad_index_lists);
    CHECK(design::mpc<10, 4>(double_integrator, move_weight(0.05), design::StateLimits{.states = {1}, .lower = {1.0}, .upper = {-1.0}}, design::TrackedOutputs{}).status == design::DesignStatus::invalid_parameter);
    CHECK(design::mpc<10, 4>(double_integrator, move_weight(0.05), design::StateLimits{.states = {1}, .softness = {.lower = {-1.0}}}, design::TrackedOutputs{}).status == design::DesignStatus::bad_weights);
}

TEST_CASE("OutputLimits on two of four outputs is the QP of every output listed, the others at ±max, in fewer rows") {
    //! Two double integrators, every state a controlled output, the positions tracked: the first
    //! axis's speed bounded softly, the second's position hard from above. Before OutputLimits the
    //! limits were MPCConstraints' y_lim on all four, the free ones at ±max.
    constexpr double              big = damp::numeric_limits<double>::max();
    constexpr StateSpace<4, 2, 4> two_axes{
        .A = {{1.0, Ts, 0.0, 0.0}, {0.0, 1.0, 0.0, 0.0}, {0.0, 0.0, 1.0, Ts}, {0.0, 0.0, 0.0, 1.0}},
        .B = {{0.5 * Ts * Ts, 0.0}, {Ts, 0.0}, {0.0, 0.5 * Ts * Ts}, {0.0, Ts}},
        .C = Matrix<4, 4>::identity(),
        .Ts = Ts,
    };
    design::MPCCost                 w{.Qy = diag(1.0, 0.0, 1.0, 0.0), .Rdu = Matrix<2, 2>::identity() * (0.1 / 4.0)}; // 0.1 on each move over the input's range, 2
    const design::ActuatorLimits<2> limits{.lower = {-1.0, -1.0}, .upper = {1.0, 1.0}};
    design::OutputLimits            subset{.outputs = {1, 2}, .lower = {-0.3, -big}, .upper = {0.3, 0.4}, .softness = {.lower = {0.6, 1.0}, .upper = {0.6, 1.0}}}; // the speed's slack over its range, 0.6
    subset.softness.upper(1) = 0.0;
    design::OutputLimits every{.outputs = {0, 1, 2, 3}, .lower = {-big, -0.3, -big, -big}, .upper = {big, 0.3, 0.4, big}, .softness = {.lower = {1.0, 0.6, 1.0, 1.0}, .upper = {1.0, 0.6, 1.0, 1.0}}};
    every.softness.upper(2) = 0.0;

    const design::TrackedOutputs positions{{0, 2}};                                                                      // r on the positions, one per input
    const auto                   a = design::mpc<12, 4>(two_axes, w, limits, subset, positions, design::TerminalCost{}); // the plain cost y_lim's commands were recorded on
    const auto                   b = design::mpc<12, 4>(two_axes, w, limits, every, positions, design::TerminalCost{});
    REQUIRE(a.success);
    REQUIRE(b.success);
    using A = std::remove_cvref_t<decltype(a.mpc)>;
    using B = std::remove_cvref_t<decltype(b.mpc)>;
    static_assert(A::NI == 8 + (12 * 2) && B::NI == 8 + (12 * 4)); // u's rows, then NP rows per bounded output
    static_assert(std::remove_cvref_t<decltype(design::mpc<12, 4>(two_axes, w, limits, positions).mpc)>::NI == 8);
    CHECK(B::NI == 56); // the output rows of every output
    for (size_t i = 0; i < 4; ++i) {
        CHECK(within_ulps(a.mpc.scale_y(i), b.mpc.scale_y(i))); // two instantiations of one design: to rounding
    }
    CHECK(a.mpc.scale_y(1) == doctest::Approx(0.6)); // a listed output with both sides finite: its range
    for (size_t i = 0; i < A::NZ1; ++i) {
        for (size_t j = 0; j < A::NZ1; ++j) {
            CHECK(a.mpc.H(i, j) == doctest::Approx(b.mpc.H(i, j)).epsilon(1e-14));
        }
    }
    //! The rows are those of the listed outputs, step by step, in the order listed, to the rounding of two instantiations.
    const double con_scale = a.mpc.A_con.A.norm();
    for (size_t kb = 0; kb < 12; ++kb) {
        for (size_t j = 0; j < 2; ++j) {
            for (size_t c = 0; c < A::NZ1; ++c) {
                CHECK(within_ulps(a.mpc.A_con.A(8 + (kb * 2) + j, c), b.mpc.A_con.A(8 + (kb * 4) + 1 + j, c), 64.0, con_scale));
            }
            CHECK(within_ulps(a.mpc.b_bound.upper(8 + (kb * 2) + j), b.mpc.b_bound.upper(8 + (kb * 4) + 1 + j), 64.0));
            CHECK(within_ulps(a.mpc.b_bound.lower(8 + (kb * 2) + j), b.mpc.b_bound.lower(8 + (kb * 4) + 1 + j), 64.0));
        }
    }

    //! The same commands, and the ones y_lim gave before the option.
    MPC          la{a};
    MPC          lb{b};
    ColVec<4>    x{};
    const ColVec r{1.0, 0.5}; // the speeds at the target's 0
    double       v_peak = 0.0;
    double       p_peak = 0.0;
    for (size_t k = 0; k < 60; ++k) {
        const auto ua = la.step(r, x);
        const auto ub = lb.step(r, x);
        REQUIRE(la.last_qp_status() == QPStatus::Success);
        CHECK(ua(0) == doctest::Approx(ub(0)).epsilon(1e-12));
        CHECK(ua(1) == doctest::Approx(ub(1)).epsilon(1e-12));
        if (k == 3) {
            CHECK(ua(0) == doctest::Approx(0.00019054062607748445).epsilon(1e-8));
            CHECK(ua(1) == doctest::Approx(1.0).epsilon(1e-12));
        }
        if (k == 6) {
            CHECK(ua(1) == doctest::Approx(-0.35740042951566808).epsilon(1e-8));
        }
        if (k == 10) {
            CHECK(ua(1) == doctest::Approx(-0.71598701148296784).epsilon(1e-8));
        }
        x = (two_axes.A * x) + (two_axes.B * ua);
        v_peak = damp::max(v_peak, x(1));
        p_peak = damp::max(p_peak, x(2));
    }
    CHECK(v_peak <= 0.3 + 1e-3); // soft: about the bound
    CHECK(p_peak <= 0.4 + 1e-9); // hard: plant == model

    //! At run time the limits are the listed outputs', in the order listed.
    auto lim = la.output_limits();
    static_assert(std::is_same_v<decltype(lim), design::OutputLimits<2>>);
    CHECK(lim.upper[1] == 0.4);
    lim.upper[1] = 0.35;
    REQUIRE(la.set_limits(lim));
    CHECK(la.output_limits().upper[1] == 0.35);
}

TEST_CASE("OutputLimits refusals: an output past the controlled ones, one listed twice, a bad box, a negative softness") {
    CHECK(design::mpc<10, 4>(double_integrator, move_weight(0.05), design::OutputLimits{.outputs = {1}}, design::TrackedOutputs{}).status == design::DesignStatus::bad_index_lists);
    CHECK(design::mpc<10, 4>(double_integrator_full, design::MPCCost{}, design::TrackedOutputs{{0}}, design::OutputLimits{.outputs = {1, 1}}).status == design::DesignStatus::bad_index_lists);
    CHECK(design::mpc<10, 4>(double_integrator, move_weight(0.05), design::OutputLimits{.outputs = {0}, .lower = {1.0}, .upper = {-1.0}}, design::TrackedOutputs{}).status == design::DesignStatus::invalid_parameter);
    CHECK(design::mpc<10, 4>(double_integrator, move_weight(0.05), design::OutputLimits{.outputs = {0}, .softness = {.lower = {-1.0}}}, design::TrackedOutputs{}).status == design::DesignStatus::bad_weights);
    CHECK(design::mpc<10, 4>(double_integrator_full, design::MPCCost{}, design::TrackedOutputs{{0}}, design::OutputLimits{.outputs = {1}}).success); // the speed, output 1 of C = I
}

TEST_CASE("QPIterations sets the QP's budget; left out, the default 10·(NMOVES + 1 + NI + 1)") {
    const auto set = design::mpc<10, 4>(double_integrator, move_weight(0.05), design::QPIterations{40}, design::TrackedOutputs{});
    const auto left_out = design::mpc<10, 4>(double_integrator, move_weight(0.05), design::TrackedOutputs{});
    REQUIRE(set.success);
    REQUIRE(left_out.success);
    CHECK(set.mpc.max_iterations == 40);
    CHECK(left_out.mpc.max_iterations == 10 * (4 + 8));                                                                                                                   // no Δu rows without an ActuatorRateLimits, no output rows without an OutputLimits
    CHECK(design::mpc<10, 4>(double_integrator, move_weight(0.05), design::ActuatorRateLimits<1>{}, design::TrackedOutputs{}).mpc.max_iterations == 10 * (4 + 16));       // with the Δu rows
    CHECK(design::mpc<10, 4>(double_integrator, move_weight(0.05), design::OutputLimits{.outputs = {0}}, design::TrackedOutputs{}).mpc.max_iterations == 340);            // with the output rows
    CHECK(design::mpc<10, 4>(double_integrator, move_weight(0.05), design::QPIterations{0}, design::TrackedOutputs{}).status == design::DesignStatus::invalid_parameter); // not one active-set step

    //! The runtime solves within it: a budget of one leaves a constrained tick MaxIterations.
    MPC  capped{design::mpc<10, 4>(double_integrator, move_weight(0.05), design::ActuatorLimits{.lower = {-0.1}, .upper = {0.1}}, design::QPIterations{1}, design::TrackedOutputs{})};
    auto u = capped.step(1.0, ColVec<2>{});
    CHECK(capped.last_iterations() <= 1);
    CHECK(capped.last_qp_status() == QPStatus::MaxIterations);
    CHECK(u <= 0.1);
}

TEST_CASE("soft output constraint recovers from an infeasible start") {
    // Start above the output ceiling with limited authority: no admissible
    // input sequence satisfies the hard rows, so a hard configuration reports
    // Infeasible while the default (soft) configuration keeps solving.
    auto weights = move_weight(0.01);

    design::ActuatorLimits<1> limits{.lower = {-1.0}, .upper = {1.0}};
    design::OutputLimits      ceiling{.outputs = {0}, .upper = {1.0}};

    const ColVec x0{2.0, 0.0}; // x₀ = 2 > y.upper
    const ColVec r{0.5};

    // Hard variant: first solve is infeasible and the fallback holds the input.
    {
        design::OutputLimits hard = ceiling;
        hard.softness.upper(0) = 0.0;
        const auto art = design::mpc<20, 8>(double_integrator, weights, limits, hard, design::TrackedOutputs{});
        REQUIRE(art.success);
        MPC        controller{art};
        const auto u = controller.step(r, x0);
        CHECK(controller.last_qp_status() == QPStatus::Infeasible);
        CHECK(u == doctest::Approx(0.0)); // Δu falls back to zero
    }

    // Soft variant (default, 1): solvable from the violated start, slack
    // active initially, and the loop still converges to the reference.
    {
        const auto art = design::mpc<20, 8>(double_integrator, weights, limits, ceiling, design::TrackedOutputs{});
        REQUIRE(art.success);
        MPC controller{art};

        ColVec<2>  x = x0;
        const auto u0 = controller.step(r, x);
        CHECK(controller.last_qp_status() == QPStatus::Success);
        CHECK(controller.last_slack() > 0.0);
        x = plant_step(x, u0);

        for (size_t k = 0; k < 400; ++k) {
            const auto u = controller.step(r, x);
            CHECK(controller.last_qp_status() == QPStatus::Success);
            x = plant_step(x, u);
        }
        CHECK(x(0) == doctest::Approx(0.5).epsilon(0.02));
        CHECK(controller.last_slack() == doctest::Approx(0.0).epsilon(1e-6));
    }
}

TEST_CASE("an infeasible tick holds the last applied input inside the u box") {
    design::ActuatorLimits<1> hard{.lower = {-1.0}, .upper = {1.0}};
    const auto                art = design::mpc<20, 8>(double_integrator, move_weight(0.01), hard, design::OutputLimits{.outputs = {0}, .upper = {1.0}, .softness = {.upper = {0.0}}}, design::TrackedOutputs{});
    REQUIRE(art.success);
    MPC          controller{art};
    ColVec<2>    x{};
    const ColVec r{0.5};
    double       prev = 0.0;
    for (size_t k = 0; k < 20; ++k) {
        const auto u = controller.step(r, x);
        CHECK(u >= -1.0);
        CHECK(u <= 1.0);
        REQUIRE(controller.last_qp_status() == QPStatus::Success);
        prev = u;
        x = plant_step(x, u);
    }
    x = ColVec{2.0, 0.0};
    const auto held = controller.step(r, x);
    CHECK(controller.last_qp_status() == QPStatus::Infeasible);
    CHECK(held == doctest::Approx(prev));
    CHECK(held >= -1.0);
    CHECK(held <= 1.0);
}

TEST_CASE("MaxIterations with hard output rows holds unless the iterate is primal feasible") {
    design::ActuatorLimits<1>  limits{.lower = {-1.0}, .upper = {1.0}};
    const design::OutputLimits cap{.outputs = {0}, .upper = {1.02}, .softness = {.upper = {0.0}}};
    const auto                 art = design::mpc<30, 10>(double_integrator, move_weight(0.01), limits, cap, design::QPIterations{1}, design::TrackedOutputs{});
    REQUIRE(art.success);
    MPC          controller{art};
    ColVec<2>    x{};
    const ColVec r{1.0};
    const auto   u0 = controller.step(r, x);
    CHECK(u0 >= -1.0);
    CHECK(u0 <= 1.0);
    const auto st0 = controller.last_qp_status();
    if (st0 == QPStatus::MaxIterations || st0 == QPStatus::Degenerate) {
        CHECK(u0 == doctest::Approx(0.0)); // no previous move
    }
    x = plant_step(x, u0);
    const auto u1 = controller.step(r, x);
    CHECK(u1 >= -1.0);
    CHECK(u1 <= 1.0);
    const auto st1 = controller.last_qp_status();
    if (st1 != QPStatus::Success) {
        CHECK(u1 == doctest::Approx(u0));
    }
}

TEST_CASE("hard output rows with ill-scaled u and y boxes stay inside both") {
    design::ActuatorLimits<1> limits{.lower = {-1.0e6}, .upper = {1.0e6}};
    const auto                art = design::mpc<20, 8>(double_integrator, move_weight(0.01), limits, design::OutputLimits{.outputs = {0}, .upper = {1.02}, .softness = {.upper = {0.0}}}, design::TrackedOutputs{});
    REQUIRE(art.success);
    MPC          controller{art};
    ColVec<2>    x{};
    const ColVec r{1.0};
    for (size_t k = 0; k < 80; ++k) {
        const auto u = controller.step(r, x);
        CHECK(u >= -1.0e6);
        CHECK(u <= 1.0e6);
        x = plant_step(x, u);
        CHECK(x(0) <= 1.02 + 1e-6);
    }
}

TEST_CASE("measured-disturbance feedforward cancels a known load") {
    // The disturbance enters like the input (Bd = B). With the MD channel the
    // controller sees it in the prediction and cancels it exactly at steady
    // state; without it, the same load leaves a residual error.
    const Matrix<2, 1> Bd = double_integrator.B;

    auto weights = move_weight(0.05);

    design::ActuatorLimits<1> limits{.lower = {-2.0}, .upper = {2.0}};

    const ColVec r{0.5};
    const double d_load = 0.4;

    // With MD feedforward:
    const auto art_md = design::mpc<15, 5>(double_integrator, weights, limits, design::MeasuredDisturbance{Bd}, design::TrackedOutputs{});
    REQUIRE(art_md.success);
    MPC       md_controller{art_md};
    ColVec<2> x_md{};
    double    u_md = 0.0;
    for (size_t k = 0; k < 400; ++k) {
        const auto u = md_controller.step(r, ColVec<1>{d_load}, x_md);
        u_md = u;
        x_md = plant_step(x_md, u_md + d_load);
    }

    // Baseline without MD, same load applied to the plant:
    const auto art_base = design::mpc<15, 5>(double_integrator, weights, limits, design::TrackedOutputs{});
    REQUIRE(art_base.success);
    MPC       base_controller{art_base};
    ColVec<2> x_base{};
    for (size_t k = 0; k < 400; ++k) {
        const auto u = base_controller.step(r, x_base);
        x_base = plant_step(x_base, u + d_load);
    }

    // MD version: exact tracking, input settles at -d (net force zero).
    CHECK(x_md(0) == doctest::Approx(0.5).epsilon(1e-5));
    CHECK(u_md == doctest::Approx(-d_load).epsilon(1e-4));
    // And it beats the disturbance-blind baseline.
    CHECK(damp::abs(x_md(0) - 0.5) < damp::abs(x_base(0) - 0.5));
}

TEST_CASE("input target pulls the input when tracking is indifferent") {
    //! A stable lag: with no output cost nothing else holds its state, so the double integrator's
    //! loop would not be stable, and design::mpc refuses it (below).
    constexpr StateSpace lag{.A = {{0.9}}, .B = {{0.1}}, .C = {{1.0}}, .Ts = Ts};
    design::MPCCost      weights{.Qy = Matrix<1, 1>{}, .Rdu = 0.1, .Ru = 1.0}; // no output cost: pure input shaping

    const auto art = design::mpc<5, 5>(lag, weights, design::TrackedOutputs{});
    REQUIRE(art.success);
    //! On the double integrator no weight sees the integrators, which the law would leave open:
    //! both costs refuse the weights (bad_weights).
    CHECK(design::mpc<5, 5>(double_integrator, weights, design::TrackedOutputs{}).status == design::DesignStatus::bad_weights);
    CHECK(design::mpc<5, 5>(double_integrator, weights, design::TrackedOutputs{}, design::TerminalCost{}).status == design::DesignStatus::bad_weights);

    MPC             controller{art};
    ColVec<1>       x{};
    const ColVec<1> r{};
    CHECK(controller.input_target() == 0.0); // the operating point is the runtime's, zero until set
    CHECK(controller.set_input_target(0.3));

    ColVec<1> u{};
    for (size_t k = 0; k < 100; ++k) {
        u = controller.step(r, x);
        x = (lag.A * x) + (lag.B * u);
    }
    CHECK(u(0) == doctest::Approx(0.3).epsilon(1e-6));

    // A new target takes effect without re-synthesis.
    CHECK(controller.set_input_target(ColVec{-0.2}));
    for (size_t k = 0; k < 100; ++k) {
        u = controller.step(r, x);
        x = (lag.A * x) + (lag.B * u);
    }
    CHECK(u(0) == doctest::Approx(-0.2).epsilon(1e-6));
}

TEST_CASE("automatic scaling is consistent with the unscaled problem") {
    // Finite ranges give su = sy = 20, and the same weights the unbounded (unit-scale) design's
    // trajectory: the cost is on the signals, not on the scaled ones (#255).
    design::ActuatorLimits<1>  wide{.lower = {-10.0}, .upper = {10.0}};
    const design::OutputLimits wide_y{.outputs = {0}, .lower = {-10.0}, .upper = {10.0}};

    const auto weights = move_weight(0.05);

    const auto art_scaled = design::mpc<12, 4>(double_integrator, weights, wide, wide_y, design::TrackedOutputs{});
    const auto art_unit = design::mpc<12, 4>(double_integrator, weights, design::TrackedOutputs{});
    REQUIRE(art_scaled.success);
    REQUIRE(art_unit.success);
    CHECK(art_scaled.mpc.scale_u(0) == doctest::Approx(20.0));
    CHECK(art_scaled.mpc.scale_y(0) == doctest::Approx(20.0));

    MPC          scaled{art_scaled};
    MPC          unit{art_unit};
    ColVec<2>    xs{};
    ColVec<2>    xu{};
    const ColVec r{1.0};

    for (size_t k = 0; k < 100; ++k) {
        const auto us = scaled.step(r, xs);
        const auto uu = unit.step(r, xu);
        CHECK(us == doctest::Approx(uu).epsilon(1e-8));
        xs = plant_step(xs, us);
        xu = plant_step(xu, uu);
    }
}

TEST_CASE("scaling handles badly-conditioned mixed units") {
    // Milli-scale actuator driving a kilo-scale output: DC gain 1e6.
    constexpr StateSpace plant{
        .A = {{0.9}},
        .B = {{1000.0}},
        .C = {{100.0}},
        .Ts = 0.01,
    };

    design::ActuatorLimits<1>  limits{.lower = {-1.0e-3}, .upper = {1.0e-3}};
    const design::OutputLimits range{.outputs = {0}, .lower = {0.0}, .upper = {1000.0}};

    const auto art = design::mpc<10, 4>(plant, design::MPCCost{}, limits, range, design::TrackedOutputs{});
    REQUIRE(art.success);

    MPC          controller{art};
    ColVec<1>    x{};
    const ColVec r{500.0};

    for (size_t k = 0; k < 200; ++k) {
        const auto u = controller.step(r, x);
        CHECK(controller.last_qp_status() == QPStatus::Success);
        CHECK(u <= 1.0e-3 + 1e-12);
        CHECK(u >= -1.0e-3 - 1e-12);
        x = ColVec<1>{0.9 * x(0) + 1000.0 * u};
    }
    CHECK(100.0 * x(0) == doctest::Approx(500.0).epsilon(0.02));
}

TEST_CASE("mpc rejects invalid plants") {
    // Continuous-time (Ts = 0): must be discretized first.
    StateSpace<2, 1, 1> continuous = double_integrator;
    continuous.Ts = 0.0;
    CHECK(design::mpc<5, 5>(continuous, design::MPCCost{}, design::TrackedOutputs{}).status == design::DesignStatus::invalid_sample_time);

    // Feedthrough (D != 0) is unsupported.
    StateSpace<2, 1, 1> feedthrough = double_integrator;
    feedthrough.D(0, 0) = 1.0;
    CHECK(!design::mpc<5, 5>(feedthrough, design::MPCCost{}, design::TrackedOutputs{}).success);

    // Non-positive slack penalty cannot keep the Hessian PD.
    CHECK(design::mpc<5, 5>(double_integrator, design::MPCCost{}, design::SlackWeight{0.0}, design::TrackedOutputs{}).status == design::DesignStatus::bad_weights);
}

TEST_CASE("mpc is constexpr") {
    constexpr auto art = design::mpc<3, 3>(double_integrator, design::MPCCost{}, design::TrackedOutputs{});
    static_assert(art.success);
    static_assert(art.mpc.max_iterations > 0);
}

namespace {

/// Whether a law reports a state estimate: one with a filter.
template<typename L>
concept estimates_state = requires(const L& law) { law.state_estimate(); };

/// Whether a law reports a disturbance estimate: one whose filter estimates a disturbance.
template<typename L>
concept estimates_disturbance = requires(const L& law) { law.disturbance_estimate(); };

/// Whether a law's step takes these arguments.
template<typename L, typename... A>
concept steps_with = requires(L& law, const A&... a) { law.step(a...); };

/// Whether a law's control takes these arguments.
template<typename L, typename... A>
concept controls_with = requires(L& law, const A&... a) { law.control(a...); };

/// Whether a law's track takes these arguments.
template<typename L, typename... A>
concept tracks_with = requires(L& law, const A&... a) { law.track(a...); };

} // namespace

TEST_CASE("Law names an MPC member's type by its design") {
    static constexpr auto art = design::mpc<3, 3>(double_integrator, design::MPCCost{}, design::TrackedOutputs{});
    struct Loop {
        Law<art, double>::Tunable mpc; // the design's law
    };
    Loop         loop{};
    MPC          plain{art};
    const ColVec r{1.0};
    const ColVec x{0.0, 0.0};
    CHECK(within_ulps(loop.mpc.step(r, x), plain.step(r, x), 8.0, 1.0));                         // two laws, one formula: to rounding
    static_assert(!estimates_state<decltype(plain)> && !estimates_disturbance<decltype(plain)>); // no filter: the state is measured
    static_assert(std::is_same_v<decltype(plain.estimator), NoEstimator> && std::is_empty_v<NoEstimator>);

    //! With an OutputLimits, and offset-free with one: the law's QP carries the bounded outputs' rows.
    static constexpr design::OutputLimits cap{.outputs = {0}, .upper = {0.5}, .softness = {.upper = {0.0}}};
    static constexpr auto                 capped = design::mpc<3, 3>(double_integrator, design::MPCCost{}, cap, design::DARECost{}, design::TrackedOutputs{});
    Law<capped, double>::Tunable          capped_law{};
    MPC                                   capped_plain{capped};
    static_assert(std::is_same_v<decltype(capped_law.output_limits()), design::OutputLimits<1>> && decltype(capped_plain)::NI1 == 3 + 3 + 1);
    CHECK(within_ulps(capped_law.step(r, x), capped_plain.step(r, x), 8.0, 1.0));
    static constexpr StateSpace<2, 1, 1, double, 2, 1> measured{.A = double_integrator.A, .B = double_integrator.B, .C = double_integrator.C, .Ts = Ts};
    static constexpr auto                              of = design::mpc<3, 3>(measured, design::MPCCost{}, design::KalmanNoise<2, 1>{.Q = Matrix<2, 2>::identity(), .R = 1.0}, design::InputDisturbance{.walk = 1.0}, cap);
    Law<of, double>::Tunable                           of_law{};
    MPC                                                of_plain{of};
    CHECK(of_law.step(r, ColVec{0.0}) == doctest::Approx(of_plain.step(r, ColVec{0.0})).epsilon(1e-12));
}

TEST_CASE("MPC through a filter without a disturbance: update(y) on the outputs, and Law runs it on constants") {
    //! design::mpc with a KalmanNoise and no disturbance model: the filter reconstructs the state
    //! from the position alone and the QP is posed about the target of r. The plant starts away
    //! from the filter's estimate, so the filter has to find it, and then the loop settles on r.
    static constexpr auto kRes = design::mpc<15, 5>(double_integrator, design::MPCCost{.Qy = {}, .Rdu = 0.05}, design::KalmanNoise{.Q = diag(1e-4, 1e-4), .R = 1e-4}, design::TrackedOutputs{});
    static_assert(kRes.success);
    MPC law{kRes};
    using Filtered = decltype(law);
    static_assert(Filtered::NYM == 1 && Filtered::ND == 0 && Filtered::NM == 0); // the reading, no disturbance state, nothing measured
    static_assert(estimates_state<Filtered> && !estimates_disturbance<Filtered>);
    static_assert(std::is_same_v<decltype(law.estimator), FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, double>>);
    static_assert(!detail::limits_held<decltype(law), design::DisturbanceLimits<>>);
    static_assert(std::is_same_v<Law<kRes, double>::Dense, Filtered>);
    static_assert(sizeof(Law<kRes, float>::Tunable) < sizeof(Law<kRes, float>::Dense)); // the filter's matrices are constants of the type

    Law<kRes, double>::Tunable fixed;
    ColVec                     x{0.4, 0.0};
    double                     worst = 0.0;
    for (int k = 0; k < 300; ++k) {
        const ColVec<1> y{x(0)};
        const ColVec<1> u = law.step(ColVec{1.0}, y);
        worst = std::fmax(worst, std::fabs(u(0) - fixed.step(ColVec{1.0}, y)));
        x = plant_step(x, u(0));
    }
    CHECK(x(0) == doctest::Approx(1.0).epsilon(1e-6));
    CHECK(x(1) == doctest::Approx(0.0).scale(1.0).epsilon(1e-6));
    CHECK((law.state_estimate() - x).norm() < 1e-6);
    CHECK(worst < 1e-9);
}

TEST_CASE("MPC through a filter with neither a TrackedOutputs nor a disturbance model is a regulator: step(y)") {
    //! The noise alone: the regulator of the measured state, through the filter. It takes no r,
    //! brings an unknown state to rest at 0, and its Law on constants gives the same commands.
    static constexpr auto kRes = design::mpc<15, 5>(double_integrator, design::MPCCost{.Qy = {}, .Rdu = 0.05}, design::KalmanNoise{.Q = diag(1e-4, 1e-4), .R = 1e-4});
    static_assert(kRes.success);
    MPC law{kRes};
    using Regulator = decltype(law);
    using V1 = ColVec<1>;
    static_assert(Regulator::NYM == 1 && Regulator::ND == 0 && estimates_state<Regulator>);
    static_assert(controls_with<Regulator> && steps_with<Regulator, V1> && tracks_with<Regulator, V1, V1>); // control(), step(y), track(u, y)
    static_assert(!controls_with<Regulator, V1> && !steps_with<Regulator, V1, V1>);                         // no r
    static_assert(std::is_same_v<Law<kRes, double>::Dense, Regulator>);

    Law<kRes, double>::Tunable fixed;
    ColVec                     x{0.4, 0.0};
    double                     worst = 0.0;
    for (int k = 0; k < 300; ++k) {
        const V1 y{x(0)};
        const V1 u = law.step(y);
        worst = std::fmax(worst, std::fabs(u(0) - fixed.step(y)));
        x = plant_step(x, u(0));
    }
    CHECK(x.norm() < 1e-6);
    CHECK((law.state_estimate() - x).norm() < 1e-6);
    CHECK(worst < 1e-9);
}

TEST_CASE("Law of a failed MPC design: a constexpr one does not compile, one made at start-up holds its input") {
    //! Law refuses a failed constexpr design with a static_assert whose error names its status, on
    //! the measured state as through a filter (checked by hand: a requires expression cannot see a
    //! static_assert). A design initialized at start-up is not known at compile time: it deploys as
    //! its ::Dense, valid() is false, and it holds its input, as an MPC built from it does.
    static const auto kStartUp = design::mpc<10, 4>(double_integrator, design::MPCCost{.Qy = Matrix{{-1.0}}}, design::TrackedOutputs{});
    REQUIRE(kStartUp.status == design::DesignStatus::bad_weights);
    Law<kStartUp, double>::Dense law{kStartUp};
    CHECK_FALSE(law.valid());
    CHECK(law.step(ColVec{1.0}, ColVec{0.5, 0.0}) == 0.0);
    CHECK(law.last_qp_status() == QPStatus::Refused); // no solve, never a Success it did not have
}

TEST_CASE("Law<kRes, T>::Tunable of an MPC with a disturbance model on the design's constants takes set_limits as its MPC does") {
    static constexpr StateSpace<2, 1, 1, double, 2, 1> measured{.A = double_integrator.A, .B = double_integrator.B, .C = double_integrator.C, .Ts = Ts};
    static constexpr design::OutputLimits              kSoftCap{.outputs = {0}, .upper = {0.8}};
    static constexpr design::DisturbanceLimits<1>      kLoad{.lower = {-1.0}, .upper = {1.0}};  // without one its Law holds no box on d̂ to move (#228)
    static constexpr design::ActuatorLimits<1>         kForce{.lower = {-5.0}, .upper = {5.0}}; // nor, without one, a row on u (#227)
    static constexpr auto                              kOnConstants = design::mpc<3, 3>(measured, design::MPCCost{}, design::KalmanNoise<2, 1>{.Q = Matrix<2, 2>::identity(), .R = 1.0}, design::InputDisturbance{.walk = 1.0}, kSoftCap, kLoad, kForce);
    Law<kOnConstants, double>::Tunable                 law{};
    MPC                                                plain{kOnConstants};
    REQUIRE(law.set_limits(design::ActuatorLimits{.lower = -0.4, .upper = 0.4}, design::OutputLimits{.outputs = {0}, .upper = 0.5}, design::DisturbanceLimits{.lower = -0.5, .upper = 0.5}));
    REQUIRE(plain.set_limits(law.actuator_limits(), law.output_limits(), law.disturbance_limits()));
    CHECK(plain.disturbance_limits().upper[0] == 0.5);

    ColVec<2> x{};
    for (size_t k = 0; k < 50; ++k) {
        const auto u = law.step(ColVec{0.6}, ColVec<1>{x(0)});
        REQUIRE(law.last_qp_status() == QPStatus::Success);
        CHECK(plain.step(ColVec{0.6}, ColVec<1>{x(0)}) == doctest::Approx(u).epsilon(1e-12));
        CHECK(std::fabs(u) <= 0.4 + 1e-12);
        if (k == 5) {
            CHECK(u == doctest::Approx(0.4).epsilon(1e-12)); // on the new limit, inside the design's
        }
        if (k == 20) {
            CHECK(u == doctest::Approx(-0.4).epsilon(1e-12));
        }
        x = plant_step(x, u);
    }
    CHECK(law.output_limits().upper[0] == 0.5);
}

/// kWith's law holds more than kWithout's in each spelling, and its Law no more than its ::Tunable, nor that than ::Dense.
template<const auto& kWith, const auto& kWithout>
void holds_more() {
    using L = Law<kWith, float>;
    static_assert(sizeof(decltype(MPC{kWithout})) < sizeof(decltype(MPC{kWith})));
    static_assert(sizeof(typename Law<kWithout, float>::Dense) < sizeof(typename L::Dense));
    static_assert(sizeof(Law<kWithout, float>) < sizeof(L));
    static_assert(sizeof(L) <= sizeof(typename L::Tunable) && sizeof(typename L::Tunable) <= sizeof(typename L::Dense));
}

TEST_CASE("an MPC without an ActuatorRateLimits holds no Δu rows, and each Law no more than its ::Tunable") {
    //! With the option the QP carries the 2·NC·NU rows, their bounds and their state map, and the
    //! fallback clamp its move box, formed where the limits are set so no tick converts the rate
    //! (#219); without it they are gone. Relations, not sizes, so a change to every MPC's members
    //! leaves them be (#274).
    static constexpr StateSpace<2, 1, 1, double, 2, 1> measured{.A = double_integrator.A, .B = double_integrator.B, .C = double_integrator.C, .Ts = Ts};
    static constexpr design::ActuatorLimits<1>         kHalf{.lower = {-0.5}, .upper = {0.5}};
    static constexpr design::ActuatorRateLimits<1>     kMoves{.lower = {-0.2 / Ts}, .upper = {0.2 / Ts}};
    static constexpr design::OutputLimits              kCap{.outputs = {0}, .upper = {0.8}};
    static constexpr design::StateLimits               kSlow{.states = {1}, .lower = {-0.3}, .upper = {0.3}};
    static constexpr auto                              kMpc = design::mpc<10, 4>(double_integrator, design::MPCCost{}, kHalf, kMoves, design::TrackedOutputs{});
    static constexpr auto                              kCapped = design::mpc<10, 4>(double_integrator, design::MPCCost{}, kHalf, kMoves, kCap, kSlow, design::TrackedOutputs{});
    static constexpr auto                              kOf = design::mpc<10, 4>(measured, design::MPCCost{}, kHalf, kMoves, design::KalmanNoise<2, 1>{.Q = Matrix<2, 2>::identity(), .R = 1.0}, design::InputDisturbance{.walk = 1.0});
    static constexpr auto                              kOfCapped = design::mpc<10, 4>(measured, design::MPCCost{}, kHalf, kMoves, kCap, design::KalmanNoise<2, 1>{.Q = Matrix<2, 2>::identity(), .R = 1.0}, design::InputDisturbance{.walk = 1.0});
    static constexpr auto                              kFree = design::mpc<10, 4>(double_integrator, design::MPCCost{}, kHalf, design::TrackedOutputs{});
    static constexpr auto                              kFreeCapped = design::mpc<10, 4>(double_integrator, design::MPCCost{}, kHalf, kCap, kSlow, design::TrackedOutputs{});
    static constexpr auto                              kFreeOf = design::mpc<10, 4>(measured, design::MPCCost{}, kHalf, design::KalmanNoise<2, 1>{.Q = Matrix<2, 2>::identity(), .R = 1.0}, design::InputDisturbance{.walk = 1.0});
    static constexpr auto                              kFreeOfCapped = design::mpc<10, 4>(measured, design::MPCCost{}, kHalf, kCap, design::KalmanNoise<2, 1>{.Q = Matrix<2, 2>::identity(), .R = 1.0}, design::InputDisturbance{.walk = 1.0});
    static_assert(!detail::limits_held<decltype(MPC{kMpc}), design::DisturbanceLimits<>>);
    static_assert(std::is_same_v<decltype(MPC{kOf}.disturbance_limits()), design::DisturbanceLimits<1>>);
    holds_more<kMpc, kFree>();
    holds_more<kCapped, kFreeCapped>();
    holds_more<kOf, kFreeOf>();
    holds_more<kOfCapped, kFreeOfCapped>();
}

/// A double integrator's position and speed, each in a unit @p s times smaller, with soft limits of ±s/2 on both.
static auto softened(double s, const design::Softness<2>& softness) {
    const StateSpace plant{.A = double_integrator.A, .B = double_integrator.B, .C = diag(s, s), .Ts = Ts};
    return design::mpc<10, 4>(
        plant,
        design::MPCCost{.Qy = diag(1.0 / (s * s), 0.0), .Rdu = 0.05},
        design::ActuatorLimits{.lower = {-3.0}, .upper = {3.0}},
        design::OutputLimits{.outputs = {0, 1}, .lower = {-0.5 * s, -0.5 * s}, .upper = {0.5 * s, 0.5 * s}, .softness = softness},
        design::QPIterations{300},
        design::TrackedOutputs{{0}}
    );
}

TEST_CASE_TEMPLATE("a Softness is valid in [0, ∞), and works from a thousandth to ten times the signal's range in any units", T, float, double) {
    static_assert(design::Softness<2>{}.valid() && design::Softness<1>{.lower = {0.0}, .upper = {1e300}}.valid());
    for (const double bad : {-1.0, -1e-300, runtime_nan<double>(), runtime_inf<double>()}) {
        CAPTURE(bad);
        CHECK(softened(1.0, {.lower = {1.0, bad}}).status == design::DesignStatus::bad_weights);
        CHECK(softened(1.0, {.upper = {bad, 1.0}}).status == design::DesignStatus::bad_weights);
    }
    for (const double s : {1e-3, 1.0, 1e3}) {
        for (const double over_range : {1e-3, 1.0, 10.0}) {
            CAPTURE(s);
            CAPTURE(over_range);
            const ColVec soft{over_range * s, over_range * s};
            const auto   res = damp::as<T>(softened(s, {.lower = soft, .upper = soft}));
            REQUIRE(res.success);
            MPC       law{res};
            ColVec<2> x{0.6, 0.6}; // past both limits
            int       unsolved = 0;
            double    rest = 0.0;
            for (int k = 0; k < 200; ++k) {
                const double u = static_cast<double>(law.step(ColVec{static_cast<T>(((k < 100) ? 0.8 : -0.8) * s)}, damp::as<T>(x)));
                unsolved += (law.last_qp_status() == QPStatus::Success) ? 0 : 1;
                x = plant_step(x, u);
                if (k % 100 == 99) {
                    rest = damp::max(rest, damp::abs(x(0)) - 0.5);
                }
                if (k % 100 == 20) {
                    x(1) += 0.8; // pushed past the speed's
                }
            }
            // In float a slack this heavy is at the floor of the solver's dependence test: coasting along the speed's
            // limit, some builds end a few ticks Degenerate at the right command.
            CHECK(unsolved <= ((std::is_same_v<T, float> && over_range == 1e-3) ? 8 : 0));
            CHECK(rest <= 0.01); // the limit holds the position against a reference past it
        }
    }
}

TEST_CASE("ActuatorRateLimits: the QP has its 2·NC·NU rows on Δu only with one, and a design without one plans as one left unbounded") {
    //! An unbounded ActuatorRateLimits is the QP every design had before the option, rows that never
    //! bind: without one the QP is smaller and the commands are the same, on every kind of design.
    constexpr design::ActuatorRateLimits<1> kUnbounded{};
    constexpr design::ActuatorLimits<1>     kUnit{.lower = {-1.0}, .upper = {1.0}};
    const auto                              w = move_weight(0.05);
    const auto                              state = [](const ColVec<2>& x) { return x; };
    const auto                              position = [](const ColVec<2>& x) { return ColVec<1>{x(0)}; };
    const auto                              same = [](const auto& without, const auto& with, auto make, auto measure) {
        REQUIRE(without.success);
        REQUIRE(with.success);
        using A = std::remove_cvref_t<decltype(without.mpc)>;
        using B = std::remove_cvref_t<decltype(with.mpc)>;
        static_assert(A::NZR == 0 && B::NZR == A::NMOVES && B::NI == A::NI + A::NMOVES);
        static_assert(decltype(make(without))::NI1 == A::NI1 && decltype(make(with))::NI1 == B::NI1);
        //! The same formulas in two instantiations: they may round apart under -ffast-math, by a few ulps.
        CHECK((without.mpc.H - with.mpc.H).norm() <= 1e-13 * with.mpc.H.norm());
        CHECK((without.mpc.F_x - with.mpc.F_x).norm() <= 1e-13 * with.mpc.F_x.norm());
        auto      la = make(without);
        auto      lb = make(with);
        ColVec<2> x{};
        double    worst = 0.0;
        for (int k = 0; k < 80; ++k) {
            const auto ua = la.step(ColVec{1.0}, measure(x));
            const auto ub = lb.step(ColVec{1.0}, measure(x));
            CHECK(la.last_qp_status() == lb.last_qp_status());
            worst = damp::max(worst, damp::abs(ua - ub));
            x = plant_step(x, ua + 0.05); // a load at the input
        }
        CHECK(worst <= 1e-11);
    };
    const auto mpc = [](const auto& res) { return MPC{res}; };
    const auto mpc_dist = [](const auto& res) { return MPC{res}; };
    same(design::mpc<10, 4>(double_integrator, w, kUnit, design::TrackedOutputs{}), design::mpc<10, 4>(double_integrator, w, kUnit, kUnbounded, design::TrackedOutputs{}), mpc, state);
    same(design::mpc<10, 4>(double_integrator, w, design::TrackedOutputs{}), design::mpc<10, 4>(double_integrator, w, kUnbounded, design::TrackedOutputs{}), mpc, state);
    same(design::mpc<30, 10>(double_integrator, move_weight(0.01), soft_box, soft_y, design::TrackedOutputs{}), design::mpc<30, 10>(double_integrator, move_weight(0.01), soft_box, kUnbounded, soft_y, design::TrackedOutputs{}), mpc, state);
    constexpr design::StateLimits kSlow{.states = {1}, .lower = {-0.3}, .upper = {0.3}};
    same(design::mpc<20, 8>(double_integrator, w, kUnit, kSlow, design::TrackedOutputs{}), design::mpc<20, 8>(double_integrator, w, kUnit, kSlow, kUnbounded, design::TrackedOutputs{}), mpc, state);
    same(design::mpc<8, 8>(double_integrator, w, kUnit, design::DARECost{}, design::TrackedOutputs{}), design::mpc<8, 8>(double_integrator, w, kUnit, design::DARECost{}, kUnbounded, design::TrackedOutputs{}), mpc, state);
    constexpr design::OutputLimits kBox{.outputs = {0}, .lower = {-1.5}, .upper = {1.5}};
    same(design::mpc<8, 8>(double_integrator, w, kUnit, kBox, design::InvariantSet<128>{}, design::TrackedOutputs{}), design::mpc<8, 8>(double_integrator, w, kUnit, kBox, design::InvariantSet<128>{}, kUnbounded, design::TrackedOutputs{}), mpc, state);
    constexpr StateSpace<2, 1, 1, double, 2, 1> measured{.A = double_integrator.A, .B = double_integrator.B, .C = double_integrator.C, .Ts = Ts};
    constexpr design::KalmanNoise<2, 1>         noise{.Q = Matrix<2, 2>::identity() * 1e-3, .R = Matrix{{1e-4}}};
    same(design::mpc<10, 4>(measured, w, kUnit, noise, design::InputDisturbance{.walk = 1e-2}), design::mpc<10, 4>(measured, w, kUnit, noise, design::InputDisturbance{.walk = 1e-2}, kUnbounded), mpc_dist, position);
}

TEST_CASE("an MPC has a move limit only with an ActuatorRateLimits, set_limits moves it, and an InvariantSet keeps it") {
    constexpr design::ActuatorLimits<1>     limits{.lower = {-0.5}, .upper = {0.5}};
    constexpr design::ActuatorRateLimits<1> moves{.lower = {-2.0}, .upper = {2.0}}; // per second: 0.2 a tick
    MPC                                     rated{design::mpc<20, 8>(double_integrator, move_weight(0.05), limits, moves, design::TrackedOutputs{})};
    MPC                                     plain{design::mpc<20, 8>(double_integrator, move_weight(0.05), limits, design::TrackedOutputs{})};
    static_assert(detail::limits_held<decltype(rated), design::ActuatorRateLimits<>> && !detail::limits_held<decltype(plain), design::ActuatorRateLimits<>>);

    auto lim = rated.actuator_rate_limits();
    CHECK(lim.upper[0] == 2.0);          // per second, as given
    lim = {.lower = -0.5, .upper = 0.5}; // 0.05 a tick
    REQUIRE(rated.set_limits(lim));
    ColVec<2> x{};
    double    prev = 0.0;
    for (int k = 0; k < 40; ++k) {
        const double u = rated.step(ColVec{1.0}, x);
        REQUIRE(rated.last_qp_status() == QPStatus::Success);
        CHECK(damp::abs(u - prev) <= 0.05 + 1e-12); // the new move limit times Ts, not the design's 0.2
        prev = u;
        x = plant_step(x, u);
    }
    const double nan = runtime_nan();
    for (const auto& bad : {design::ActuatorRateLimits{.lower = 0.1, .upper = -0.1}, design::ActuatorRateLimits{.lower = nan}, design::ActuatorRateLimits{.upper = nan}}) {
        CHECK_FALSE(rated.set_limits(bad));
        CHECK(rated.actuator_rate_limits().upper[0] == 0.5); // nothing changed
    }

    //! The terminal set was built for the move limit too: the limit in force is taken, another refused.
    constexpr design::OutputLimits position{.outputs = {0}, .lower = {-1.0}, .upper = {1.0}};
    MPC                            terminal{design::mpc<8, 8>(double_integrator, move_weight(0.05), design::ActuatorLimits<1>{.lower = {-1.0}, .upper = {1.0}}, moves, position, design::InvariantSet<128>{}, design::TrackedOutputs{})};
    REQUIRE(terminal.valid());
    auto in_force = terminal.actuator_rate_limits();
    CHECK(terminal.set_limits(in_force));
    in_force.upper[0] = 1.0;
    CHECK_FALSE(terminal.set_limits(in_force));
    CHECK(terminal.actuator_rate_limits().upper[0] == 2.0);
}

TEST_CASE("Law<kRes, float>::Tunable of a constexpr MPC with an ActuatorRateLimits is the runtime's law") {
    static constexpr auto kRated = design::mpc<10, 4>(double_integrator, design::MPCCost{.Qy = {}, .Rdu = 0.05}, design::ActuatorLimits<1>{.lower = {-0.5}, .upper = {0.5}}, design::ActuatorRateLimits<1>{.lower = {-1.0}, .upper = {1.0}}, design::TrackedOutputs{}); // 0.1 a tick
    static_assert(kRated.success);
    static constinit Law<kRated, float>::Tunable at_start{};
    Law<kRated, float>::Tunable                  law{};
    MPC                                          held{kRated.as<float>()};
    static_assert(std::is_same_v<Law<kRated, float>::Dense, decltype(held)> && decltype(held)::NI1 == 2 * 4);
    static_assert(std::is_same_v<runtime_t<decltype(kRated), float>, decltype(held)>); // the runtime of the result's type, no shape written out
    CHECK(at_start.actuator_rate_limits().upper[0] == 1.0f);
    ColVec<2, float> x{};
    float            prev = 0.0f;
    for (int k = 0; k < 40; ++k) {
        const auto u = law.step(ColVec{1.0f}, x);
        CHECK(within_ulps(u, held.step(ColVec{1.0f}, x), 64.0f, 1.0f)); // two laws, one formula: to rounding, carried over the run
        CHECK(damp::abs(u - prev) <= 0.1f + 1e-6f);
        prev = u;
        x = ColVec<2, float>{plant_step(x.as<double>(), static_cast<double>(u)).as<float>()};
    }
}
