// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/design/invariant_set.hpp"
#include "damp/design/qp.hpp"
#include "damp/design/riccati.hpp"
#include "damp/design/status.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/matrix_traits.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::within_ulps;

namespace {

constexpr double Ts = 0.1;

/// The state measured; the position is the controlled output the tests track and bound.
constexpr StateSpace double_integrator{
    .A = {{1.0, Ts}, {0.0, 1.0}},
    .B = {{0.5 * Ts * Ts}, {Ts}},
    .C = {{1.0, 0.0}},
    .Ts = Ts,
};

/// Every state a controlled output (C = I), for the LQR-equivalence test.
constexpr StateSpace double_integrator_full{
    .A = {{1.0, Ts}, {0.0, 1.0}},
    .B = {{0.5 * Ts * Ts}, {Ts}},
    .C = {{1.0, 0.0}, {0.0, 1.0}},
    .Ts = Ts,
};

/// The move weight @p rdu, the position weighted by the default Qy = 1.
auto move_weight(double rdu) {
    design::MPCCost w{.Qy = {}, .Rdu = rdu};
    return w;
}

/// |u| ≤ 1.
constexpr design::ActuatorLimits<1> kUnitInput{.lower = {-1.0}, .upper = {1.0}};

/// The position within ±1 (@p hard: no slack).
design::OutputLimits<1> position_box(bool hard) {
    design::OutputLimits<1> position{.outputs = {0}, .lower = {-1.0}, .upper = {1.0}};
    if (hard) {
        position.softness.lower(0) = 0.0;
        position.softness.upper(0) = 0.0;
    }
    return position;
}

/// The four-state plant: two double integrators, the state measured; both positions tracked and bounded.
constexpr StateSpace two_axes{
    .A = {{1.0, Ts, 0.0, 0.0}, {0.0, 1.0, 0.0, 0.0}, {0.0, 0.0, 1.0, Ts}, {0.0, 0.0, 0.0, 1.0}},
    .B = {{0.5 * Ts * Ts, 0.0}, {Ts, 0.0}, {0.0, 0.5 * Ts * Ts}, {0.0, Ts}},
    .C = {{1.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 1.0, 0.0}},
    .Ts = Ts,
};

constexpr auto two_axes_weights() {
    design::MPCCost weights{.Qy = {}, .Rdu = Matrix<2, 2>::identity() * 0.1};
    return weights;
}

constexpr ColVec<2> plant_step(const ColVec<2>& x, double u) {
    return ColVec<2>{
        x(0) + (Ts * x(1)) + (0.5 * Ts * Ts * u),
        x(1) + (Ts * u),
    };
}

[[nodiscard]] bool has_facet(
    const Matrix<64, 2>& G,
    const ColVec<64>&    h,
    size_t               n,
    double               a0,
    double               a1,
    double               beta
) {
    const double na = damp::hypot(a0, a1);
    if (!(na > 0.0)) {
        return false;
    }
    const double tol = 64.0 * eps<double>() * (1.0 + na + damp::abs(beta));
    for (size_t i = 0; i < n; ++i) {
        const double g0 = G(i, 0);
        const double g1 = G(i, 1);
        const double ng = damp::hypot(g0, g1);
        if (!(ng > 0.0)) {
            continue;
        }
        const double s = ng / na;
        if ((g0 * a0) + (g1 * a1) <= 0.0) {
            continue;
        }
        if (damp::abs(g0 - (s * a0)) <= tol && damp::abs(g1 - (s * a1)) <= tol && damp::abs(h(i) - (s * beta)) <= tol) {
            return true;
        }
    }
    return false;
}

} // namespace

TEST_CASE("default mpc: the DARE terminal cost, no terminal rows, NI is the box formula") {
    const auto art = design::mpc<8, 4>(double_integrator, design::MPCCost{}, design::TrackedOutputs{});
    REQUIRE(art.success);
    CHECK(art.status == design::DesignStatus::ok);
    CHECK(art.mpc.n_terminal == 0);
    CHECK(art.mpc.terminal == design::detail::MPCTerminal::dare_cost);
    CHECK(std::remove_cvref_t<decltype(art.mpc)>::NI == 4); // u rows; Δu has none without an ActuatorRateLimits, the outputs none without an OutputLimits
    CHECK(std::remove_cvref_t<decltype(design::mpc<8, 4>(double_integrator, design::MPCCost{}, position_box(false), design::TrackedOutputs{}).mpc)>::NI == 4 + 8);
    CHECK(art.mpc.P(0, 0) > 0.0);
    CHECK(art.mpc.K_terminal(0, 0) > 0.0);

    //! DareCost{} spells it: the same QP, to the rounding of two instantiations.
    const auto spelled = design::mpc<8, 4>(double_integrator, design::MPCCost{}, design::TrackedOutputs{}, design::DareCost{});
    REQUIRE(spelled.success);
    CHECK(within_ulps(spelled.mpc.H, art.mpc.H, 64.0));
    CHECK(within_ulps(spelled.mpc.F_x, art.mpc.F_x, 64.0));
    CHECK(within_ulps(spelled.mpc.P, art.mpc.P, 64.0));

    //! TerminalCost opts out: no terminal cost, the same rows.
    const auto plain = design::mpc<8, 4>(double_integrator, design::MPCCost{}, design::TrackedOutputs{}, design::TerminalCost{});
    REQUIRE(plain.success);
    CHECK(plain.mpc.terminal == design::detail::MPCTerminal::weight);
    CHECK(plain.mpc.n_terminal == 0);
    CHECK(plain.mpc.P(0, 0) == 0.0);
    CHECK(plain.mpc.K_terminal(0, 0) == 0.0);
    static_assert(std::is_same_v<decltype(plain.mpc), decltype(art.mpc)>);
}

TEST_CASE("#139: the plain cost's short horizons diverge and are refused; the default's are stable") {
    //! A double integrator at 10 ms, its position read through an offset-free filter, r = 1 under
    //! an input load of 0.5 the filter is not told of, for 30 s.
    constexpr double          h = 0.01;
    constexpr StateSpace      cart{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
    const auto                cart_d = discretize(cart, h).value();
    constexpr design::MPCCost w{.Qy = Matrix{{10.0}}, .Rdu = 0.1};
    const design::KalmanNoise noise{.Q = Matrix<2, 2>::identity(), .R = 0.01};
    struct Run {
        double last{};
        double peak{};
        double settled{-1.0}; ///< [s] from when x stays within 2 % of r (−1: it does not)
    };
    const auto run = [&](const auto& res) {
        MPC    law{res};
        ColVec x{0.0, 0.0};
        Run    out{};
        for (size_t k = 0; k < 3000; ++k) {
            const double u = law.step(ColVec{1.0}, ColVec{x(0)});
            x = (cart_d.A * x) + (cart_d.B * ColVec{u + 0.5});
            out.peak = std::max(out.peak, x(0));
            const bool inside = std::abs(x(0) - 1.0) <= 0.02;
            out.settled = !inside ? -1.0 : ((out.settled < 0.0) ? static_cast<double>(k + 1) * h : out.settled);
        }
        out.last = x(0);
        return out;
    };

    //! The plain cost, MATLAB®'s default: nothing weighs the state left at NP, so a horizon short
    //! of the loop's settling closes a loop that diverges (x ≈ −57 and −1.3e6 at 30 s, when it
    //! designed). The design certifies its unconstrained loop and refuses each.
    CHECK(design::mpc<10, 5>(cart, h, w, noise, design::InputDisturbance{.walk = 1.0}, design::TerminalCost{}).status == design::DesignStatus::not_stabilizable);
    CHECK(design::mpc<50, 10>(cart, h, w, noise, design::InputDisturbance{.walk = 1.0}, design::TerminalCost{}).status == design::DesignStatus::not_stabilizable);
    CHECK(design::mpc<50, 50>(cart, h, w, noise, design::InputDisturbance{.walk = 1.0}, design::TerminalCost{}).status == design::DesignStatus::not_stabilizable);
    //! Two seconds of horizon cover it: stable, with a 50 % overshoot, settled in 8.5 s.
    const auto long_plain = design::mpc<200, 10>(cart, h, w, noise, design::InputDisturbance{.walk = 1.0}, design::TerminalCost{});
    REQUIRE(long_plain.success);
    const Run slow = run(long_plain);
    CHECK(slow.last == doctest::Approx(1.0).epsilon(1e-6));
    CHECK(slow.peak == doctest::Approx(1.5).epsilon(0.02));
    CHECK(slow.settled == doctest::Approx(8.46).epsilon(0.02));

    //! The default terminal cost: stable at 0.1 s and 0.5 s of horizon, settled in 5.3 s and 5.5 s.
    const auto short_default = design::mpc<10, 5>(cart, h, w, noise, design::InputDisturbance{.walk = 1.0});
    const auto mid_default = design::mpc<50, 10>(cart, h, w, noise, design::InputDisturbance{.walk = 1.0});
    REQUIRE(short_default.success);
    REQUIRE(mid_default.success);
    const Run fast = run(short_default);
    const Run mid = run(mid_default);
    CHECK(fast.last == doctest::Approx(1.0).epsilon(1e-6));
    CHECK(fast.peak < 1.45);
    CHECK(fast.settled == doctest::Approx(5.26).epsilon(0.02));
    CHECK(mid.last == doctest::Approx(1.0).epsilon(1e-6));
    CHECK(mid.peak < 1.45);
    CHECK(mid.settled == doctest::Approx(5.54).epsilon(0.02));
}

TEST_CASE("unconstrained DARE terminal reproduces the LQR law") {
    const Matrix Q{{1.0, 0.0}, {0.0, 0.1}};
    const Matrix R{{0.5}};
    const auto   lqr = design::detail::discrete_lqr(double_integrator_full.A, double_integrator_full.B, Q, R);
    REQUIRE(lqr.success);

    design::MPCCost weights{.Qy = Q, .Rdu = Matrix<1, 1>{}, .Ru = R};

    const auto art = design::mpc<8, 8>(double_integrator_full, weights, design::DareCost{}); // a regulator, as the LQR
    REQUIRE(art.success);
    CHECK(art.status == design::DesignStatus::ok);
    CHECK(art.mpc.n_terminal == 0);
    //! With no move penalty the applied input u = v + Δ is free each step, so the Δu-form
    //! cost-to-go on z = [e; v] is the LQR one on e alone: P = blkdiag(S, 0), Δ = −K e − v.
    for (size_t i = 0; i < 2; ++i) {
        for (size_t j = 0; j < 2; ++j) {
            CHECK(art.mpc.P(i, j) == doctest::Approx(lqr.S(i, j)).epsilon(1e-8));
        }
        CHECK(art.mpc.P(i, 2) == doctest::Approx(0.0).scale(1.0).epsilon(1e-8));
        CHECK(art.mpc.K_terminal(0, i) == doctest::Approx(lqr.K(0, i)).epsilon(1e-8));
    }
    CHECK(art.mpc.P(2, 2) == doctest::Approx(0.0).scale(1.0).epsilon(1e-8));
    CHECK(art.mpc.K_terminal(0, 2) == doctest::Approx(1.0).epsilon(1e-8));

    MPC    controller{art};
    LQR    regulator{design::state_feedback(double_integrator_full, design::LQRCost{.Q = Q, .R = R})}; // the LQR regulator: the same ticks, step(x)
    ColVec x{1.0, -0.5};
    double V_prev = -1.0;
    for (size_t k = 0; k < 30; ++k) {
        const auto   u_mpc = controller.step(x);
        const double u_lqr = -((lqr.K(0, 0) * x(0)) + (lqr.K(0, 1) * x(1)));
        CHECK(u_mpc == doctest::Approx(u_lqr).epsilon(1e-6));
        CHECK(u_mpc == doctest::Approx(regulator.step(x)).epsilon(1e-6));
        CHECK(controller.last_qp_status() == QPStatus::Success);
        CHECK(damp::isfinite(controller.last_cost()));
        const double V = (x(0) * ((lqr.S(0, 0) * x(0)) + (lqr.S(0, 1) * x(1)))) + (x(1) * ((lqr.S(1, 0) * x(0)) + (lqr.S(1, 1) * x(1))));
        if (k > 0) {
            CHECK(V <= V_prev + 1e-9);
        }
        V_prev = V;
        x = plant_step(x, u_mpc);
    }
}

TEST_CASE("short-horizon SIL is infeasible without the set and recursively feasible with it") {
    const auto weights = move_weight(0.01);
    const auto position = position_box(true);

    const ColVec r{0.9}; // the target (x_t, u_t) = ([0.9, 0], 0)
    // Fast approach to a near-limit setpoint: 4-step reachable to the MPI set,
    // but a terminal-free short horizon over-commits on speed and later QP-fails.
    const ColVec x0{0.5, 0.8};

    bool saw_infeasible = false;
    {
        //! The plain cost (TerminalCost): its unconstrained loop is stable, so it designs.
        const auto art = design::mpc<4, 2>(double_integrator, weights, kUnitInput, position, design::TrackedOutputs{}, design::TerminalCost{});
        REQUIRE(art.success);
        MPC       controller{art};
        ColVec<2> x = x0;
        for (size_t k = 0; k < 40; ++k) {
            const auto u = controller.step(r, x);
            if (controller.last_qp_status() == QPStatus::Infeasible) {
                saw_infeasible = true;
                break;
            }
            x = plant_step(x, u);
        }
    }
    CHECK(saw_infeasible);

    const auto art = design::mpc<4, 4>(double_integrator, weights, kUnitInput, position, design::InvariantSet<64>{}, design::TrackedOutputs{});
    REQUIRE(art.success);
    REQUIRE(art.mpc.n_terminal > 0);
    CHECK(art.mpc.terminal == design::detail::MPCTerminal::invariant_set);

    MPC       controller{art};
    ColVec<2> x = x0;
    for (size_t k = 0; k < 80; ++k) {
        const auto u = controller.step(r, x);
        CHECK(controller.last_qp_status() == QPStatus::Success);
        CHECK(u <= 1.0 + 1e-9);
        CHECK(u >= -1.0 - 1e-9);
        x = plant_step(x, u);
        CHECK(x(0) <= 1.0 + 1e-6);
        CHECK(x(0) >= -1.0 - 1e-6);
    }
}

TEST_CASE("DareCost and InvariantSet are the terminal ingredients MPCConstraints' terminal mode gave") {
    //! The numbers MPCConstraints{.terminal = MPCTerminal::dare_cost} and {.terminal = invariant_set,
    //! .terminal_target_margin} gave on these designs before the options replaced them. P and H are
    //! those numbers times 4: the cost was then on each signal over its limits' range, 2 on both (#255).
    const auto weights = move_weight(0.01);
    const auto dare = design::mpc<10, 10>(double_integrator, weights, kUnitInput, position_box(false), design::DareCost{}, design::TrackedOutputs{});
    REQUIRE(dare.success);
    CHECK(dare.mpc.terminal == design::detail::MPCTerminal::dare_cost);
    CHECK(dare.mpc.n_terminal == 0);
    CHECK(dare.mpc.P(0, 0) == doctest::Approx(4.0 * 1.0965552578151061).epsilon(1e-10));
    CHECK(dare.mpc.P(1, 1) == doctest::Approx(4.0 * 0.056434107620236471).epsilon(1e-10));
    CHECK(dare.mpc.P(2, 2) == doctest::Approx(4.0 * 0.0060475875124775674).epsilon(1e-10));
    CHECK(dare.mpc.K_terminal(0, 0) == doctest::Approx(3.1434107620236484).epsilon(1e-10));
    CHECK(dare.mpc.K_terminal(0, 1) == doctest::Approx(1.3787694394278474).epsilon(1e-10));
    CHECK(dare.mpc.K_terminal(0, 2) == doctest::Approx(0.6047587512477568).epsilon(1e-10));
    CHECK(dare.mpc.H(0, 0) == doctest::Approx(4.0 * 5.1646379276333167).epsilon(1e-10));
    {
        MPC    law{dare};
        ColVec x{0.5, 0.8};
        for (size_t k = 0; k <= 20; ++k) {
            const auto u = law.step(ColVec{0.9}, x);
            if (k == 0) {
                CHECK(u == doctest::Approx(-0.017088475124310592).epsilon(1e-8));
            }
            if (k == 5) {
                CHECK(u == doctest::Approx(-1.0).epsilon(1e-12));
            }
            if (k == 20) {
                CHECK(u == doctest::Approx(-0.0041662305933684307).epsilon(1e-8));
            }
            x = plant_step(x, u);
        }
    }

    //! The set takes its margin from the option: 48 facets at the default 5 %, 42 at 10 %.
    struct Margin {
        double margin;
        size_t facets;
    };
    for (const Margin m : {Margin{0.05, 48}, Margin{0.1, 42}}) {
        CAPTURE(m.margin);
        const auto set = design::mpc<4, 4>(double_integrator, weights, kUnitInput, position_box(true), design::InvariantSet<64>{.target_margin = m.margin}, design::TrackedOutputs{});
        REQUIRE(set.success);
        CHECK(set.mpc.terminal == design::detail::MPCTerminal::invariant_set);
        CHECK(set.mpc.n_terminal == m.facets);
        CHECK(set.mpc.h_terminal(0) == doctest::Approx(1.0));
        CHECK(set.mpc.G_terminal(0, 0) == doctest::Approx(1.0));
        CHECK(set.mpc.G_terminal_target(0, 0) == doctest::Approx(1.0));
        MPC    law{set};
        ColVec x{0.5, 0.8};
        for (size_t k = 0; k <= 10; ++k) {
            const auto u = law.step(ColVec{0.9}, x);
            REQUIRE(law.last_qp_status() == QPStatus::Success);
            if (k == 0) {
                CHECK(u == doctest::Approx(-0.2058527959246389).epsilon(1e-8));
            }
            if (k == 3) {
                CHECK(u == doctest::Approx(-0.94818294297025996).epsilon(1e-8));
            }
            if (k == 10) {
                CHECK(u == doctest::Approx(-0.31028923330465674).epsilon(1e-8));
            }
            x = plant_step(x, u);
        }
    }
    CHECK(design::mpc<4, 4>(double_integrator, weights, kUnitInput, position_box(true), design::InvariantSet<64>{.target_margin = 1.0}, design::TrackedOutputs{}).status == design::DesignStatus::invalid_parameter);
    CHECK(design::mpc<4, 4>(double_integrator, weights, kUnitInput, position_box(true), design::InvariantSet<64>{.target_margin = 0.0}, design::TrackedOutputs{}).status == design::DesignStatus::invalid_parameter);
    CHECK(design::mpc<4, 4>(double_integrator, weights, kUnitInput, position_box(true), design::InvariantSet<64>{.target_margin = 0.1}, design::TrackedOutputs{}).mpc.terminal == design::detail::MPCTerminal::invariant_set);
}

TEST_CASE("maximal_invariant_set matches a hand-derived 2-state MPI polytope") {
    const Matrix A{{0.5, 0.0}, {0.0, 0.5}};
    const Matrix G0{{1.0, 0.0}, {-1.0, 0.0}, {0.0, 1.0}, {0.0, -1.0}};
    const ColVec h0{1.0, 1.0, 1.0, 1.0};
    const auto   set = design::maximal_invariant_set<64>(A, G0, h0);
    REQUIRE(set.success);
    CHECK(set.status == design::DesignStatus::ok);
    CHECK(set.n_rows >= 4);
    CHECK(has_facet(set.G, set.h, set.n_rows, 1.0, 0.0, 1.0));
    CHECK(has_facet(set.G, set.h, set.n_rows, -1.0, 0.0, 1.0));
    CHECK(has_facet(set.G, set.h, set.n_rows, 0.0, 1.0, 1.0));
    CHECK(has_facet(set.G, set.h, set.n_rows, 0.0, -1.0, 1.0));
}

TEST_CASE("maximal_invariant_set adds the first propagated cut of a shear map") {
    const Matrix A{{0.8, 0.5}, {0.0, 0.8}};
    const Matrix G0{{1.0, 0.0}, {-1.0, 0.0}, {0.0, 1.0}, {0.0, -1.0}};
    const ColVec h0{1.0, 1.0, 1.0, 1.0};
    const auto   set = design::maximal_invariant_set<64>(A, G0, h0);
    REQUIRE(set.success);
    CHECK(set.n_rows > 4);
    CHECK(has_facet(set.G, set.h, set.n_rows, 0.8, 0.5, 1.0));
    CHECK(has_facet(set.G, set.h, set.n_rows, -0.8, -0.5, 1.0));
}

TEST_CASE("maximal_invariant_set is constexpr: |x| ≤ 1 under a shear, its first propagated cut kept") {
    constexpr auto set = design::maximal_invariant_set<16>(Matrix{{0.5, 0.5}, {0.0, 0.5}}, Matrix{{1.0, 0.0}, {-1.0, 0.0}, {0.0, 1.0}, {0.0, -1.0}}, ColVec{1.0, 1.0, 1.5, 1.5});
    static_assert(set.success);
    static_assert(set.n_rows == 6); // the box's four, and ±(0.5·x₀ + 0.5·x₁) ≤ 1, which the corner (1, 1.5) breaks
}

TEST_CASE("maximal_invariant_set reports empty on inconsistent G0 h0") {
    const Matrix A{{0.5}};
    const Matrix G0{{1.0}, {-1.0}};
    const ColVec h0{-1.0, -1.0};
    const auto   set = design::maximal_invariant_set<8>(A, G0, h0);
    CHECK_FALSE(set.success);
    CHECK(set.status == design::DesignStatus::not_converged);
}

TEST_CASE_TEMPLATE("maximal_invariant_set refuses a NaN or ±Inf in A, G0 or h0", T, float, double) {
    //! hᵢ ≥ max/4 marks a row without a bound: under -ffinite-math-only that test may read a NaN hᵢ as
    //! one, and the set came back without the row.
    const Matrix<1, 1, T> A{{T{0.5}}};
    const Matrix<2, 1, T> G0{{T{1}}, {T{-1}}};
    const ColVec<2, T>    h0{T{1}, T{1}};
    for (const T bad : {damp::test::runtime_nan<T>(), damp::test::runtime_inf<T>(), -damp::test::runtime_inf<T>()}) {
        CHECK(design::maximal_invariant_set<8>(Matrix<1, 1, T>{{bad}}, G0, h0).status == design::DesignStatus::non_finite_model);
        CHECK(design::maximal_invariant_set<8>(A, Matrix<2, 1, T>{{bad}, {T{-1}}}, h0).status == design::DesignStatus::invalid_parameter);
        const auto set = design::maximal_invariant_set<8>(A, G0, ColVec<2, T>{bad, T{1}});
        CHECK(set.status == design::DesignStatus::invalid_parameter);
        CHECK_FALSE(set.success);
    }
    CHECK(design::maximal_invariant_set<8>(A, G0, h0).success);
}

TEST_CASE("float conversion keeps terminal rows and the float tick stays in budget") {
    const auto weights = move_weight(0.01);
    const auto art = design::mpc<4, 4>(double_integrator, weights, kUnitInput, position_box(true), design::InvariantSet<64>{}, design::TrackedOutputs{});
    REQUIRE(art.success);
    const auto art_f = art.as<float>();
    CHECK(art_f.success);
    CHECK(art_f.status == art.status);
    CHECK(art_f.mpc.n_terminal == art.mpc.n_terminal);
    CHECK(art_f.mpc.terminal == art.mpc.terminal);
    CHECK(art_f.mpc.P(0, 0) == doctest::Approx(art.mpc.P(0, 0)).epsilon(1e-5));
    CHECK(art_f.mpc.K_terminal(0, 0) == doctest::Approx(art.mpc.K_terminal(0, 0)).epsilon(1e-5));
    REQUIRE(art.mpc.n_terminal > 0);
    CHECK(art_f.mpc.G_terminal(0, 0) == doctest::Approx(art.mpc.G_terminal(0, 0)).epsilon(1e-5));
    CHECK(art_f.mpc.h_terminal(0) == doctest::Approx(art.mpc.h_terminal(0)).epsilon(1e-5));

    MPC          controller{art_f};
    ColVec       x{0.5F, 0.8F};
    const ColVec r{0.9F};
    for (size_t k = 0; k < 40; ++k) {
        const auto u = controller.step(r, x);
        CHECK(controller.last_qp_status() == QPStatus::Success);
        CHECK(controller.last_iterations() <= art_f.mpc.max_qp_iterations);
        x = ColVec<2, float>{
            x(0) + (0.1F * x(1)) + (0.005F * u),
            x(1) + (0.1F * u),
        };
    }
}

TEST_CASE("terminal set moves with the target: every admissible target is inside, a near-bound overshoot is not") {
    const auto weights = move_weight(0.01);
    const auto art = design::mpc<4, 4>(double_integrator, weights, kUnitInput, position_box(false), design::InvariantSet<64>{}, design::TrackedOutputs{});
    REQUIRE(art.success);
    REQUIRE(art.mpc.n_terminal > 0);

    //! Rows are G·z + G_target·[y_t; u_t] ≤ h, z = [e; v]: the largest row excess at (z, y_t).
    const auto excess = [&](const ColVec<3>& z, double y_t) {
        double w = -1.0;
        for (size_t r = 0; r < art.mpc.n_terminal; ++r) {
            double g = art.mpc.G_terminal_target(r, 0) * y_t;
            for (size_t j = 0; j < 3; ++j) {
                g += art.mpc.G_terminal(r, j) * z(j);
            }
            w = damp::max(w, g - art.mpc.h_terminal(r));
        }
        return w;
    };
    bool target_enters = false;
    for (size_t r = 0; r < art.mpc.n_terminal; ++r) {
        target_enters = target_enters || (art.mpc.G_terminal_target(r, 0) != 0.0);
    }
    CHECK(target_enters);
    //! The target itself (z = 0) is in its own set anywhere in the 5 %-tightened box.
    for (const double y_t : {-0.95, -0.5, 0.0, 0.5, 0.9, 0.95}) {
        CHECK(excess(ColVec<3>{}, y_t) <= 1e-12);
    }
    //! y = y_t + 0.11 = 1.01 is past the bound: excluded whatever the input.
    CHECK(excess(ColVec{0.11, 0.0, 0.0}, 0.9) > 0.0);
}

TEST_CASE("4-state NP=10 dare_cost design is constexpr under default ops") {
    // The Δu-form terminal cost is a DARE on z = [e; v] (6 states here): cheap enough for constinit.
    constexpr auto art = [] {
        constexpr auto            weights = two_axes_weights();
        design::ActuatorLimits<2> limits{.lower = {-1.0, -1.0}, .upper = {1.0, 1.0}};
        return design::mpc<10, 4>(two_axes, weights, limits, design::DareCost{}, design::TrackedOutputs{});
    }();
    static_assert(art.success);
    static_assert(art.mpc.P(4, 4) > 0.0); // the v block carries the move cost
}

TEST_CASE("4-state NP=10 invariant_set design") {
    // The target-augmented set lives on [z; q] (NX + NU + NY + NU = 10 here) and needs ~160
    // facets: it is designed at initialization with the capacity raised accordingly.
    const auto art = [] {
        constexpr auto             weights = two_axes_weights();
        design::ActuatorLimits<2>  limits{.lower = {-1.0, -1.0}, .upper = {1.0, 1.0}};
        const design::OutputLimits positions{.outputs = {0, 1}, .lower = {-1.0, -1.0}, .upper = {1.0, 1.0}};
        return design::mpc<10, 10>(two_axes, weights, limits, positions, design::InvariantSet<192>{}, design::TrackedOutputs{});
    }();
    REQUIRE(art.success);
    CHECK(art.mpc.n_terminal > 64);
    CHECK(art.status == design::DesignStatus::ok);
}

TEST_CASE("maximal_invariant_set does not depend on the units of h") {
    //! The ridge LP stood in for max aᵀe with an absolute weight: past h ≈ 1e7 (1e3 in float) a
    //! direction where the set was still unbounded read as bounded, propagated facets were
    //! dropped and a non-invariant set came back ok (2 facets at 1e8 against 26).
    const Matrix A{{0.9, 0.5}, {0.0, 0.9}};
    const Matrix G0{{1.0, 0.0}, {-1.0, 0.0}};
    const auto   unit = design::maximal_invariant_set<64>(A, G0, ColVec{1.0, 1.0});
    REQUIRE(unit.success);
    for (const double scale : {1e5, 1e8}) {
        const auto big = design::maximal_invariant_set<64>(A, G0, ColVec<2>{scale, scale});
        REQUIRE(big.success);
        CHECK(big.n_rows == unit.n_rows);
        for (size_t r = 0; r < unit.n_rows; ++r) {
            CHECK(big.h(r) == doctest::Approx(scale * unit.h(r)).epsilon(1e-9));
        }
    }
    const auto unit_f = design::maximal_invariant_set<64>(A.as<float>(), G0.as<float>(), ColVec{1.0F, 1.0F});
    const auto big_f = design::maximal_invariant_set<64>(A.as<float>(), G0.as<float>(), ColVec{1000.0F, 1000.0F});
    REQUIRE(unit_f.success);
    REQUIRE(big_f.success);
    CHECK(big_f.n_rows == unit_f.n_rows);
}

TEST_CASE("MaxIterations with an invariant_set holds unless the iterate is primal feasible") {
    const auto   position = position_box(true);
    const ColVec r{0.9};
    const ColVec x0{0.5, 0.8};

    const auto art_ok = design::mpc<4, 4>(double_integrator, move_weight(0.01), kUnitInput, position, design::InvariantSet<64>{}, design::TrackedOutputs{});
    REQUIRE(art_ok.success);
    REQUIRE(art_ok.mpc.n_terminal > 0);
    MPC        ok{art_ok};
    const auto u_ok = ok.step(r, x0);
    CHECK(ok.last_qp_status() == QPStatus::Success);
    CHECK(u_ok >= -1.0);
    CHECK(u_ok <= 1.0);

    const auto art = design::mpc<4, 4>(double_integrator, move_weight(0.01), kUnitInput, position, design::InvariantSet<64>{}, design::QPIterations{1}, design::TrackedOutputs{});
    REQUIRE(art.success);
    MPC        controller{art};
    const auto u0 = controller.step(r, x0);
    CHECK(u0 >= -1.0);
    CHECK(u0 <= 1.0);
    if (controller.last_qp_status() != QPStatus::Success) {
        CHECK(u0 == doctest::Approx(0.0));
    }
    const auto u1 = controller.step(r, plant_step(x0, u0));
    CHECK(u1 >= -1.0);
    CHECK(u1 <= 1.0);
    if (controller.last_qp_status() != QPStatus::Success) {
        CHECK(u1 == doctest::Approx(u0));
    }
}

TEST_CASE("with an InvariantSet set_limits refuses a change of the QP's limits: they and the QP stay the design's") {
    //! The set was built for the design's limits, so a change of any of them is refused, and the
    //! law plans as one never asked does. The limits in force are taken: nothing moves.
    const auto art = design::mpc<4, 4>(double_integrator, move_weight(0.01), kUnitInput, position_box(true), design::InvariantSet<64>{}, design::TrackedOutputs{});
    REQUIRE(art.success);
    REQUIRE(art.mpc.n_terminal > 0);
    MPC          law{art};
    MPC          twin{art};   // never asked
    ColVec       x{0.5, 0.8}; // a fast approach the set keeps feasible
    const ColVec r{0.9};

    CHECK_FALSE(law.set_limits(design::ActuatorLimits{.lower = -0.8, .upper = 0.8}));
    CHECK(law.actuator_limits().upper[0] == 1.0);
    auto position = law.output_limits();
    position.upper(0) = 0.9;
    CHECK_FALSE(law.set_limits(position));
    CHECK(law.output_limits().upper[0] == 1.0);
    CHECK(law.set_limits(law.actuator_limits(), law.output_limits()));
    for (size_t k = 0; k < 30; ++k) {
        const auto u = law.step(r, x);
        CHECK(law.last_qp_status() == QPStatus::Success);
        CHECK(twin.step(r, x) == doctest::Approx(u).epsilon(1e-12));
        x = plant_step(x, u);
    }
}
