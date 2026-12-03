// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <cstddef>
#include <limits>

#include "damp/backend.hpp"
#include "damp/controllers/action_governor.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/design/invariant_set.hpp"
#include "damp/design/qp.hpp"
#include "damp/design/state_limits.hpp"
#include "damp/estimation/mhe.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/matrix_traits.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/toolbox/bounds.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_inf;
using damp::test::runtime_nan;
using damp::test::within_ulps;

namespace {

// MATLAB® quadprog documentation example: x* = [2/3; 4/3], fval = -74/9,
// lambda = [28/9, 4/9, 0]. Shared known answer across all solvers.
struct QuadprogExample {
    Matrix<2, 2> H{{1.0, -1.0}, {-1.0, 2.0}};
    ColVec<2>    f{-2.0, -6.0};
    Matrix<3, 2> A{{1.0, 1.0}, {-1.0, 2.0}, {2.0, 1.0}};
    ColVec<3>    b{2.0, 2.0, 3.0};
};

constexpr double Ts = 0.1;

constexpr StateSpace double_integrator{
    .A = {{1.0, Ts}, {0.0, 1.0}},
    .B = {{0.5 * Ts * Ts}, {Ts}},
    .C = {{1.0, 0.0}}, // the state measured, the position controlled
    .Ts = Ts,
};

constexpr ColVec<2> plant_step(const ColVec<2>& x, double u) {
    return ColVec<2>{
        x(0) + (Ts * x(1)) + (0.5 * Ts * Ts * u),
        x(1) + (Ts * u),
    };
}

} // namespace

// --- Warm-started active set ---------------------------------------------------

TEST_CASE("warm-start policy matches the stateless solve exactly") {
    const QuadprogExample                  qp;
    design::WarmStartActiveSetSolver<2, 3> solver{};

    const auto cold_ref = design::solve_qp(qp.H, qp.f, qp.A, qp.b);
    const auto first = solver(qp.H, qp.f, qp.A, qp.b, 100);
    REQUIRE(first.success);
    CHECK(first.x(0) == doctest::Approx(cold_ref.x(0)).epsilon(1e-12));
    CHECK(first.x(1) == doctest::Approx(cold_ref.x(1)).epsilon(1e-12));
    CHECK(first.lambda(0) == doctest::Approx(cold_ref.lambda(0)).epsilon(1e-12));

    // Second solve runs off the harvested hint: same answer, no extra work.
    const auto second = solver(qp.H, qp.f, qp.A, qp.b, 100);
    REQUIRE(second.success);
    CHECK(second.x(0) == doctest::Approx(first.x(0)).epsilon(1e-12));
    CHECK(second.iterations <= first.iterations);
}

TEST_CASE("warm-start solver stays correct across a shifting constraint set") {
    // Sweep the bounds the way an MPC tick does (same H/A, moving b): every
    // solve must satisfy the KKT conditions even as the active set changes and
    // the hint goes stale.
    const QuadprogExample                  qp;
    design::WarmStartActiveSetSolver<2, 3> solver{};

    for (int step = 0; step <= 20; ++step) {
        const double    shift = 0.2 * step; // loosens until nothing binds
        const ColVec<3> b{2.0 + shift, 2.0 + shift, 3.0 + shift};

        const auto res = solver(qp.H, qp.f, qp.A, b, 100);
        REQUIRE(res.success);

        // Primal feasibility + complementary slackness.
        for (size_t i = 0; i < 3; ++i) {
            double s = -b(i);
            for (size_t c = 0; c < 2; ++c) {
                s += qp.A(i, c) * res.x(c);
            }
            CHECK(s <= 1e-9);
            CHECK(res.lambda(i) * s == doctest::Approx(0.0).epsilon(1e-8));
        }
        // Stationarity.
        for (size_t r = 0; r < 2; ++r) {
            double g = qp.f(r);
            for (size_t c = 0; c < 2; ++c) {
                g += qp.H(r, c) * res.x(c);
            }
            for (size_t i = 0; i < 3; ++i) {
                g += qp.A(i, r) * res.lambda(i);
            }
            CHECK(g == doctest::Approx(0.0).epsilon(1e-8));
        }
    }
}

TEST_CASE("warm-start policy reads a two-sided limit's rows in pairs and hands back its active set") {
    //! Box limits on two variables and a slack, each written as aᵢᵀz ≤ u and −aᵢᵀz ≤ −l with its
    //! own softness in the last column, as design::mpc writes them, and the slack's own row: the
    //! scan forms each pair's aᵢᵀz once. The answer is the cold solve's, row for row.
    const Matrix<3, 3> H{{2.0, 0.5, 0.0}, {0.5, 1.0, 0.0}, {0.0, 0.0, 200.0}};
    const ColVec<3>    f{-4.0, 3.0, 0.0};
    const Matrix<5, 3> A{{1.0, 0.0, -1.0}, {0.0, 1.0, 0.0}, {-1.0, 0.0, -0.5}, {0.0, -1.0, 0.0}, {0.0, 0.0, -1.0}};
    for (const double width : {0.2, 0.6, 1.0, 5.0}) {
        const ColVec<5>                        b{width, width, width, width, 0.0};
        design::WarmStartActiveSetSolver<3, 5> warm{};
        const auto                             cold = design::solve_qp(H, f, A, b);
        REQUIRE(cold.success);
        REQUIRE(warm.prepare(H, A)); // the caches before the first solve, as a runtime is built
        for (size_t tick = 0; tick < 2; ++tick) {
            const auto active = warm.solve_active_set(H, f, A, b, 50);
            REQUIRE(active.success);
            const auto dense = active.dense<5>();
            for (size_t v = 0; v < 3; ++v) {
                CHECK(within_ulps(dense.x(v), cold.x(v), 64.0, 1.0));
            }
            for (size_t i = 0; i < 5; ++i) {
                CHECK(within_ulps(dense.lambda(i), cold.lambda(i), 64.0, 1.0));
            }
            CHECK(active.active <= 3);
            CHECK(dense.objective == doctest::Approx(cold.objective).epsilon(1e-12));
        }
    }
    // A NaN on one side of a pair: that row stands alone, and the solve is refused.
    Matrix<5, 3> bad = A;
    bad(2, 0) = runtime_nan<double>();
    design::WarmStartActiveSetSolver<3, 5> warm{};
    const auto                             refused = warm.solve_active_set(H, f, bad, ColVec<5>{0.2, 0.2, 0.2, 0.2, 0.0}, 50);
    CHECK(refused.status == design::QPStatus::NonFinite);
    CHECK(refused.active == 0);
}

TEST_CASE("warm-start solver is constexpr") {
    constexpr auto twice = [] {
        constexpr QuadprogExample              qp;
        design::WarmStartActiveSetSolver<2, 3> solver{};
        const auto                             a = solver(qp.H, qp.f, qp.A, qp.b, 100);
        const auto                             b2 = solver(qp.H, qp.f, qp.A, qp.b, 100);
        return damp::pair{a, b2};
    }();
    static_assert(twice.first.success);
    static_assert(twice.second.success);
    static_assert(twice.second.iterations <= twice.first.iterations);
}

TEST_CASE("warm-start default MPC matches the stateless policy tick for tick") {
    design::MPCWeights<1, 1> weights{};
    weights.Rdu = 0.05;
    design::InputLimits<1>     limits{.lower = {-0.5}, .upper = {0.5}};
    design::InputRateLimits<1> moves{.lower = {-0.2 / Ts}, .upper = {0.2 / Ts}}; // 0.2 a tick

    const auto art = design::mpc<15, 5>(double_integrator, weights, limits, moves, design::TrackedOutputs{});
    REQUIRE(art.success);

    MPC warm{art}; // WarmStartActiveSetSolver is the default policy
    MPC cold{art, design::ActiveSetSolver{}};

    ColVec<2>    xw{};
    ColVec<2>    xc{};
    const ColVec r{1.0};
    size_t       warm_settled = 0;
    size_t       cold_settled = 0;
    for (size_t k = 0; k < 200; ++k) {
        const auto uw = warm.step(r, xw);
        const auto uc = cold.step(r, xc);
        CHECK(uw(0) == doctest::Approx(uc(0)).epsilon(1e-9));
        // Transient pick orders may differ either way; the guaranteed win is at
        // steady state, where the hint equals the active set.
        if (k >= 150) {
            warm_settled += warm.last_iterations();
            cold_settled += cold.last_iterations();
        }
        xw = plant_step(xw, uw(0));
        xc = plant_step(xc, uc(0));
    }
    CHECK(warm_settled <= cold_settled);
    CHECK(xw(0) == doctest::Approx(1.0).epsilon(0.02));
}

// --- ADMM --------------------------------------------------------------------

TEST_CASE("ADMM reproduces the quadprog example") {
    const QuadprogExample qp;
    const auto            res = design::solve_qp_admm(qp.H, qp.f, qp.A, qp.b);
    REQUIRE(res.success);
    CHECK(res.x(0) == doctest::Approx(2.0 / 3.0).epsilon(1e-6));
    CHECK(res.x(1) == doctest::Approx(4.0 / 3.0).epsilon(1e-6));
    CHECK(res.objective == doctest::Approx(-74.0 / 9.0).epsilon(1e-6));
    CHECK(res.lambda(0) == doctest::Approx(28.0 / 9.0).epsilon(1e-4));
    CHECK(res.lambda(1) == doctest::Approx(4.0 / 9.0).epsilon(1e-4));
}

TEST_CASE("ADMM warm start cuts the iteration count on a repeated solve") {
    const QuadprogExample    qp;
    design::AdmmSolver<2, 3> solver{};

    const auto cold = solver(qp.H, qp.f, qp.A, qp.b, 4000);
    REQUIRE(cold.success);
    const auto warm = solver(qp.H, qp.f, qp.A, qp.b, 4000);
    REQUIRE(warm.success);
    CHECK(warm.iterations < cold.iterations);
    CHECK(warm.x(0) == doctest::Approx(cold.x(0)).epsilon(1e-8));
}

TEST_CASE("ADMM solver policy drives the MPC like the active-set default") {
    design::MPCWeights<1, 1> weights{};
    weights.Rdu = 0.05;
    design::InputLimits<1> limits{.lower = {-0.5}, .upper = {0.5}};

    const auto art = design::mpc<15, 5>(double_integrator, weights, limits, design::QPIterations{20000}, design::TrackedOutputs{});
    REQUIRE(art.success);

    using Ctl = decltype(MPC{art});
    MPC exact{art};
    MPC admm{art, design::AdmmSolver<Ctl::NZ1, Ctl::NI1, double>{}};

    ColVec<2>    xe{};
    ColVec<2>    xa{};
    const ColVec r{1.0};
    for (size_t k = 0; k < 120; ++k) {
        const auto ue = exact.step(r, xe);
        const auto ua = admm.step(r, xa);
        CHECK(ua(0) == doctest::Approx(ue(0)).epsilon(1e-4));
        xe = plant_step(xe, ue(0));
        xa = plant_step(xa, ua(0));
    }
    CHECK(xa(0) == doctest::Approx(1.0).epsilon(0.02));
}

TEST_CASE("ADMM certifies a primal-infeasible QP from its dual iterate difference") {
    // The quadprog example plus x1 + x2 >= 3, against row 0's x1 + x2 <= 2.
    const QuadprogExample qp;
    const Matrix          A{{1.0, 1.0}, {-1.0, 2.0}, {2.0, 1.0}, {-1.0, -1.0}};
    const ColVec          b{2.0, 2.0, 3.0, -3.0};

    design::AdmmSolver<2, 4> solver{};
    const auto               res = solver(qp.H, qp.f, A, b, 4000);
    CHECK(!res.success);
    CHECK(res.status == design::QPStatus::Infeasible);
    CHECK(res.iterations < 200); // certified long before the 4000-iteration budget
    CHECK(design::solve_qp(qp.H, qp.f, A, b).status == design::QPStatus::Infeasible);

    // The certificate clears the warm start: the next feasible solve (same A,
    // row 3 disabled) runs as on a fresh solver: the same iterations, and the same
    // iterate up to rounding (the two calls are inlined at different sites, which
    // -ffast-math and FMA contraction may round differently).
    const ColVec<4> b_ok{2.0, 2.0, 3.0, design::unbounded_bound<double>()};
    const auto      after = solver(qp.H, qp.f, A, b_ok, 4000);
    const auto      fresh = design::solve_qp_admm(qp.H, qp.f, A, b_ok);
    REQUIRE(after.success);
    CHECK(after.iterations == fresh.iterations);
    const double ulps = (after.x - fresh.x).norm() / (eps<double>() * fresh.x.norm());
    INFO("after vs fresh: ", ulps, " ulps of |x|"); // GCC 15: 3
    CHECK(ulps <= 16.0);
    CHECK(after.x(0) == doctest::Approx(2.0 / 3.0).epsilon(1e-6));
}

TEST_CASE("ADMM primal certificate: contradictory bounds, and one infeasible variable beside an active one") {
    const Matrix H1{{1.0}};
    const ColVec f1{0.0};
    const Matrix A1{{1.0}, {-1.0}};
    const ColVec b1{-1.0, -1.0}; // x <= -1 and x >= 1
    const auto   one = design::solve_qp_admm(H1, f1, A1, b1);
    CHECK(one.status == design::QPStatus::Infeasible);
    CHECK(one.iterations < 10);

    // x1 infeasible as above; x2 pushed onto its bound x2 <= 1, whose multiplier settles.
    const auto   H2 = Matrix<2, 2>::identity();
    const ColVec f2{0.0, -5.0};
    const Matrix A2{{1.0, 0.0}, {-1.0, 0.0}, {0.0, 1.0}};
    const ColVec b2{-1.0, -1.0, 1.0};
    const auto   two = design::solve_qp_admm(H2, f2, A2, b2);
    CHECK(two.status == design::QPStatus::Infeasible);
    CHECK(two.iterations < 400);

    // Scaling a row (aᵢ, bᵢ) or the whole problem leaves the certificate in place.
    const Matrix A1s{{1.0e3}, {-1.0}};
    const ColVec b1s{-1.0e3, -1.0};
    CHECK(design::solve_qp_admm(H1, f1, A1s, b1s).status == design::QPStatus::Infeasible);
    CHECK(design::solve_qp_admm(H2, f2, A2 * 1.0e4, b2 * 1.0e4).status == design::QPStatus::Infeasible);
}

TEST_CASE("ADMM certifies a dual-infeasible (unbounded) QP from its primal iterate difference") {
    // LP min −x1 with only x2 <= 1: x1 → +∞.
    const Matrix<2, 2> H0{};
    const ColVec       f_lp{-1.0, 0.0};
    const Matrix       A_lp{{0.0, 1.0}};
    const ColVec       b_lp{1.0};
    const auto         lp = design::solve_qp_admm(H0, f_lp, A_lp, b_lp);
    CHECK(!lp.success);
    CHECK(lp.status == design::QPStatus::Unbounded);

    // Semidefinite H with a coupled null direction: ½(x1 − x2)² − x1 − 2x2 with
    // x1 − x2 <= 1 and x1 >= 0 decreases without bound along (1, 1).
    const Matrix H{{1.0, -1.0}, {-1.0, 1.0}};
    const ColVec f{-1.0, -2.0};
    const Matrix A{{1.0, -1.0}, {-1.0, 0.0}};
    const ColVec b{1.0, 0.0};
    const auto   res = design::solve_qp_admm(H, f, A, b);
    CHECK(res.status == design::QPStatus::Unbounded);
    CHECK(res.iterations < 200);
    // The factoring solvers cannot factor this H.
    CHECK(design::solve_qp(H, f, A, b).status == design::QPStatus::NotPositiveDefinite);
    CHECK(design::solve_qp_interior_point(H, f, A, b).status == design::QPStatus::NotPositiveDefinite);
}

TEST_CASE("ADMM feasible results do not depend on the certificate tolerance") {
    // A certificate is only tested after the convergence test fails, so on a
    // feasible problem it changes nothing: a loose tolerance takes the same iterations to the same x, to rounding.
    design::AdmmSettings<double> loose{};
    loose.eps_infeasible = 1.0e-2;

    const QuadprogExample qp;
    const auto            tight_qp = design::solve_qp_admm(qp.H, qp.f, qp.A, qp.b);
    const auto            loose_qp = design::solve_qp_admm(qp.H, qp.f, qp.A, qp.b, 4000, loose);
    REQUIRE(tight_qp.success);
    REQUIRE(loose_qp.success);
    CHECK(loose_qp.iterations == tight_qp.iterations);
    CHECK(within_ulps(loose_qp.x, tight_qp.x, 64.0)); // two calls of one solver: to rounding

    // A bounded LP (H = 0, which the factoring solvers refuse) still solves: min −x on [0, 2].
    const Matrix<1, 1> H0{};
    const ColVec       f{-1.0};
    const Matrix       A{{1.0}, {-1.0}};
    const ColVec       b{2.0, 0.0};
    const auto         lp = design::solve_qp_admm(H0, f, A, b);
    const auto         lp_loose = design::solve_qp_admm(H0, f, A, b, 4000, loose);
    REQUIRE(lp.success);
    CHECK(lp.x(0) == doctest::Approx(2.0).epsilon(1e-6));
    CHECK(within_ulps(lp_loose.x, lp.x, 64.0));
    CHECK(lp_loose.iterations == lp.iterations);
}

TEST_CASE("ADMM reports an MPC's infeasible constraint set like the active-set default") {
    // The held input 2.0 lies outside |u| <= 0.5 and |Δu| <= 0.1 cannot bring it
    // back in one move: the hard boxes admit no move. Both solvers say so, the
    // command holds the input clamped to the box, and the next tick (held input
    // back in range) solves again.
    design::MPCWeights<1, 1> weights{};
    weights.Rdu = 0.05;
    design::InputLimits<1>     limits{.lower = {-0.5}, .upper = {0.5}};
    design::InputRateLimits<1> moves{.lower = {-0.1 / Ts}, .upper = {0.1 / Ts}}; // 0.1 a tick

    const auto art = design::mpc<15, 5>(double_integrator, weights, limits, moves, design::QPIterations{20000}, design::TrackedOutputs{});
    REQUIRE(art.success);

    using Ctl = decltype(MPC{art});
    MPC exact{art};
    MPC admm{art, design::AdmmSolver<Ctl::NZ1, Ctl::NI1, double>{}};

    const ColVec<2> x{};
    const ColVec    r{1.0};
    exact.back_calculate(ColVec{2.0});
    admm.back_calculate(ColVec{2.0});
    const auto ue = exact.step(r, x);
    const auto ua = admm.step(r, x);
    CHECK(exact.last_status() == design::QPStatus::Infeasible);
    CHECK(admm.last_status() == design::QPStatus::Infeasible);
    CHECK(admm.last_iterations() < 2000); // was the whole 20000 budget, reported as MaxIterations
    CHECK(ue(0) == doctest::Approx(0.5));
    CHECK(ua(0) == doctest::Approx(0.5));

    exact.back_calculate(ColVec{0.3});
    admm.back_calculate(ColVec{0.3});
    const auto ue2 = exact.step(r, x);
    const auto ua2 = admm.step(r, x);
    CHECK(exact.last_status() == design::QPStatus::Success);
    CHECK(admm.last_status() == design::QPStatus::Success);
    CHECK(ua2(0) == doctest::Approx(ue2(0)).epsilon(1e-6));
}

// --- Interior point ------------------------------------------------------------

TEST_CASE("interior point reproduces the quadprog example") {
    const QuadprogExample qp;
    const auto            res = design::solve_qp_interior_point(qp.H, qp.f, qp.A, qp.b);
    REQUIRE(res.success);
    CHECK(res.x(0) == doctest::Approx(2.0 / 3.0).epsilon(1e-6));
    CHECK(res.x(1) == doctest::Approx(4.0 / 3.0).epsilon(1e-6));
    CHECK(res.lambda(0) == doctest::Approx(28.0 / 9.0).epsilon(1e-4));
    CHECK(res.lambda(1) == doctest::Approx(4.0 / 9.0).epsilon(1e-4));
    CHECK(res.lambda(2) == doctest::Approx(0.0).epsilon(1e-6));
}

TEST_CASE("interior point returns the unconstrained minimum on sentinel rows") {
    const QuadprogExample qp;
    ColVec<3>             b_open{};
    for (size_t i = 0; i < 3; ++i) {
        b_open(i) = design::unbounded_bound<double>();
    }
    const auto res = design::solve_qp_interior_point(qp.H, qp.f, qp.A, b_open);
    REQUIRE(res.success);
    CHECK(res.x(0) == doctest::Approx(10.0));
    CHECK(res.x(1) == doctest::Approx(8.0));
}

TEST_CASE("interior point flags an infeasible constraint set") {
    const Matrix H{{1.0}};
    const ColVec f{0.0};
    const Matrix A{{1.0}, {-1.0}};
    const ColVec b{-1.0, -1.0}; // x <= -1 and x >= 1

    const auto res = design::solve_qp_interior_point(H, f, A, b, 100);
    CHECK(!res.success);
    CHECK(res.status != design::QPStatus::Success);
}

TEST_CASE("interior-point solver policy drives the MPC like the active-set default") {
    design::MPCWeights<1, 1> weights{};
    weights.Rdu = 0.05;
    design::InputLimits<1> limits{.lower = {-0.5}, .upper = {0.5}};

    const auto art = design::mpc<15, 5>(double_integrator, weights, limits, design::TrackedOutputs{});
    REQUIRE(art.success);

    MPC exact{art};
    MPC ip{art, design::InteriorPointSolver{}};

    ColVec<2>    xe{};
    ColVec<2>    xi{};
    const ColVec r{1.0};
    for (size_t k = 0; k < 120; ++k) {
        const auto ue = exact.step(r, xe);
        const auto ui = ip.step(r, xi);
        CHECK(ui(0) == doctest::Approx(ue(0)).epsilon(1e-5));
        xe = plant_step(xe, ue(0));
        xi = plant_step(xi, ui(0));
    }
    CHECK(xi(0) == doctest::Approx(1.0).epsilon(0.02));
}

// --- MIQP ---------------------------------------------------------------------

TEST_CASE("MIQP matches the continuous solve when the relaxation is integral") {
    // Unconstrained minimum at exactly (3, -2): already integral, zero branching.
    const auto   H = Matrix<2, 2>::identity();
    const ColVec f{-3.0, 2.0};
    Matrix       A{{1.0, 0.0}};
    ColVec<1>    b{design::unbounded_bound<double>()};

    damp::array<bool, 2> all_int{};
    all_int[0] = true;
    all_int[1] = true;

    const auto mi = design::solve_miqp(H, f, A, b, all_int);
    REQUIRE(mi.success);
    CHECK(mi.status == design::QPStatus::Success);
    CHECK(mi.x(0) == doctest::Approx(3.0));
    CHECK(mi.x(1) == doctest::Approx(-2.0));
    CHECK(mi.iterations == 1); // root relaxation only
}

TEST_CASE("MIQP branches to the best lattice point under a coupling constraint") {
    // min ||x - (2.4, 1.6)||^2 with x integer and x1 + x2 <= 3.
    // Relaxed optimum (1.9, 1.1) is fractional; best integer point is (2, 1).
    const auto   H = Matrix<2, 2>::identity();
    const ColVec f{-2.4, -1.6};
    const Matrix A{{1.0, 1.0}};
    const ColVec b{3.0};

    damp::array<bool, 2> all_int{};
    all_int[0] = true;
    all_int[1] = true;

    const auto mi = design::solve_miqp(H, f, A, b, all_int);
    REQUIRE(mi.success);
    CHECK(mi.status == design::QPStatus::Success);
    CHECK(mi.x(0) == doctest::Approx(2.0));
    CHECK(mi.x(1) == doctest::Approx(1.0));
    CHECK(mi.iterations > 1); // branching actually happened
}

TEST_CASE("MIQP handles mixed integer and continuous variables") {
    // x0 integer, x1 continuous: min (x0-0.6)^2 + (x1-0.7)^2 -> (1, 0.7).
    const auto   H = Matrix<2, 2>::identity();
    const ColVec f{-0.6, -0.7};
    Matrix       A{{1.0, 0.0}};
    ColVec<1>    b{design::unbounded_bound<double>()};

    damp::array<bool, 2> mask{};
    mask[0] = true;

    const auto mi = design::solve_miqp(H, f, A, b, mask);
    REQUIRE(mi.success);
    CHECK(mi.x(0) == doctest::Approx(1.0));
    CHECK(mi.x(1) == doctest::Approx(0.7));
}

TEST_CASE("MIQP proves infeasibility when no lattice point fits") {
    // 0.2 <= x <= 0.8 contains no integer.
    const Matrix H{{1.0}};
    const ColVec f{0.0};
    const Matrix A{{1.0}, {-1.0}};
    const ColVec b{0.8, -0.2};

    damp::array<bool, 1> mask{};
    mask[0] = true;

    const auto mi = design::solve_miqp(H, f, A, b, mask);
    CHECK(!mi.success);
    CHECK(mi.status == design::QPStatus::Infeasible);
}

// --- constexpr coverage ---------------------------------------------------------

TEST_CASE("alternative solvers are constexpr") {
    constexpr QuadprogExample qp;

    constexpr auto ip = design::solve_qp_interior_point(qp.H, qp.f, qp.A, qp.b);
    static_assert(ip.success);
    static_assert(ip.x(0) - (2.0 / 3.0) < 1e-6 && ip.x(0) - (2.0 / 3.0) > -1e-6);

    constexpr auto admm = design::solve_qp_admm(qp.H, qp.f, qp.A, qp.b);
    static_assert(admm.success);
    constexpr auto admm_infeasible = design::solve_qp_admm(Matrix{{1.0}}, ColVec{0.0}, Matrix{{1.0}, {-1.0}}, ColVec{-1.0, -1.0});
    static_assert(admm_infeasible.status == design::QPStatus::Infeasible);

    constexpr auto mi = [] {
        constexpr auto       H = Matrix{{1.0}};
        constexpr ColVec     f{-1.4};
        constexpr Matrix     A{{1.0}};
        constexpr ColVec<1>  b{design::unbounded_bound<double>()};
        damp::array<bool, 1> mask{};
        mask[0] = true;
        return design::solve_miqp(H, f, A, b, mask);
    }();
    static_assert(mi.success);
    static_assert(mi.x(0) - 1.0 < 1e-9 && mi.x(0) - 1.0 > -1e-9);
}

TEST_CASE("interior-point QP is invariant to scaling the cost") {
    for (const double s : {1e-6, 1.0, 1e9}) {
        const Matrix<2, 2> H{{s, -s}, {-s, 2.0 * s}};
        const ColVec<2>    f{-2.0 * s, -6.0 * s};
        const Matrix       A{{1.0, 1.0}, {-1.0, 2.0}, {2.0, 1.0}};
        const ColVec       b{2.0, 2.0, 3.0};
        const auto         res = design::solve_qp_interior_point(H, f, A, b);
        CAPTURE(s);
        REQUIRE(res.success);
        CHECK(res.x(0) == doctest::Approx(2.0 / 3.0).epsilon(1e-6));
        CHECK(res.x(1) == doctest::Approx(4.0 / 3.0).epsilon(1e-6));
    }
}

TEST_CASE("ADMM reports a NaN input as NonFinite and its warm start recovers on finite data") {
    //! The residual maxima dropped the NaN: Success at iteration 1, and x = NaN on every later
    //! call until reset().
    const QuadprogExample        qp;
    design::AdmmSolver<2, 3>     solver;
    const ColVec<3>              b_nan{2.0, runtime_nan(), 3.0};
    const design::QPResult<2, 3> bad = solver(qp.H, qp.f, qp.A, b_nan, 1000);
    CHECK(bad.status == design::QPStatus::NonFinite);
    CHECK_FALSE(bad.success);
    const design::QPResult<2, 3> good = solver(qp.H, qp.f, qp.A, qp.b, 1000);
    REQUIRE(good.success);
    CHECK(good.x(0) == doctest::Approx(2.0 / 3.0).epsilon(1e-6));
    CHECK(good.x(1) == doctest::Approx(4.0 / 3.0).epsilon(1e-6));
}

TEST_CASE_TEMPLATE("every QP solver refuses a NaN or ±Inf in H, f, A or b and reports no solution", T, float, double) {
    //! solve_qp tested bᵢ ≥ max/4 before bᵢ's bits: under clang's -ffinite-math-only a NaN bᵢ read
    //! as unbounded, its row was dropped, and the solve reported Success at x = [3, 3]. A NaN in H
    //! read NotPositiveDefinite, and the interior point's tests could take a NaN row of A as met.
    const Matrix<2, 2, T> H{{T{1}, T{-1}}, {T{-1}, T{2}}}; // the MATLAB® quadprog example
    const ColVec<2, T>    f{T{-2}, T{-6}};
    const Matrix<3, 2, T> A{{T{1}, T{1}}, {T{-1}, T{2}}, {T{2}, T{1}}};
    const ColVec<3, T>    b{T{2}, T{2}, T{3}};
    const auto            zero = [](T v) { return damp::isfinite(v) && v == T{0}; }; // the bits first: NaN == 0 may read true
    const auto            refused = [&zero](const auto& res) {
        return res.status == design::QPStatus::NonFinite && !res.success && mat::all_of(res.x, zero) && mat::all_of(res.lambda, zero)
            && zero(res.objective);
    };
    for (const T bad : {runtime_nan<T>(), runtime_inf<T>(), -runtime_inf<T>()}) {
        Matrix<2, 2, T> H_bad = H; // both triangles: cholesky reads the lower one
        H_bad(1, 0) = bad;
        H_bad(0, 1) = bad;
        ColVec<2, T> f_bad = f;
        f_bad(0) = bad;
        Matrix<3, 2, T> A_bad = A; // a bounded row
        A_bad(0, 0) = bad;
        ColVec<3, T> b_bad = b;
        b_bad(1) = bad;
        const auto each = [&](const auto& solve) {
            CHECK(refused(solve(H_bad, f, A, b)));
            CHECK(refused(solve(H, f_bad, A, b)));
            CHECK(refused(solve(H, f, A_bad, b)));
            CHECK(refused(solve(H, f, A, b_bad)));
            CHECK(solve(H, f, A, b).success);
        };
        each([](const auto& h, const auto& g, const auto& a, const auto& c) { return design::solve_qp(h, g, a, c); });
        each([](const auto& h, const auto& g, const auto& a, const auto& c) { return design::ActiveSetSolver{}(h, g, a, c, 100); });
        each([](const auto& h, const auto& g, const auto& a, const auto& c) { return design::WarmStartActiveSetSolver<2, 3, T>{}(h, g, a, c, 100); });
        each([](const auto& h, const auto& g, const auto& a, const auto& c) { return design::solve_qp_admm(h, g, a, c); });
        each([](const auto& h, const auto& g, const auto& a, const auto& c) { return design::AdmmSolver<2, 3, T>{}(h, g, a, c, 4000); });
        each([](const auto& h, const auto& g, const auto& a, const auto& c) { return design::solve_qp_interior_point(h, g, a, c); });
        each([](const auto& h, const auto& g, const auto& a, const auto& c) { return design::InteriorPointSolver{}(h, g, a, c, 50); });
        each([](const auto& h, const auto& g, const auto& a, const auto& c) { return design::solve_miqp(h, g, a, c, damp::array<bool, 2>{true, false}); });

        // The equality form: a bad Aeq or beq reaches the paired rows.
        const Matrix<1, 2, T> Aeq{{T{1}, T{-1}}};
        CHECK(refused(design::solve_qp(H, f, A, b, Aeq, ColVec<1, T>{bad})));
        CHECK(refused(design::solve_qp(H, f, A, b, Matrix<1, 2, T>{{bad, T{-1}}}, ColVec<1, T>{T{0}})));

        // A held solver refuses the bad bound, and its warm start still solves the next problem.
        design::WarmStartActiveSetSolver<2, 3, T> warm;
        design::AdmmSolver<2, 3, T>               admm;
        REQUIRE(warm(H, f, A, b, 100).success);
        REQUIRE(admm(H, f, A, b, 4000).success);
        CHECK(refused(warm(H, f, A, b_bad, 100)));
        CHECK(refused(admm(H, f, A, b_bad, 4000)));
        CHECK(warm(H, f, A, b, 100).success);
        CHECK(admm(H, f, A, b, 4000).success);

        // The action governor's projection (solve_qp) fails closed on a bad bound.
        const auto projected = design::project_affine(ColVec<2, T>{T{3}, T{3}}, A, b_bad);
        CHECK(projected.status == design::QPStatus::NonFinite);
        CHECK_FALSE(projected.success);

        // A tolerance reaches a comparison too: a NaN one could pass ADMM's convergence test on the
        // first iterate, or read every MIQP relaxation as integral.
        design::AdmmSettings<T> settings{};
        settings.eps_abs = bad;
        CHECK(refused(design::solve_qp_admm(H, f, A, b, 4000, settings)));
        CHECK(refused(design::solve_miqp(H, f, A, b, damp::array<bool, 2>{true, false}, 32, bad)));
    }
}

TEST_CASE("ActionGovernor::as keeps a NaN or ±Inf bound one, and the converted governor refuses it") {
    //! convert_bounds compared bᵢ ≥ max/4 before bᵢ's bits: under -ffinite-math-only a NaN could
    //! read as unbounded and become float's sentinel, its row dropped from every projection.
    const Matrix<3, 2> A{{1.0, 1.0}, {-1.0, 2.0}, {2.0, 1.0}};
    for (const double bad : {runtime_nan(), runtime_inf(), -runtime_inf()}) {
        const ActionGovernor<2, 3, double> gov{A, ColVec<3>{2.0, bad, 3.0}};
        auto                               narrow = gov.as<float>();
        CHECK_FALSE(damp::isfinite(narrow.b()(1)));
        const auto res = narrow.filter(ColVec<2, float>{3.0F, 3.0F});
        CHECK(res.status == design::QPStatus::NonFinite);
        CHECK_FALSE(res.success);
    }
    auto sound = ActionGovernor<2, 3, double>{A, ColVec<3>{2.0, design::unbounded_bound<double>(), 3.0}}.as<float>();
    CHECK(sound.b()(1) == design::unbounded_bound<float>());
    CHECK(sound.filter(ColVec<2, float>{3.0F, 3.0F}).success);
}

TEST_CASE("a finite double bound past float's range becomes float's sentinel in every as<float>() that converts QP rows, as Bounds::as makes it") {
    //! convert_bounds cast a finite bound short of double's sentinel (max/4) straight to float:
    //! 1e300 overflowed, which is undefined, where Bounds::as saturates it. Both convert an end alike.
    constexpr float big = std::numeric_limits<float>::max();
    static_assert(design::detail::convert_bounds<float>(ColVec{1e300, -1e300, 0.5}) == ColVec{big, -big, 0.5F});
    volatile double read = 1e300; // at run time too, where nothing folds the cast
    const double    wide = read;
    const ColVec<3> b{wide, -wide, 0.5};
    CHECK(design::detail::convert_bounds<float>(b) == ColVec{big, -big, 0.5F});
    const auto box = Bounds<1>{.lower = -wide, .upper = wide}.as<float>();
    CHECK(box.lower(0) == -big);
    CHECK(box.upper(0) == big);

    //! ActionGovernor::as.
    const Matrix<3, 2> A{{1.0, 1.0}, {-1.0, 2.0}, {2.0, 1.0}};
    CHECK(ActionGovernor<2, 3, double>{A, b}.as<float>().b() == ColVec{big, -big, 0.5F});

    //! An MPC's rows and its terminal set's (MPCResult::as converts its MPCArtifacts).
    auto mpc = design::mpc<5, 2>(double_integrator, design::MPCWeights<1, 1>{.Qy = {1.0}, .Rdu = {0.1}}, design::TrackedOutputs{});
    REQUIRE(mpc.success);
    mpc.mpc.b_bound(0) = wide;
    mpc.mpc.b_bound(1) = -wide;
    const auto mpc_f = mpc.as<float>();
    CHECK(mpc_f.success);
    CHECK(mpc_f.mpc.b_bound(0) == big);
    CHECK(mpc_f.mpc.b_bound(1) == -big);
    design::MPCArtifacts<2, 1, 1, 4, 2, 0, double, 2> terminal{};
    terminal.h_terminal = ColVec{wide, -wide};
    CHECK(terminal.as<float>().h_terminal == ColVec{big, -big});

    //! An MHE's rows.
    constexpr StateSpace<1, 1, 1, double, 1, 1> tank{.A = {{0.90}}, .B = {{0.10}}, .C = {{1.0}}, .Ts = 0.1};
    auto                                        mhe = design::mhe<4>(tank, {.process = 1e-4, .measurement = 2.5e-3}, design::StateLimits{.states = {0}, .lower = {0.0}});
    REQUIRE(mhe.success);
    mhe.b_bound(0) = wide;
    mhe.b_bound(1) = -wide;
    const auto mhe_f = mhe.as<float>();
    CHECK(mhe_f.success);
    CHECK(mhe_f.b_bound(0) == big);
    CHECK(mhe_f.b_bound(1) == -big);

    //! An invariant set's offsets.
    design::InvariantSetResult<2, 2, 2> set{};
    set.h = ColVec{wide, -wide};
    CHECK(set.as<float>().h == ColVec{big, -big});
}

TEST_CASE("float ADMM reaches its default tolerances") {
    //! eps_abs = eps_rel = 1e-8 sat below float's ε: every float solve ran the budget out.
    const Matrix                    H{{1.0F, -1.0F}, {-1.0F, 2.0F}};
    const ColVec                    f{-2.0F, -6.0F};
    const Matrix                    A{{1.0F, 1.0F}, {-1.0F, 2.0F}, {2.0F, 1.0F}};
    const ColVec                    b{2.0F, 2.0F, 3.0F};
    design::AdmmSolver<2, 3, float> solver;
    const auto                      res = solver(H, f, A, b, 1000);
    REQUIRE(res.success);
    CHECK(res.iterations < 1000);
    CHECK(res.x(0) == doctest::Approx(2.0 / 3.0).epsilon(1e-3));
    CHECK(res.x(1) == doctest::Approx(4.0 / 3.0).epsilon(1e-3));
}

TEST_CASE("float MIQP solves at 1e4, where a bound sits inside the relaxation's slack tolerance") {
    //! It returned MaxIterations with no incumbent: x₁ ≥ 10000 at x₁ = 9999.6 lies within the
    //! active-set solver's (NV+1)·64·ε of 2e4, so the up child never bound and was re-branched.
    const float               t = 9999.6F;
    const Matrix<2, 2, float> H = Matrix<2, 2, float>::identity();
    const ColVec<2, float>    f{-t, -(t + 0.3F)};
    const Matrix              A{{1.0F, 1.0F}};
    const ColVec<1, float>    b{(2.0F * t) + 0.1F};
    const auto                mi = design::solve_miqp(H, f, A, b, damp::array<bool, 2>{true, true});
    REQUIRE(mi.success);
    CHECK(mi.status == design::QPStatus::Success);
    CHECK(mi.x(0) == 9999.0F);
    CHECK(mi.x(1) == 10000.0F);
}

TEST_CASE("float MIQP does not take a half-integer at 1.5e5 as integral") {
    //! The relative integrality term 8·(NV+1)·ε·|x| exceeded 0.5 past 1.05e5 for NV = 4, so the
    //! root relaxation x₀ = 150000.5 returned as Success.
    const Matrix<4, 4, float> H = Matrix<4, 4, float>::identity();
    const ColVec              f{-150000.5F, 0.0F, 0.0F, 0.0F};
    const Matrix<1, 4, float> A{};
    const ColVec<1, float>    b{design::unbounded_bound<float>()};
    const auto                mi = design::solve_miqp(H, f, A, b, damp::array<bool, 4>{true, true, true, true});
    REQUIRE(mi.success);
    CHECK((mi.x(0) == 150000.0F || mi.x(0) == 150001.0F));
}

TEST_CASE("MIQP refuses non-finite data") {
    //! A NaN relaxation reached floor_scalar's long long cast (undefined behavior).
    const Matrix<2, 2> H = Matrix<2, 2>::identity();
    const ColVec<2>    f{runtime_nan(), -1.0};
    const Matrix       A{{1.0, 1.0}};
    const auto         mi = design::solve_miqp(H, f, A, ColVec{2.0}, damp::array<bool, 2>{true, true});
    CHECK(mi.status == design::QPStatus::NonFinite);
    CHECK_FALSE(mi.success);
}
