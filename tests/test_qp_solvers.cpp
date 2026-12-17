// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <cmath>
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
    const QuadprogExample              qp;
    WarmStartActiveSetSolver::On<2, 3> solver{};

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
    const QuadprogExample              qp;
    WarmStartActiveSetSolver::On<2, 3> solver{};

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

TEST_CASE("warm-start policy solves on two-sided rows and hands back its active set by side") {
    //! Box limits on two variables, each l ≤ aᵢᵀz ≤ u in one row with a softness of its own per
    //! side on the slack, as design::mpc writes them, and the slack's own row. The answer is the
    //! cold solve's on both sides written as rows aᵀz ≤ b, side for side.
    const Matrix<3, 3>               H{{2.0, 0.5, 0.0}, {0.5, 1.0, 0.0}, {0.0, 0.0, 200.0}};
    const ColVec<3>                  f{-4.0, 3.0, 0.0};
    constexpr double                 big = design::unbounded_bound<double>();
    const design::TwoSidedRows<3, 3> rows{.A = {{1.0, 0.0, -1.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, -1.0}}, .lower_offset = {-1.5, 0.0, 0.0}};
    CHECK(rows.one_sided() == Matrix{{1.0, 0.0, -1.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, -1.0}, {-1.0, 0.0, -0.5}, {0.0, -1.0, 0.0}, {0.0, 0.0, 1.0}});
    for (const double width : {0.2, 0.6, 1.0, 5.0}) {
        const Bounds<3>                    b{.lower = {-width, -width, -big}, .upper = {width, width, 0.0}};
        WarmStartActiveSetSolver::On<3, 3> warm{};
        const auto                         cold = design::solve_qp(H, f, rows.one_sided(), rows.one_sided_bounds(b));
        REQUIRE(cold.success);
        REQUIRE(warm.prepare(H, rows)); // the caches before the first solve, as a runtime is built
        for (size_t tick = 0; tick < 2; ++tick) {
            const auto active = warm.solve_active_set(H, f, rows, b, 50);
            REQUIRE(active.success);
            const auto dense = active.dense<6>();
            for (size_t v = 0; v < 3; ++v) {
                CHECK(within_ulps(dense.x(v), cold.x(v), 64.0, 1.0));
            }
            for (size_t i = 0; i < 6; ++i) {
                CHECK(within_ulps(dense.lambda(i), cold.lambda(i), 64.0, 1.0));
            }
            CHECK(active.active <= 3);
            CHECK(dense.objective == doctest::Approx(cold.objective).epsilon(1e-12));
        }
    }
    // A NaN in a row, in its lower side's softness or in either bound refuses the solve.
    const Bounds<3> box{.lower = {-0.2, -0.2, -big}, .upper = {0.2, 0.2, 0.0}};
    const auto      refuses = [&](const design::TwoSidedRows<3, 3>& r, const Bounds<3>& b) {
        WarmStartActiveSetSolver::On<3, 3> warm{};
        const auto                         res = warm.solve_active_set(H, f, r, b, 50);
        CHECK(res.status == design::QPStatus::NonFinite);
        CHECK(res.active == 0);
    };
    auto bad_row = rows;
    bad_row.A(1, 0) = runtime_nan<double>();
    refuses(bad_row, box);
    refuses(bad_row, Bounds<3>{.lower = {-0.2, -big, -big}, .upper = {0.2, big, 0.0}}); // its own bounds unbounded: A is tested once, whole
    auto bad_last = rows;
    bad_last.lower_offset(0) = runtime_nan<double>();
    refuses(bad_last, box);
    Bounds<3> bad_lower = box;
    bad_lower.lower(1) = runtime_nan<double>();
    refuses(rows, bad_lower);
}

TEST_CASE_TEMPLATE("a two-sided row with nothing but its coefficients holds both its sides, on the last variable too (#494)", T, float, double) {
    const Matrix<2, 2, T>                 H = Matrix<2, 2, T>::identity();
    const design::TwoSidedRows<2, 1, T>   rows{.A = {{T{0}, T{1}}}};
    const Bounds<1, T>                    b{.lower = {T{-1}}, .upper = {T{1}}};
    WarmStartActiveSetSolver::On<2, 1, T> solver{};
    for (const T f : {T{5}, T{-5}}) {
        const auto res = solver.solve_active_set(H, ColVec<2, T>{T{0}, f}, rows, b, 10);
        REQUIRE(res.status == design::QPStatus::Success);
        CHECK(res.x(1) == doctest::Approx((f > T{0}) ? -1.0 : 1.0));
    }
}

/// A solver policy that keeps where its rows are: a runtime forms them once.
struct RowsAddress {
    const void* rows{nullptr};

    template<size_t NV, size_t NI, typename T>
    design::QPResult<NV, NI, T> operator()(const Matrix<NV, NV, T>& H, const ColVec<NV, T>& f, const Matrix<NI, NV, T>& A, const ColVec<NI, T>& b, size_t max_iterations) {
        rows = &A;
        return ActiveSetSolver{}(H, f, A, b, max_iterations);
    }
};

TEST_CASE_TEMPLATE("a solver policy named without a size runs an MPC and an MHE (#494)", T, float, double) {
    //! Soft and hard rows on both, every policy to the same command and estimate.
    const StateSpace<2, 1, 1> plant{.A = {{1.0, 0.1}, {0.0, 1.0}}, .B = {{0.005}, {0.1}}, .C = {{1.0, 0.0}}, .Ts = 0.1};
    const auto                law = design::mpc<10, 4>(plant, design::MPCCost<double, double>{.Qy = 1.0, .Rdu = 0.1}, design::TrackedOutputs{}, design::ActuatorLimits{.lower = {-0.5}, .upper = {0.5}}, design::StateLimits{.states = {1}, .lower = {-0.2}, .upper = {0.2}}, design::QPIterations{20000}).template as<T>();
    const auto                window = design::mhe<5>(plant, design::KalmanNoise{.Q = Matrix<2, 2>::identity() * 1e-2, .R = 1e-2}, design::StateLimits{.states = {1}, .lower = {-0.1}, .upper = {0.1}}, design::QPIterations{20000}).template as<T>();
    REQUIRE(law.success);
    REQUIRE(window.success);
    const auto agree = [&](const auto& policy, double tol) {
        MPC       exact{law};
        MPC       controller{law, policy};
        MHE       reference{window};
        MHE       estimator{window, policy};
        ColVec<2> x{-0.5, 0.0};
        for (size_t k = 0; k < 30; ++k) {
            const auto m = x.template as<T>();
            const T    u = exact.step(T{1}, m);
            CHECK(controller.step(T{1}, m) == doctest::Approx(u).epsilon(tol).scale(1.0));
            controller.back_calculate(u);
            const ColVec<1, T> y{m(0)};
            const auto         xh = reference.step(y, ColVec<1, T>{u});
            CHECK((estimator.step(y, ColVec<1, T>{u}) - xh).norm() <= static_cast<T>(tol));
            CHECK(controller.last_qp_status() == design::QPStatus::Success);
            CHECK(estimator.last_qp_status() == design::QPStatus::Success);
            x = plant.A * x + plant.B * ColVec<1>{static_cast<double>(u)};
        }
    };
    const double exact = (sizeof(T) == 4) ? 1e-3 : 1e-9;
    const double loose = (sizeof(T) == 4) ? 1e-1 : 1e-3; // ADMM and the interior point stop at √ε of the cost's terms, which the window's Hessian scales up
    agree(WarmStartActiveSetSolver{}, exact);
    agree(ActiveSetSolver{}, exact);
    agree(InteriorPointSolver{}, loose);
    agree(AdmmSolver{}, loose);
    agree(AdmmSolver{AdmmSettings<T>{.rho = T{0.5}}}, loose);

    MPC          controller{law, RowsAddress{}};
    const ColVec x{T{-0.5}, T{0}};
    static_cast<void>(controller.step(T{1}, x));
    const void* const rows = controller.qp_solver().rows;
    CHECK(rows >= &controller); // held by the law, not formed for the call
    CHECK(rows < &controller + 1);
}

TEST_CASE_TEMPLATE("two-sided rows in the active set agree with their one-sided form over random problems", T, float, double) {
    //! Soft boxes on random combinations of four variables and a slack, some sides unbounded, some
    //! boxes an equality, warm-started from one problem to the next: the KKT point is unique, so
    //! both forms give it.
    uint32_t   state = 12345;
    const auto draw = [&state] { // [−1, 1), xorshift
        state ^= state << 13U;
        state ^= state >> 17U;
        state ^= state << 5U;
        return static_cast<T>((static_cast<double>(state) / 2147483648.0) - 1.0);
    };
    constexpr T big = design::unbounded_bound<T>();
    for (size_t problem = 0; problem < 20; ++problem) {
        design::TwoSidedRows<5, 8, T> rows{};
        Matrix<5, 5, T>               H{};
        for (size_t i = 0; i < 4; ++i) {
            H(i, i) = T{1} + (T{3} * damp::abs(draw()));
        }
        H(4, 4) = T{200};
        for (size_t i = 0; i < 7; ++i) {
            for (size_t c = 0; c < 4; ++c) {
                rows.A(i, c) = draw();
            }
            rows.A(i, 4) = (i < 2) ? T{-1} : T{-0.5};
            rows.lower_offset(i) = T{-1.5};
        }
        rows.A(7, 4) = T{-1}; // ε ≥ 0
        WarmStartActiveSetSolver::On<5, 8, T> warm{};
        for (size_t tick = 0; tick < 20; ++tick) {
            ColVec<5, T> f{};
            Bounds<8, T> b{};
            for (size_t c = 0; c < 4; ++c) {
                f(c) = T{8} * draw();
            }
            for (size_t i = 0; i < 7; ++i) {
                const T mid = T{0.5} * draw();
                const T half = (i == 3) ? T{0} : (T{0.5} * damp::abs(draw()));
                b.lower(i) = (i == 5) ? -big : mid - half;
                b.upper(i) = (i == 6) ? big : mid + half;
            }
            b.upper(7) = T{0};
            const auto two = warm.solve_active_set(H, f, rows, b, 200);
            const auto one = design::solve_qp(H, f, rows.one_sided(), rows.one_sided_bounds(b), 200);
            REQUIRE(two.status == design::QPStatus::Success);
            REQUIRE(one.status == design::QPStatus::Success);
            for (size_t v = 0; v < 5; ++v) {
                CHECK(within_ulps(two.x(v), one.x(v), T{4096}, T{8}));
            }
            CHECK(within_ulps(two.objective, one.objective, T{4096}, damp::max(T{8}, damp::abs(one.objective))));
        }
    }
}

TEST_CASE_TEMPLATE("a small variable beside a large one: a limit it breaks by more than its own roundoff is a violation", T, float, double) {
    //! The scan compares a slack with the part of its tolerance that needs no product before it
    //! forms the rest. That rest is Σ|aᵢ(c)x(c)|, not ‖aᵢ‖₁‖x‖∞: here the bound would take the
    //! first variable's violation of 0.01 for the second's roundoff (64·(NV+1)·ε·10⁴ in float is 0.2).
    const Matrix<2, 2, T> H = Matrix<2, 2, T>::identity();
    const ColVec<2, T>    f{static_cast<T>(-0.02), static_cast<T>(-1e4)};
    const Matrix<1, 2, T> A{{T{1}, T{0}}};
    const auto            res = design::solve_qp(H, f, A, ColVec<1, T>{static_cast<T>(0.01)});
    REQUIRE(res.success);
    CHECK(res.iterations == 1);
    CHECK(within_ulps(res.x(0), static_cast<T>(0.01)));
}

TEST_CASE("warm-start solver is constexpr") {
    constexpr auto twice = [] {
        constexpr QuadprogExample          qp;
        WarmStartActiveSetSolver::On<2, 3> solver{};
        const auto                         a = solver(qp.H, qp.f, qp.A, qp.b, 100);
        const auto                         b2 = solver(qp.H, qp.f, qp.A, qp.b, 100);
        return damp::pair{a, b2};
    }();
    static_assert(twice.first.success);
    static_assert(twice.second.success);
    static_assert(twice.second.iterations <= twice.first.iterations);
}

TEST_CASE("warm-start default MPC matches the stateless policy tick for tick") {
    design::MPCCost               weights{.Rdu = 0.05};
    design::ActuatorLimits<1>     limits{.lower = {-0.5}, .upper = {0.5}};
    design::ActuatorRateLimits<1> moves{.lower = {-0.2 / Ts}, .upper = {0.2 / Ts}}; // 0.2 a tick

    const auto art = design::mpc<15, 5>(double_integrator, weights, limits, moves, design::TrackedOutputs{});
    REQUIRE(art.success);

    MPC warm{art}; // WarmStartActiveSetSolver is the default policy
    MPC cold{art, ActiveSetSolver{}};

    ColVec<2>    xw{};
    ColVec<2>    xc{};
    const ColVec r{1.0};
    size_t       warm_settled = 0;
    size_t       cold_settled = 0;
    for (size_t k = 0; k < 200; ++k) {
        const auto uw = warm.step(r, xw);
        const auto uc = cold.step(r, xc);
        CHECK(uw == doctest::Approx(uc).epsilon(1e-9));
        // Transient pick orders may differ either way; the guaranteed win is at
        // steady state, where the hint equals the active set.
        if (k >= 150) {
            warm_settled += warm.last_iterations();
            cold_settled += cold.last_iterations();
        }
        xw = plant_step(xw, uw);
        xc = plant_step(xc, uc);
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
    const QuadprogExample  qp;
    AdmmSolver<>::On<2, 3> solver{};

    const auto cold = solver(qp.H, qp.f, qp.A, qp.b, 4000);
    REQUIRE(cold.success);
    const auto warm = solver(qp.H, qp.f, qp.A, qp.b, 4000);
    REQUIRE(warm.success);
    CHECK(warm.iterations < cold.iterations);
    CHECK(warm.x(0) == doctest::Approx(cold.x(0)).epsilon(1e-7)); // each inside √ε of the solution
}

TEST_CASE("ADMM adapts ρ, so a QP of any scale converges, from any ρ (#508)") {
    //! 200 random QPs, H over six decades and b over two. At a fixed ρ = 0.1 a third ran to the cap.
    unsigned   state = 5;
    const auto rnd = [&state] {
        state = (state * 1664525U) + 1013904223U;
        return (static_cast<double>(state >> 8U) / static_cast<double>(1U << 24U) * 2.0) - 1.0;
    };
    for (int k = 0; k < 200; ++k) {
        CAPTURE(k);
        Matrix<6, 6> M{};
        for (size_t i = 0; i < 36; ++i) {
            M(i / 6, i % 6) = rnd();
        }
        const double       h = std::pow(10.0, 3.0 * rnd());
        const double       size = std::pow(10.0, rnd());
        const Matrix<6, 6> H = ((M * M.t()) + (Matrix<6, 6>::identity() * 0.05)) * h;
        ColVec<6>          f{};
        Matrix<12, 6>      A{};
        ColVec<12>         b{};
        for (size_t i = 0; i < 6; ++i) {
            f(i) = 3.0 * h * size * rnd();
        }
        for (size_t i = 0; i < 12; ++i) {
            for (size_t c = 0; c < 6; ++c) {
                A(i, c) = rnd();
            }
            b(i) = size * (0.1 + damp::abs(rnd()));
        }
        const auto              exact = design::solve_qp(H, f, A, b);
        AdmmSolver<>::On<6, 12> solver{};
        const auto              res = solver(H, f, A, b, 2000);
        REQUIRE(exact.success);
        CHECK(res.success);
        CHECK((res.x - exact.x).norm() <= 1e-4 * size);
    }

    const QuadprogExample qp;
    for (const double rho : {1e-5, 0.1, 1e5}) {
        CAPTURE(rho);
        CHECK(AdmmSolver<double>::On<2, 3>{AdmmSolver<double>{AdmmSettings<double>{.rho = rho}}}(qp.H, qp.f, qp.A, qp.b, 1000).success);
    }
    const AdmmSettings<double> fixed{.rho = 1e5, .adapt_every = 0}; // kept as given
    CHECK(AdmmSolver<double>::On<2, 3>{AdmmSolver<double>{fixed}}(qp.H, qp.f, qp.A, qp.b, 1000).status == design::QPStatus::MaxIterations);
}

TEST_CASE_TEMPLATE("AdmmSolver runs an MHE with limits inside the design's own iteration budget (#508)", T, float, double) {
    //! Its cost is in 1/Q and 1/R, H's diagonal 500 to 2·10⁵: at a fixed ρ = 0.1 every tick ran to the
    //! cap, the estimate off by 0.2.
    const StateSpace<2, 1, 1>       plant{.A = {{0.95, 0.1}, {-0.05, 0.9}}, .B = {{0.02}, {0.2}}, .C = {{1.0, 0.0}}, .Ts = 0.1};
    const design::KalmanNoise<2, 1> noise{.Q = {{1e-3, 0.0}, {0.0, 4e-3}}, .R = 1e-2};
    const auto                      check = [&](const design::StateLimits<2>& limits) {
        const auto res = design::mhe<5>(plant, noise, limits).template as<T>();
        REQUIRE(res.success);
        MHE        exact{res};
        MHE        admm{res, AdmmSolver{}};
        unsigned   state = 777;
        const auto rnd = [&state] {
            state = (state * 1664525U) + 1013904223U;
            return (static_cast<double>(state >> 8U) / static_cast<double>(1U << 24U) * 2.0) - 1.0;
        };
        ColVec<2> x{0.3, -0.2};
        int       capped = 0;
        double    worst = 0.0;
        for (int k = 0; k < 200; ++k) {
            const double u = 0.5 * rnd();
            x = (plant.A * x) + (plant.B * ColVec<1>{u + 0.5}) + ColVec<2>{0.03 * rnd(), 0.06 * rnd()};
            const double y = x(0) + (0.15 * rnd()) + (((k / 9) % 3 == 1) ? 0.6 : 0.0);
            exact.step(ColVec{static_cast<T>(y)}, ColVec{static_cast<T>(u)});
            admm.step(ColVec{static_cast<T>(y)}, ColVec{static_cast<T>(u)});
            if (k >= 5) {
                capped += (admm.last_qp_status() == design::QPStatus::Success) ? 0 : 1;
                worst = damp::max(worst, static_cast<double>((admm.state() - exact.state()).norm()));
            }
        }
        MESSAGE("ticks at the cap ", capped, " of 195, worst gap ", worst);
        CHECK(capped <= 20); // the budget is the active set's: a few ticks of the tightest tolerance run past it
        CHECK(worst <= ((sizeof(T) == 4) ? 0.05 : 1e-3));
    };
    check(design::StateLimits{.states = {0, 1}, .lower = {0.0, -0.2}, .upper = {0.4, 0.2}, .softness = {.lower = {0.0, 0.0}, .upper = {0.0, 0.0}}});
    check(design::StateLimits{.states = {1, 0}, .lower = {-0.3, -0.1}, .upper = {0.4, 0.5}, .softness = {.lower = {0.0, 1.0}, .upper = {0.3, 0.02}}});
}

TEST_CASE("ADMM solver policy drives the MPC like the active-set default") {
    design::MPCCost           weights{.Rdu = 0.05};
    design::ActuatorLimits<1> limits{.lower = {-0.5}, .upper = {0.5}};

    const auto art = design::mpc<15, 5>(double_integrator, weights, limits, design::QPIterations{20000}, design::TrackedOutputs{});
    REQUIRE(art.success);

    MPC exact{art};
    MPC admm{art, AdmmSolver{}};

    ColVec<2>    xe{};
    ColVec<2>    xa{};
    const ColVec r{1.0};
    for (size_t k = 0; k < 120; ++k) {
        const auto ue = exact.step(r, xe);
        const auto ua = admm.step(r, xa);
        CHECK(ua == doctest::Approx(ue).epsilon(1e-4));
        xe = plant_step(xe, ue);
        xa = plant_step(xa, ua);
    }
    CHECK(xa(0) == doctest::Approx(1.0).epsilon(0.02));
}

TEST_CASE("ADMM certifies a primal-infeasible QP from its dual iterate difference") {
    // The quadprog example plus x1 + x2 >= 3, against row 0's x1 + x2 <= 2.
    const QuadprogExample qp;
    const Matrix          A{{1.0, 1.0}, {-1.0, 2.0}, {2.0, 1.0}, {-1.0, -1.0}};
    const ColVec          b{2.0, 2.0, 3.0, -3.0};

    AdmmSolver<>::On<2, 4> solver{};
    const auto             res = solver(qp.H, qp.f, A, b, 4000);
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
    AdmmSettings<double> loose{};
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
    design::MPCCost               weights{.Rdu = 0.05};
    design::ActuatorLimits<1>     limits{.lower = {-0.5}, .upper = {0.5}};
    design::ActuatorRateLimits<1> moves{.lower = {-0.1 / Ts}, .upper = {0.1 / Ts}}; // 0.1 a tick

    const auto art = design::mpc<15, 5>(double_integrator, weights, limits, moves, design::QPIterations{20000}, design::TrackedOutputs{});
    REQUIRE(art.success);

    MPC exact{art};
    MPC admm{art, AdmmSolver{}};

    const ColVec<2> x{};
    const ColVec    r{1.0};
    exact.back_calculate(ColVec{2.0});
    admm.back_calculate(ColVec{2.0});
    const auto ue = exact.step(r, x);
    const auto ua = admm.step(r, x);
    CHECK(exact.last_qp_status() == design::QPStatus::Infeasible);
    CHECK(admm.last_qp_status() == design::QPStatus::Infeasible);
    CHECK(admm.last_iterations() < 2000); // was the whole 20000 budget, reported as MaxIterations
    CHECK(ue == doctest::Approx(0.5));
    CHECK(ua == doctest::Approx(0.5));

    exact.back_calculate(ColVec{0.3});
    admm.back_calculate(ColVec{0.3});
    const auto ue2 = exact.step(r, x);
    const auto ua2 = admm.step(r, x);
    CHECK(exact.last_qp_status() == design::QPStatus::Success);
    CHECK(admm.last_qp_status() == design::QPStatus::Success);
    CHECK(ua2 == doctest::Approx(ue2).epsilon(1e-6));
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
    design::MPCCost           weights{.Rdu = 0.05};
    design::ActuatorLimits<1> limits{.lower = {-0.5}, .upper = {0.5}};

    const auto art = design::mpc<15, 5>(double_integrator, weights, limits, design::TrackedOutputs{});
    REQUIRE(art.success);

    MPC exact{art};
    MPC ip{art, InteriorPointSolver{}};

    ColVec<2>    xe{};
    ColVec<2>    xi{};
    const ColVec r{1.0};
    for (size_t k = 0; k < 120; ++k) {
        const auto ue = exact.step(r, xe);
        const auto ui = ip.step(r, xi);
        CHECK(ui == doctest::Approx(ue).epsilon(1e-5));
        xe = plant_step(xe, ue);
        xi = plant_step(xi, ui);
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

TEST_CASE_TEMPLATE("MIQP reports an H that is not positive definite as solve_qp does (#515)", T, float, double) {
    //! It returned MaxIterations, which reads as a search cut short.
    const Matrix<1, 2, T> A{{T{1}, T{1}}};
    for (const T h : {T{-1}, T{0}}) {
        const Matrix<2, 2, T> H{{T{1}, T{0}}, {T{0}, h}};
        const auto            mi = design::solve_miqp(H, ColVec<2, T>{T{1}, T{1}}, A, ColVec<1, T>{T{3}}, damp::array<bool, 2>{true, true});
        CHECK_FALSE(mi.success);
        CHECK(mi.status == design::QPStatus::NotPositiveDefinite);
        CHECK(mi.status == design::solve_qp(H, ColVec<2, T>{T{1}, T{1}}, A, ColVec<1, T>{T{3}}).status);
    }
}

TEST_CASE_TEMPLATE("ADMM refuses a setting out of its range (#515)", T, float, double) {
    const Matrix<1, 1, T> H{{T{1}}};
    const ColVec<1, T>    f{T{-1}};
    const Matrix<1, 1, T> A{{T{1}}};
    const ColVec<1, T>    b{T{2}};
    const auto            solve = [&](const AdmmSettings<T>& settings) { return design::solve_qp_admm(H, f, A, b, 4000, settings); };
    REQUIRE(solve({}).success);
    for (const T alpha : {static_cast<T>(0.5), static_cast<T>(1.9)}) {
        CHECK(solve({.alpha = alpha}).success);
    }
    //! With α = 3 this QP ran off to x = −3e60 and ended as MaxIterations.
    for (const AdmmSettings<T>& bad : {AdmmSettings<T>{.alpha = T{3}}, AdmmSettings<T>{.alpha = T{2}}, AdmmSettings<T>{.alpha = T{0}}, AdmmSettings<T>{.rho = T{0}}, AdmmSettings<T>{.rho = T{-1}}, AdmmSettings<T>{.sigma = T{-1}}, AdmmSettings<T>{.eps_abs = T{-1}}, AdmmSettings<T>{.eps_rel = T{-1}}, AdmmSettings<T>{.eps_infeasible = T{-1}}}) {
        const auto res = solve(bad);
        CHECK(res.status == design::QPStatus::Refused);
        CHECK_FALSE(res.success);
        CHECK(res.x(0) == T{0});
    }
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
    AdmmSolver<>::On<2, 3>       solver;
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
        each([](const auto& h, const auto& g, const auto& a, const auto& c) { return ActiveSetSolver{}(h, g, a, c, 100); });
        each([](const auto& h, const auto& g, const auto& a, const auto& c) { return WarmStartActiveSetSolver::On<2, 3, T>{}(h, g, a, c, 100); });
        each([](const auto& h, const auto& g, const auto& a, const auto& c) { return design::solve_qp_admm(h, g, a, c); });
        each([](const auto& h, const auto& g, const auto& a, const auto& c) { return AdmmSolver<>::On<2, 3, T>{}(h, g, a, c, 4000); });
        each([](const auto& h, const auto& g, const auto& a, const auto& c) { return design::solve_qp_interior_point(h, g, a, c); });
        each([](const auto& h, const auto& g, const auto& a, const auto& c) { return InteriorPointSolver{}(h, g, a, c, 50); });
        each([](const auto& h, const auto& g, const auto& a, const auto& c) { return design::solve_miqp(h, g, a, c, damp::array<bool, 2>{true, false}); });

        // The equality form: a bad Aeq or beq reaches the paired rows.
        const Matrix<1, 2, T> Aeq{{T{1}, T{-1}}};
        CHECK(refused(design::solve_qp(H, f, A, b, Aeq, ColVec<1, T>{bad})));
        CHECK(refused(design::solve_qp(H, f, A, b, Matrix<1, 2, T>{{bad, T{-1}}}, ColVec<1, T>{T{0}})));

        // A held solver refuses the bad bound, and its warm start still solves the next problem.
        WarmStartActiveSetSolver::On<2, 3, T> warm;
        AdmmSolver<>::On<2, 3, T>             admm;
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
        AdmmSettings<T> settings{};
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
        CHECK_FALSE(damp::isfinite(narrow.limits().b(1)));
        const auto res = narrow.filter(ColVec<2, float>{3.0F, 3.0F});
        CHECK(res.status == design::QPStatus::NonFinite);
        CHECK_FALSE(res.success);
    }
    auto sound = ActionGovernor<2, 3, double>{A, ColVec<3>{2.0, design::unbounded_bound<double>(), 3.0}}.as<float>();
    CHECK(sound.limits().b(1) == design::unbounded_bound<float>());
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
    CHECK(ActionGovernor<2, 3, double>{A, b}.as<float>().limits().b == ColVec{big, -big, 0.5F});

    //! An MPC's rows and its terminal set's (MPCResult::as converts its MPCArtifacts).
    auto mpc = design::mpc<5, 2>(double_integrator, design::MPCCost{.Qy = 1.0, .Rdu = 0.1}, design::TrackedOutputs{});
    REQUIRE(mpc.success);
    mpc.mpc.b_bound.upper(0) = wide;
    mpc.mpc.b_bound.upper(1) = -wide;
    const auto mpc_f = mpc.as<float>();
    CHECK(mpc_f.success);
    CHECK(mpc_f.mpc.b_bound.upper(0) == big);
    CHECK(mpc_f.mpc.b_bound.upper(1) == -big);
    design::MPCArtifacts<2, 1, 1, 4, 2, 0, double, 2> terminal{};
    terminal.h_terminal = ColVec{wide, -wide};
    CHECK(terminal.as<float>().h_terminal == ColVec{big, -big});

    //! An MHE's rows.
    constexpr StateSpace<1, 1, 1, double, 1, 1> tank{.A = {{0.90}}, .B = {{0.10}}, .C = {{1.0}}, .Ts = 0.1};
    auto                                        mhe = design::mhe<4>(tank, design::KalmanNoise{.Q = 1e-4, .R = 2.5e-3}, design::StateLimits{.states = {0}, .lower = {0.0}});
    REQUIRE(mhe.success);
    mhe.b_bound.upper(0) = wide;
    mhe.b_bound.upper(1) = -wide;
    const auto mhe_f = mhe.as<float>();
    CHECK(mhe_f.success);
    CHECK(mhe_f.b_bound.upper(0) == big);
    CHECK(mhe_f.b_bound.upper(1) == -big);

    //! An invariant set's offsets.
    design::InvariantSetResult<2, 2, 2> set{};
    set.h = ColVec{wide, -wide};
    CHECK(set.as<float>().h == ColVec{big, -big});
}

TEST_CASE("float ADMM reaches its default tolerances") {
    //! eps_abs = eps_rel = 1e-8 sat below float's ε: every float solve ran the budget out.
    const Matrix                  H{{1.0F, -1.0F}, {-1.0F, 2.0F}};
    const ColVec                  f{-2.0F, -6.0F};
    const Matrix                  A{{1.0F, 1.0F}, {-1.0F, 2.0F}, {2.0F, 1.0F}};
    const ColVec                  b{2.0F, 2.0F, 3.0F};
    AdmmSolver<>::On<2, 3, float> solver;
    const auto                    res = solver(H, f, A, b, 1000);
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

TEST_CASE_TEMPLATE("the scan's limit on x is max/8 over the largest row, rounded down to a power of two (#494)", T, double, float) {
    constexpr T eighth = std::numeric_limits<T>::max() / T{8};
    const auto  check = [](T v) {
        const T p = damp::detail::eighth_of_max_over(v);
        return p * v <= eighth && p * v > eighth / T{2}; // p·v is exact
    };
    static_assert(damp::detail::eighth_of_max_over(T{1}) * T{8} < std::numeric_limits<T>::max());
    for (T v = T{1}; v < std::numeric_limits<T>::max() / T{4}; v *= T{2}) {
        CHECK(check(v));
        CHECK(check(v * static_cast<T>(1.37)));
        CHECK(check(v * (T{2} - std::numeric_limits<T>::epsilon()))); // the last number before the next power of two
    }
    CHECK(check(std::numeric_limits<T>::max()));
}
