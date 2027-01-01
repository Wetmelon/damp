// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)


#include <limits>
#include <utility>

#include "damp/controllers/action_governor.hpp"
#include "damp/design/qp.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/toolbox/bounds.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;

// =============================================================================
// Box projection
// =============================================================================

TEST_CASE("project_box is identity when already safe") {
    const ColVec    u{0.5, -0.5};
    const Bounds<2> b{
        .lower = {-1.0, -1.0},
        .upper = {1.0, 1.0},
    };

    const auto out = project_box(u, b);
    CHECK(out(0) == doctest::Approx(0.5));
    CHECK(out(1) == doctest::Approx(-0.5));
}

TEST_CASE("project_box clamps violated channels") {
    const ColVec    u{-2.0, 0.5, 9.0};
    const Bounds<3> b{
        .lower = {-1.0, 0.0, -5.0},
        .upper = {1.0, 2.0, 5.0},
    };

    const auto out = project_box(u, b);
    CHECK(out(0) == doctest::Approx(-1.0));
    CHECK(out(1) == doctest::Approx(0.5));
    CHECK(out(2) == doctest::Approx(5.0));
}

TEST_CASE("project_box is constexpr") {
    constexpr Bounds<2> b{
        .lower = {-1.0, -2.0},
        .upper = {1.0, 2.0},
    };
    constexpr ColVec u_des{1.5, -3.0};
    constexpr auto   u = project_box(u_des, b);
    static_assert(u(0) == 1.0);
    static_assert(u(1) == -2.0);

    constexpr auto u_id = project_box(ColVec{0.0, 0.0}, b);
    static_assert(u_id(0) == 0.0);
    static_assert(u_id(1) == 0.0);
}

// =============================================================================
// Affine / QP projection
// =============================================================================

TEST_CASE("project_affine is identity when already safe") {
    // Half-space u0 + u1 ≤ 2; desired (0.5, 0.5) is interior.
    const Matrix A{{1.0, 1.0}};
    const ColVec b{2.0};
    const ColVec u_des{0.5, 0.5};

    const auto res = project_affine(u_des, A, b);
    REQUIRE(res.success);
    CHECK_FALSE(res.modified);
    CHECK(res.u(0) == doctest::Approx(0.5).epsilon(1e-9));
    CHECK(res.u(1) == doctest::Approx(0.5).epsilon(1e-9));
}

TEST_CASE("project_affine projects onto a half-space boundary") {
    // min ‖u − (2,2)‖² s.t. u0 + u1 ≤ 1 → nearest point on the line is (0.5, 0.5).
    const Matrix A{{1.0, 1.0}};
    const ColVec b{1.0};
    const ColVec u_des{2.0, 2.0};

    const auto res = project_affine(u_des, A, b);
    REQUIRE(res.success);
    CHECK(res.modified);
    CHECK(res.u(0) == doctest::Approx(0.5).epsilon(1e-9));
    CHECK(res.u(1) == doctest::Approx(0.5).epsilon(1e-9));

    // Feasibility: A u ≤ b
    CHECK(res.u(0) + res.u(1) == doctest::Approx(1.0).epsilon(1e-9));
}

TEST_CASE_TEMPLATE("project_affine says it changed a command of any size (#515)", T, float, double) {
    //! The tolerance was absolute: in float, a command cut from 1e-7 to 1e-9 read as not modified.
    const Matrix<1, 2, T> A{{T{1}, T{0}}};
    for (const T size : {static_cast<T>(1e-12), static_cast<T>(1e-7), T{1}, static_cast<T>(1e7)}) {
        CAPTURE(size);
        const auto cut = project_affine(ColVec<2, T>{size, size}, A, ColVec<1, T>{size / T{100}});
        REQUIRE(cut.success);
        CHECK(cut.modified);
        const auto held = project_affine(ColVec<2, T>{size, size}, A, ColVec<1, T>{size * T{2}});
        REQUIRE(held.success);
        CHECK_FALSE(held.modified);
        CHECK(held.u(0) == size);
    }
}

TEST_CASE("project_affine projects onto two half-spaces") {
    // u0 ≤ 1, u1 ≤ 1; desired (2, 3) → (1, 1)
    const Matrix A{{1.0, 0.0}, {0.0, 1.0}};
    const ColVec b{1.0, 1.0};
    const ColVec u_des{2.0, 3.0};

    const auto res = project_affine(u_des, A, b);
    REQUIRE(res.success);
    CHECK(res.modified);
    CHECK(res.u(0) == doctest::Approx(1.0).epsilon(1e-9));
    CHECK(res.u(1) == doctest::Approx(1.0).epsilon(1e-9));
}

TEST_CASE("project_affine reports infeasible") {
    // u ≤ -1 and -u ≤ -1 (u ≥ 1) cannot both hold.
    const Matrix A{{1.0}, {-1.0}};
    const ColVec b{-1.0, -1.0};
    const ColVec u_des{0.0};

    const auto res = project_affine(u_des, A, b);
    CHECK_FALSE(res.success);
    CHECK(res.status == QPStatus::Infeasible);
    CHECK(res.u(0) == doctest::Approx(0.0)); // fallback = u_des
}

TEST_CASE("ActionGovernor operator is fail-closed") {
    // Feasible first: u ≤ 1; then infeasible pair so operator keeps last safe u.
    ActionGovernor<1, 1, double> ok_filt{Matrix{{1.0}}, ColVec{1.0}};
    const auto                   u_ok = ok_filt(ColVec{0.25});
    CHECK(u_ok == doctest::Approx(0.25)); // one input: a number

    ActionGovernor<1, 2, double> bad{Matrix{{1.0}, {-1.0}}, ColVec{-1.0, -1.0}};
    // No prior success → zero (not the wild u_des)
    const auto u0 = bad(ColVec{5.0});
    CHECK(u0 == doctest::Approx(0.0));
    CHECK_FALSE(bad.filter(ColVec{5.0}).success);
}

TEST_CASE("ActionGovernor::filter is fail-closed: a failed projection returns the last safe command") {
    // filter() used to hand back the unprojected u_des on failure; only operator() held.
    ActionGovernor<1, 2, double> gov{Matrix{{1.0}, {-1.0}}, ColVec{1.0, 1.0}}; // |u| ≤ 1
    REQUIRE(gov.filter(ColVec{0.5}).success);
    const auto failed = gov.filter(ColVec{5.0}, ColVec{-1.0, -1.0}); // u ≤ −1 and u ≥ 1: infeasible
    CHECK_FALSE(failed.success);
    CHECK(failed.u(0) == doctest::Approx(0.5));
    CHECK(failed.modified);
    CHECK(gov(ColVec{2.0}) == doctest::Approx(1.0)); // one input: the command is a number, as a law's
    CHECK(gov(2.0) == doctest::Approx(1.0));
}

TEST_CASE("ActionGovernor::as maps a disabled row to the target sentinel, not inf") {
    const ActionGovernor<1, 2, double> gov{Matrix{{1.0}, {-1.0}}, ColVec<2>{1.0, unbounded_bound<double>()}};
    const auto                         govf = gov.as<float>();
    CHECK(damp::isfinite(govf.limits().b(1)));
    CHECK(govf.limits().b(1) == std::numeric_limits<float>::max());
    CHECK(govf.limits().b(0) == 1.0f);
}

TEST_CASE("project_affine is constexpr") {
    constexpr Matrix A{{1.0, 1.0}};
    constexpr ColVec b{1.0};
    constexpr ColVec u_des{2.0, 2.0};
    constexpr auto   res = project_affine(u_des, A, b);
    static_assert(res.success);
    static_assert(res.modified);
    static_assert(res.u(0) - 0.5 < 1e-9 && res.u(0) - 0.5 > -1e-9);
    static_assert(res.u(1) - 0.5 < 1e-9 && res.u(1) - 0.5 > -1e-9);
}

TEST_CASE("ActionGovernor ticks under constant evaluation") {
    static_assert([] {
        ActionGovernor<2, 1, float> gov{Matrix{{1.0F, 1.0F}}, ColVec{1.0F}};
        const auto                  res = gov.filter(ColVec{2.0F, 2.0F}); // onto u₀ + u₁ = 1
        const ColVec                moved = gov.filter(ColVec{2.0F, 2.0F}, ColVec{3.0F}).u;
        const ColVec                kept = gov(ColVec{0.25F, 0.5F});
        return res.success && damp::abs(res.u(0) - 0.5F) < 1e-6F && damp::abs(moved(0) - 1.5F) < 1e-6F && kept == ColVec{0.25F, 0.5F};
    }());
}

TEST_CASE("ActionGovernor runtime matches project_affine") {
    const Matrix                A{{1.f, 1.f}};
    const ColVec                b{1.f};
    ActionGovernor<2, 1, float> filt{A, b};

    const ColVec u_des{2.f, 2.f};
    const auto   res = filt.filter(u_des);
    REQUIRE(res.success);
    CHECK(res.u(0) == doctest::Approx(0.5f).epsilon(1e-5));
    CHECK(res.u(1) == doctest::Approx(0.5f).epsilon(1e-5));

    const auto u_op = filt(u_des);
    CHECK(u_op(0) == doctest::Approx(res.u(0)));
    CHECK(u_op(1) == doctest::Approx(res.u(1)));
}

TEST_CASE_TEMPLATE("ActionGovernor: limits() and set_limits move the polyhedron, refusing an entry that is not finite", T, float, double) {
    ActionGovernor<2, 1, T> gov{Matrix<1, 2, T>{{T{1}, T{0}}}, ColVec<1, T>{T{2}}};
    CHECK(gov.limits().b(0) == T{2});
    CHECK(gov.set_limits(ColVec<1, T>{static_cast<T>(0.5)})); // b only, A kept
    CHECK(gov.limits().A(0, 0) == T{1});
    CHECK(gov.filter(ColVec<2, T>{T{1}, T{0}}).u(0) == doctest::Approx(0.5));
    CHECK(gov.set_limits({.A = Matrix<1, 2, T>{{T{0}, T{1}}}, .b = ColVec<1, T>{T{1}}})); // A and b
    CHECK(gov.filter(ColVec<2, T>{T{0}, T{3}}).u(1) == doctest::Approx(1.0));
    CHECK(gov.set_limits(ColVec<1, T>{unbounded_bound<T>()})); // a row unbounded: skipped
    for (const T bad : {damp::test::runtime_nan<T>(), damp::test::runtime_inf<T>()}) {
        CHECK_FALSE(gov.set_limits(ColVec<1, T>{bad}));
        CHECK_FALSE(gov.set_limits({.A = Matrix<1, 2, T>{{bad, T{1}}}, .b = ColVec<1, T>{T{1}}}));
        CHECK(gov.limits().A(0, 0) == T{0}); // nothing changed
        CHECK(gov.limits().b(0) == unbounded_bound<T>());
    }
}

TEST_CASE("ActionGovernor tick-varying b") {
    // Fixed normal A = [1, 0]; b changes: first u0 ≤ 2 (safe), then u0 ≤ 0.5
    ActionGovernor<2, 1, double> filt{Matrix{{1.0, 0.0}}, ColVec{2.0}};
    const ColVec                 u_des{1.0, 0.0};

    auto res = filt.filter(u_des);
    REQUIRE(res.success);
    CHECK_FALSE(res.modified);

    res = filt.filter(u_des, ColVec{0.5});
    REQUIRE(res.success);
    CHECK(res.modified);
    CHECK(res.u(0) == doctest::Approx(0.5).epsilon(1e-9));
    CHECK(res.u(1) == doctest::Approx(0.0).epsilon(1e-9));
}

// =============================================================================
// CBF row helper
// =============================================================================

TEST_CASE("cbf_relative_degree_1 builds the affine row") {
    // ḣ = Lf + Lg·u ≥ −α h  →  (−Lg) u ≤ Lf + α h
    // Lg = (1, 2), Lf = 0.5, h = 1, α = 2 → A = (−1, −2), b = 0.5 + 2 = 2.5
    const auto cbf = cbf_relative_degree_1(ColVec{1.0, 2.0}, 0.5, 1.0, 2.0);
    CHECK(cbf.A(0, 0) == doctest::Approx(-1.0));
    CHECK(cbf.A(0, 1) == doctest::Approx(-2.0));
    CHECK(cbf.b(0) == doctest::Approx(2.5));
}

TEST_CASE("cbf_relative_degree_1 enforces barrier via project_affine") {
    // Scalar input: ẋ = u, h = 1 − x (safe for x ≤ 1). At x = 0.9, h = 0.1,
    // Lf = 0 (no drift), Lg = −1 (∂h/∂x · g = −1 · 1).
    // CBF: −α h ≤ ḣ = −u  ⇒  u ≤ α h. With α = 1, u ≤ 0.1.
    // Desired u_des = 1.0 must project to 0.1.
    constexpr double x = 0.9;
    constexpr double h = 1.0 - x;
    constexpr double Lf = 0.0;
    constexpr double Lg = -1.0; // ∂h/∂x * g
    constexpr double alpha = 1.0;

    const auto cbf = cbf_relative_degree_1(ColVec<1>{Lg}, Lf, h, alpha);
    const auto res = project_affine(ColVec{1.0}, cbf.A, cbf.b);
    REQUIRE(res.success);
    CHECK(res.u(0) == doctest::Approx(alpha * h).epsilon(1e-9));

    // Already safe: u_des = 0.05 < 0.1
    const auto res_safe = project_affine(ColVec{0.05}, cbf.A, cbf.b);
    REQUIRE(res_safe.success);
    CHECK_FALSE(res_safe.modified);
    CHECK(res_safe.u(0) == doctest::Approx(0.05).epsilon(1e-9));
}

TEST_CASE("cbf_relative_degree_1 is constexpr") {
    constexpr auto cbf = cbf_relative_degree_1(ColVec{-1.0}, 0.0, 0.1, 1.0);
    static_assert(cbf.A(0, 0) == 1.0); // −Lg = −(−1) = 1
    static_assert(cbf.b(0) - 0.1 < 1e-12 && cbf.b(0) - 0.1 > -1e-12);

    constexpr auto res = project_affine(ColVec{1.0}, cbf.A, cbf.b);
    static_assert(res.success);
    static_assert(res.u(0) - 0.1 < 1e-9 && res.u(0) - 0.1 > -1e-9);
}

TEST_CASE("cbf_relative_degree_2 builds the exponential CBF row") {
    // ḧ + (α₁ + α₂)ḣ + α₁α₂h ≥ 0, ḧ = Lf² + LgLf·u  →  (−LgLf) u ≤ Lf² + (α₁ + α₂)Lf + α₁α₂h
    // LgLf = (1, −2), Lf² = 0.5, Lf = −1, h = 2, α₁ = 2, α₂ = 3 → A = (−1, 2), b = 0.5 − 5 + 12 = 7.5
    constexpr auto cbf = cbf_relative_degree_2(ColVec{1.0, -2.0}, 0.5, -1.0, 2.0, 2.0, 3.0);
    static_assert(cbf.A(0, 0) == -1.0 && cbf.A(0, 1) == 2.0);
    static_assert(cbf.b(0) == 7.5);
}

TEST_CASE_TEMPLATE("cbf_relative_degree_2 holds a double integrator's position limit under a constant push", T, float, double) {
    // ẍ = u, x ≤ x_max: h = x_max − x, ḣ = L_f h = −v, ḧ = −u (L_f² h = 0, L_g L_f h = −1). The law
    // pushes toward the limit with u_des = 1 on every tick; the row u ≤ −(α₁ + α₂)·v + α₁α₂·h brakes
    // the cart onto it from rest. Exact ZOH of the double integrator at Ts.
    constexpr T             kTs = static_cast<T>(1e-3);
    constexpr T             kXmax = T{1};
    ActionGovernor<1, 1, T> governor;
    for (const auto& [alpha1, alpha2] : {std::pair{T{5}, T{5}}, std::pair{T{4}, T{8}}, std::pair{T{2}, T{20}}}) {
        CAPTURE(alpha1);
        CAPTURE(alpha2);
        T   x{0};
        T   v{0};
        T   top{0};
        int braked = 0;
        for (int k = 0; k < 10000; ++k) { // 10 s
            const auto row = cbf_relative_degree_2(ColVec{T{-1}}, T{0}, -v, kXmax - x, alpha1, alpha2);
            const auto res = governor.filter(ColVec{T{1}}, row.A, row.b);
            REQUIRE(res.success);
            const T u = res.u(0);
            braked += res.modified ? 1 : 0;
            x += (v * kTs) + (T{0.5} * u * kTs * kTs);
            v += u * kTs;
            top = damp::max(top, x);
        }
        CHECK(top <= kXmax);                              // never past the limit
        CHECK(x == doctest::Approx(kXmax).epsilon(1e-4)); // and at it, held there by the push
        CHECK(damp::abs(v) < static_cast<T>(1e-3));
        CHECK(braked > 8500); // the row cut the push from about 1 s on
    }

    // Far from the limit and at rest, the push passes unchanged.
    const auto free = cbf_relative_degree_2(ColVec{T{-1}}, T{0}, T{0}, T{1}, T{5}, T{5});
    CHECK_FALSE(project_affine(ColVec{T{1}}, free.A, free.b).modified);
}

TEST_CASE_TEMPLATE("cbf_relative_degree_2 needs the start inside ḣ + α₁·h ≥ 0", T, float, double) {
    // Moving toward the limit at v₀ = 2 from h₀ = 0.5, braked at α₂ = 1: α₁ ≥ v₀/h₀ = 4 keeps the
    // cart inside; at α₁ = 1 the row brakes too late, and the cart passes x_max by about 0.4.
    constexpr T kTs = static_cast<T>(1e-3);
    const auto  run = [&](T alpha1) {
        T x{0.5};
        T v{2};
        T top{x};
        for (int k = 0; k < 5000; ++k) {
            const auto row = cbf_relative_degree_2(ColVec{T{-1}}, T{0}, -v, T{1} - x, alpha1, T{1});
            const auto res = project_affine(ColVec{T{0}}, row.A, row.b);
            const T    u = res.u(0);
            x += (v * kTs) + (T{0.5} * u * kTs * kTs);
            v += u * kTs;
            top = damp::max(top, x);
        }
        return top;
    };
    CHECK(run(T{5}) <= T{1}); // ḣ + α₁h = −2 + 2.5 ≥ 0 at the start
    CHECK(run(T{1}) > T{1});  // ḣ + α₁h = −2 + 0.5 < 0: past the edge
}
