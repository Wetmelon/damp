// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <initializer_list>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/controllers/lqi.hpp"
#include "damp/controllers/lqr.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/design/riccati.hpp"
#include "damp/design/stability.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/eigen.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/matrix_traits.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"
#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;

// The Riccati solvers (care/dare, in namespace damp) are
// foundational: LQR, LQI, LQG and LQGI all stand on top of dare(), yet they had
// no direct test of their own. These tests validate by residual (plug the
// returned P back into the defining equation and check the residual is ~0) so
// they don't depend on a hand-derived closed-form solution, plus a cross-check
// that design::discrete_lqr's Riccati solution S matches dare() on the same
// system.
//
// @see "Optimal Control" (Anderson & Moore, 1990), §3.3 (CARE) and Ch. 4 (DARE).

TEST_SUITE("Riccati Solvers") {
    // ---- Continuous-time algebraic Riccati equation: AᵀP + PA − PBR⁻¹BᵀP + Q = 0 ----

    TEST_CASE("CARE scalar has known solution P = 1") {
        // a = 0, b = 1, q = 1, r = 1  ⇒  −P² + 1 = 0  ⇒  P = 1.
        constexpr Matrix A{{0.0}};
        constexpr Matrix B{{1.0}};
        constexpr Matrix Q{{1.0}};
        constexpr Matrix R{{1.0}};

        const auto P = care(A, B, Q, R);
        REQUIRE(P.has_value());
        CHECK(P.value()(0, 0) == doctest::Approx(1.0));
    }

    TEST_CASE("CARE residual is ~0 for a double integrator") {
        // Double integrator: position/velocity, acceleration input.
        constexpr Matrix A{{0.0, 1.0}, {0.0, 0.0}};
        constexpr Matrix B{{0.0}, {1.0}};
        constexpr auto   Q = Matrix<2, 2>::identity();
        constexpr auto   R = Matrix<1, 1>::identity(); // R = I ⇒ R⁻¹ = I, no inverse needed

        const auto P_opt = care(A, B, Q, R);
        REQUIRE(P_opt.has_value());
        const Matrix<2, 2>& P = P_opt.value();

        // Residual: AᵀP + PA − PB(R⁻¹)BᵀP + Q  (R⁻¹ = I)
        const Matrix<2, 2> residual = A.t() * P + P * A - P * B * B.t() * P + Q;
        CHECK(residual.norm() == doctest::Approx(0.0).epsilon(1e-6));

        // P of a CARE solution is symmetric positive definite.
        CHECK(P(0, 1) == doctest::Approx(P(1, 0)));
        CHECK(P(0, 0) > 0.0);
    }

    TEST_CASE("CARE is usable at compile time (constexpr)") {
        constexpr Matrix A{{0.0}};
        constexpr Matrix B{{1.0}};
        constexpr Matrix Q{{1.0}};
        constexpr Matrix R{{1.0}};
        constexpr auto   P = care(A, B, Q, R);
        static_assert(P.has_value(), "scalar CARE must converge at compile time");
    }

    TEST_CASE("CARE scalar cross-term has the stabilizing root") {
        // (X + N)² = Q with N = 1/2, Q = R = 1 ⇒ X = 1/2 (closed loop pole −1).
        // X = −3/2 also has a zero residual and an unstable closed loop.
        constexpr Matrix A{{0.0}};
        constexpr Matrix B{{1.0}};
        constexpr Matrix Q{{1.0}};
        constexpr Matrix R{{1.0}};
        constexpr Matrix N{{0.5}};
        const auto       P = care(A, B, Q, R, N);
        REQUIRE(P.has_value());
        CHECK(P.value()(0, 0) == doctest::Approx(0.5));
    }

    TEST_CASE("CARE tiny input weight matches the analytic double integrator") {
        // q1 = q2 = 1, r = 1e−8. Stabilizing root:
        //   p12 = √(q1 r),  p22 = √(r (q2 + 2 p12)),  p11 = p12 p22 / r.
        constexpr Matrix       A{{0.0, 1.0}, {0.0, 0.0}};
        constexpr Matrix       B{{0.0}, {1.0}};
        constexpr auto         Q = Matrix<2, 2>::identity();
        constexpr double       r = 1e-8;
        constexpr Matrix<1, 1> R{{r}};
        const auto             P = care(A, B, Q, R);
        REQUIRE(P.has_value());
        const double p12 = damp::sqrt(r);
        const double p22 = damp::sqrt(r * (1.0 + 2.0 * p12));
        const double p11 = p12 * p22 / r;
        CHECK(P.value()(0, 0) == doctest::Approx(p11).epsilon(1e-8));
        CHECK(P.value()(0, 1) == doctest::Approx(p12).epsilon(1e-8));
        CHECK(P.value()(1, 0) == doctest::Approx(p12).epsilon(1e-8));
        CHECK(P.value()(1, 1) == doctest::Approx(p22).epsilon(1e-8));
    }

    // CAREX cases from Benner, Laub, Mehrmann, SPC 95_23. Reference solutions are
    // scipy.linalg.solve_continuous_are (1.17, balanced). A returned X must also
    // have a small relative residual; CAREX #12 is refused because even the
    // balanced residual sits near 3×10⁻⁴, above the certificate.

    TEST_CASE("CARE CAREX 7 matches the balanced reference") {
        constexpr Matrix A{{1.0, 0.0}, {0.0, -2.0}};
        constexpr Matrix B{{1e-6}, {0.0}};
        constexpr Matrix Q{{1.0, 1.0}, {1.0, 1.0}};
        constexpr Matrix R{{1.0}};
        const auto       P = care(A, B, Q, R);
        REQUIRE(P.has_value());
        CHECK(P.value()(0, 0) == doctest::Approx(2e12).epsilon(1e-8));
        CHECK(P.value()(0, 1) == doctest::Approx(1.0 / 3.0).epsilon(1e-6));
        CHECK(P.value()(1, 1) == doctest::Approx(0.25).epsilon(1e-8));
    }

    TEST_CASE("CARE CAREX 9 matches the balanced reference") {
        constexpr Matrix A{{0.0, 1e6}, {0.0, 0.0}};
        constexpr Matrix B{{0.0}, {1.0}};
        constexpr auto   Q = Matrix<2, 2>::identity();
        constexpr Matrix R{{1.0}};
        const auto       P = care(A, B, Q, R);
        REQUIRE(P.has_value());
        const double s = damp::sqrt(2.0);
        CHECK(P.value()(0, 0) == doctest::Approx(s * 1e-3).epsilon(1e-6));
        CHECK(P.value()(0, 1) == doctest::Approx(1.0).epsilon(1e-8));
        CHECK(P.value()(1, 1) == doctest::Approx(s * 1e3).epsilon(1e-6));
    }

    TEST_CASE("CARE CAREX 13 matches the balanced reference") {
        constexpr Matrix A{{0.0, 0.4, 0.0, 0.0}, {0.0, 0.0, 0.345, 0.0}, {0.0, -5.24e5, -4.65e5, 2.62e5}, {0.0, 0.0, 0.0, -1e6}};
        constexpr Matrix B{{0.0}, {0.0}, {0.0}, {1e6}};
        Matrix<4, 4>     Q = Matrix<4, 4>::zeros();
        Q(0, 0) = 1.0;
        Q(2, 2) = 1.0;
        constexpr Matrix R{{1.0}};
        const auto       P = care(A, B, Q, R);
        REQUIRE(P.has_value());
        constexpr Matrix Xref{{7.38402467, 5.90476206, 3.99308234e-6, 1.00000000e-6}, {5.90476206, 7.15160630, 3.79969886e-6, 8.61234718e-7}, {3.99308234e-6, 3.79969886e-6, 1.04029358e-6, 1.80359619e-7}, {1.00000000e-6, 8.61234718e-7, 1.80359619e-7, 4.61875742e-8}};
        CHECK((P.value() - Xref).norm() / Xref.norm() < 1e-7);
    }

    TEST_CASE("CARE CAREX 14 stays near the identity with a tiny residual") {
        // Eigenvalues sit on the imaginary axis. The residual is flat, so X
        // agrees with SciPy to about 3×10⁻⁴; a false subspace used to return
        // a residual of 0.46.
        constexpr Matrix A{{-1e-6, 1.0, 0.0, 0.0}, {-1.0, -1e-6, 0.0, 0.0}, {0.0, 0.0, 1e-6, 1.0}, {0.0, 0.0, -1.0, 1e-6}};
        constexpr Matrix B{{1.0}, {1.0}, {1.0}, {1.0}};
        constexpr Matrix Q{{1, 1, 1, 1}, {1, 1, 1, 1}, {1, 1, 1, 1}, {1, 1, 1, 1}};
        constexpr Matrix R{{1.0}};
        const auto       P = care(A, B, Q, R);
        REQUIRE(P.has_value());
        const Matrix<4, 4> G = B * B.transpose();
        const auto         AtX = A.transpose() * P.value();
        const auto         XA = P.value() * A;
        const auto         XGX = P.value() * G * P.value();
        const auto         Res = AtX + XA - XGX + Q;
        const double       rel = Res.norm() / (AtX.norm() + XA.norm() + XGX.norm() + Q.norm());
        CHECK(rel < 1e-8);
        for (size_t i = 0; i < 4; ++i) {
            CHECK(P.value()(i, i) == doctest::Approx(1.0).epsilon(1e-3));
            for (size_t j = 0; j < 4; ++j) {
                if (i != j) {
                    CHECK(damp::abs(P.value()(i, j)) < 1e-2);
                }
            }
        }
    }

    TEST_CASE("float CARE succeeds on a double integrator") {
        constexpr Matrix A{{0.0f, 1.0f}, {0.0f, 0.0f}};
        constexpr Matrix B{{0.0f}, {1.0f}};
        constexpr auto   Q = Matrix<2, 2, float>::identity();
        constexpr auto   R = Matrix<1, 1, float>::identity();
        const auto       P = care(A, B, Q, R);
        REQUIRE(P.has_value());
        CHECK(P.value()(0, 0) == doctest::Approx(damp::sqrt(3.0f)).epsilon(1e-4));
        CHECK(P.value()(0, 1) == doctest::Approx(1.0f).epsilon(1e-4));
    }

    // A = V·diag(1, 2, 3)·10⁶·V and Q = V·diag(10⁻⁶, 1, 10⁶)·V share the eigenvectors of the
    // reflection V = M/3, so with B = I and R = 10⁶·I the equation decouples into three scalar
    // ones: xᵢ = r(λᵢ + √(λᵢ² + qᵢ/r)). Until the Schur form deflated by Ahues–Tisseur this
    // example came back with a residual the certificate refused; SciPy's solve_continuous_are
    // is off by 5e-4 relative here.
    TEST_CASE("CARE CAREX 12 matches its closed form") {
        constexpr Matrix<3, 3> A{{7000000.0 / 3.0, 2000000.0 / 3.0, 0.0}, {2000000.0 / 3.0, 6000000.0 / 3.0, -2000000.0 / 3.0}, {0.0, -2000000.0 / 3.0, 5000000.0 / 3.0}};
        constexpr auto         B = Matrix<3, 3>::identity();
        constexpr Matrix       M{{1.0, -2.0, -2.0}, {-2.0, 1.0, -2.0}, {-2.0, -2.0, 1.0}};
        Matrix<3, 3>           D = Matrix<3, 3>::zeros();
        D(0, 0) = 1e-6;
        D(1, 1) = 1.0;
        D(2, 2) = 1e6;
        const Matrix<3, 3> Q = (M * D * M) * (1.0 / 9.0);
        constexpr auto     R = Matrix<3, 3>::identity() * 1e6;
        const auto         X = care(A, B, Q, R);
        REQUIRE(X.has_value());
        const Matrix<3, 3> V = M * (1.0 / 3.0);
        Matrix<3, 3>       Xd = Matrix<3, 3>::zeros();
        const double       lam[3] = {1e6, 2e6, 3e6};
        const double       q[3] = {1e-6, 1.0, 1e6};
        for (size_t i = 0; i < 3; ++i) {
            Xd(i, i) = 1e6 * (lam[i] + std::sqrt((lam[i] * lam[i]) + (q[i] / 1e6)));
        }
        const Matrix<3, 3> exact = V * Xd * V;
        for (size_t i = 0; i < 3; ++i) {
            for (size_t j = 0; j < 3; ++j) {
                CHECK(std::fabs((*X)(i, j) - exact(i, j)) <= 1e-5 * 6e12);
            }
        }
    }

    // ---- Discrete-time algebraic Riccati equation ----
    // AᵀPA − P − AᵀPB(R + BᵀPB)⁻¹BᵀPA + Q = 0

    TEST_CASE("DARE residual is ~0 for a scalar system") {
        constexpr Matrix A{{1.0}};
        constexpr Matrix B{{1.0}};
        constexpr Matrix Q{{1.0}};
        constexpr Matrix R{{1.0}};

        const auto P_opt = dare(A, B, Q, R);
        REQUIRE(P_opt.has_value());
        const Matrix<1, 1>& P = P_opt.value();

        const Matrix<1, 1> S = R + B.t() * P * B; // scalar, positive
        const Matrix<1, 1> Sinv{{1.0 / S(0, 0)}};
        const Matrix<1, 1> residual = A.t() * P * A - P - A.t() * P * B * Sinv * B.t() * P * A + Q;
        CHECK(residual.norm() == doctest::Approx(0.0).epsilon(1e-6));
        CHECK(P(0, 0) > 0.0);
    }

    TEST_CASE("DARE residual is ~0 for a discretized double integrator") {
        // x[k+1] = A x[k] + B u[k], Ts = 0.1 s.
        constexpr Matrix A{{1.0, 0.1}, {0.0, 1.0}};
        constexpr Matrix B{{0.005}, {0.1}};
        constexpr auto   Q = Matrix<2, 2>::identity();
        constexpr auto   R = Matrix<1, 1>::identity();

        const auto P_opt = dare(A, B, Q, R);
        REQUIRE(P_opt.has_value());
        const Matrix<2, 2>& P = P_opt.value();

        const Matrix<1, 1> S = R + B.t() * P * B;
        const Matrix<1, 1> Sinv{{1.0 / S(0, 0)}};
        const Matrix<2, 2> residual = A.t() * P * A - P - A.t() * P * B * Sinv * B.t() * P * A + Q;
        CHECK(residual.norm() == doctest::Approx(0.0).epsilon(1e-6));

        // Symmetric, positive definite.
        CHECK(P(0, 1) == doctest::Approx(P(1, 0)));
        CHECK(P(0, 0) > 0.0);
    }

    TEST_CASE("DARE solution matches discrete_lqr's Riccati solution S") {
        // discrete_lqr solves the same DARE internally; its S field must agree
        // with calling design::dare directly on the same (A, B, Q, R).
        constexpr Matrix A{{1.0, 0.1}, {0.0, 1.0}};
        constexpr Matrix B{{0.005}, {0.1}};
        constexpr auto   Q = Matrix<2, 2>::identity();
        constexpr auto   R = Matrix<1, 1>::identity();

        const auto P_opt = dare(A, B, Q, R);
        REQUIRE(P_opt.has_value());

        const auto lqr = design::detail::discrete_lqr(A, B, Q, R);
        REQUIRE(lqr.success);

        const Matrix<2, 2> diff = P_opt.value() - lqr.S;
        CHECK(diff.norm() == doctest::Approx(0.0).epsilon(1e-6));
    }

    TEST_CASE("DARE is usable at compile time (constexpr)") {
        constexpr Matrix A{{1.0}};
        constexpr Matrix B{{1.0}};
        constexpr Matrix Q{{1.0}};
        constexpr Matrix R{{1.0}};
        constexpr auto   P = damp::dare(A, B, Q, R);
        static_assert(P.has_value(), "scalar DARE must converge at compile time");
    }

    TEST_CASE("float DARE succeeds on a simple discrete plant") {
        // Hard-coded 1e-12 tol fails float DARE; default_tol<float>() = 1e-6.
        constexpr Matrix A{{1.0f}};
        constexpr Matrix B{{1.0f}};
        constexpr Matrix Q{{1.0f}};
        constexpr Matrix R{{1.0f}};

        const auto P_opt = dare(A, B, Q, R);
        REQUIRE(P_opt.has_value());
        CHECK(P_opt.value()(0, 0) > 0.0f);
        CHECK(damp::isfinite(P_opt.value()(0, 0)));
    }

    TEST_CASE("float DARE succeeds on discretized double integrator") {
        constexpr Matrix A{{1.0f, 0.1f}, {0.0f, 1.0f}};
        constexpr Matrix B{{0.005f}, {0.1f}};
        constexpr auto   Q = Matrix<2, 2, float>::identity();
        constexpr auto   R = Matrix<1, 1, float>::identity();

        const auto P_opt = dare(A, B, Q, R);
        REQUIRE(P_opt.has_value());
        CHECK(P_opt.value()(0, 0) > 0.0f);
        CHECK(damp::isfinite(P_opt.value()(0, 0)));
        CHECK(damp::isfinite(P_opt.value()(1, 1)));
    }

    //! An inverted pendulum with its control dear: X is about R/‖B‖², up to 10¹⁶ times Q. The input's
    //! unit, its scale on B, and a cross term change nothing.
    TEST_CASE("float DARE on an unstable plant with a large R matches double") {
        const Matrix<2, 2> A{{1.0005, 0.01}, {0.1, 1.0005}};
        const Matrix<2, 2> Q = Matrix<2, 2>::identity();
        for (const double b : {1.0, 1e-2}) {
            const Matrix<2, 1> B{{5e-5 * b}, {1e-2 * b}};
            for (const double n : {0.0, 0.5}) {
                const Matrix<2, 1> N{{n}, {0.0}};
                for (double r = 1.0; r < 1e13; r *= 10.0) {
                    CAPTURE(b);
                    CAPTURE(n);
                    CAPTURE(r);
                    const auto X = dare(A, B, Q, Matrix{{r}}, N);
                    const auto Xf = dare(A.as<float>(), B.as<float>(), Q.as<float>(), Matrix{{static_cast<float>(r)}}, N.as<float>());
                    REQUIRE(X.has_value());
                    REQUIRE(Xf.has_value());
                    CHECK((Xf->as<double>() - *X).norm() <= 1e-4 * X->norm());
                }
            }
        }
    }
}

TEST_SUITE("DARE: Cross-Term N Support") {
    TEST_CASE("dare with zero cross-term N matches no-N variant") {
        // Verify that dare(A, B, Q, R, N={0}) produces same result as dare(A, B, Q, R)
        Matrix       A{{0.95, 0.1}, {0.0, 0.9}};
        Matrix       B{{0.1}, {0.1}};
        Matrix<2, 2> Q = Matrix<2, 2>::identity();
        Matrix       R = {{1.0}};
        Matrix<2, 1> N{};

        auto P_no_N = dare(A, B, Q, R);
        auto P_with_zero_N = dare(A, B, Q, R, N);

        CHECK(P_no_N.has_value());
        CHECK(P_with_zero_N.has_value());

        for (size_t i = 0; i < 2; ++i) {
            for (size_t j = 0; j < 2; ++j) {
                CHECK(doctest::Approx(P_no_N.value()(i, j)).epsilon(1e-10) == P_with_zero_N.value()(i, j));
            }
        }
    }

    TEST_CASE("dare with non-zero cross-term N produces valid result") {
        Matrix A = {{1.0}};
        Matrix B = {{1.0}};
        Matrix Q = {{1.0}};
        Matrix R = {{1.0}};
        Matrix N = {{0.1}};

        auto P_opt = dare(A, B, Q, R, N);
        auto P0 = dare(A, B, Q, R);
        REQUIRE(P_opt.has_value());
        REQUIRE(P0.has_value());

        double P = P_opt.value()(0, 0);
        CHECK(P > 0.0);
        // Non-zero N must change the solution
        CHECK(P != doctest::Approx(P0.value()(0, 0)));
    }

    TEST_CASE("dare rejects a cross term that makes the joint cost indefinite") {
        // Q − N R⁻¹ Nᵀ = 1 − 4 < 0 although Q and R are each positive definite.
        const Matrix<1, 1> A{{0.9}}, B{{1.0}}, Q{{1.0}}, R{{1.0}}, N{{2.0}};
        CHECK_FALSE(dare(A, B, Q, R, N).has_value());
    }
}

TEST_SUITE("DARE: stabilizing certificate") {
    TEST_CASE("Q = 0 with unstable A gives the minimum-energy solution, not X = 0") {
        // SDA sits at the non-stabilizing fixed point X = 0 (K = 0, closed-loop pole 2) and is
        // refused. The stabilizing solution is X = 3, which puts the pole at 1/2.
        const Matrix<1, 1> A{{2.0}}, B{{1.0}}, Q{{0.0}}, R{{1.0}};
        CHECK_FALSE(dare(A, B, Q, R, Matrix<1, 1>{}, DareMethod::SDA).has_value());
        for (const auto method : {DareMethod::Auto, DareMethod::QZ}) {
            const auto X = dare(A, B, Q, R, Matrix<1, 1>{}, method);
            REQUIRE(X.has_value());
            CHECK((*X)(0, 0) == doctest::Approx(3.0).epsilon(1e-14));
        }
        CHECK(design::detail::discrete_lqr(A, B, Q, R).K(0, 0) == doctest::Approx(1.5).epsilon(1e-14));
    }

    TEST_CASE("a uniformly tiny Q is judged like a unit one") {
        const Matrix<1, 1> A{{0.9}}, B{{1.0}}, R{{1.0}};
        CHECK(dare(A, B, Matrix{{1e-14}}, R).has_value());
        CHECK_FALSE(dare(A, B, Matrix{{-1e-14}}, R).has_value());
    }
}

TEST_SUITE("DARE: R=0 (Positive Semidefinite R)") {
    TEST_CASE("dare with R=0, scalar system (deadbeat)") {
        // A=1, B=1, Q=1, R=0 → X = A'XA + Q - A'XB(B'XB)⁻¹B'XA = X - X + 1 = 1
        Matrix A{{1.0}};
        Matrix B{{1.0}};
        Matrix Q{{1.0}};
        Matrix R{{0.0}};

        auto P = dare(A, B, Q, R);
        REQUIRE(P.has_value());
        CHECK(P.value()(0, 0) == doctest::Approx(1.0).epsilon(1e-10));
    }

    TEST_CASE("dare with R=0, 2x2 system") {
        // scipy: solve_discrete_are(A.T, B.T, Q, zeros(1,1))
        // A = [[0.9, 0.1],[0, 0.8]], B = [[0.1],[0.2]], Q = I, R = 0
        Matrix       A{{0.9, 0.1}, {0.0, 0.8}};
        Matrix       B{{0.1}, {0.2}};
        Matrix<2, 2> Q = Matrix<2, 2>::identity();
        Matrix       R{{0.0}};

        auto P = dare(A, B, Q, R);
        REQUIRE(P.has_value());
        // Verify DARE residual: A'PA - P - A'PB(B'PB)⁻¹B'PA + Q ≈ 0
        const auto& Pv = P.value();
        auto        BtP = B.transpose() * Pv;
        auto        BtPB = BtP * B;
        auto        BtPA = BtP * A;
        auto        residual = A.transpose() * Pv * A - Pv
                             - A.transpose() * Pv * B * (BtPA * (1.0 / BtPB(0, 0))) + Q;
        CHECK(residual.norm() < 1e-8);
    }

    TEST_CASE("dare with diagonal PSD R (partially singular)") {
        Matrix       A{{0.9, 0.1}, {0.0, 0.8}};
        Matrix       B{{1.0, 0.0}, {0.0, 1.0}};
        Matrix<2, 2> Q = Matrix<2, 2>::identity();
        Matrix       R{{1.0, 0.0}, {0.0, 0.0}};

        auto P = dare(A, B, Q, R);
        REQUIRE(P.has_value());
        // Verify symmetry and positive semidefiniteness
        auto Pv = P.value();
        CHECK(Pv(0, 1) == doctest::Approx(Pv(1, 0)).epsilon(1e-10));
        CHECK(Pv(0, 0) > 0.0);
        CHECK(Pv(1, 1) > 0.0);
    }

    TEST_CASE("DareMethod::SDA rejects R=0") {
        Matrix       A{{0.9, 0.1}, {0.0, 0.8}};
        Matrix       B{{0.1}, {0.2}};
        Matrix<2, 2> Q = Matrix<2, 2>::identity();
        Matrix       R{{0.0}};

        auto P = dare(A, B, Q, R, Matrix<2, 1>{}, DareMethod::SDA);
        CHECK_FALSE(P.has_value());
    }

    TEST_CASE("DareMethod::QZ succeeds for R=0") {
        Matrix       A{{0.9, 0.1}, {0.0, 0.8}};
        Matrix       B{{0.1}, {0.2}};
        Matrix<2, 2> Q = Matrix<2, 2>::identity();
        Matrix       R{{0.0}};

        auto P = dare(A, B, Q, R, Matrix<2, 1>{}, DareMethod::QZ);
        REQUIRE(P.has_value());
    }

    TEST_CASE("SDA and QZ agree for R>0") {
        Matrix       A{{0.9, 0.1}, {0.0, 0.8}};
        Matrix       B{{0.1}, {0.2}};
        Matrix<2, 2> Q = Matrix<2, 2>::identity();
        Matrix       R{{1.0}};

        auto P_sda = dare(A, B, Q, R, Matrix<2, 1>{}, DareMethod::SDA);
        auto P_qz = dare(A, B, Q, R, Matrix<2, 1>{}, DareMethod::QZ);

        REQUIRE(P_sda.has_value());
        REQUIRE(P_qz.has_value());

        for (size_t i = 0; i < 2; ++i) {
            for (size_t j = 0; j < 2; ++j) {
                CHECK(doctest::Approx(P_sda.value()(i, j)).epsilon(1e-8) == P_qz.value()(i, j));
            }
        }
    }

    TEST_CASE("dare with R>0 regression (SDA path unchanged)") {
        constexpr Matrix A{{0.9, 0.1}, {0.0, 0.8}};
        constexpr Matrix B{{0.1}, {0.2}};
        constexpr Matrix Q{{1.0, 0.0}, {0.0, 1.0}};
        constexpr Matrix R{{1.0}};

        constexpr auto P = dare(A, B, Q, R);
        static_assert(P.has_value());
        CHECK(doctest::Approx(P.value()(0, 0)).epsilon(1e-6) == 4.201439333611463);
        CHECK(doctest::Approx(P.value()(0, 1)).epsilon(1e-6) == 0.5954889098912259);
        CHECK(doctest::Approx(P.value()(1, 1)).epsilon(1e-6) == 2.543807455993601);
    }
}

namespace {

/** @brief stability::is_stabilizable on a discrete model of (A, B). */
template<size_t NX, size_t NU, typename T>
bool discrete_stabilizable(const Matrix<NX, NX, T>& A, const Matrix<NX, NU, T>& B) {
    StateSpace<NX, NU, 1, T> sys{};
    sys.A = A;
    sys.B = B;
    sys.Ts = T{1};
    return stability::is_stabilizable(sys);
}

} // namespace

TEST_SUITE("is_stabilizable") {
    TEST_CASE("one large-gain input does not hide the others (column scaling)") {
        // Double integrator in each of two axes. Input 0 drives axis 0 only, with a gain 10⁸
        // times input 1's, which drives axis 1 only. Scaling a column of B cannot change
        // stabilizability, so this pair is stabilizable whatever the gains.
        Matrix<4, 4> A = Matrix<4, 4>::identity();
        A(0, 1) = 1.0;
        A(2, 3) = 1.0;
        Matrix<4, 2> B{};
        B(1, 0) = 1.0e8;
        B(3, 1) = 1.0;
        CHECK(discrete_stabilizable(A, B));
        Matrix<4, 2> B_axis0_only{};
        B_axis0_only(1, 0) = 1.0e8;
        CHECK_FALSE(discrete_stabilizable(A, B_axis0_only)); // axis 1 has no input at all
    }

    TEST_CASE("a badly scaled change of coordinates does not change the verdict (balancing)") {
        // T = diag(1, 1e6, 1, 1e-4) mixes scales across A's rows the way a delay state copying an
        // accelerometer row does. Stabilizability is invariant under it.
        Matrix<4, 4> A = Matrix<4, 4>::identity();
        A(0, 1) = 1.0;
        A(2, 3) = 1.0;
        Matrix<4, 2> B{};
        B(1, 0) = 1.0;
        B(3, 1) = 1.0;
        const double s[4] = {1.0, 1.0e6, 1.0, 1.0e-4};
        Matrix<4, 4> As{};
        Matrix<4, 2> Bs{};
        for (size_t r = 0; r < 4; ++r) {
            for (size_t c = 0; c < 4; ++c) {
                As(r, c) = s[r] * A(r, c) / s[c];
            }
            for (size_t c = 0; c < 2; ++c) {
                Bs(r, c) = s[r] * B(r, c);
            }
        }
        CHECK(discrete_stabilizable(As, Bs));
        Matrix<4, 2> Bs_axis0{};
        Bs_axis0(1, 0) = Bs(1, 0);
        CHECK_FALSE(discrete_stabilizable(As, Bs_axis0)); // axis 1 still has no input
    }

    TEST_CASE_TEMPLATE("an accelerometer delay state next to an integrator disturbance: the dual is detectable", T, float, double) {
        // Mass-spring at 1 kHz with k/m = 1e5. A delay state copies the accelerometer row −k/m·x₁ + d one
        // sample late (entries of 1e5 next to rows of 1e-3); d is an integrator disturbance. Outputs: the
        // position and the delay state. Row scaling alone called the dual not detectable; the pair itself is
        // not stabilizable (d has no input) in either precision.
        const T         dt = static_cast<T>(1e-3);
        const T         km = static_cast<T>(1e5);
        Matrix<4, 4, T> A{};
        A(0, 0) = T{1};
        A(0, 1) = dt;
        A(1, 0) = -dt * km;
        A(1, 1) = T{1};
        A(1, 3) = dt;
        A(2, 0) = -km;
        A(2, 3) = T{1};
        A(3, 3) = T{1};
        Matrix<4, 1, T> B{};
        B(1, 0) = dt;
        Matrix<2, 4, T> C{};
        C(0, 0) = T{1};
        C(1, 2) = T{1};
        CHECK(discrete_stabilizable(Matrix<4, 4, T>(A.t()), Matrix<4, 2, T>(C.t())));
        CHECK_FALSE(discrete_stabilizable(A, B));
        A(3, 3) = T{0}; // without the disturbance the plant alone is stabilizable
        A(1, 3) = T{0};
        A(2, 3) = T{0};
        CHECK(discrete_stabilizable(A, B));
    }

    TEST_CASE_TEMPLATE("an undamped mode with no input is never skipped as stable", T, float, double) {
        // |λ| = 1 exactly; the computed magnitude lands on either side of 1 by roundoff. Within √eps of the
        // unit circle counts as unstable, so every angle gives the same verdict.
        for (int k = 1; k <= 20; ++k) {
            const T         th = static_cast<T>(0.05 * k);
            Matrix<3, 3, T> A{};
            A(0, 0) = damp::cos(th);
            A(0, 1) = -damp::sin(th);
            A(1, 0) = damp::sin(th);
            A(1, 1) = damp::cos(th);
            A(2, 2) = static_cast<T>(0.5);
            Matrix<3, 1, T> B{};
            B(2, 0) = T{1};
            CHECK_FALSE(discrete_stabilizable(A, B));
        }
    }

    TEST_CASE("a continuous model is judged against the imaginary axis, not the unit circle") {
        // A stable uncontrollable mode at s = −2 is stabilizable; an unstable one at s = +0.5 is not.
        // Read against the unit circle, both verdicts would flip.
        StateSpace<2, 1, 1> sys{};
        sys.B = Matrix{{0.0}, {1.0}};
        sys.A = Matrix{{-2.0, 0.0}, {0.0, -1.0}};
        CHECK(stability::is_stabilizable(sys));
        sys.A = Matrix{{0.5, 0.0}, {0.0, -1.0}};
        CHECK_FALSE(stability::is_stabilizable(sys));
        sys.A = Matrix{{0.0, 0.0}, {0.0, -0.5}}; // an uncontrollable integrator: on the axis
        CHECK_FALSE(stability::is_stabilizable(sys));
        sys.Ts = 0.1; // the same matrices as a discrete model: |λ| < 1 for all, stabilizable
        CHECK(stability::is_stabilizable(sys));
    }

    TEST_CASE("a mode with no input and no coupling is found whatever the roundoff in its eigenvalue") {
        // x₁ keeps its value (or grows) with no input; x₂, x₃ are random. The PBH row of x₁ is
        // [λ − a₁₁, 0, 0 | 0]: λ's roundoff, which a row scaled to unit size read as controllable in
        // about half the draws.
        std::uint32_t seed = 12345U;
        const auto    draw = [&seed]() {
            seed = (seed * 1664525U) + 1013904223U;
            return (static_cast<double>(seed >> 8U) / 16777216.0) - 0.5;
        };
        for (int k = 0; k < 200; ++k) {
            StateSpace<3, 1, 1> sys{};
            sys.A = Matrix<3, 3>{{0.0, 0.0, 0.0}, {draw(), draw(), draw()}, {draw(), draw(), draw()}};
            sys.B = Matrix<3, 1>{{0.0}, {draw()}, {draw()}};
            sys.Ts = 0.01;
            for (const double a11 : {1.0, 1.2}) {
                sys.A(0, 0) = a11;
                CHECK_FALSE(stability::is_stabilizable(sys));
            }
            sys.Ts = 0.0;
            for (const double a11 : {0.0, 0.3}) {
                sys.A(0, 0) = a11;
                CHECK_FALSE(stability::is_stabilizable(sys));
            }
        }
    }

    TEST_CASE_TEMPLATE("a plant sampled far faster than it moves stays stabilizable and designable", T, float, double) {
        // λI − A and B are O(h) next to |λ| = 1. Each PBH row with an entry besides λ − aᵣᵣ is
        // brought to its own unit size, so real entries this small still count.
        const T                h = std::is_same_v<T, float> ? static_cast<T>(1e-5) : static_cast<T>(1e-8);
        StateSpace<2, 1, 1, T> sys{};
        sys.A = Matrix<2, 2, T>{{T{1}, h}, {T{0}, T{1}}};
        sys.B = Matrix<2, 1, T>{{h * h / T{2}}, {h}};
        sys.Ts = h;
        CHECK(stability::is_stabilizable(sys));
        CHECK(design::detail::discrete_lqr(sys.A, sys.B, Matrix<2, 2, T>::identity(), Matrix<1, 1, T>{{T{1}}}).success);
    }
}

TEST_SUITE("DARE stabilizability certificate") {
    TEST_CASE("an uncontrollable mode on the unit circle is refused after the solve") {
        // Axis 1 is a double integrator with no input; Q does not weight it, so a
        // Riccati fixed point exists with that mode left at z = 1 in A − BK. The
        // closed-loop PBH test must still refuse the pair.
        Matrix<4, 4> A = Matrix<4, 4>::identity();
        A(0, 1) = 0.1;
        A(2, 3) = 0.1;
        Matrix<4, 1> B{};
        B(1, 0) = 0.1;
        Matrix<4, 4> Q{};
        Q(0, 0) = 1.0;
        Q(1, 1) = 1.0;
        CHECK_FALSE(dare(A, B, Q, Matrix{{1.0}}).has_value());
        CHECK_FALSE(dare(A, B, Matrix<4, 4>::identity(), Matrix{{1.0}}).has_value());

        // An uncontrollable but stable mode is fine.
        Matrix<4, 4> A_stable = A;
        A_stable(2, 2) = 0.5;
        A_stable(3, 3) = 0.5;
        CHECK(dare(A_stable, B, Matrix<4, 4>::identity(), Matrix{{1.0}}).has_value());
    }
}

namespace {
// Chain of five unit masses on springs (10 states), forward-Euler at 10 ms; forces on
// the end masses, their positions measured. Lightly damped, so every open-loop pole
// sits near the unit circle — the costly case for the design-time checks.
constexpr StateSpace<10, 2, 2> mass_chain() {
    StateSpace<10, 2, 2> s{};
    const double         Ts = 0.01;
    const double         k = 50.0;
    for (size_t i = 0; i < 10; ++i) {
        s.A(i, i) = 1.0;
    }
    for (size_t m = 0; m < 5; ++m) {
        s.A(2 * m, (2 * m) + 1) = Ts;
        double kk = 0.0;
        if (m > 0) {
            s.A((2 * m) + 1, 2 * (m - 1)) += Ts * k;
            kk += k;
        }
        if (m + 1 < 5) {
            s.A((2 * m) + 1, 2 * (m + 1)) += Ts * k;
            kk += k;
        }
        s.A((2 * m) + 1, 2 * m) -= Ts * kk;
        s.A((2 * m) + 1, (2 * m) + 1) -= Ts * 0.2;
    }
    s.B(1, 0) = Ts;
    s.B(9, 1) = Ts;
    s.C(0, 0) = 1.0;
    s.C(1, 8) = 1.0;
    s.Ts = Ts;
    return s;
}
} // namespace

TEST_CASE("10-state LQI and steady-state Kalman designs fit a 2^26 constexpr budget on GCC") {
    // Tripwire for -fconstexpr-ops-limit=67108864 (2^26, set in Tuprules.lua for GCC): both
    // must stay designable at compile time.
    constexpr auto sys = mass_chain();
    // A stiff integrator weight on ∫e: the budget tripwire needs a well-separated closed loop.
    constexpr auto lqi = design::state_feedback(sys, design::LQRCost{.Q = Matrix<10, 10>::identity(), .R = Matrix<2, 2>::identity()}, design::IntegralAction{.Q = Matrix<2, 2>::identity() * (1.0 / (0.01 * 0.01))});
    static_assert(lqi.success);
    constexpr StateSpace noisy{.A = sys.A, .B = sys.B, .C = sys.C, .G = Matrix<10, 10>::identity(), .H = Matrix<2, 2>::identity(), .Ts = sys.Ts};
    constexpr auto       kf = design::kalman(noisy, design::KalmanNoise{.Q = Matrix<10, 10>::identity() * 1e-4, .R = Matrix<2, 2>::identity() * 1e-2});
    static_assert(kf.success);
    CHECK(lqi.success);
    CHECK(kf.success);
}

TEST_SUITE("DARE scale invariance") {
    // Scaling Q and R together scales X and leaves K unchanged. A stop test with an absolute
    // floor (tol · max(1, ‖X‖)) declared a covariance-sized X (‖X‖ ≪ 1) converged after one
    // iteration and returned a gain five orders of magnitude off.
    TEST_CASE_TEMPLATE("a solution far below unit size converges to the same gain", T, float, double) {
        Matrix<4, 4, T> A = Matrix<4, 4, T>::identity();
        A(0, 1) = static_cast<T>(1e-3);
        A(2, 3) = static_cast<T>(1e-3);
        Matrix<4, 2, T> B{};
        B(1, 0) = static_cast<T>(1e-3);
        B(3, 1) = static_cast<T>(1e-3);
        const Matrix<4, 4, T> Q0 = Matrix<4, 4, T>::identity();
        const Matrix<2, 2, T> R0 = Matrix<2, 2, T>::identity() * static_cast<T>(0.1);
        const auto            X0 = dare(A, B, Q0, R0);
        REQUIRE(X0.has_value());
        const auto K0 = design::detail::lqr_gain(A, B, *X0, R0);
        REQUIRE(K0.has_value());
        const T    scale = std::is_same_v<T, float> ? static_cast<T>(1e-8) : static_cast<T>(1e-16);
        const auto X = dare(A, B, Matrix<4, 4, T>(Q0 * scale), Matrix<2, 2, T>(R0 * scale));
        REQUIRE(X.has_value());
        const auto K = design::detail::lqr_gain(A, B, *X, Matrix<2, 2, T>(R0 * scale));
        REQUIRE(K.has_value());
        for (size_t r = 0; r < 2; ++r) {
            for (size_t c = 0; c < 4; ++c) {
                CHECK((*K)(r, c) == doctest::Approx((*K0)(r, c)).epsilon(static_cast<double>(T{100} * damp::sqrt(eps<T>()))));
            }
        }
        CHECK(X->norm() / scale == doctest::Approx(X0->norm()).epsilon(1e-6));
    }

    TEST_CASE("a float design does not depend on the unit of position") {
        // Double integrator at 1 kHz with position in units s times smaller: the eigenvalues are the
        // same, the unbalanced ‖A − BK‖_F grows with s. A certificate scaled by it refused s ≥ 3e6.
        const auto design_at = [](float s) {
            const float               Ts = 1e-3F;
            const Matrix<2, 2, float> A{{1.0F, s * Ts}, {0.0F, 1.0F}};
            const Matrix<2, 1, float> B{{s * Ts * Ts / 2.0F}, {Ts}};
            const Matrix<2, 2, float> Q{{1.0F / (s * s), 0.0F}, {0.0F, 0.01F}};
            return design::detail::discrete_lqr(A, B, Q, Matrix{{1.0F}});
        };
        const auto ref = design_at(1.0F);
        REQUIRE(ref.success);
        const float ref_mag = damp::max(ref.e[0].abs(), ref.e[1].abs());
        for (const float s : {1e3F, 1e6F, 3e6F, 1e7F}) {
            const auto res = design_at(s);
            REQUIRE(res.success);
            CHECK(damp::max(res.e[0].abs(), res.e[1].abs()) == doctest::Approx(ref_mag).epsilon(1e-5));
        }
    }
}

TEST_SUITE("real Schur block swap") {
    // A standardized quasi-triangular window: P×P block (eigenvalue re or re ± i·im), Q×Q
    // block at re + gap, coupling of size beta.
    template<size_t P, size_t Q>
    Matrix<P + Q, P + Q> window(double re, double gap, double im, double beta, double skew, unsigned& seed) {
        auto rnd = [&seed]() {
            seed = (seed * 1103515245U) + 12345U;
            return (static_cast<double>((seed >> 8) & 0xFFFFU) / 32768.0) - 1.0;
        };
        Matrix<P + Q, P + Q> W{};
        const auto           put = [&W](size_t o, double r, double i, double k) {
            W(o, o) = r;
            W(o + 1, o + 1) = r;
            W(o, o + 1) = i * k;
            W(o + 1, o) = -i / k;
        };
        if constexpr (P == 2) {
            put(0, re, im, skew);
        } else {
            W(0, 0) = re;
        }
        if constexpr (Q == 2) {
            put(P, re + gap, im, 1.0 / skew);
        } else {
            W(P, P) = re + gap;
        }
        for (size_t r = 0; r < P; ++r) {
            for (size_t c = P; c < P + Q; ++c) {
                W(r, c) = beta * rnd();
            }
        }
        return W;
    }

    // An accepted swap is an orthogonal similarity that puts the Q block first, stores the
    // vanished block as exact zeros and leaves standardized 2×2 blocks; a refused one leaves
    // the form and the Schur vectors as they were.
    template<size_t P, size_t Q>
    void check_swaps() {
        constexpr size_t S = P + Q;
        unsigned         seed = 99U;
        int              accepted = 0;
        for (int trial = 0; trial < 400; ++trial) {
            const double gap = std::pow(10.0, -static_cast<double>(trial % 13));
            const double beta = std::pow(10.0, static_cast<double>(trial % 7));
            const double skew = std::pow(10.0, static_cast<double>((trial % 5) - 2));
            const auto   T0 = window<P, Q>(0.3, gap, 0.8, beta, skew, seed);
            auto         Tm = T0;
            auto         Z = Matrix<S, S>::identity();
            if (!mat::detail::swap_schur_blocks<P, Q>(Tm, Z, 0)) {
                for (size_t r = 0; r < S; ++r) {
                    for (size_t c = 0; c < S; ++c) {
                        CHECK(Tm(r, c) == T0(r, c));
                        CHECK(Z(r, c) == (r == c ? 1.0 : 0.0));
                    }
                }
                continue;
            }
            ++accepted;
            double tmax = 0.0;
            for (size_t r = 0; r < S; ++r) {
                for (size_t c = 0; c < S; ++c) {
                    tmax = std::max(tmax, std::fabs(T0(r, c)));
                }
            }
            const Matrix<S, S> back = Z * Tm * Z.transpose();
            const Matrix<S, S> ztz = Z.transpose() * Z;
            for (size_t r = 0; r < S; ++r) {
                for (size_t c = 0; c < S; ++c) {
                    CHECK(std::fabs(back(r, c) - T0(r, c)) <= 100.0 * damp::eps<double>() * tmax);
                    CHECK(std::fabs(ztz(r, c) - (r == c ? 1.0 : 0.0)) <= 100.0 * damp::eps<double>());
                }
            }
            for (size_t r = Q; r < S; ++r) {
                for (size_t c = 0; c < Q; ++c) {
                    CHECK(Tm(r, c) == 0.0);
                }
            }
            CHECK(Tm(0, 0) == doctest::Approx(0.3 + gap).epsilon(1e-9)); // the Q block now leads
            if constexpr (Q == 2) {
                CHECK(Tm(0, 0) == Tm(1, 1));
                CHECK(Tm(0, 1) * Tm(1, 0) < 0.0);
            }
            if constexpr (P == 2) {
                CHECK(Tm(Q, Q) == Tm(Q + 1, Q + 1));
                CHECK(Tm(Q, Q + 1) * Tm(Q + 1, Q) < 0.0);
            }
        }
        CHECK(accepted > 300);
    }

    TEST_CASE("1×1 with 1×1") {
        check_swaps<1, 1>();
    }
    TEST_CASE("1×1 with 2×2") {
        check_swaps<1, 2>();
    }
    TEST_CASE("2×2 with 1×1") {
        check_swaps<2, 1>();
    }
    TEST_CASE("2×2 with 2×2") {
        check_swaps<2, 2>();
    }

    // A window that is not block upper triangular has no swap: the similarity built from the
    // Sylvester solution leaves the old coupling in the block that should vanish. The weak
    // stability test refuses it instead of storing a zero over it.
    TEST_CASE("a swap that would not leave a Schur form is refused and changes nothing") {
        unsigned seed = 5U;
        auto     T0 = window<2, 2>(0.3, 0.5, 0.8, 1.0, 1.0, seed);
        T0(2, 0) = 1e-3; // not a Schur form
        auto Tm = T0;
        auto Z = Matrix<4, 4>::identity();
        CHECK_FALSE(mat::detail::swap_schur_blocks<2, 2>(Tm, Z, 0));
        for (size_t r = 0; r < 4; ++r) {
            for (size_t c = 0; c < 4; ++c) {
                CHECK(Tm(r, c) == T0(r, c));
            }
        }
    }

    // The block test once used max(scale, 1) as its scale, an absolute floor: a complex pair
    // with entries of 1e-20 read as two 1×1 blocks. It is now relative to the block.
    TEST_CASE("a 2×2 block is recognized at any scale") {
        for (const double s : {1e-20, 1.0, 1e20}) {
            Matrix<3, 3> T{};
            T(0, 0) = s * 0.5;
            T(0, 1) = s * 2.0;
            T(1, 0) = -s * 0.5;
            T(1, 1) = s * 0.5;
            T(2, 2) = -s;
            T(0, 2) = s;
            CHECK(mat::detail::schur_subdiagonal(T, 0));
            CHECK_FALSE(mat::detail::schur_subdiagonal(T, 1));
        }
    }
}

TEST_SUITE("Riccati refusals") {
    TEST_CASE("a controllable unit-circle mode that Q does not see is refused, not deployed") {
        // A = 1, B = 1, Q = 0: the maximal DARE solution X = 0 leaves the pole at z = 1.
        const auto scalar = design::detail::discrete_lqr(Matrix{{1.0}}, Matrix{{1.0}}, Matrix{{0.0}}, Matrix{{1.0}});
        CHECK_FALSE(scalar.success);
        CHECK(scalar.status == design::DesignStatus::bad_weights);
        // A position loop that weights only velocity: position is never regulated.
        const Matrix A{{1.0, 0.1}, {0.0, 1.0}};
        const Matrix B{{0.005}, {0.1}};
        const Matrix Q_vel{{0.0, 0.0}, {0.0, 1.0}};
        const auto   vel = design::detail::discrete_lqr(A, B, Q_vel, Matrix{{1.0}});
        CHECK_FALSE(vel.success);
        CHECK(vel.status == design::DesignStatus::bad_weights);
        CHECK_FALSE(vel.is_stable());
        // The continuous analogue gets the same status.
        const auto cont = design::detail::continuous_lqr(Matrix{{0.0, 1.0}, {0.0, 0.0}}, Matrix{{0.0}, {1.0}}, Q_vel, Matrix{{1.0}});
        CHECK_FALSE(cont.success);
        CHECK(cont.status == design::DesignStatus::bad_weights);
        // Weighting position as well designs normally.
        CHECK(design::detail::discrete_lqr(A, B, Matrix<2, 2>::identity(), Matrix{{1.0}}).success);
    }

    TEST_CASE("the velocity-only loop is refused in any coordinates, not only where its pole lands on the boundary") {
        // The same problem in z = T·x: the maximal solution's pole at z = 1 is computed 2.4e-15 inside
        // the circle (s = −5e-8 for the CARE), beyond the n·ε band. The cost's dual PBH test refuses it.
        const double h = 0.01;
        const Matrix T{{1.0, 2.0}, {0.4, 1.0}};
        const auto   Ti = mat::solve(T, Matrix<2, 2>::identity());
        REQUIRE(Ti.has_value());
        const Matrix       Q0{{0.0, 0.0}, {0.0, 1.0}};
        const Matrix<2, 2> Q = (Ti->t() * Q0) * (*Ti);
        const Matrix<2, 2> Qs = (Q + Q.t()) * 0.5;
        const Matrix<2, 2> Ad = (T * Matrix<2, 2>{{1.0, h}, {0.0, 1.0}}) * (*Ti);
        const Matrix<2, 1> Bd = T * Matrix<2, 1>{{h * h / 2.0}, {h}};
        const auto         disc = design::detail::discrete_lqr(Ad, Bd, Qs, Matrix{{1.0}});
        CHECK_FALSE(disc.success);
        CHECK(disc.status == design::DesignStatus::bad_weights);
        const Matrix<2, 2> Ac = (T * Matrix{{0.0, 1.0}, {0.0, 0.0}}) * (*Ti);
        const Matrix<2, 1> Bc = T * Matrix{{0.0}, {1.0}};
        const auto         cont = design::detail::continuous_lqr(Ac, Bc, Qs, Matrix{{1.0}});
        CHECK_FALSE(cont.success);
        CHECK(cont.status == design::DesignStatus::bad_weights);

        // The CARE's boundary pole is a defective double root of the Hamiltonian: in these
        // coordinates it lands at s = −2.05e-8, 1.3× outside √ε·‖D⁻¹(A − BK)D‖_F, and the position
        // gain comes out 2e-8. The continuous PBH band is 4√ε·‖·‖, so the dual PBH test still runs.
        const Matrix T2{{0.79911688464871933, 0.4482679214500308}, {0.4648456983561382, 0.53133651872453869}};
        const auto   T2i = mat::solve(T2, Matrix<2, 2>::identity());
        REQUIRE(T2i.has_value());
        const Matrix<2, 2> Q2 = (T2i->t() * Q0) * (*T2i);
        const auto         rotated = design::detail::continuous_lqr(
            (T2 * Matrix{{0.0, 1.0}, {0.0, 0.0}}) * (*T2i), T2 * Matrix{{0.0}, {1.0}}, (Q2 + Q2.t()) * 0.5, Matrix{{1.0}}
        );
        CHECK_FALSE(rotated.success);
        CHECK(rotated.status == design::DesignStatus::bad_weights);
    }

    TEST_CASE_TEMPLATE("a decoupled state with a small input gain is stabilizable whatever its unit", T, float, double) {
        // x₁⁺ = x₁ + b·u, x₂⁺ = 0.5·x₂ + u: controllable for every b ≠ 0, and a new unit for x₁ changes
        // only b. Each PBH row is brought to its own unit size, so b counts at any scale.
        StateSpace<2, 1, 1, T> sys{};
        sys.A = Matrix<2, 2, T>{{T{1}, T{0}}, {T{0}, T{0.5}}};
        sys.Ts = static_cast<T>(0.01);
        for (const double b : {1e-5, 1e-6, 3e-7, 1e-12, 1e-14}) {
            if (std::is_same_v<T, float> && b < 1e-7) {
                continue;
            }
            sys.B = Matrix<2, 1, T>{{static_cast<T>(b)}, {T{1}}};
            CHECK(stability::is_stabilizable(sys));
        }
        sys.B = Matrix<2, 1, T>{{static_cast<T>(1e-5)}, {T{1}}};
        CHECK(design::detail::discrete_lqr(sys.A, sys.B, Matrix<2, 2, T>::identity(), Matrix<1, 1, T>{{T{1}}}).success);
    }

    TEST_CASE_TEMPLATE("a triple integrator whose Q does not see position is bad weights at any sample time", T, float, double) {
        // (A, B) is controllable. The triple eigenvalue at z = 1 is computed only to O(∛ε), outside
        // the √ε boundary band in some builds, but the position row of the dual (Aᵀ, Q) has no entry
        // besides a₁₁ = 1, which makes z = 1 an unseen eigenvalue exactly.
        for (const double hd : {0.1, 0.05, 0.01, 0.005, 0.001}) {
            const T               h = static_cast<T>(hd);
            const Matrix<3, 3, T> A{{T{1}, h, h * h / T{2}}, {T{0}, T{1}, h}, {T{0}, T{0}, T{1}}};
            const Matrix<3, 1, T> B{{h * h * h / T{6}}, {h * h / T{2}}, {h}};
            const Matrix<3, 3, T> Q{{T{0}, T{0}, T{0}}, {T{0}, T{1}, T{0}}, {T{0}, T{0}, static_cast<T>(0.1)}};
            const auto            r = design::detail::discrete_lqr(A, B, Q, Matrix<1, 1, T>{{T{1}}});
            CAPTURE(hd);
            CHECK_FALSE(r.success);
            CHECK(r.status == design::DesignStatus::bad_weights);
        }
    }

    TEST_CASE_TEMPLATE("an output-weighted cost with feedthrough is accepted (Q − N R⁻¹ Nᵀ = 0)", T, float, double) {
        // z = C x + D u with D invertible: Q = CᵀC, N = CᵀD, R = DᵀD. The joint weight is PSD by
        // construction and its Schur complement cancels to roundoff, so the PSD shift scales with Q.
        for (int k = 0; k < 40; ++k) {
            const double          th = 0.157 * static_cast<double>(k);
            const Matrix<1, 2, T> C{{static_cast<T>(damp::cos(th) * (1.0 + (0.1 * k))), static_cast<T>(damp::sin(th))}};
            const Matrix<1, 1, T> D{{static_cast<T>(0.3 + (0.05 * k))}};
            const Matrix<2, 2, T> Q = C.t() * C;
            const Matrix<2, 1, T> N = C.t() * D;
            const Matrix<1, 1, T> R = D.t() * D;
            const Matrix<2, 1, T> B{{T{1}}, {T{0.5}}};
            const Matrix<2, 1, T> BDinv = B * (T{1} / D(0, 0));
            const Matrix<2, 2, T> Ad = (Matrix<2, 2, T>::identity() * T{0.5}) + (BDinv * C); // A − B R⁻¹ Nᵀ = 0.5·I
            const Matrix<2, 2, T> Ac = (Matrix<2, 2, T>::identity() * T{-0.5}) + (BDinv * C);
            CAPTURE(k);
            CHECK(design::detail::discrete_lqr(Ad, B, Q, R, N).success);
            CHECK(design::detail::continuous_lqr(Ac, B, Q, R, N).success);
            const Matrix<2, 1, T> N_over = N * static_cast<T>(1.01); // 1% past PSD: still refused
            CHECK(design::detail::discrete_lqr(Ad, B, Q, R, N_over).status == design::DesignStatus::bad_weights);
            // Zero dynamics with a boundary mode (A − B R⁻¹ Nᵀ = diag(1, 0.5), or diag(0, −0.5)): z
            // does not see it, so no stabilizing solution exists. The roundoff left in Q − N R⁻¹ Nᵀ
            // and A − B R⁻¹ Nᵀ read as a weight and a coupling, giving success with a pole 3e-8
            // inside, or not_stabilizable / not_converged.
            const Matrix<2, 2, T> Ad_b = Matrix<2, 2, T>{{T{1}, T{0}}, {T{0}, T{0.5}}} + (BDinv * C);
            const Matrix<2, 2, T> Ac_b = Matrix<2, 2, T>{{T{0}, T{0}}, {T{0}, T{-0.5}}} + (BDinv * C);
            CHECK(design::detail::discrete_lqr(Ad_b, B, Q, R, N).status == design::DesignStatus::bad_weights);
            CHECK(design::detail::continuous_lqr(Ac_b, B, Q, R, N).status == design::DesignStatus::bad_weights);
        }
    }

    TEST_CASE("an unweighted integrator gets the same status in either domain, A = 0 included") {
        // Continuous A = 0 makes the boundary band √ε·‖A‖ zero, with the eigenvalue exactly on it.
        const auto cont = design::detail::continuous_lqr(Matrix{{0.0}}, Matrix{{1.0}}, Matrix{{0.0}}, Matrix{{1.0}});
        const auto disc = design::detail::discrete_lqr(Matrix{{1.0}}, Matrix{{1.0}}, Matrix{{0.0}}, Matrix{{1.0}});
        CHECK(cont.status == design::DesignStatus::bad_weights);
        CHECK(disc.status == design::DesignStatus::bad_weights);
        const auto cont2 = design::detail::continuous_lqr(Matrix<2, 2>{}, Matrix<2, 2>::identity(), Matrix{{1.0, 0.0}, {0.0, 0.0}}, Matrix<2, 2>::identity());
        CHECK(cont2.status == design::DesignStatus::bad_weights);
    }

    TEST_CASE("a controllable integrator that Q does not see is bad weights whatever the roundoff in its eigenvalue") {
        // x₁ integrates x₂, x₃ and the input (z = 1, or s = 0) and feeds nothing back; Q weights only
        // x₂ and x₃. In the dual (Aᵀ, Q) the PBH row of x₁ is [λ − a₁₁, 0, 0 | 0, 0, 0]: λ's roundoff,
        // which a row scaled to unit size read as seen, giving not_stabilizable or not_converged in
        // most draws.
        std::uint32_t seed = 54321U;
        const auto    draw = [&seed]() {
            seed = (seed * 1664525U) + 1013904223U;
            return (static_cast<double>(seed >> 8U) / 16777216.0) - 0.5;
        };
        const Matrix Q{{0.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
        for (int k = 0; k < 100; ++k) {
            Matrix<3, 3>       A{{1.0, draw(), draw()}, {0.0, draw(), draw()}, {0.0, draw(), draw()}};
            const Matrix<3, 1> B{{draw()}, {draw()}, {draw()}};
            CHECK(design::detail::discrete_lqr(A, B, Q, Matrix{{1.0}}).status == design::DesignStatus::bad_weights);
            A(0, 0) = 0.0;
            CHECK(design::detail::continuous_lqr(A, B, Q, Matrix{{1.0}}).status == design::DesignStatus::bad_weights);
        }
    }

    TEST_CASE_TEMPLATE("design::state_feedback takes a singular R on a discrete or sampled plant, and a continuous gain refuses it (#485)", T, float, double) {
        using enum design::DesignStatus;
        using test::runtime_inf;
        using test::runtime_nan;
        using test::within_ulps;
        const auto m = [](double v) { return Matrix{{static_cast<T>(v)}}; };
        // Cheap control on a scalar plant is deadbeat: S = Q, K = A/B, the pole at 0.
        const auto disc = design::detail::discrete_lqr(m(0.95), m(2.0), m(1.0), m(0.0));
        REQUIRE(disc.status == ok);
        CHECK(within_ulps(disc.K(0, 0), static_cast<T>(0.475), 8));
        CHECK(within_ulps(disc.S(0, 0), T{1}, 8));
        CHECK(static_cast<double>(damp::abs(disc.e[0])) <= 16.0 * static_cast<double>(eps<T>()));
        const StateSpace scalar{.A = m(0.95), .B = m(2.0), .C = m(1.0), .Ts = static_cast<T>(0.1)};
        const auto       law = design::state_feedback(scalar, design::LQRCost{.Q = T{1}, .R = T{0}});
        REQUIRE(law.status == ok);
        CHECK(within_ulps(law.K(0, 0), static_cast<T>(0.475), 8));

        // A double integrator, discrete and sampled: R = 0 against the double design at R = 10⁻¹², the
        // limit it converges to.
        const double                 h = 0.1;
        const StateSpace<2, 1, 1, T> di_c{.A = Matrix<2, 2, T>{{T{0}, T{1}}, {T{0}, T{0}}}, .B = Matrix<2, 1, T>{{T{0}}, {T{1}}}, .C = Matrix<1, 2, T>{{T{1}, T{0}}}};
        const StateSpace<2, 1, 1>    di_c_ref{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
        const StateSpace<2, 1, 1, T> di_d{.A = Matrix<2, 2, T>{{T{1}, static_cast<T>(h)}, {T{0}, T{1}}}, .B = Matrix<2, 1, T>{{static_cast<T>(h * h / 2)}, {static_cast<T>(h)}}, .C = Matrix<1, 2, T>{{T{1}, T{0}}}, .Ts = static_cast<T>(h)};
        const StateSpace<2, 1, 1>    di_d_ref{.A = Matrix{{1.0, h}, {0.0, 1.0}}, .B = Matrix{{h * h / 2}, {h}}, .C = Matrix{{1.0, 0.0}}, .Ts = h};
        const auto                   cheap = design::LQRCost{.Q = Matrix<2, 2, T>::identity(), .R = T{0}};
        const auto                   near = design::LQRCost{.Q = Matrix<2, 2>::identity(), .R = 1e-12};
        const double                 tol = std::is_same_v<T, float> ? 1e-4 : 1e-8;
        const auto                   close = [tol](const auto& got, const auto& ref) {
            REQUIRE(got.status == ok);
            REQUIRE(ref.status == ok);
            for (size_t j = 0; j < 2; ++j) {
                CAPTURE(j);
                CHECK(std::abs(static_cast<double>(got.K(0, j)) - ref.K(0, j)) <= tol * ref.K.norm());
            }
            CHECK(got.is_stable());
        };
        close(design::state_feedback(di_d, cheap), design::state_feedback(di_d_ref, near));
        close(design::state_feedback(di_c, static_cast<T>(h), cheap), design::state_feedback(di_c_ref, h, near));
        // With integrators, and with an input delay that the sampled cost spreads over two periods.
        CHECK(design::state_feedback(di_d, cheap, design::IntegralAction{.Q = T{1}}).status == ok);
        CHECK(design::state_feedback(di_c, static_cast<T>(h), cheap, design::InputDelay<2>{static_cast<T>(0.15)}).is_stable());

        // The gain alone of a continuous plant divides by R.
        CHECK(design::state_feedback(di_c, cheap).status == bad_weights);
        CHECK(design::detail::continuous_lqr(m(-1.0), m(1.0), m(1.0), m(0.0)).status == bad_weights);
        // An indefinite R, one that is not finite, and an input neither R nor the plant feels are refused on
        // every route: the sampled cost's R_d would be positive definite at a small negative R.
        for (const T r : {static_cast<T>(-1e-4), runtime_nan<T>(), runtime_inf<T>()}) {
            CAPTURE(static_cast<double>(r));
            const auto bad = design::LQRCost{.Q = Matrix<2, 2, T>::identity(), .R = r};
            CHECK(design::state_feedback(di_d, bad).status == bad_weights);
            CHECK(design::state_feedback(di_c, static_cast<T>(h), bad).status == bad_weights);
            CHECK(design::state_feedback(di_c, static_cast<T>(h), bad, design::InputDelay<2>{static_cast<T>(0.15)}).status == bad_weights);
            CHECK(design::state_feedback(di_c, bad).status == bad_weights);
        }
        CHECK(design::detail::discrete_lqr(m(0.95), m(1.0), m(1.0), m(-1.0)).status == bad_weights);
        const StateSpace<2, 2, 1, T> dead{.A = di_d.A, .B = Matrix<2, 2, T>{{static_cast<T>(h * h / 2), T{0}}, {static_cast<T>(h), T{0}}}, .C = di_d.C, .Ts = static_cast<T>(h)};
        CHECK(design::state_feedback(dead, design::LQRCost{.Q = Matrix<2, 2, T>::identity(), .R = Matrix<2, 2, T>{}}).status == bad_weights);
        // dare() itself keeps R ≥ 0 for the estimator dual.
        CHECK(dare(m(0.95), m(1.0), m(1.0), m(0.0)).has_value());
    }

    TEST_CASE("CARE refuses an indefinite joint cost, as the DARE does") {
        // Q − N R⁻¹ Nᵀ = 1 − 4 = −3.
        const auto stable = design::detail::continuous_lqr(Matrix{{-1.0}}, Matrix{{1.0}}, Matrix{{1.0}}, Matrix{{1.0}}, Matrix{{2.0}});
        CHECK(stable.status == design::DesignStatus::bad_weights);
        const auto unstable = design::detail::continuous_lqr(Matrix{{0.5}}, Matrix{{1.0}}, Matrix{{1.0}}, Matrix{{1.0}}, Matrix{{2.0}});
        CHECK(unstable.status == design::DesignStatus::bad_weights);
        const auto disc = design::detail::discrete_lqr(Matrix{{0.5}}, Matrix{{1.0}}, Matrix{{1.0}}, Matrix{{1.0}}, Matrix{{2.0}});
        CHECK(disc.status == design::DesignStatus::bad_weights);
    }

    TEST_CASE("CARE and DARE give the same status for an uncontrollable marginal mode") {
        const auto cont = design::detail::continuous_lqr(Matrix{{0.0}}, Matrix{{0.0}}, Matrix{{1.0}}, Matrix{{1.0}});
        const auto disc = design::detail::discrete_lqr(Matrix{{1.0}}, Matrix{{0.0}}, Matrix{{1.0}}, Matrix{{1.0}});
        CHECK(cont.status == design::DesignStatus::not_stabilizable);
        CHECK(disc.status == design::DesignStatus::not_stabilizable);
    }

    TEST_CASE("a singular R with a cross term it does not cover is refused as bad weights") {
        const auto sol = damp::detail::solve_dare(Matrix{{0.5}}, Matrix{{1.0}}, Matrix{{1.0}}, Matrix{{0.0}}, Matrix{{0.5}}, DareMethod::Auto);
        CHECK(sol.status == design::DesignStatus::bad_weights);
    }

    TEST_CASE("a failed LQR design is not reported stable") {
        // The unstable mode z = 1.2 has no input.
        const auto res = design::detail::discrete_lqr(Matrix{{1.2, 0.0}, {0.0, 0.5}}, Matrix{{0.0}, {1.0}}, Matrix<2, 2>::identity(), Matrix{{1.0}});
        CHECK(res.status == design::DesignStatus::not_stabilizable);
        CHECK_FALSE(res.is_stable());
    }
}

TEST_SUITE("DARE: singular R and A, by QZ") {
    // z = Cx + Du with two inputs that act alike on z (D of rank 1): R = DᵀD is singular and
    // N = CᵀD is not zero. X is the cost, so the joint weight scaled by s gives s·X.
    TEST_CASE_TEMPLATE("a singular R with the cross term of an output cost, at any scale", T, float, double) {
        const Matrix<2, 2, T> A{{T(1.25), T(0.5)}, {T(-0.25), T(0.75)}};
        const Matrix<2, 2, T> B{{T(0.5), T(0)}, {T(1), T(0.25)}};
        const Matrix<2, 2, T> C{{T(2), T(1)}, {T(0), T(1)}};
        const Matrix<2, 2, T> D{{T(1), T(2)}, {T(0), T(0)}};
        const Matrix<2, 2, T> Q = C.t() * C;
        const Matrix<2, 2, T> R = D.t() * D;
        const Matrix<2, 2, T> N = C.t() * D;
        const auto            X = dare(A, B, Q, R, N);
        REQUIRE(X.has_value());
        for (const double s : {1e-6, 1e6}) {
            const T    k = static_cast<T>(s);
            const auto Xs = dare(A, B, Matrix<2, 2, T>(Q * k), Matrix<2, 2, T>(R * k), Matrix<2, 2, T>(N * k));
            REQUIRE(Xs.has_value());
            CHECK(static_cast<double>(Matrix<2, 2, T>(*Xs - (*X * k)).norm()) <= 1e3 * static_cast<double>(eps<T>() * Xs->norm()));
        }
        // N past what Q and R cover makes the cost indefinite.
        CHECK(damp::detail::solve_dare(A, B, Q, R, Matrix<2, 2, T>(N * T(1.5)), DareMethod::Auto).status == design::DesignStatus::bad_weights);
    }

    TEST_CASE_TEMPLATE("a singular R that leaves no solution is bad weights, and its well-posed neighbours solve (#494)", T, float, double) {
        const auto status = []<size_t NU>(T Ts, const Matrix<2, NU>& B, const Matrix<2, 2>& Q, const Matrix<NU, NU>& R) {
            const Matrix<2, 2, T> A{{T{1}, Ts}, {T{0}, T{1}}};
            const auto            sol = damp::detail::solve_dare(A, damp::as<T>(B), damp::as<T>(Q), damp::as<T>(R), Matrix<2, NU, T>{}, DareMethod::Auto);
            return sol.status;
        };
        using enum design::DesignStatus;
        const auto I = Matrix<2, 2>::identity();
        const auto none = Matrix<2, 2>{};
        const T    h = static_cast<T>(0.1);
        // An input neither R nor the plant feels: R + BᵀXB is singular at every X.
        CHECK(status(h, Matrix<2, 2>{{0.0, 0.0}, {0.1, 0.0}}, I, diag(1.0, 0.0)) == bad_weights);
        CHECK(status(h, Matrix<2, 2>{{0.005, 0.01}, {0.1, 0.2}}, I, none) == bad_weights); // two inputs that push alike
        CHECK(status(h, Matrix<2, 2>{{0.0, 0.0}, {0.1, 0.0}}, I, diag(0.0, 1.0)) == ok);   // the dead input weighted
        CHECK(status(h, Matrix<2, 2>{{0.005, 0.01}, {0.1, 0.2}}, I, diag(1.0, 0.0)) == ok);
        CHECK(status(h, Matrix<2, 2>{{0.005, 0.0}, {0.1, 1e-6}}, I, none) == ok); // a weak input in other units
        // The double integrator's sampling zero at z = −1, which a cost on the position alone misses: the
        // float solve returned a closed-loop pole there as a success at 7 ms.
        for (const double Ts : {1.0, 0.1, 0.02, 0.007, 0.003, 0.0003}) {
            CAPTURE(Ts);
            const Matrix B{{0.5 * Ts * Ts}, {Ts}};
            const Matrix zero{{0.0}};
            CHECK(status(static_cast<T>(Ts), B, diag(1.0, 0.0), zero) == bad_weights);
            CHECK(status(static_cast<T>(Ts), B, diag(0.0, 1.0), zero) == bad_weights); // the zero at z = 1: the position unseen
            CHECK(status(static_cast<T>(Ts), B, diag(1.0, 0.01), zero) == ok);
            CHECK(status(static_cast<T>(Ts), B, diag(1.0, 0.0), Matrix{{1e-3 * Ts * Ts}}) == ok); // R > 0
        }
        // Not stabilizable comes first.
        CHECK(damp::detail::solve_dare(Matrix<2, 2, T>{{T{2}, T{0}}, {T{0}, T{0.5}}}, Matrix<2, 1, T>{{T{0}}, {T{0}}}, I.as<T>(), Matrix<1, 1, T>{}, Matrix<2, 1, T>{}, DareMethod::Auto).status == not_stabilizable);
    }

    TEST_CASE("a deadbeat design at compile time: a delay chain with R = 0") {
        // x₁ = the input two samples late, weighted alone: X counts the samples left to pay for.
        constexpr Matrix A{{0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}, {0.0, 0.0, 0.0}};
        constexpr Matrix B{{0.0}, {0.0}, {1.0}};
        constexpr Matrix Q{{1.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
        constexpr auto   X = dare(A, B, Q, Matrix{{0.0}});
        static_assert(X.has_value());
        static_assert((*X - Matrix<3, 3>::identity()).norm() < 1e-13);
    }
}

TEST_SUITE("DARE: QZ with a slow closed loop") {
    TEST_CASE_TEMPLATE("QZ matches SDA with a slow closed loop", T, float, double) {
        // Double integrator at 100 Hz: ρ(A − BK) ≈ 0.99.
        const Matrix<2, 2, T> A{{T{1}, static_cast<T>(0.01)}, {T{0}, T{1}}};
        const Matrix<2, 1, T> B{{static_cast<T>(5e-5)}, {static_cast<T>(0.01)}};
        const Matrix<2, 2, T> Q = Matrix<2, 2, T>::identity();
        for (const double r : {1.0, 1e-2, 1e-4}) {
            const Matrix<1, 1, T> R{{static_cast<T>(r)}};
            const auto            qz = dare(A, B, Q, R, Matrix<2, 1, T>{}, DareMethod::QZ);
            const auto            sda = dare(A, B, Q, R, Matrix<2, 1, T>{}, DareMethod::SDA);
            REQUIRE(qz.has_value());
            REQUIRE(sda.has_value());
            const T tol = std::is_same_v<T, float> ? static_cast<T>(1e-3) : static_cast<T>(1e-10);
            CHECK(static_cast<double>((*qz - *sda).norm()) <= static_cast<double>(tol * sda->norm()));
        }
        // A singular R takes the same path.
        CHECK(dare(A, B, Q, Matrix<1, 1, T>{{T{0}}}).has_value());
    }

    TEST_CASE("a Kalman filter with one noise-free sensor and a slowly observed state designs") {
        // A = diag(1, 0.5), both states measured, process noise on the random walk only (H = [1; 0]):
        // R_eff = H R Hᵀ is singular, so the filter DARE takes the QZ path.
        for (const double q : {1e-4, 1e-6}) {
            const StateSpace sys{
                .A = Matrix{{1.0, 0.0}, {0.0, 0.5}},
                .B = Matrix{{1.0}, {0.0}},
                .C = Matrix<2, 2>::identity(),
                .G = Matrix<2, 2>::identity(),
                .H = Matrix{{1.0}, {0.0}},
                .Ts = 1.0,
            };
            const auto kf = design::kalman(sys, design::KalmanNoise{.Q = Matrix<2, 2>{{q, 0.0}, {0.0, 1.0}}, .R = Matrix{{1.0}}});
            CHECK(kf.success);
        }
    }
}

TEST_SUITE("reorder_schur at any scale") {
    template<typename T>
    void check_reorder_scales(std::initializer_list<double> scales) {
        for (const double sd : scales) {
            const T s = static_cast<T>(sd);
            CAPTURE(sd);
            // Two 1×1 blocks: the swap's rotation norm √(b² + (c − a)²) overflowed past √max and
            // vanished below √min, and the swap was refused.
            Matrix<2, 2, T> T2{{s, s}, {T(0), -s}};
            Matrix<2, 2, T> Z2 = Matrix<2, 2, T>::identity();
            CHECK(mat::detail::reorder_schur(T2, Z2, [](const damp::complex<T>& l) { return l.real() < T{0}; }) == 1);
            CHECK(static_cast<double>(T2(0, 0) / s) == doctest::Approx(-1.0).epsilon(1e-6));
            CHECK(static_cast<double>(T2(1, 1) / s) == doctest::Approx(1.0).epsilon(1e-6));
            CHECK(T2(1, 0) == T{0});
            // A complex pair ahead of a stable real eigenvalue: the standardization and the 2×2
            // swap run on entries of the matrix's own scale.
            Matrix<3, 3, T> T3{{s, T(2) * s, s}, {T(-3) * s, T(1.5) * s, s}, {T(0), T(0), -s}};
            Matrix<3, 3, T> Z3 = Matrix<3, 3, T>::identity();
            CHECK(mat::detail::reorder_schur(T3, Z3, [](const damp::complex<T>& l) { return l.real() < T{0}; }) == 1);
            CHECK(static_cast<double>(T3(0, 0) / s) == doctest::Approx(-1.0).epsilon(1e-5));
            CHECK(static_cast<double>((T3(1, 1) + T3(2, 2)) / s) == doctest::Approx(2.5).epsilon(1e-5));
            CHECK(T3(1, 0) == T{0});
            CHECK(T3(2, 0) == T{0});
        }
    }

    TEST_CASE("float, from 1e-30 to 1e30") {
        check_reorder_scales<float>({1e-30, 1e-20, 1.0, 1e20, 1e30});
    }

    TEST_CASE("double, from 1e-300 to 1e300") {
        check_reorder_scales<double>({1e-300, 1e-160, 1.0, 1e160, 1e300});
    }
}

// The integral of a cost or of process noise over one period, ∫₀^Ts e^{Fᵀτ} S e^{Fτ} dτ, and e^{F·Ts}
// beside it. The inputs are dyadic, so one reference serves float and double: the series of a much
// smaller step, doubled, in 70-digit decimal arithmetic (SciPy's quad_vec agrees to its own 1e-13).
TEST_SUITE("van_loan: the integral and the exponential by their series") {
    using design::detail::van_loan;
    using design::detail::van_loan_integral;
    using test::runtime_inf;
    using test::runtime_nan;
    using test::within_ulps;

    TEST_CASE("the series' cap: the first count whose remainder is under ε/2 of ‖W‖") {
        static_assert(design::detail::van_loan_terms<float>() == 10);
        static_assert(design::detail::van_loan_terms<double>() == 17);
        static_assert(design::detail::van_loan_terms<float>(6) == 16); // and past the first term of a chain's far end, 10
        static_assert(design::detail::van_loan_terms<double>(6) == 23);
    }

    TEST_CASE_TEMPLATE("a dense F, over several doublings", T, float, double) {
        const auto F = Matrix{{-0.5, 1.0, 0.25}, {-2.0, -0.25, 1.0}, {0.5, 0.0, -1.0}}.as<T>();
        const auto S = Matrix{{2.0, 0.5, 0.0}, {0.5, 1.0, -0.25}, {0.0, -0.25, 4.0}}.as<T>();
        const auto r = van_loan(F, S, T{1.5});
        REQUIRE(r.has_value());
        const Matrix W{{1.5401623560507887, 0.010222469126770294, 0.31909016491666964}, {0.010222469126770294, 1.2303568103845244, 0.64990499386337131}, {0.31909016491666964, 0.64990499386337131, 2.3674527239487748}};
        const Matrix Phi{{-0.24536559801780491, 0.40212677065973235, 0.36614408962346129}, {-0.640799758575755, -0.18569735103879925, 0.075219205172313022}, {0.078473048272083928, 0.16345378274370967, 0.32997648468494978}};
        CHECK(within_ulps(r->W, W.as<T>()));
        CHECK(within_ulps(r->Phi, Phi.as<T>()));
    }

    TEST_CASE_TEMPLATE("slow modes beside a fast stable one keep every digit", T, float, double) {
        // A motor's electrical pole, 4096 1/s, under a 31 ms period. Nine doublings of e^{Fh} itself
        // would cost the slow modes 2⁹·ε.
        const auto F = Matrix{{0.0, 1.0, 0.0}, {0.0, -0.5, 8.0}, {0.0, -16.0, -4096.0}}.as<T>();
        const auto S = damp::as<T>(diag(1.0, 0.25, 0.0625));
        const auto r = van_loan(F, S, T{0.03125});
        REQUIRE(r.has_value());
        const Matrix W{{0.03125, 0.00048559397784591284, 9.3376198976305475e-07}, {0.00048559397784591284, 0.0076944152828056292, 1.488086314349005e-05}, {9.3376198976305475e-07, 1.488086314349005e-05, 7.6583456319307148e-06}};
        const Matrix Phi{{1.0, 0.030992262819240834, 6.0062712697830597e-05}, {0.0, 0.98354286518721434, 0.0019212313436125614}, {0.0, -0.0038424626872251228, -7.5057834413281674e-06}};
        CHECK(within_ulps(r->W, W.as<T>()));
        CHECK(within_ulps(r->Phi, Phi.as<T>()));
        CHECK(within_ulps(r->W(1, 1), static_cast<T>(W(1, 1)), T{16}));
        CHECK(within_ulps(r->W(2, 2), static_cast<T>(W(2, 2)), T{16}));
    }

    TEST_CASE_TEMPLATE("an unstable F", T, float, double) {
        const auto r = van_loan(Matrix{{0.0, 1.0}, {16.0, 0.5}}.as<T>(), damp::as<T>(diag(1.0, 0.5)), T{0.5});
        REQUIRE(r.has_value());
        CHECK(within_ulps(r->W, Matrix{{16.408518283684405, 4.7145254218863686}, {4.7145254218863686, 1.4213835517659981}}.as<T>()));
        CHECK(within_ulps(r->Phi, Matrix{{4.0217966715375075, 1.0296008215913919}, {16.47361314546227, 4.5365970823332038}}.as<T>()));
    }

    TEST_CASE_TEMPLATE("a nilpotent F keeps every entry, at any period", T, float, double) {
        // Three integrators under white noise on the last: Wᵢⱼ is a power of Ts from 1 to 5, 10²⁰ and
        // more apart at the short period. A stop on the norm of a term would leave the small ones 0.
        const Matrix<3, 3, T> F{{T{0}, T{0}, T{0}}, {T{1}, T{0}, T{0}}, {T{0}, T{1}, T{0}}}; // Aᵀ
        const auto            S = damp::as<T>(diag(0.0, 0.0, 1.0));
        for (const T h : {T{0.5}, T{0.0078125}, T{7.62939453125e-06}}) {
            CAPTURE(h);
            const auto r = van_loan(F, S, h);
            REQUIRE(r.has_value());
            const T h2 = h * h;
            CHECK(within_ulps(r->W(0, 0), h2 * h2 * h / T{20}));
            CHECK(within_ulps(r->W(0, 1), h2 * h2 / T{8}));
            CHECK(within_ulps(r->W(0, 2), h2 * h / T{6}));
            CHECK(within_ulps(r->W(1, 1), h2 * h / T{3}));
            CHECK(within_ulps(r->W(1, 2), h2 / T{2}));
            CHECK(within_ulps(r->W(2, 2), h));
            CHECK(within_ulps(r->Phi(2, 0), h2 / T{2}));
            CHECK(within_ulps(r->Phi(1, 0), h));
            CHECK(r->Phi(0, 1) == T{0});
        }
    }

    TEST_CASE("the far end of a chain of six lags has every digit in float") {
        // Its first term is the series' tenth, where the count that converges ‖W‖ ends: W₀₀ was 26 % off.
        Matrix<6, 6> A{};
        for (size_t i = 0; i < 6; ++i) {
            A(i, i) = -0.125;
            if (i < 5) {
                A(i, i + 1) = 0.125;
            }
        }
        const Matrix<6, 6> S = Matrix<6, 6>::diagonal({0.0, 0.0, 0.0, 0.0, 0.0, 1.0});
        const auto         W = van_loan_integral(Matrix<6, 6, float>(damp::as<float>(A).t()), damp::as<float>(S), 1.0F);
        const auto         want = van_loan_integral(Matrix<6, 6>(A.t()), S, 1.0);
        REQUIRE(W.has_value());
        REQUIRE(want.has_value());
        for (size_t i = 0; i < 6; ++i) {
            CHECK(within_ulps((*W)(i, i), static_cast<float>((*want)(i, i))));
        }
    }

    TEST_CASE("in float, slow modes mixed with a fast one keep their digits (#778)") {
        // Modes at 24,576 and 3 1/s and an integrator, in mixed states. Each entry of F holds the fast mode, whose
        // rounding the fourteen doublings doubled in the slow ones: W and Phi were off by 500 and 270 ulps.
        const Matrix V{{1.0, 1.0, 0.0}, {-1.0, 1.0, 1.0}, {0.0, 1.0, 2.0}};
        const Matrix Vi{{1.0, -2.0, 1.0}, {2.0, 2.0, -1.0}, {-1.0, -1.0, 2.0}};
        REQUIRE(Matrix<3, 3>(V * Vi) == Matrix<3, 3>(Matrix<3, 3>::identity() * 3.0));
        const Matrix<3, 3> F = V * Matrix<3, 3>::diagonal({-8192.0, -1.0, 0.0}) * Vi; // 3 times the modes, exact in float
        const Matrix<3, 3> S = Matrix<3, 3>::diagonal({1.0, 0.25, 0.0625});
        const auto         r = van_loan(damp::as<float>(F), damp::as<float>(S), 0.25F);
        const auto         want = van_loan(F, S, 0.25);
        REQUIRE(r.has_value());
        REQUIRE(want.has_value());
        CHECK(within_ulps(r->W, want->W.as<float>(), 1.0F));
        CHECK(within_ulps(r->Phi, want->Phi.as<float>(), 1.0F));
        CHECK(want->Phi(0, 0) == doctest::Approx(2.0 / 3.0 * std::exp(-0.75)).epsilon(1e-10)); // V·e^{ΛTs}·V⁻¹, the integrator's share 0 there
    }

    TEST_CASE("in float, a result past float's range is refused where double holds it") {
        volatile float rate = 60.0F; // e^{120}/120 = 1.1e50
        CHECK_FALSE(van_loan(Matrix<1, 1, float>{{static_cast<float>(rate)}}, Matrix<1, 1, float>{{1.0F}}, 1.0F).has_value());
        CHECK(van_loan(Matrix<1, 1>{{static_cast<double>(rate)}}, Matrix{{1.0}}, 1.0).has_value());
    }

    TEST_CASE_TEMPLATE("F = 0 and S = 0", T, float, double) {
        const auto S = Matrix{{2.0, 0.5}, {0.5, 1.0}}.as<T>();
        const auto held = van_loan(Matrix<2, 2, T>{}, S, T{0.25});
        REQUIRE(held.has_value());
        CHECK(within_ulps(held->W, Matrix<2, 2, T>(S * T{0.25}), T{1}));
        CHECK(held->Phi == Matrix<2, 2, T>::identity());

        const auto free = van_loan(Matrix{{0.0, 1.0}, {16.0, 0.5}}.as<T>(), Matrix<2, 2, T>{}, T{0.5});
        REQUIRE(free.has_value());
        CHECK(free->W == Matrix<2, 2, T>{});
        CHECK(within_ulps(free->Phi(0, 0), static_cast<T>(4.0217966715375075)));
    }

    TEST_CASE_TEMPLATE("one state: W = (e^{2fTs} − 1)/(2f)", T, float, double) {
        for (const double f : {-64.0, -1.0, 0.0009765625, 2.0}) {
            CAPTURE(f);
            const auto r = van_loan(Matrix<1, 1, T>{{static_cast<T>(f)}}, Matrix<1, 1, T>{{T{3}}}, T{0.5});
            REQUIRE(r.has_value());
            CHECK(within_ulps(r->W(0, 0), static_cast<T>(3.0 * std::expm1(f) / (2.0 * f)), T{16}));
            CHECK(within_ulps(r->Phi(0, 0), static_cast<T>(std::exp(0.5 * f)), T{4}, T{1}));
        }
    }

    TEST_CASE_TEMPLATE("S at any scale, and its symmetric part alone", T, float, double) {
        const auto F = Matrix{{0.0, 1.0}, {-4.0, -0.5}}.as<T>();
        const auto S = Matrix{{2.0, 0.5}, {0.5, 1.0}}.as<T>();
        const auto W = van_loan_integral(F, S, T{1}).value();
        const T    big = damp::is_same_v<T, float> ? static_cast<T>(1.2676506002282294e30) : static_cast<T>(1.0715086071862673e301); // 2¹⁰⁰, 2¹⁰⁰⁰
        for (const T c : {big, T{1} / big}) {
            const auto scaled = van_loan_integral(F, Matrix<2, 2, T>(S * c), T{1});
            REQUIRE(scaled.has_value());
            CHECK(within_ulps(Matrix<2, 2, T>(*scaled * (T{1} / c)), W));
        }
        const auto skewed = van_loan_integral(F, Matrix{{2.0, 0.75}, {0.25, 1.0}}.as<T>(), T{1});
        REQUIRE(skewed.has_value());
        CHECK(within_ulps(*skewed, W));
        CHECK((*skewed)(0, 1) == (*skewed)(1, 0));
    }

    TEST_CASE_TEMPLATE("an overflow over the period or a non-finite input is refused", T, float, double) {
        volatile T rate = T{1000};
        const auto I = Matrix<2, 2, T>::identity();
        const auto fast = Matrix<2, 2, T>(I * static_cast<T>(rate));
        CHECK_FALSE(van_loan(fast, I, T{1}).has_value());
        CHECK_FALSE(van_loan(fast, Matrix<2, 2, T>{}, T{1}).has_value()); // S = 0, but e^{F·Ts} overflows
        CHECK(van_loan(Matrix<2, 2, T>(fast * T{-1}), I, T{1}).has_value());
        for (const T bad : {runtime_nan<T>(), runtime_inf<T>()}) {
            Matrix<2, 2, T> M = I;
            M(0, 1) = bad;
            CHECK_FALSE(van_loan(M, I, T{1}).has_value());
            CHECK_FALSE(van_loan(I, M, T{1}).has_value());
            CHECK_FALSE(van_loan(I, I, bad).has_value());
        }
    }

    TEST_CASE("constant evaluation, whose products skip zeros, agrees with run time") {
        constexpr auto F = Matrix{{0.0, 1.0, 0.0}, {0.0, -0.5, 8.0}, {0.0, -16.0, -4096.0}}.as<float>();
        constexpr auto S = diag(1.0, 0.25, 0.0625).as<float>();
        constexpr auto at_compile_time = van_loan(F, S, 0.03125f).value();
        volatile float Ts = 0.03125f;
        const auto     at_run_time = van_loan(F, S, static_cast<float>(Ts)).value();
        CHECK(within_ulps(at_compile_time.W, at_run_time.W));
        CHECK(within_ulps(at_compile_time.Phi, at_run_time.Phi));
    }
}

namespace {
/** @brief Every pole of @p got beside one of @p want, to 64 ulps of @p scale (the closed loop's norm). */
template<size_t N, typename T>
void check_poles(const damp::array<damp::complex<T>, N>& got, const damp::array<damp::complex<T>, N>& want, T scale) {
    damp::array<bool, N> used{};
    for (size_t i = 0; i < N; ++i) {
        size_t best = N;
        for (size_t j = 0; j < N; ++j) {
            if (!used[j] && (best == N || (got[i] - want[j]).abs() < (got[i] - want[best]).abs())) {
                best = j;
            }
        }
        used[best] = true;
        CAPTURE(i);
        CHECK((got[i] - want[best]).abs() <= T{64} * eps<T>() * scale);
    }
}
} // namespace

TEST_SUITE("the poles a design reports are its closed loop's") {
    // discrete_lqr and continuous_lqr report the eigenvalues their certificate computed, of A − BK with
    // the residual's K; closed_loop_poles computes them again from the K the result ships.

    TEST_CASE_TEMPLATE("axes that do not couple leave exact zeros in the gain, whichever solver answers (#507)", T, float, double) {
        const auto plant = StateSpace{
            .A = Matrix{{0.0, 1.0, 0.0, 0.0}, {4.0, -0.4, 0.0, 0.0}, {0.0, 0.0, 0.0, 1.0}, {0.0, 0.0, 9.0, -0.6}},
            .B = Matrix{{0.0, 0.0}, {1.0, 0.0}, {0.0, 0.0}, {0.0, 1.0}},
            .C = Matrix<4, 4>::identity(),
        }
                               .as<T>();
        const auto I4 = Matrix<4, 4, T>::identity();
        const auto I2 = Matrix<2, 2, T>::identity();
        const auto decoupled = [](const Matrix<2, 4, T>& K) {
            return K(0, 2) == T{0} && K(0, 3) == T{0} && K(1, 0) == T{0} && K(1, 1) == T{0} && K(0, 0) != T{0} && K(1, 3) != T{0};
        };
        const auto unweighted = design::state_feedback(plant, static_cast<T>(0.001), design::LQRCost<4, 2, T>{.Q = Matrix<4, 4, T>{}, .R = I2}); // SDA stops at X = 0, QZ answers
        REQUIRE(unweighted.success);
        CHECK(decoupled(unweighted.K));
        const auto continuous = design::state_feedback(plant, design::LQRCost<4, 2, T>{.Q = I4, .R = I2});
        REQUIRE(continuous.success);
        CHECK(decoupled(continuous.K));

        //! A weight that couples the axes couples the gain: only what nothing connects is 0.
        auto Q = I4;
        Q(0, 2) = Q(2, 0) = static_cast<T>(0.5);
        const auto X = dare(discretize(plant, static_cast<T>(0.01))->A, discretize(plant, static_cast<T>(0.01))->B, Q, I2, Matrix<4, 2, T>{}, DareMethod::QZ);
        REQUIRE(X.has_value());
        CHECK((*X)(1, 3) != T{0});
    }

    TEST_CASE_TEMPLATE("discrete and continuous LQR, and a placed gain", T, float, double) {
        const auto A = Matrix{{0.0, 1.0, 0.0, 0.0}, {0.0, 0.0, -0.98, 0.0}, {0.0, 0.0, 0.0, 1.0}, {0.0, 0.0, 20.6, 0.0}}.as<T>();
        const auto B = Matrix{{0.0}, {1.0}, {0.0}, {-2.0}}.as<T>();
        const auto Q = damp::as<T>(diag(10.0, 1.0, 100.0, 1.0));
        const auto R = Matrix{{1.0}}.as<T>();

        const auto c = design::detail::continuous_lqr(A, B, Q, R);
        REQUIRE(c.success);
        check_poles(c.e, stability::closed_loop_poles(A, B, c.K).value(), Matrix<4, 4, T>(A - (B * c.K)).norm());

        const StateSpace plant{.A = A, .B = B, .C = Matrix<1, 4, T>{{T{1}, T{0}, T{0}, T{0}}}};
        const auto       sampled = discretize(plant, static_cast<T>(0.02)).value();
        const auto       d = design::detail::discrete_lqr(sampled.A, sampled.B, Q, R);
        REQUIRE(d.success);
        check_poles(d.e, stability::closed_loop_poles(sampled.A, sampled.B, d.K).value(), Matrix<4, 4, T>(sampled.A - (sampled.B * d.K)).norm());

        const auto p = design::detail::place(plant, {T{-2}, T{-3}, T{-4}, T{-5}});
        REQUIRE(p.success);
        check_poles(p.e, stability::closed_loop_poles(A, B, p.K).value(), Matrix<4, 4, T>(A - (B * p.K)).norm());
    }

    TEST_CASE_TEMPLATE("a filter's late reading leaves its delay states' poles at 0 to roundoff", T, float, double) {
        // eig(A − L C) is the same spectrum, but splits the pair at 0 by √ε.
        const StateSpace plant{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}.as<T>(), .B = Matrix{{0.0}, {1.0}}.as<T>(), .C = Matrix{{1.0, 0.0}}.as<T>()};
        const auto       kf = design::kalman(plant, static_cast<T>(0.01), design::KalmanNoise{.Q = damp::as<T>(diag(0.0, 0.01)), .R = static_cast<T>(1e-6)}, design::OutputDelay<2>{static_cast<T>(0.015)});
        REQUIRE(kf.success);
        size_t at_zero = 0;
        for (const auto& z : kf.e) {
            at_zero += (z.abs() <= T{64} * eps<T>()) ? size_t{1} : size_t{0};
        }
        CHECK(at_zero == 2);
    }
}
