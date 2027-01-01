// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <random>

#include "damp/backend.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/design/pole_placement.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/observer.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/functions.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/matrix/svd.hpp"
#include "damp/systems/state_space.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_nan;
using namespace damp::design;
using namespace damp::design::detail; // place, place_gain: the placement kernels
using damp::complex;

namespace {

// Rigorously verify that A − B·K has exactly the requested Jordan structure.
//
// The Jordan structure at an eigenvalue λ is fixed by the rank sequence
// rₖ = rank((Acl − λI)ᵏ): the kernel dimension dₖ = N − rₖ must equal
// Σ min(pᵢ, k) over the block orders pᵢ. Matching this for k = 1…max(pᵢ)
// pins down every block size and the algebraic multiplicity — and unlike
// eigenvalue extraction it stays well-conditioned for defective spectra.
//
// Singular values of the kᵗʰ power are thresholded against σ_max(Acl − λI)ᵏ:
// a relative-to-self rank (MATLAB® semantics) would call the numerically-zero
// high powers "full rank", so the operator scale must come from the base matrix.
template<size_t N, size_t NB>
bool has_jordan_structure(
    const Matrix<N, N, double>&           Acl,
    const damp::array<JordanBlock<>, NB>& blocks,
    double                                rank_tol = 1e-7
) {
    using Cplx = complex<double>;
    const Matrix<N, N, Cplx> Ac = damp::as<Cplx>(Acl);
    // Operator scale for the rank threshold: tie it to the closed-loop matrix,
    // not to (Acl − λI), which can be the zero matrix for a semisimple λ.
    const double          acl_scale = mat::svd(Ac).singular_values[0];
    damp::array<bool, NB> done{};

    for (size_t bi = 0; bi < NB; ++bi) {
        if (done[bi]) {
            continue;
        }
        const Cplx lam = blocks[bi].eigenvalue;

        // Gather all mini-block orders for this eigenvalue.
        damp::array<size_t, NB> orders{};
        size_t                  g = 0;
        size_t                  max_p = 0;
        for (size_t bj = 0; bj < NB; ++bj) {
            if (!done[bj] && damp::abs(blocks[bj].eigenvalue - lam) < 1e-7) {
                orders[g] = blocks[bj].size;
                max_p = std::max(max_p, blocks[bj].size);
                ++g;
                done[bj] = true;
            }
        }

        // Shifted pencil (Acl − λI); its powers scale at most as (‖Acl‖+|λ|)ᵏ.
        Matrix<N, N, Cplx> shifted = Ac;
        for (size_t i = 0; i < N; ++i) {
            shifted(i, i) -= lam;
        }
        const double base = acl_scale + damp::abs(lam);

        // Kernel dimension of each power, thresholded at rank_tol·baseᵏ.
        Matrix<N, N, Cplx> power = Matrix<N, N, Cplx>::identity();
        for (size_t k = 1; k <= max_p; ++k) {
            power = power * shifted;
            const auto   s = mat::svd(power);
            const double thresh = rank_tol * std::pow(base, static_cast<double>(k));
            size_t       rank = 0;
            for (size_t i = 0; i < N; ++i) {
                if (s.singular_values[i] > thresh) {
                    ++rank;
                }
            }
            size_t expected = 0;
            for (size_t t = 0; t < g; ++t) {
                expected += std::min(orders[t], k);
            }
            if ((N - rank) != expected) {
                return false;
            }
        }
    }
    return true;
}

// A continuous plant with the given A and B (outputs = states).
template<size_t NX, size_t NU>
constexpr StateSpace<NX, NU, NX> plant(const Matrix<NX, NX, double>& A, const Matrix<NX, NU, double>& B) {
    return StateSpace{.A = A, .B = B, .C = Matrix<NX, NX, double>::identity()};
}

// The placement of JordanPoles{.blocks, .objective, .objective_weight} on a plant's (A, B).
template<size_t NX, size_t NU, size_t NB>
constexpr PlaceResult<NX, NU, double> place_jordan(
    const StateSpace<NX, NU, NX>&         sys,
    const damp::array<JordanBlock<>, NB>& blocks,
    JordanObjective                       objective = JordanObjective::Separated,
    double                                objective_weight = 1.0
) {
    JordanPoles<NB> spec{.objective = objective, .objective_weight = objective_weight};
    for (size_t i = 0; i < NB; ++i) {
        spec.blocks[i] = blocks[i];
    }
    return place_gain(sys.A, sys.B, placed_blocks<NX, double>(spec), design::detail::TimeDomain::continuous);
}

// κ_F of the loop's unit eigenvectors, for distinct poles: each the last right singular vector of Acl − λI.
template<size_t N, size_t M>
constexpr double condition(const Matrix<N, N>& A, const Matrix<N, M>& B, const Matrix<M, N>& K, const damp::array<JordanBlock<>, N>& poles) {
    const Matrix<N, N>                  Acl = A - (B * K);
    Matrix<N, N, damp::complex<double>> V{};
    for (size_t p = 0; p < N; ++p) {
        Matrix<N, N, damp::complex<double>> shifted{};
        for (size_t i = 0; i < N; ++i) {
            for (size_t j = 0; j < N; ++j) {
                shifted(i, j) = damp::complex<double>{Acl(i, j)} - ((i == j) ? poles[p].eigenvalue : damp::complex<double>{});
            }
        }
        const auto s = mat::svd(shifted);
        for (size_t i = 0; i < N; ++i) {
            V(i, p) = s.singular_V(i, N - 1);
        }
    }
    const auto P = mat::solve(V, Matrix<N, N, damp::complex<double>>::identity());
    return P ? V.norm() * P->norm() : 1e300;
}

// The departure from normality of a loop with these eigenvalues: ‖Acl‖²_F = Σ|λ|² + δ².
template<size_t N, size_t NB>
double departure(const Matrix<N, N>& Acl, const damp::array<JordanBlock<>, NB>& blocks) {
    double d2 = Acl.norm() * Acl.norm();
    for (const auto& b : blocks) {
        d2 -= static_cast<double>(b.size) * b.eigenvalue.norm();
    }
    return std::sqrt(std::max(d2, 0.0));
}

template<size_t R, size_t C>
double max_abs(const Matrix<R, C, double>& Mx) {
    double m = 0.0;
    for (size_t i = 0; i < R; ++i) {
        for (size_t j = 0; j < C; ++j) {
            m = std::max(m, std::abs(Mx(i, j)));
        }
    }
    return m;
}

} // namespace

TEST_SUITE("placement in a given Jordan structure") {
    TEST_CASE("SISO distinct poles match the unique Ackermann gain") {
        // SISO pole placement has a unique solution, so place_jordan must agree
        // with the independent Ackermann formula to machine precision.
        const Matrix                        A = {{0, 1, 0}, {0, 0, 1}, {-6, -11, -6}};
        const Matrix                        B = {{0}, {0}, {1}};
        const damp::array<JordanBlock<>, 3> blocks = {{{{-1, 0}, 1}, {{-2, 0}, 1}, {{-3, 0}, 1}}};

        const auto K = place_jordan(plant(A, B), blocks);
        REQUIRE(K.success);

        // Ackermann by hand on the companion form: s³ + 6s² + 11s + 6 is already the open loop.
        CHECK(max_abs(K.K) < 1e-9);
        const auto unique = place(plant(A, B), {-1.0, -2.0, -3.0});
        REQUIRE(unique.success);
        CHECK(max_abs(K.K - unique.K) < 1e-9);
        CHECK(has_jordan_structure(A - (B * K.K), blocks));
    }

    TEST_CASE("MIMO distinct poles") {
        const Matrix                        A = {{0, 1, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, 1}, {1, 2, 3, 4}};
        const Matrix                        B = {{0, 0}, {1, 0}, {0, 0}, {0, 1}};
        const damp::array<JordanBlock<>, 4> blocks = {{{{-1, 0}, 1}, {{-2, 0}, 1}, {{-3, 0}, 1}, {{-4, 0}, 1}}};

        const auto K = place_jordan(plant(A, B), blocks);
        REQUIRE(K.success);
        CHECK(has_jordan_structure(A - (B * K.K), blocks));
    }

    TEST_CASE("Repeated semisimple eigenvalue (two 1×1 blocks)") {
        // -2 with two independent eigenvectors: A − B·K must be exactly −2·I.
        const Matrix                        A = {{0, 1}, {0, 0}};
        const Matrix<2, 2, double>          B = Matrix<2, 2, double>::identity();
        const damp::array<JordanBlock<>, 2> blocks = {{{{-2, 0}, 1}, {{-2, 0}, 1}}};

        const auto K = place_jordan(plant(A, B), blocks);
        REQUIRE(K.success);
        const Matrix<2, 2, double> Acl = A - (B * K.K);
        CHECK(has_jordan_structure(Acl, blocks));
        // Semisimple ⇒ minimal polynomial degree 1 ⇒ (Acl + 2I) = 0.
        CHECK(max_abs(Acl + (2.0 * Matrix<2, 2, double>::identity())) < 1e-10);
    }

    TEST_CASE("Defective real block: deadbeat with a single 3×3 Jordan block") {
        // All poles at 0 in one chain ⇒ nilpotent of index exactly 3.
        const Matrix                        A = {{0, 1, 0}, {0, 0, 1}, {-6, -11, -6}};
        const Matrix                        B = {{0}, {0}, {1}};
        const damp::array<JordanBlock<>, 1> blocks = {{{{0, 0}, 3}}};

        const auto K = place_jordan(plant(A, B), blocks);
        REQUIRE(K.success);
        const Matrix<3, 3, double> Acl = A - (B * K.K);
        CHECK(has_jordan_structure(Acl, blocks));
        // Independent confirmation: nilpotency index exactly 3.
        const Matrix<3, 3, double> A2 = Acl * Acl;
        CHECK(max_abs(A2) > 0.1);        // index > 2
        CHECK(max_abs(A2 * Acl) < 1e-9); // (A−BK)³ = 0
    }

    TEST_CASE("single-input place() assigns a repeated pole as one chain") {
        // With one input a double pole has one eigenvector: place() assigns it as one
        // 2×2 Jordan block, the same gain the block gives for that structure.
        const Matrix                        A = {{0, 1}, {0, 0}};
        const Matrix                        B = {{0}, {1}};
        const damp::array<JordanBlock<>, 1> blocks = {{{{-3, 0}, 2}}};

        const auto Kj = place_jordan(plant(A, B), blocks);
        REQUIRE(Kj.success);
        const Matrix<2, 2, double> Acl = A - (B * Kj.K);
        CHECK(has_jordan_structure(Acl, blocks)); // one 2×2 block, not two 1×1

        const auto Kp = place(plant(A, B), {-3.0, -3.0});
        REQUIRE(Kp.success);
        CHECK(max_abs(Kp.K - Kj.K) < 1e-9);
    }

    TEST_CASE("Complex conjugate pair yields a real gain") {
        const Matrix                        A = {{0, 1}, {0, 0}};
        const Matrix                        B = {{0}, {1}};
        const damp::array<JordanBlock<>, 2> blocks = {{{{-1, 2}, 1}, {{-1, -2}, 1}}};

        const auto K = place_jordan(plant(A, B), blocks);
        REQUIRE(K.success);
        CHECK(damp::isfinite(K.K(0, 0)));
        CHECK(has_jordan_structure(A - (B * K.K), blocks));
    }

    TEST_CASE("Defective complex pair: two 2×2 Jordan blocks at -1±1j") {
        // Four-integrator chain, controllability indices {2,2}.
        const Matrix                        A = {{0, 1, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, 1}, {0, 0, 0, 0}};
        const Matrix                        B = {{0, 0}, {1, 0}, {0, 0}, {0, 1}};
        const damp::array<JordanBlock<>, 2> blocks = {{{{-1, 1}, 2}, {{-1, -1}, 2}}};

        const auto K = place_jordan(plant(A, B), blocks);
        REQUIRE(K.success);
        const Matrix<4, 4, double> Acl = A - (B * K.K);
        CHECK(has_jordan_structure(Acl, blocks));

        // Independent confirmation via the real quadratic factor
        // Q = Acl² − 2σ·Acl + |λ|²·I, which is nilpotent of index 2: scale-
        // relative ‖Q²‖ ≪ ‖Q‖² while Q itself is not nilpotent of index 1.
        const auto                 I4 = Matrix<4, 4, double>::identity();
        const Matrix<4, 4, double> Q = (Acl * Acl) - (-2.0 * Acl) + (2.0 * I4);
        const double               nq = Q.norm();
        CHECK((Q * Q).norm() < 1e-10 * nq * nq); // (defective) index 2
        CHECK(nq > 0.1);                         // not already zero
    }

    TEST_CASE("Mixed structure: a defective real block, a simple pole, a complex pair") {
        // n = 5: a 2×2 Jordan block at -2, a 1×1 at -5, and a simple pair ±j.
        const Matrix A = {
            {0, 1, 0, 0, 0},
            {0, 0, 1, 0, 0},
            {0, 0, 0, 1, 0},
            {0, 0, 0, 0, 1},
            {0, 0, 0, 0, 0},
        };
        const Matrix                        B = {{0, 0}, {1, 0}, {0, 0}, {0, 0}, {0, 1}};
        const damp::array<JordanBlock<>, 4> blocks = {{{{-2, 0}, 2}, {{-5, 0}, 1}, {{0, 1}, 1}, {{0, -1}, 1}}};

        const auto K = place_jordan(plant(A, B), blocks);
        REQUIRE(K.success);
        CHECK(has_jordan_structure(A - (B * K.K), blocks));
    }

    TEST_CASE("Two inputs: more repeats than inputs take the least defective structure") {
        // Three and four poles at −2 on controllability indices {2, 2}: two chains, 2 + 1 and 2 + 2.
        const Matrix A = {{0, 1, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, 1}, {1, 2, 3, 4}};
        const Matrix B = {{0, 0}, {1, 0}, {0, 0}, {0, 1}};
        const auto   all = place(plant(A, B), {-2.0, -2.0, -2.0, -2.0});
        REQUIRE(all.success);
        CHECK(has_jordan_structure(A - (B * all.K), damp::array<JordanBlock<>, 2>{{{{-2, 0}, 2}, {{-2, 0}, 2}}}));
        const auto three = place(plant(A, B), {-2.0, -5.0, -2.0, -2.0});
        REQUIRE(three.success);
        CHECK(has_jordan_structure(A - (B * three.K), damp::array<JordanBlock<>, 3>{{{{-2, 0}, 2}, {{-2, 0}, 1}, {{-5, 0}, 1}}}));
    }

    TEST_CASE_TEMPLATE("Poles keeps a complex pair and real poles apart on three inputs", T, float, double) {
        // place_mimo_5x3 of the oracle data places with κ(V) = 158 where no sweep runs over a spectrum with
        // a pair; here the same kind of plant stays well conditioned in float.
        const Matrix<5, 5, T>   A = Matrix<5, 5>{{0, 1, 0, 0, 0}, {0, 0, 1, 0, 0}, {1, 0, -1, 1, 0}, {0, 0, 0, 0, 1}, {0, 2, 0, 0, 1}}.as<T>();
        const Matrix<5, 3, T>   B = Matrix<5, 3>{{0, 0, 1}, {0, 0, 0.5}, {1, 0, 0}, {0, 0.2, 0}, {0, 1, 0}}.as<T>();
        const PlacedPoles<5, T> request{.poles = {damp::complex<T>{T{-1}, T{2}}, damp::complex<T>{T{-1}, T{-2}}, damp::complex<T>{T{-2}}, damp::complex<T>{T{-3}}, damp::complex<T>{T{-4}}}};
        const auto              r = place_gain(A, B, request, design::detail::TimeDomain::continuous);
        REQUIRE(r.success);
        const damp::array<JordanBlock<>, 5> blocks{{{{-1.0, 2.0}, 1}, {{-1.0, -2.0}, 1}, {{-2.0, 0.0}, 1}, {{-3.0, 0.0}, 1}, {{-4.0, 0.0}, 1}}};
        CHECK(condition(damp::as<double>(A), damp::as<double>(B), damp::as<double>(r.K), blocks) < 30.0);
    }

    TEST_CASE("JordanPoles and ObserverJordanPoles through the design calls") {
        constexpr StateSpace sys{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
        constexpr double     kTs = 0.01;
        constexpr auto       listed = design::state_feedback(sys, kTs, Poles{-8.0, -8.0, -4.0}, IntegralAction{.Q = 1.0});
        constexpr auto       given = design::state_feedback(sys, kTs, JordanPoles{.blocks = {JordanBlock{-8.0, 2}, JordanBlock{-4.0}}}, IntegralAction{.Q = 1.0});
        static_assert(listed.success && given.success);
        CHECK(max_abs(listed.K - given.K) < 1e-8 * max_abs(listed.K));                                                                 // one input: the gain is unique
        CHECK(design::state_feedback(sys, kTs, JordanPoles{.blocks = {JordanBlock{-8.0}}}).status == DesignStatus::invalid_parameter); // one pole of two
        CHECK(design::state_feedback(sys, JordanPoles{.blocks = {JordanBlock{damp::complex{-1.0, 2.0}}, JordanBlock{damp::complex{-1.0, -2.0}}}}).success);

        constexpr auto filter = design::observer(sys, kTs, ObserverJordanPoles{.blocks = {JordanBlock{-30.0, 2}, JordanBlock{-40.0}}}, InputDisturbance{});
        constexpr auto same = design::observer(sys, kTs, ObserverPoles{-30.0, -30.0, -40.0}, InputDisturbance{});
        static_assert(filter.success && same.success);
        CHECK(max_abs(filter.M - same.M) < 1e-8 * max_abs(same.M));
        CHECK(design::state_feedback(sys, kTs, Poles{-8.0, -8.0}, ObserverJordanPoles{.blocks = {JordanBlock{-30.0, 3}}}).status == DesignStatus::invalid_parameter);
        CHECK(design::state_feedback(sys, kTs, Poles{-8.0, -8.0}, ObserverJordanPoles{.blocks = {JordanBlock{-30.0, 2}}}).success);

        // A block's smaller gain: the weight needs a searched objective.
        CHECK(design::state_feedback(sys, kTs, JordanPoles{.blocks = {JordanBlock{-8.0, 2}}, .objective_weight = 0.5}).status == DesignStatus::invalid_parameter);
    }

    TEST_CASE_TEMPLATE("Jordan blocks of unequal size are placed in any order, and a chain past the controllability indices too (#494)", T, float, double) {
        const auto place = []<size_t NX, size_t NB>(const Matrix<NX, NX>& A, const Matrix<NX, 2>& B, const damp::array<JordanBlock<>, NB>& blocks) {
            JordanPoles<NB> spec{};
            for (size_t i = 0; i < NB; ++i) {
                spec.blocks[i] = blocks[i];
            }
            const auto res = place_gain(damp::as<T>(A), damp::as<T>(B), placed_blocks<NX, T>(spec), design::detail::TimeDomain::continuous);
            CHECK(res.success);
            CHECK(has_jordan_structure(Matrix<NX, NX>(A - (B * damp::as<double>(res.K))), blocks, damp::is_same_v<T, float> ? 1e-4 : 1e-7));
            return res.K;
        };
        // Controllability indices (2, 1): x0 is a chain of one, x1 and x2 one of two.
        const Matrix A = {{0.0, 0.0, 0.0}, {0.0, 0.0, 1.0}, {0.0, 0.0, 0.0}};
        const Matrix B = {{1.0, 0.0}, {0.0, 0.0}, {0.0, 1.0}};
        for (const double pole : {0.0, -1.0}) {
            CAPTURE(pole);
            const auto long_first = place(A, B, damp::array<JordanBlock<>, 2>{{{{pole, 0}, 2}, {{pole, 0}, 1}}});
            const auto short_first = place(A, B, damp::array<JordanBlock<>, 2>{{{{pole, 0}, 1}, {{pole, 0}, 2}}});
            CHECK(mat::all_of(Matrix<2, 3, T>(long_first - short_first), [](T v) { return v == T{0}; }));
            static_cast<void>(place(A, B, damp::array<JordanBlock<>, 1>{{{{pole, 0}, 3}}})); // one chain through both inputs' states
        }
        // Indices (2, 2): a chain of three and one of one is admissible (Rosenbrock), two of two are the indices.
        const Matrix A4 = {{0.0, 1.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 1.0}, {0.0, 0.0, 0.0, 0.0}};
        const Matrix B4 = {{0.0, 0.0}, {1.0, 0.0}, {0.0, 0.0}, {0.0, 1.0}};
        static_cast<void>(place(A4, B4, damp::array<JordanBlock<>, 2>{{{{-1.0, 0}, 1}, {{-1.0, 0}, 3}}}));
        static_cast<void>(place(A4, B4, damp::array<JordanBlock<>, 2>{{{{-1.0, 0}, 2}, {{-1.0, 0}, 2}}}));
        static_cast<void>(place(A4, B4, damp::array<JordanBlock<>, 2>{{{{-1.0, 1.0}, 2}, {{-1.0, -1.0}, 2}}}));
        // Indices (3, 1) admit no two chains of two.
        const Matrix A31 = {{0.0, 1.0, 0.0, 0.0}, {0.0, 0.0, 1.0, 0.0}, {0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0}};
        const Matrix B31 = {{0.0, 0.0}, {0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}};
        CHECK(place_jordan(plant(A31, B31), damp::array<JordanBlock<>, 2>{{{{-1.0, 0}, 2}, {{-1.0, 0}, 2}}}).status == DesignStatus::not_placeable);
        // A block past the states is counted as too many at once, whatever its size.
        CHECK(place_jordan(plant(A, B), damp::array<JordanBlock<>, 1>{{{{-1.0, 0}, static_cast<size_t>(-1)}}}).status == DesignStatus::invalid_parameter);
    }

    TEST_CASE_TEMPLATE("A structure the plant does not admit is refused whatever the states' units (#496)", T, float, double) {
        // Indices (3, 1) in a basis with no zeros, then in states whose units are far apart.
        const Matrix Ac = {{0.0, 1.0, 0.0, 0.0}, {0.0, 0.0, 1.0, 0.0}, {0.3, -0.2, 0.7, 0.4}, {-0.5, 0.6, 0.1, -0.8}};
        const Matrix Bc = {{0.0, 0.0}, {0.0, 0.0}, {1.0, 0.3}, {-0.2, 1.0}};
        const Matrix S = {{1.0, 0.4, -0.7, 0.2}, {-0.3, 1.1, 0.5, 0.6}, {0.8, -0.2, 0.9, -0.5}, {0.1, 0.7, -0.4, 1.2}};
        const auto   Si = mat::solve(S, Matrix<4, 4>::identity());
        REQUIRE(Si);
        const Matrix<4, 4> A0 = S * Ac * *Si;
        const Matrix<4, 2> B0 = S * Bc;

        const JordanPoles<2, T>         two_of_two{.blocks = {{T{0.5}, 2}, {T{0.5}, 2}}};
        const JordanPoles<4, T>         two_pairs{.blocks = {{T{0.5}, 1}, {T{0.5}, 1}, {T{0.25}, 1}, {T{0.25}, 1}}};
        const JordanPoles<2, T>         of_the_indices{.blocks = {{T{0.5}, 3}, {T{0.5}, 1}}};
        const ObserverJordanPoles<2, T> filter_two_of_two{.blocks = {{T{0.5}, 2}, {T{0.5}, 2}}};
        const ObserverJordanPoles<4, T> filter_two_pairs{.blocks = {{T{0.5}, 1}, {T{0.5}, 1}, {T{0.25}, 1}, {T{0.25}, 1}}};
        const ObserverJordanPoles<2, T> filter_of_the_indices{.blocks = {{T{0.5}, 3}, {T{0.5}, 1}}};
        struct Spread {
            double states; // the largest state unit, beside its root and one over it
            double input;  // the second input's
        };
        for (const auto [far, input] : {Spread{1.0, 1.0}, Spread{1e2, 1.0}, Spread{1e4, 1.0}, Spread{1e4, 1e4}, Spread{1e6, 1.0}}) {
            for (size_t turn = 0; turn < 4; ++turn) { // which states are the far ones
                CAPTURE(far);
                CAPTURE(turn);
                CAPTURE(input);
                const damp::array<double, 4> units{1.0, far, damp::sqrt(far), 1.0 / damp::sqrt(far)};
                StateSpace<4, 2, 4, T>       sys{.C = Matrix<4, 4, T>::identity(), .Ts = T{1}};
                for (size_t i = 0; i < 4; ++i) {
                    const double to = units[(i + turn) % 4];
                    for (size_t j = 0; j < 4; ++j) {
                        sys.A(i, j) = static_cast<T>(A0(i, j) * to / units[(j + turn) % 4]);
                    }
                    sys.B(i, 0) = static_cast<T>(B0(i, 0) * to);
                    sys.B(i, 1) = static_cast<T>(B0(i, 1) * to * input);
                }
                const StateSpace<4, 4, 2, T> dual{.A = sys.A.transpose(), .B = Matrix<4, 4, T>::identity(), .C = sys.B.transpose(), .Ts = T{1}};
                CHECK(design::state_feedback(sys, two_of_two).status == DesignStatus::not_placeable);
                CHECK(design::state_feedback(sys, two_pairs).status == DesignStatus::not_placeable);
                CHECK(design::observer(dual, filter_two_of_two).status == DesignStatus::not_placeable);
                CHECK(design::observer(dual, filter_two_pairs).status == DesignStatus::not_placeable);
                CHECK(design::state_feedback(sys, of_the_indices).success); // float too, placed in the reach units (#510)
                CHECK(design::observer(dual, filter_of_the_indices).success);
            }
        }
    }

    TEST_CASE_TEMPLATE("A plant whose states' and inputs' units are far apart is placed and certified in float too (#510)", T, float, double) {
        // The #496 plant, its states up to 10⁶ apart and its inputs 10⁴: each request is placed and
        // certified, and B reads as of full rank. Float refused nine of the ten with the states 10⁶ apart.
        const Matrix Ac = {{0.0, 1.0, 0.0, 0.0}, {0.0, 0.0, 1.0, 0.0}, {0.3, -0.2, 0.7, 0.4}, {-0.5, 0.6, 0.1, -0.8}};
        const Matrix Bc = {{0.0, 0.0}, {0.0, 0.0}, {1.0, 0.3}, {-0.2, 1.0}};
        const Matrix S = {{1.0, 0.4, -0.7, 0.2}, {-0.3, 1.1, 0.5, 0.6}, {0.8, -0.2, 0.9, -0.5}, {0.1, 0.7, -0.4, 1.2}};
        const auto   Si = mat::solve(S, Matrix<4, 4>::identity());
        REQUIRE(Si);
        const Matrix<4, 4> A0 = S * Ac * *Si;
        const Matrix<4, 2> B0 = S * Bc;
        const auto         in_units = [&](double far, double input) {
            const damp::array<double, 4> units{1.0, far, damp::sqrt(far), 1.0 / damp::sqrt(far)};
            StateSpace<4, 2, 4, T>       sys{.C = Matrix<4, 4, T>::identity(), .Ts = T{1}};
            for (size_t i = 0; i < 4; ++i) {
                for (size_t j = 0; j < 4; ++j) {
                    sys.A(i, j) = static_cast<T>(A0(i, j) * units[i] / units[j]);
                }
                sys.B(i, 0) = static_cast<T>(B0(i, 0) * units[i]);
                sys.B(i, 1) = static_cast<T>(B0(i, 1) * units[i] * input);
            }
            return sys;
        };
        const auto check = [&](const auto& spec) {
            for (const double far : {1.0, 1e4, 1e6}) {
                for (const double input : {1.0, 1e4}) {
                    CAPTURE(far);
                    CAPTURE(input);
                    const auto placed = design::state_feedback(in_units(far, input), spec); // certified: eig(A − B·K) in the plant's units
                    CHECK(placed.success);
                }
            }
        };
        check(JordanPoles<2, T>{.blocks = {{T{0.5}, 3}, {T{0.5}, 1}}});
        check(JordanPoles<2, T>{.blocks = {{T{0.5}, 2}, {T{0.25}, 2}}});
        check(JordanPoles<1, T>{.blocks = {{T{0.5}, 4}}});
        check(Poles<4, T>{T{0.5}, T{0.5}, T{0.25}, T{-0.25}});
        check(Poles<4, T>{damp::complex<T>{static_cast<T>(0.3), static_cast<T>(0.4)}, damp::complex<T>{static_cast<T>(0.3), static_cast<T>(-0.4)}, damp::complex<T>{T{0.5}}, damp::complex<T>{T{0.5}}});
        if constexpr (damp::is_same_v<T, float>) {
            CHECK(mat::rank(in_units(1e6, 1e4).B) == 1); // B's own rank in float reads it as singular
        }
    }

    TEST_CASE_TEMPLATE("Two blocks of two at one pole are placed with the states' units 10⁶ apart (#543)", T, float, double) {
        // Indices (2, 2), which admit them. The loop has two Jordan blocks at its one eigenvalue, and
        // on one plant in some 10⁵, in double, the eigensolver that certifies it ran out of sweeps (with
        // this seed on one of these, at the -O1 -ffast-math the runner builds with).
        const Matrix Bc = {{0.0, 0.0}, {1.0, 0.3}, {0.0, 0.0}, {-0.2, 1.0}};
        const Matrix S = {{1.0, 0.4, -0.7, 0.2}, {-0.3, 1.1, 0.5, 0.6}, {0.8, -0.2, 0.9, -0.5}, {0.1, 0.7, -0.4, 1.2}};
        const auto   Si = mat::solve(S, Matrix<4, 4>::identity());
        REQUIRE(Si);
        const Matrix<4, 2>           B0 = S * Bc;
        const damp::array<double, 4> units{1.0, 1e6, 1e3, 1e-3};
        std::mt19937                 gen(53);
        const auto                   entry = [&gen] { return (static_cast<double>(gen() % 19U) - 9.0) / 10.0; };
        for (int trial = 0; trial < 2000; ++trial) {
            CAPTURE(trial);
            Matrix<4, 4> Ac{};
            Ac(0, 1) = 1.0;
            Ac(2, 3) = 1.0;
            for (size_t j = 0; j < 4; ++j) {
                Ac(1, j) = entry();
                Ac(3, j) = entry();
            }
            const Matrix<4, 4>     A0 = S * Ac * *Si;
            StateSpace<4, 2, 4, T> sys{.C = Matrix<4, 4, T>::identity(), .Ts = T{1}};
            for (size_t i = 0; i < 4; ++i) {
                for (size_t j = 0; j < 4; ++j) {
                    sys.A(i, j) = static_cast<T>(A0(i, j) * units[i] / units[j]);
                }
                sys.B(i, 0) = static_cast<T>(B0(i, 0) * units[i]);
                sys.B(i, 1) = static_cast<T>(B0(i, 1) * units[i]);
            }
            const T pole = (trial % 2 == 0) ? T{0} : T{0.5};
            CHECK(design::state_feedback(sys, JordanPoles<2, T>{.blocks = {{pole, 2}, {pole, 2}}}).success);
        }
    }

    TEST_CASE_TEMPLATE("The gain is the same in any units a power of two apart, and so is whether there is one (#543)", T, float, double) {
        // Four states, two inputs, every state reached from both. Before, the same request in other units
        // took another gain on most of these, and was refused in some units and placed in others.
        std::mt19937 gen(543);
        const auto   entry = [&gen] { return (static_cast<double>(gen() % 2001U) - 1000.0) / 1000.0; };
        const auto   unit = [&gen] { return static_cast<int>(gen() % 27U) - 13; };
        for (int trial = 0; trial < 200; ++trial) {
            CAPTURE(trial);
            // Dense, or a sampled chain of integrators x0 ← x1 ← x2 ← x3 with a little feedback.
            const bool             chain = trial % 2 == 1;
            const auto             domain = chain ? design::detail::TimeDomain::discrete : design::detail::TimeDomain::continuous;
            StateSpace<4, 2, 4, T> sys{};
            for (size_t i = 0; i < 4; ++i) {
                for (size_t j = 0; j < 4; ++j) {
                    const double link = (j == i + 1) ? 0.01 : 0.0;
                    sys.A(i, j) = static_cast<T>(chain ? (((i == j) ? 1.0 : link) + (0.001 * entry())) : entry());
                }
                sys.B(i, 0) = static_cast<T>(chain ? ((i == 3) ? 0.01 : 0.0) : entry());
                sys.B(i, 1) = static_cast<T>(chain ? ((i == 1) ? 0.01 : 0.0) : entry());
            }
            const auto pole = [&](double re, double im) {
                return damp::complex<T>{static_cast<T>(chain ? 1.0 + (0.02 * re) : re), static_cast<T>(chain ? 0.02 * im : im)};
            };
            const PlacedPoles<4, T>         request = (trial % 4 < 2)
                                                        ? PlacedPoles<4, T>{.poles = {pole(-1.0, 0.0), pole(-1.5, 0.0), pole(-2.0, 0.0), pole(-0.5, 0.0)}}
                                                        : PlacedPoles<4, T>{.poles = {pole(-1.0, 0.7), pole(-1.0, -0.7), pole(-2.0, 0.0), pole(-0.5, 0.0)}};
            damp::optional<Matrix<2, 4, T>> first{};
            for (int turn = 0; turn < 4; ++turn) {
                CAPTURE(turn);
                PlacementUnits<4, 2> units{};
                for (size_t i = 0; i < 4 && turn > 0; ++i) {
                    units.states[i] = unit();
                }
                for (size_t c = 0; c < 2 && turn > 0; ++c) {
                    units.inputs[c] = unit();
                }
                const auto pair = in_units(sys.A, sys.B, units);
                const auto placed = place_gain(pair.A, pair.B, request, domain);
                CHECK(placed.success);
                const auto K = gain_in_plant_units(damp::optional<Matrix<2, 4, T>>(placed.K), units); // exact: powers of two
                if (turn == 0) {
                    first = K;
                }
                CHECK(damp::test::within_ulps(*K, *first));
            }
        }
    }

    TEST_CASE_TEMPLATE("Two blocks of two are placed whichever states the far units are given to (#543)", T, float, double) {
        // The #496 plant. With the units given to some of the states the request was placed, and with the
        // same units given to others the gain found had a norm near 10¹¹ and it was refused.
        const Matrix Ac = {{0.0, 1.0, 0.0, 0.0}, {0.0, 0.0, 1.0, 0.0}, {0.3, -0.2, 0.7, 0.4}, {-0.5, 0.6, 0.1, -0.8}};
        const Matrix Bc = {{0.0, 0.0}, {0.0, 0.0}, {1.0, 0.3}, {-0.2, 1.0}};
        const Matrix S = {{1.0, 0.4, -0.7, 0.2}, {-0.3, 1.1, 0.5, 0.6}, {0.8, -0.2, 0.9, -0.5}, {0.1, 0.7, -0.4, 1.2}};
        const auto   Si = mat::solve(S, Matrix<4, 4>::identity());
        REQUIRE(Si);
        const Matrix<4, 4> A0 = S * Ac * *Si;
        const Matrix<4, 2> B0 = S * Bc;
        for (const double far : {1.0, 1e2, 1e4, 1e6}) {
            damp::array<size_t, 4>       order{0, 1, 2, 3};
            const damp::array<double, 4> units{1.0, far, damp::sqrt(far), 1.0 / damp::sqrt(far)};
            do {
                CAPTURE(far);
                CAPTURE(order[0]);
                CAPTURE(order[1]);
                CAPTURE(order[2]);
                StateSpace<4, 2, 4, T> sys{.C = Matrix<4, 4, T>::identity(), .Ts = T{1}};
                for (size_t i = 0; i < 4; ++i) {
                    for (size_t j = 0; j < 4; ++j) {
                        sys.A(i, j) = static_cast<T>(A0(i, j) * units[order[i]] / units[order[j]]);
                    }
                    sys.B(i, 0) = static_cast<T>(B0(i, 0) * units[order[i]]);
                    sys.B(i, 1) = static_cast<T>(B0(i, 1) * units[order[i]]);
                }
                const auto placed = design::state_feedback(sys, JordanPoles<2, T>{.blocks = {{T{0.5}, 2}, {T{0.25}, 2}}});
                CHECK(placed.success);
                double size = 0.0; // ‖K‖ in the first units
                for (size_t c = 0; c < 4; ++c) {
                    size = std::hypot(size, static_cast<double>(placed.K(0, c)) * units[order[c]], static_cast<double>(placed.K(1, c)) * units[order[c]]);
                }
                CHECK(size < 100.0);
            } while (std::next_permutation(order.begin(), order.end()));
        }
    }

    TEST_CASE_TEMPLATE("A sampled chain of integrators keeps every digit of its gain with its poles near 1 (#543)", T, float, double) {
        // On Φ = [1, h; 0, 1], Γ = [h²/2; h], poles at 1 − m: k₁ = m²/h² and k₂ = (2m − m²/2)/h, exact for
        // powers of two. In float the first came out 10% off.
        const T                 h = static_cast<T>(damp::pow(2.0, -13.0));
        const T                 m = static_cast<T>(damp::pow(2.0, -10.0));
        const Matrix<2, 2, T>   A{{T{1}, h}, {T{0}, T{1}}};
        const Matrix<2, 1, T>   B{{h * h / T{2}}, {h}};
        const PlacedPoles<2, T> request{.poles = {damp::complex<T>{T{1} - m}, damp::complex<T>{T{1} - m}}};
        const auto              r = place_gain(A, B, request, design::detail::TimeDomain::discrete);
        REQUIRE(r.success);
        CHECK(damp::test::within_ulps(r.K(0, 0), T{64}));
        CHECK(damp::test::within_ulps(r.K(0, 1), static_cast<T>(((T{2} * m) - (m * m / T{2})) / h)));
    }

    TEST_CASE("A structure is admitted by the pair's indices, chains of integrators in far units included (#496)") {
        const auto admits = []<size_t NX, size_t NU>(const Matrix<NX, NX>& A, const Matrix<NX, NU>& B, const damp::array<size_t, NU>& degrees) {
            const bool narrow = admits_structure(damp::as<float>(A), damp::as<float>(B), degrees);
            CHECK(narrow == admits_structure(A, B, degrees));
            return narrow;
        };
        // Three and one integrators, the links 10⁸ apart: balancing A alone does not move them.
        const Matrix A31 = {{0.0, 1e4, 0.0, 0.0}, {0.0, 0.0, 1e-4, 0.0}, {0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0}};
        const Matrix B31 = {{0.0, 0.0}, {0.0, 0.0}, {1e-3, 0.0}, {0.0, 1e5}};
        CHECK_FALSE(admits(A31, B31, damp::array<size_t, 2>{2, 2}));
        CHECK(admits(A31, B31, damp::array<size_t, 2>{3, 1}));
        CHECK(admits(A31, B31, damp::array<size_t, 2>{4, 0}));
        // Three inputs, indices (3, 2, 1).
        Matrix<6, 6> A321{};
        A321(0, 1) = 1e3;
        A321(1, 2) = 1e-3;
        A321(3, 4) = 1e5;
        Matrix<6, 3> B321{};
        B321(2, 0) = 1.0;
        B321(4, 1) = 1e-4;
        B321(5, 2) = 1e4;
        CHECK_FALSE(admits(A321, B321, damp::array<size_t, 3>{2, 2, 2}));
        CHECK(admits(A321, B321, damp::array<size_t, 3>{3, 2, 1}));
        CHECK(admits(A321, B321, damp::array<size_t, 3>{3, 3, 0}));
        CHECK(admits(A321, B321, damp::array<size_t, 3>{4, 1, 1}));
    }

    TEST_CASE("Inadmissible requests are refused") {
        const Matrix A = {{0, 1, 0}, {0, 0, 1}, {-6, -11, -6}};
        const Matrix B = {{0}, {0}, {1}};

        // Block sizes do not sum to NX (2 ≠ 3).
        const damp::array<JordanBlock<>, 1> too_few = {{{{-1, 0}, 2}}};
        CHECK_FALSE(place_jordan(plant(A, B), too_few).success);

        // Single-input system: an eigenvalue cannot have two independent
        // eigenvectors (g = 2 > NU = 1), so a repeated semisimple pole fails.
        const damp::array<JordanBlock<>, 3> two_chains = {{{{-1, 0}, 1}, {{-1, 0}, 1}, {{-2, 0}, 1}}};
        CHECK_FALSE(place_jordan(plant(A, B), two_chains).success);
    }

    TEST_CASE("Conjugate blocks with different orders are refused (a real gain mirrors λ onto λ̄)") {
        const Matrix                        A = {{0, 1, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, 1}, {1, 2, 3, 4}};
        const Matrix                        B = {{0, 0}, {1, 0}, {0, 0}, {0, 1}};
        const damp::array<JordanBlock<>, 3> mismatched = {{{{-1, 1}, 2}, {{-1, -1}, 1}, {{-1, -1}, 1}}};
        const auto                          r = place_jordan(plant(A, B), mismatched);
        CHECK_FALSE(r.success);
        CHECK(r.status == DesignStatus::not_placeable);
        const damp::array<JordanBlock<>, 2> matched = {{{{-1, 1}, 2}, {{-1, -1}, 2}}};
        CHECK(place_jordan(plant(A, B), matched).success);
    }

    TEST_CASE("Slow distinct eigenvalues are not merged, and a non-finite one is refused") {
        const Matrix                        A = {{0, 1}, {0, 0}};
        const Matrix                        B = {{0}, {1}};
        const damp::array<JordanBlock<>, 2> slow = {{{{-1e-8, 0}, 1}, {{-2e-8, 0}, 1}}};
        CHECK(place_jordan(plant(A, B), slow).success);
        const damp::array<JordanBlock<>, 2> bad = {{{{runtime_nan(), 0}, 1}, {{-2, 0}, 1}}};
        CHECK(place_jordan(plant(A, B), bad).status == DesignStatus::invalid_parameter);
    }
}

TEST_SUITE("searched placement objectives") {
    // A 4-state, 2-input system whose separated placement leaves the searches room to improve.
    const Matrix                        A = {{0, 1, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, 1}, {1, 2, 3, 4}};
    const Matrix                        B = {{0, 0}, {1, 0}, {0, 0}, {0, 1}};
    const damp::array<JordanBlock<>, 4> poles = {{{{-1, 0}, 1}, {{-2, 0}, 1}, {{-3, 0}, 1}, {{-4, 0}, 1}}};

    TEST_CASE("The condition number objective keeps the spectrum and improves on the separated eigenvectors") {
        const auto separated = place_jordan(plant(A, B), poles);
        REQUIRE(separated.success);
        const auto r = place_jordan(plant(A, B), poles, JordanObjective::ConditionNumber, 1.0);
        REQUIRE(r.success);

        // The optimizer only moves within exact-placement solutions.
        CHECK(has_jordan_structure(A - (B * r.K), poles));
        CHECK(condition(A, B, separated.K, poles) < 30.0); // well-conditioned eigenvectors before the search
        CHECK(condition(A, B, r.K, poles) <= condition(A, B, separated.K, poles) * (1.0 + 1e-9));
    }

    TEST_CASE("Minimum gain (objective_weight = 0) drives the feedback norm below the robust solution") {
        const auto robust = place_jordan(plant(A, B), poles, JordanObjective::ConditionNumber, 1.0);
        const auto mingain = place_jordan(plant(A, B), poles, JordanObjective::ConditionNumber, 0.0);
        REQUIRE(robust.success);
        REQUIRE(mingain.success);

        CHECK(has_jordan_structure(A - (B * mingain.K), poles));
        CHECK(mingain.K.norm() <= robust.K.norm() + 1e-6);
    }

    TEST_CASE("DepartureFromNormality minimizes departure from normality") {
        const auto m1 = place_jordan(plant(A, B), poles, JordanObjective::ConditionNumber, 1.0);
        const auto m2 = place_jordan(plant(A, B), poles, JordanObjective::DepartureFromNormality, 1.0);
        REQUIRE(m1.success);
        REQUIRE(m2.success);

        CHECK(has_jordan_structure(A - (B * m2.K), poles));
        CHECK(departure(A - (B * m2.K), poles) <= departure(A - (B * m1.K), poles) + 1e-6); // the measure it minimizes
    }

    TEST_CASE_TEMPLATE("The search keeps a real pole's eigenvector real beside a complex pair (#494)", T, float, double) {
        // With a complex vector at a real pole K is complex, and its real part placed nothing: not_placeable.
        const StateSpace four{
            .A = Matrix<4, 4, T>{{T{1}, T{1}, T{0}, T{1}}, {T{-1}, T{-1}, T{0}, T{0}}, {T{-1}, T{1}, T{-1}, T{-1}}, {T{2}, T{1}, T{0}, T{2}}},
            .B = Matrix<4, 2, T>{{T{-1}, T{-2}}, {T{0}, T{1}}, {T{0}, T{1}}, {T{-1}, T{2}}},
            .C = Matrix<4, 4, T>::identity()
        };
        const StateSpace five{
            .A = Matrix<5, 5, T>{{T{0}, T{0}, T{0}, T{1}, T{-1}}, {T{0}, T{1}, T{2}, T{1}, T{0}}, {T{-1}, T{-1}, T{0}, T{-2}, T{-1}}, {T{0}, T{2}, T{-2}, T{1}, T{0}}, {T{1}, T{0}, T{1}, T{0}, T{1}}},
            .B = Matrix<5, 3, T>{{T{1}, T{-1}, T{-1}}, {T{2}, T{-1}, T{2}}, {T{1}, T{-1}, T{-2}}, {T{0}, T{-1}, T{-1}}, {T{2}, T{1}, T{-1}}},
            .C = Matrix<5, 5, T>::identity()
        };
        for (const auto objective : {JordanObjective::ConditionNumber, JordanObjective::DepartureFromNormality}) {
            CHECK(design::state_feedback(four, JordanPoles{.blocks = {JordanBlock{damp::complex{-1.0, 2.0}}, JordanBlock{damp::complex{-1.0, -2.0}}, JordanBlock{-3.0}, JordanBlock{-4.0}}, .objective = objective}).success);
            CHECK(design::state_feedback(five, JordanPoles{.blocks = {JordanBlock{damp::complex{-1.0, 2.0}}, JordanBlock{damp::complex{-1.0, -2.0}}, JordanBlock{-3.0}, JordanBlock{-4.0}, JordanBlock{-5.0}}, .objective = objective}).success);
        }
    }

    TEST_CASE_TEMPLATE("The departure search reaches its minimum, not its iteration cap (#494)", T, float, double) {
        // With the eigenvectors' lengths left to drift, the double search stopped at a departure of 28.8.
        const Matrix<4, 4, T>   At{{T{-1}, T{-1}, T{-1}, T{-2}}, {T{-1}, T{1}, T{-2}, T{0}}, {T{1}, T{0}, T{-1}, T{-2}}, {T{1}, T{2}, T{2}, T{-1}}};
        const Matrix<4, 2, T>   Bt{{T{-2}, T{2}}, {T{0}, T{1}}, {T{1}, T{1}}, {T{-1}, T{-1}}};
        const PlacedPoles<4, T> request{.poles = {damp::complex<T>{T{-1}}, damp::complex<T>{T{-2}}, damp::complex<T>{T{-3}}, damp::complex<T>{T{-4}}}, .objective = JordanObjective::DepartureFromNormality};
        const auto              r = place_gain(At, Bt, request, design::detail::TimeDomain::continuous);
        REQUIRE(r.success);
        CHECK(departure(Matrix<4, 4>(damp::as<double>(Matrix<4, 4, T>(At - (Bt * r.K)))), poles) < 17.0);
    }

    TEST_CASE("Optimization preserves a defective Jordan structure") {
        // Two 2×2 Jordan blocks at -1±1j on the integrator chain.
        const Matrix                        Achain = {{0, 1, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, 1}, {0, 0, 0, 0}};
        const Matrix                        Bchain = {{0, 0}, {1, 0}, {0, 0}, {0, 1}};
        const damp::array<JordanBlock<>, 2> defective = {{{{-1, 1}, 2}, {{-1, -1}, 2}}};

        const auto r = place_jordan(plant(Achain, Bchain), defective, JordanObjective::ConditionNumber, 0.5);
        REQUIRE(r.success);
        CHECK(has_jordan_structure(Achain - (Bchain * r.K), defective));
    }

    TEST_CASE("Inadmissible request is refused") {
        const damp::array<JordanBlock<>, 1> too_few = {{{{-1, 0}, 2}}}; // 2 ≠ 4
        CHECK_FALSE(place_jordan(plant(A, B), too_few, JordanObjective::ConditionNumber).success);
    }

    TEST_CASE("Runs at compile time (constexpr)") {
        // The analytic-gradient BFGS fits the constexpr op budget for small
        // systems, so a robust gain can be baked in at compile time.
        constexpr Matrix                        Ac = {{0, 1}, {0, 0}};
        constexpr Matrix                        Bc = {{0}, {1}};
        constexpr damp::array<JordanBlock<>, 2> pc = {{{{-1, 0}, 1}, {{-2, 0}, 1}}};
        constexpr auto                          r = place_jordan(plant(Ac, Bc), pc, JordanObjective::ConditionNumber);
        static_assert(r.success);
        static_assert(condition(Ac, Bc, r.K, pc) < 10.0);
    }
}
