// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// Generalized eigenvalues (QZ): hand-built pencils with known answers. The scipy comparisons are
// in test_oracle_spectral.cpp.

#include <cmath>
#include <random>

#include "damp/backend.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/eigen.hpp"
#include "damp/matrix/generalized_eigen.hpp"
#include "damp/matrix/matrix.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "jordan_blocks.hpp"
#include "nonfinite.hpp"

using namespace damp;
using damp::test::runtime_nan;

namespace {

/// Every expected root has a distinct computed root within tol·max(1, |root|).
template<size_t N, size_t M>
bool contains_roots(const damp::array<damp::complex<double>, N>& got, size_t n_got, const damp::array<damp::complex<double>, M>& want, double tol) {
    if (n_got != M) {
        return false;
    }
    damp::array<bool, N> used{};
    for (size_t i = 0; i < M; ++i) {
        bool found = false;
        for (size_t j = 0; j < n_got && !found; ++j) {
            if (!used[j] && damp::abs(got[j] - want[i]) <= tol * damp::max(1.0, damp::abs(want[i]))) {
                used[j] = true;
                found = true;
            }
        }
        if (!found) {
            return false;
        }
    }
    return true;
}

} // namespace

TEST_SUITE("Generalized eigenvalues") {
    TEST_CASE("B = I gives the eigenvalues of A") {
        const Matrix A{{1.0, 2.0, 0.0, -1.0}, {0.5, -3.0, 1.0, 0.0}, {1.0, 0.0, 2.0, 1.5}, {0.0, 1.0, -1.0, 0.5}};
        const auto   ge = mat::generalized_eigenvalues(A, Matrix<4, 4>::identity());
        const auto   ev = mat::eigenvalues(A);
        REQUIRE(ge.success);
        REQUIRE(ge.n_finite == 4);
        CHECK(contains_roots(ge.values, ge.n_finite, ev.values, 1e-12));
    }

    TEST_CASE("a singular B gives an infinite eigenvalue, constant-evaluated") {
        // det(A − λ·diag(1, 1, 0)) = 2(λ − 2)²
        constexpr Matrix A{{1.0, 2.0, 0.0}, {0.0, 3.0, 1.0}, {1.0, 0.0, 2.0}};
        constexpr Matrix B{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 0.0}};
        constexpr auto   ev = mat::generalized_eigenvalues(A, B);
        static_assert(ev.success && ev.n_finite == 2);
        CHECK(ev.values[0].real() == doctest::Approx(2.0).epsilon(1e-7)); // a double root: √ε
        CHECK(ev.values[1].real() == doctest::Approx(2.0).epsilon(1e-7));
    }

    TEST_CASE("a zero leading diagonal entry of B is chased down and deflated") {
        // det(A − λ·diag(0, 1, 1)) = λ² − 5λ + 8: 5/2 ± i√7/2
        const Matrix A{{1.0, 2.0, 0.0}, {0.0, 3.0, 1.0}, {1.0, 0.0, 2.0}};
        const Matrix B{{0.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
        const auto   ev = mat::generalized_eigenvalues(A, B);
        REQUIRE(ev.success);
        REQUIRE(ev.n_finite == 2);
        CHECK(ev.values[0].real() == doctest::Approx(2.5));
        CHECK(damp::abs(ev.values[0].imag()) == doctest::Approx(std::sqrt(7.0) / 2.0));
        CHECK(ev.values[1].imag() == doctest::Approx(-ev.values[0].imag())); // an exact conjugate pair
    }

    TEST_CASE("B = 0 has every eigenvalue at infinity") {
        const Matrix A{{1.0, 2.0, 0.0}, {0.0, 3.0, 1.0}, {1.0, 0.0, 2.0}};
        const auto   ev = mat::generalized_eigenvalues(A, Matrix<3, 3>{});
        CHECK(ev.success);
        CHECK(ev.n_finite == 0);
    }

    TEST_CASE("a non-finite entry is refused") {
        Matrix<2, 2> A = Matrix<2, 2>::identity();
        A(0, 1) = runtime_nan();
        CHECK_FALSE(mat::generalized_eigenvalues(A, Matrix<2, 2>::identity()).success);
    }

    TEST_CASE("float") {
        const Matrix A{{1.0f, 2.0f, 0.0f}, {0.0f, 3.0f, 1.0f}, {1.0f, 0.0f, 2.0f}};
        const Matrix B{{0.0f, 0.0f, 0.0f}, {0.0f, 1.0f, 0.0f}, {0.0f, 0.0f, 1.0f}};
        const auto   ev = mat::generalized_eigenvalues(A, B);
        REQUIRE(ev.success);
        REQUIRE(ev.n_finite == 2);
        CHECK(ev.values[0].real() == doctest::Approx(2.5f).epsilon(1e-5));
        const auto evd = ev.as<double>();
        CHECK(evd.n_finite == 2);
    }
}

TEST_SUITE("Generalized eigenvalues: close pairs and scaling") {
    TEST_CASE("a slow undamped mode beside a fast one keeps its frequency in float (#873)") {
        // ±3e-4·i beside 5: both diagonal entries of the mode's block are 0, and its small entry was dropped against ‖A‖
        const Matrix A{{0.0f, 1.0f, 0.0f}, {-9e-8f, 0.0f, 0.0f}, {0.0f, 0.0f, 5.0f}};
        const auto   ev = mat::generalized_eigenvalues(A, Matrix<3, 3, float>::identity());
        REQUIRE(ev.success);
        REQUIRE(ev.n_finite == 3);
        float mode = 0.0f;
        for (const auto& v : ev.values) {
            mode = damp::max(mode, v.imag());
        }
        CHECK(mode == doctest::Approx(3e-4f).epsilon(1e-5));
    }

    // The 2×2 block's eigenvalues came from the unshifted quadratic det(A − λB) = 0, whose
    // discriminant q₁² − 4q₂q₀ cancels when the two eigenvalues are close: their imaginary part
    // lost ε·λ²/gap, and whether they were real followed the sign of the cancelled difference.
    // A rotation by θ has eigenvalues c ± i·s exactly (c, s the stored cos θ, sin θ); at θ = 1e-4
    // in float and 1e-8 in double the old code returned a real double eigenvalue.
    TEST_CASE_TEMPLATE("a rotation pencil keeps its small imaginary part", T, float, double) {
        const T               theta = damp::is_same_v<T, float> ? static_cast<T>(1e-4) : static_cast<T>(1e-8);
        const T               c = damp::cos(theta);
        const T               s = damp::sin(theta);
        const Matrix<2, 2, T> A{{c, -s}, {s, c}};
        const T               e = eps<T>();
        const auto            ev = mat::generalized_eigenvalues(A, Matrix<2, 2, T>::identity());
        REQUIRE(ev.success);
        REQUIRE(ev.n_finite == 2);
        CHECK(damp::abs(ev.values[0].real() - c) <= T{4} * e);
        CHECK(damp::abs(ev.values[0].imag() - s) <= T{8} * e * s); // to the digits of s, not of 1
        CHECK(ev.values[1].real() == ev.values[0].real());
        CHECK(ev.values[1].imag() == -ev.values[0].imag());

        // The same eigenvalues from (A·Bt, Bt): the rounding of A·Bt moves them by a few ε.
        const Matrix<2, 2, T> Bt{{T{2}, T{0.5}}, {T{0}, T{0.25}}};
        const auto            evt = mat::generalized_eigenvalues(Matrix<2, 2, T>(A * Bt), Bt);
        REQUIRE(evt.success);
        REQUIRE(evt.n_finite == 2);
        const damp::complex<T> want{c, s};
        const T                err0 = damp::min(damp::abs(evt.values[0] - want), damp::abs(evt.values[1] - want));
        CHECK(err0 <= T{32} * e);
        CHECK(damp::abs(evt.values[0].imag()) > s / T{2});
    }

    // A symmetric A with B = I has real eigenvalues a + g/2 ± √(g²/4 + d²). With d and g small
    // the old discriminant cancelled to a negative number and reported a complex pair (216 of
    // 40,000 such double pencils, more under x86-64-v3); the shifted one is (g/2)² + d².
    TEST_CASE_TEMPLATE("a symmetric pencil with close eigenvalues stays real", T, float, double) {
        const bool            f = damp::is_same_v<T, float>;
        const T               a = T{1} + T{0.0009765625};                                                          // 1 + 2⁻¹⁰, exact
        const T               d = f ? static_cast<T>(3.814697265625e-06) : static_cast<T>(1.4551915228366852e-11); // 2⁻¹⁸, 2⁻³⁶
        const T               g = f ? static_cast<T>(6.103515625e-05) : static_cast<T>(7.450580596923828125e-09);  // 2⁻¹⁴, 2⁻²⁷
        const Matrix<2, 2, T> A{{a, d}, {d, a + g}};
        const auto            ev = mat::generalized_eigenvalues(A, Matrix<2, 2, T>::identity());
        REQUIRE(ev.success);
        REQUIRE(ev.n_finite == 2);
        const double mid = static_cast<double>(a) + (static_cast<double>(g) / 2.0);
        const double half_gap = std::hypot(static_cast<double>(g) / 2.0, static_cast<double>(d));
        const double want_hi = mid + half_gap;
        const double want_lo = mid - half_gap;
        const double tol = 4.0 * static_cast<double>(eps<T>());
        for (size_t i = 0; i < 2; ++i) {
            CHECK(ev.values[i].imag() == T{0});
        }
        const double hi = static_cast<double>(damp::max(ev.values[0].real(), ev.values[1].real()));
        const double lo = static_cast<double>(damp::min(ev.values[0].real(), ev.values[1].real()));
        CHECK(damp::abs(hi - want_hi) <= tol);
        CHECK(damp::abs(lo - want_lo) <= tol);
    }

    // The first column of the double-shift polynomial is quadratic in A·B⁻¹, so on the pencil as
    // given it overflowed or underflowed once ‖A‖/‖B‖ left about [2⁻⁶⁰, 2⁶⁰] in float and
    // [2⁻⁴⁹⁷, 2⁵⁰⁸] in double, and the sweep failed. A and B are now scaled by powers of two
    // (exact), so the eigenvalues of (2ᵏA, B) are those of (A, B) times 2ᵏ to rounding.
    TEST_CASE_TEMPLATE("a pencil with an extreme ‖A‖/‖B‖ is solved by exact scaling", T, float, double) {
        const Matrix<5, 5, T> A{
            {T{1}, T{2}, T{0.5}, T{-1}, static_cast<T>(0.3)},
            {T{0.5}, T{-3}, T{1}, T{0}, T{2}},
            {T{1}, T{0.25}, T{2}, T{1.5}, static_cast<T>(-0.7)},
            {T{0}, T{1}, T{-1}, T{0.5}, static_cast<T>(1.1)},
            {static_cast<T>(0.9), static_cast<T>(-0.4), static_cast<T>(0.3), T{2}, static_cast<T>(-1.2)},
        };
        const Matrix<5, 5, T> B{
            {T{2}, static_cast<T>(0.1), T{0}, static_cast<T>(0.3), static_cast<T>(-0.2)},
            {static_cast<T>(0.4), T{1}, static_cast<T>(0.2), T{0}, static_cast<T>(0.1)},
            {T{0}, static_cast<T>(-0.3), T{1.5}, static_cast<T>(0.2), T{0}},
            {static_cast<T>(0.1), T{0}, static_cast<T>(0.4), static_cast<T>(0.8), static_cast<T>(0.3)},
            {T{0}, static_cast<T>(0.2), T{0}, static_cast<T>(-0.1), static_cast<T>(1.2)},
        };
        const auto ref = mat::generalized_eigenvalues(A, B);
        REQUIRE(ref.success);
        REQUIRE(ref.n_finite == 5);
        const bool f = damp::is_same_v<T, float>;
        struct Scale {
            int a; ///< A times 2^a
            int b; ///< B times 2^b
        };
        const Scale scales[] = {
            {f ? 80 : 600, 0},
            {f ? -80 : -600, 0},
            {0, f ? 80 : 600},
            {0, f ? -80 : -600},
            {f ? 100 : 1000, -20},
            {f ? -100 : -1000, f ? -110 : -1010},
        };
        for (const Scale sc : scales) {
            CAPTURE(sc.a);
            CAPTURE(sc.b);
            Matrix<5, 5, T> As{};
            Matrix<5, 5, T> Bs{};
            for (size_t i = 0; i < 5; ++i) {
                for (size_t j = 0; j < 5; ++j) {
                    As(i, j) = std::ldexp(A(i, j), sc.a);
                    Bs(i, j) = std::ldexp(B(i, j), sc.b);
                }
            }
            const auto ev = mat::generalized_eigenvalues(As, Bs);
            REQUIRE(ev.success);
            REQUIRE(ev.n_finite == 5);
            damp::array<damp::complex<double>, 5> got{};
            damp::array<damp::complex<double>, 5> want{};
            for (size_t i = 0; i < 5; ++i) {
                got[i] = {std::ldexp(static_cast<double>(ev.values[i].real()), sc.b - sc.a), std::ldexp(static_cast<double>(ev.values[i].imag()), sc.b - sc.a)};
                want[i] = {static_cast<double>(ref.values[i].real()), static_cast<double>(ref.values[i].imag())};
            }
            CHECK(contains_roots(got, 5, want, 8.0 * static_cast<double>(eps<T>())));
        }
    }

    TEST_CASE_TEMPLATE("an eigenvalue too large for the type fails the pencil", T, float, double) {
        const int       k = damp::numeric_limits<T>::max_exponent - 4; // λ ≈ 2^(2k) overflows
        Matrix<2, 2, T> A{{T{1}, T{2}}, {T{0}, T{3}}};
        Matrix<2, 2, T> B = Matrix<2, 2, T>::identity();
        for (size_t i = 0; i < 2; ++i) {
            for (size_t j = 0; j < 2; ++j) {
                A(i, j) = std::ldexp(A(i, j), k);
                B(i, j) = std::ldexp(B(i, j), -k);
            }
        }
        CHECK_FALSE(mat::generalized_eigenvalues(A, B).success);
        const Matrix<1, 1, T> a1{std::ldexp(T{1}, k)};
        const Matrix<1, 1, T> b1{std::ldexp(T{1}, -k)};
        CHECK_FALSE(mat::generalized_eigenvalues(a1, b1).success);
        CHECK(mat::generalized_eigenvalues(a1, a1).success);
    }
}

TEST_SUITE("Generalized Schur form") {
    template<size_t N, typename T>
    Matrix<N, N, T> random_matrix(std::mt19937 & gen) {
        std::uniform_real_distribution<double> u(-1.0, 1.0);
        Matrix<N, N, T>                        M{};
        for (size_t i = 0; i < N; ++i) {
            for (size_t j = 0; j < N; ++j) {
                M(i, j) = static_cast<T>(u(gen));
            }
        }
        return M;
    }

    /** ‖FᵀG − Zᵀ(AᵀB)Z‖ over the scale: zero for F = QᵀAZ, G = QᵀBZ with any orthogonal Q. */
    template<size_t N, typename T>
    double gram_error(const Matrix<N, N, T>& F, const Matrix<N, N, T>& G, const Matrix<N, N, T>& A, const Matrix<N, N, T>& B, const Matrix<N, N, T>& Z) {
        const Matrix<N, N, T> d = (F.transpose() * G) - (Z.transpose() * A.transpose() * B * Z);
        return static_cast<double>(d.norm()) / static_cast<double>(A.norm() * B.norm());
    }

    template<size_t N, typename T>
    void check_form(const mat::detail::GeneralizedSchur<N, T>& f, const Matrix<N, N, T>& A, const Matrix<N, N, T>& B) {
        const double tol = 64.0 * static_cast<double>(N) * static_cast<double>(eps<T>());
        for (size_t i = 0; i < N; ++i) {
            for (size_t j = 0; j < i; ++j) {
                CHECK(f.P(i, j) == T{0});
                if (j + 1 < i) {
                    CHECK(f.S(i, j) == T{0});
                }
            }
            if (i + 2 < N) {
                CHECK((f.S(i + 1, i) == T{0} || f.S(i + 2, i + 1) == T{0}));
            }
        }
        CHECK(static_cast<double>(Matrix<N, N, T>(f.Z.transpose() * f.Z - Matrix<N, N, T>::identity()).norm()) <= tol);
        CHECK(gram_error(f.S, f.S, A, A, f.Z) <= tol);
        CHECK(gram_error(f.S, f.P, A, B, f.Z) <= tol);
        CHECK(gram_error(f.P, f.P, B, B, f.Z) <= tol);
    }

    TEST_CASE_TEMPLATE("a pencil with several Jordan blocks at one eigenvalue converges (#543)", T, float, double) {
        std::mt19937 gen(543);
        for (const double lambda : {0.0, 0.5, -1.0}) {
            CAPTURE(lambda);
            for (int trial = 0; trial < 5000; ++trial) {
                CAPTURE(trial);
                const Matrix<6, 6>    B = damp::test::diagonally_heavy<6>(gen);
                const Matrix<6, 6>    A = B * damp::test::repeated_jordan_blocks<6>(gen, 3, lambda);
                const Matrix<6, 6, T> At = damp::as<T>(A);
                const Matrix<6, 6, T> Bt = damp::as<T>(B);
                CHECK(mat::generalized_eigenvalues(At, Bt).success);
                const auto f = mat::detail::generalized_schur(At, Bt);
                REQUIRE(f.success);
            }
        }
    }

    TEST_CASE_TEMPLATE("QZ keeps the form and its right vectors, and the ordering leads with |λ| < 1", T, float, double) {
        constexpr size_t N = 8;
        std::mt19937     gen(459);
        size_t           pairs_moved = 0;
        for (int trial = 0; trial < 40; ++trial) {
            CAPTURE(trial);
            Matrix<N, N, T> A = random_matrix<N, T>(gen);
            Matrix<N, N, T> B = random_matrix<N, T>(gen);
            // The largest entry 1, as the form is scaled.
            A(0, 0) = T(1);
            B(0, 0) = T(1);
            if (trial % 4 == 1) { // an infinite and a zero eigenvalue
                for (size_t j = 0; j < N; ++j) {
                    B(3, j) = B(5, j);
                    A(6, j) = A(2, j);
                }
            }
            const Matrix<N, N, T> Bs = B * T(4); // |λ| < 1 is the pencil's own, whatever scale the form is kept in
            const auto            ev = mat::generalized_eigenvalues(A, Bs);
            REQUIRE(ev.success);
            size_t inside = 0;
            for (size_t i = 0; i < ev.n_finite; ++i) {
                inside += (ev.values[i].abs() < T(1)) ? 1u : 0u;
            }
            auto f = mat::detail::generalized_schur(A, Bs);
            REQUIRE(f.success);
            check_form(f, A, B);
            CHECK(mat::detail::order_inside_unit_circle(f) == inside);
            check_form(f, A, B);
            for (size_t i = 0; i < N; ++i) {
                if (i + 1 < N && f.S(i + 1, i) != T(0)) {
                    const T num = (f.S(i, i) * f.S(i + 1, i + 1)) - (f.S(i, i + 1) * f.S(i + 1, i));
                    CHECK((damp::abs(num) < T(16) * damp::abs(f.P(i, i) * f.P(i + 1, i + 1))) == (i < inside));
                    ++pairs_moved;
                    ++i;
                } else {
                    CHECK((damp::abs(f.S(i, i)) < T(4) * damp::abs(f.P(i, i))) == (i < inside));
                }
            }
        }
        CHECK(pairs_moved > 40); // the 2×2 exchanges ran
    }
}
