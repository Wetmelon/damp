// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <initializer_list>
#include <limits>
#include <numbers>
#include <random>

#include "damp/backend.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/decomposition.hpp"
#include "damp/matrix/eigen.hpp"
#include "damp/matrix/generalized_eigen.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/matrix_traits.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "jordan_blocks.hpp"
#include "nonfinite.hpp"

using namespace damp;
using damp::test::runtime_inf;
using damp::test::runtime_nan;
using namespace damp::mat;

namespace {
constexpr double kEps = std::numeric_limits<double>::epsilon();

template<size_t N>
double eigen_residual(const Matrix<N, N, double>& A, const mat::EigenResult<N, double>& r, size_t i) {
    double res = 0.0;
    for (size_t row = 0; row < N; ++row) {
        double av = 0.0;
        for (size_t k = 0; k < N; ++k) {
            av += A(row, k) * r.schur_vectors(k, i);
        }
        res = std::fmax(res, std::fabs(av - (r.values[i].real() * r.schur_vectors(row, i))));
    }
    return res;
}

} // namespace

TEST_CASE("Complex Matrix Support") {
    using Cplx = damp::complex<double>;

    SUBCASE("Complex matrix creation") {
        Matrix<2, 2, Cplx> A;
        A(0, 0) = Cplx{1.0, 2.0};
        A(0, 1) = Cplx{3.0, -1.0};
        A(1, 0) = Cplx{-2.0, 1.0};
        A(1, 1) = Cplx{0.0, 1.0};

        CHECK(A(0, 0).real() == 1.0);
        CHECK(A(0, 0).imag() == 2.0);
    }
}

TEST_CASE("Eigen Decomposition") {
    SUBCASE("2x2 symmetric matrix") {
        Mat2<double> A = {{4.0, 1.0}, {1.0, 3.0}};
        auto         result = mat::eigenvalues(A);

        CHECK(result.success);

        auto lambda1 = result.values[0];
        auto lambda2 = result.values[1];

        CHECK(std::abs(lambda1.imag()) < 1e-6);
        CHECK(std::abs(lambda2.imag()) < 1e-6);

        double ev1 = lambda1.real();
        double ev2 = lambda2.real();

        if (ev1 < ev2) {
            damp::swap(ev1, ev2);
        }

        CHECK(ev1 == doctest::Approx(4.618).epsilon(0.01));
        CHECK(ev2 == doctest::Approx(2.382).epsilon(0.01));
    }

    SUBCASE("3x3 symmetric: Schur vectors satisfy A v ≈ λ v") {
        // Non-diagonal SPD-ish matrix so the Schur basis is a real eigenbasis.
        Mat3<double> A = {
            {4.0, 1.0, 0.5},
            {1.0, 3.0, 0.2},
            {0.5, 0.2, 2.0},
        };
        auto result = mat::eigenvalues(A);
        REQUIRE(result.success);

        for (size_t i = 0; i < 3; ++i) {
            ColVec<3, double> v{
                result.schur_vectors(0, i),
                result.schur_vectors(1, i),
                result.schur_vectors(2, i),
            };
            const double nrm = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
            REQUIRE(nrm > 1e-12);
            v = v * (1.0 / nrm);
            const auto   Av = A * v;
            const double lam = result.values[i].real();
            CHECK(Av[0] == doctest::Approx(lam * v[0]).epsilon(1e-5));
            CHECK(Av[1] == doctest::Approx(lam * v[1]).epsilon(1e-5));
            CHECK(Av[2] == doctest::Approx(lam * v[2]).epsilon(1e-5));
        }
    }

    SUBCASE("Diagonal matrix") {
        Mat3<double> D = {{2.0, 0.0, 0.0}, {0.0, 5.0, 0.0}, {0.0, 0.0, -3.0}};

        auto result = mat::eigenvalues(D);
        CHECK(result.success);

        std::array<double, 3> evs{};
        for (size_t i = 0; i < 3; ++i) {
            evs[i] = result.values[i].real();
            CHECK(std::abs(result.values[i].imag()) < 1e-6);
        }

        std::ranges::sort(evs);

        CHECK(evs[0] == doctest::Approx(-3.0));
        CHECK(evs[1] == doctest::Approx(2.0));
        CHECK(evs[2] == doctest::Approx(5.0));
    }

    SUBCASE("2x2 general matrix (Buck converter closed-loop)") {
        // This is approximately what the Buck converter A-B*K looks like
        // with large values typical of power electronics
        Mat2<double> A_cl = {{-3e4, -5e3}, {6.8e4, -6.8e3}};

        auto result = mat::eigenvalues(A_cl);
        CHECK(result.success);

        // Both eigenvalues should be computed (non-zero)
        double ev1 = result.values[0].real();
        double ev2 = result.values[1].real();

        CHECK(ev1 != 0.0);
        CHECK(ev2 != 0.0);
        // trace = -3e4 - 6.8e3 = -36800, so sum of eigenvalues should be this
        CHECK(ev1 + ev2 == doctest::Approx(-36800.0).epsilon(0.01));
    }

    SUBCASE("2x2 consteval eigenvalue computation") {
        // Test that eigenvalues work in consteval context
        constexpr Mat2<double> A_cl = {{-3e4, -5e3}, {6.8e4, -6.8e3}};
        constexpr auto         result = mat::eigenvalues(A_cl);

        static_assert(result.success, "Eigenvalue computation should converge");

        constexpr double ev1 = result.values[0].real();
        constexpr double ev2 = result.values[1].real();

        // At compile time, verify eigenvalues are non-zero
        static_assert(ev1 != 0.0 || ev2 != 0.0, "At least one eigenvalue should be non-zero");

        CHECK(ev1 != 0.0);
        CHECK(ev2 != 0.0);
        CHECK(ev1 + ev2 == doctest::Approx(-36800.0).epsilon(0.01));
    }
}

TEST_CASE("mat::eigenvalues - 1x1 matrix") {
    Matrix A = {{5.0}};

    auto result = mat::eigenvalues(A);

    CHECK(result.success);
    CHECK(result.values[0].real() == doctest::Approx(5.0));
}

TEST_CASE("mat::eigenvalues - 2x2 diagonal matrix") {
    Matrix A = {
        {3.0, 0.0},
        {0.0, 7.0}
    };

    auto result = mat::eigenvalues(A);

    CHECK(result.success);
    // Eigenvalues should be 3 and 7 (on diagonal)
    CHECK((result.values[0].real() == doctest::Approx(3.0) || result.values[0].real() == doctest::Approx(7.0)));
    CHECK((result.values[1].real() == doctest::Approx(7.0) || result.values[1].real() == doctest::Approx(3.0)));
}

TEST_CASE("mat::eigenvalues - 2x2 symmetric matrix") {
    // Symmetric matrix with known eigenvalues
    Matrix A = {
        {4.0, 1.0},
        {1.0, 4.0}
    };

    auto result = mat::eigenvalues(A);

    CHECK(result.success);
    // Eigenvalues should be 3 and 5
    double lambda1 = result.values[0].real();
    double lambda2 = result.values[1].real();

    // Check that we got both eigenvalues (order may vary)
    bool has_3 = (std::abs(lambda1 - 3.0) < 1e-6 || std::abs(lambda2 - 3.0) < 1e-6);
    bool has_5 = (std::abs(lambda1 - 5.0) < 1e-6 || std::abs(lambda2 - 5.0) < 1e-6);

    CHECK(has_3);
    CHECK(has_5);
}

TEST_CASE("mat::eigenvalues - 2x2 identity matrix") {
    Matrix<2, 2> A = Matrix<2, 2>::identity();

    auto result = mat::eigenvalues(A);

    CHECK(result.success);
    CHECK(result.values[0].real() == doctest::Approx(1.0));
    CHECK(result.values[1].real() == doctest::Approx(1.0));
}

TEST_CASE("mat::eigenvalues - 3x3 symmetric matrix") {
    // Symmetric matrix
    Matrix A = {
        {6.0, 2.0, 1.0},
        {2.0, 3.0, 1.0},
        {1.0, 1.0, 1.0}
    };

    auto result = mat::eigenvalues(A);

    CHECK(result.success);

    // Sum of eigenvalues should equal trace
    double trace = A(0, 0) + A(1, 1) + A(2, 2);
    double sum_eigenvalues = result.values[0].real() + result.values[1].real() + result.values[2].real();
    CHECK(sum_eigenvalues == doctest::Approx(trace).epsilon(1e-5));
}

TEST_CASE("mat::eigenvalues - positive definite matrix") {
    // Positive definite matrix (all eigenvalues should be positive)
    Matrix A = {
        {2.0, 0.5},
        {0.5, 2.0}
    };

    auto result = mat::eigenvalues(A);

    CHECK(result.success);
    CHECK(result.values[0].real() > 0.0);
    CHECK(result.values[1].real() > 0.0);
}

TEST_CASE("mat::eigenvalues - negative eigenvalues") {
    // Matrix with negative eigenvalues
    Matrix A = {
        {-3.0, 0.0},
        {0.0, -5.0}
    };

    auto result = mat::eigenvalues(A);

    CHECK(result.success);
    CHECK(result.values[0].real() == doctest::Approx(-3.0));
    CHECK(result.values[1].real() == doctest::Approx(-5.0));
}

TEST_CASE("mat::eigenvalues - check for positive definiteness") {
    SUBCASE("positive definite matrix") {
        Matrix Q = {
            {2.0, 0.1, 0.1},
            {0.1, 2.0, 0.1},
            {0.1, 0.1, 2.0}
        };

        auto result = mat::eigenvalues(Q);

        if (result.success) {
            bool all_positive = true;
            for (size_t i = 0; i < 3; ++i) {
                if (result.values[i].real() <= 0.0) {
                    all_positive = false;
                    break;
                }
            }
            CHECK(all_positive);
        }
    }

    SUBCASE("non-positive definite matrix") {
        Matrix Q = {
            {1.0, 2.0},
            {2.0, 1.0}
        };

        auto result = mat::eigenvalues(Q);

        if (result.success) {
            // Should have eigenvalues 3 and -1
            double lambda1 = result.values[0].real();
            double lambda2 = result.values[1].real();

            bool has_negative = (lambda1 < 0.0 || lambda2 < 0.0);
            CHECK(has_negative);
        }
    }
}

TEST_CASE("mat::eigenvalues - zero matrix") {
    Matrix<2, 2> A = Matrix<2, 2>::zeros();

    auto result = mat::eigenvalues(A);

    // Zero matrix should converge immediately (already diagonal)
    // or may not converge if QR decomposition fails
    // Either way, eigenvalues should be zero
    CHECK(result.values[0].real() == doctest::Approx(0.0));
    CHECK(result.values[1].real() == doctest::Approx(0.0));
}

namespace {

// Largest |A - B| element over an N x M pair.
template<size_t N, size_t M>
double max_abs_diff(const Matrix<N, M>& A, const Matrix<N, M>& B) {
    double worst = 0.0;
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = 0; j < M; ++j) {
            worst = damp::max(worst, std::abs(A(i, j) - B(i, j)));
        }
    }
    return worst;
}

// Returns {real, imag} eigenvalue pairs sorted by real then imag part, reading
// the QR/Schur result's diagonal real part and corresponding imaginary part.
template<size_t N>
std::array<damp::pair<double, double>, N> eig_pairs(const EigenResult<N, double>& r) {
    std::array<damp::pair<double, double>, N> out;
    for (size_t i = 0; i < N; ++i) {
        out[i] = {r.values[i].real(), r.values[i].imag()};
    }
    std::sort(out.begin(), out.end());
    return out;
}

} // namespace

TEST_CASE("mat::qr reconstructs A and Q is orthonormal") {
    SUBCASE("square 3x3") {
        Matrix A = {
            {12.0, -51.0, 4.0},
            {6.0, 167.0, -68.0},
            {-4.0, 24.0, -41.0},
        };
        auto qr = mat::qr(A);
        for (size_t j = 0; j < 3; ++j) {
            REQUIRE(qr.R(j, j) != 0.0); // no column dropped as roundoff
        }

        // Q * R == A
        CHECK(max_abs_diff(qr.Q * qr.R, A) < 1e-9);

        // Qᵀ Q == I (orthonormal columns)
        Matrix<3, 3> QtQ = qr.Q.transpose() * qr.Q;
        CHECK(max_abs_diff(QtQ, Matrix<3, 3>::identity()) < 1e-9);

        // R is upper triangular
        CHECK(std::abs(qr.R(1, 0)) < 1e-9);
        CHECK(std::abs(qr.R(2, 0)) < 1e-9);
        CHECK(std::abs(qr.R(2, 1)) < 1e-9);
    }

    SUBCASE("tall 4x2") {
        Matrix A = {
            {1.0, 2.0},
            {3.0, 4.0},
            {5.0, 6.0},
            {7.0, 9.0},
        };
        auto qr = mat::qr(A);
        REQUIRE(qr.R(0, 0) != 0.0);
        REQUIRE(qr.R(1, 1) != 0.0);
        CHECK(max_abs_diff(qr.Q * qr.R, A) < 1e-9);
        // Columns of Q orthonormal: QᵀQ == I_2
        Matrix<2, 2> QtQ = qr.Q.transpose() * qr.Q;
        CHECK(max_abs_diff(QtQ, Matrix<2, 2>::identity()) < 1e-9);
    }
}

template<typename M>
concept has_real_eigensolver = requires(const M& m) { mat::eigenvalues(m); mat::generalized_eigenvalues(m, m); };

TEST_CASE("the real eigen solvers refuse a complex matrix at the signature, and a default result is not a success") {
    // Regression: complex T compiled into the real QR / QZ and failed deep inside, and a
    // default-constructed EigenResult claimed converged.
    static_assert(has_real_eigensolver<Matrix<2, 2, double>>);
    static_assert(has_real_eigensolver<Matrix<2, 2, float>>);
    static_assert(!has_real_eigensolver<Matrix<2, 2, damp::complex<double>>>);
    static_assert(!mat::EigenResult<2, double>{}.success);
    static_assert(!mat::EigenResult<2, double>{});
    CHECK(static_cast<bool>(mat::eigenvalues(Matrix{{1.0, 0.0}, {0.0, 2.0}})));
}

TEST_CASE("eigenvalues come back as a list, like the pole lists") {
    using List = damp::array<damp::complex<double>, 3>;
    static_assert(damp::is_same_v<decltype(mat::EigenResult<3, double>::values), List>);
    static_assert(damp::is_same_v<decltype(mat::GeneralizedEigenResult<3, double>::values), List>);
}

TEST_CASE("mat::eigenvalues resolves complex conjugate eigenvalues") {
    SUBCASE("2x2 pure rotation has eigenvalues ±i") {
        Matrix A = {
            {0.0, -1.0},
            {1.0, 0.0},
        };
        auto r = mat::eigenvalues(A);
        REQUIRE(r.success);
        CHECK(std::abs(r.values[0].real()) < 1e-9);
        CHECK(std::abs(r.values[1].real()) < 1e-9);
        CHECK(std::abs(std::abs(r.values[0].imag()) - 1.0) < 1e-9);
        CHECK(r.values[0].imag() == doctest::Approx(-r.values[1].imag())); // conjugate pair
    }

    SUBCASE("2x2 damped oscillator: λ = -1 ± 2i") {
        // [[-1, -2], [2, -1]] has eigenvalues -1 ± 2i.
        Matrix A = {
            {-1.0, -2.0},
            {2.0, -1.0},
        };
        auto r = mat::eigenvalues(A);
        REQUIRE(r.success);
        CHECK(r.values[0].real() == doctest::Approx(-1.0).epsilon(1e-9));
        CHECK(r.values[1].real() == doctest::Approx(-1.0).epsilon(1e-9));
        CHECK(std::abs(std::abs(r.values[0].imag()) - 2.0) < 1e-9);
    }

    SUBCASE("mat::eigenvalues now resolves complex pairs (Francis double-shift)") {
        // Previously the QR path returned only real parts. With the Francis
        // double-shift it resolves the 2x2 block into a true conjugate pair.
        Matrix A = {
            {0.0, -1.0},
            {1.0, 0.0},
        };
        auto r = mat::eigenvalues(A);
        REQUIRE(r.success);
        CHECK(std::abs(r.values[0].real()) < 1e-9);
        CHECK(std::abs(r.values[1].real()) < 1e-9);
        CHECK(std::abs(std::abs(r.values[0].imag()) - 1.0) < 1e-9);
        CHECK(r.values[0].imag() == doctest::Approx(-r.values[1].imag()));
    }

    SUBCASE("mat::eigenvalues - 6x6 mixed real and two complex pairs") {
        // Block diagonal: rotation(4±3i), real 2 and -1, rotation(±5i).
        Matrix A = {
            {4.0, -3.0, 0.0, 0.0, 0.0, 0.0},
            {3.0, 4.0, 0.0, 0.0, 0.0, 0.0},
            {0.0, 0.0, 2.0, 0.0, 0.0, 0.0},
            {0.0, 0.0, 0.0, -1.0, 0.0, 0.0},
            {0.0, 0.0, 0.0, 0.0, 0.0, -5.0},
            {0.0, 0.0, 0.0, 0.0, 5.0, 0.0},
        };
        auto r = mat::eigenvalues(A);
        REQUIRE(r.success);
        auto                                      got = eig_pairs(r);
        std::array<damp::pair<double, double>, 6> want = {{
            {-1.0, 0.0},
            {2.0, 0.0},
            {4.0, -3.0},
            {4.0, 3.0},
            {0.0, -5.0},
            {0.0, 5.0},
        }};
        std::ranges::sort(want);
        for (size_t i = 0; i < 6; ++i) {
            CHECK(got[i].first == doctest::Approx(want[i].first).epsilon(1e-9));
            CHECK(got[i].second == doctest::Approx(want[i].second).epsilon(1e-9));
        }
    }

    SUBCASE("companion matrix recovers polynomial roots 1..5") {
        // Companion of (x-1)(x-2)(x-3)(x-4)(x-5): eigenvalues 1,2,3,4,5.
        Matrix A = {
            {15.0, -85.0, 225.0, -274.0, 120.0},
            {1.0, 0.0, 0.0, 0.0, 0.0},
            {0.0, 1.0, 0.0, 0.0, 0.0},
            {0.0, 0.0, 1.0, 0.0, 0.0},
            {0.0, 0.0, 0.0, 1.0, 0.0},
        };
        auto r = mat::eigenvalues(A);
        REQUIRE(r.success);
        auto got = eig_pairs(r);
        for (size_t i = 0; i < 5; ++i) {
            CHECK(got[i].first == doctest::Approx(static_cast<double>(i + 1)).epsilon(1e-6));
            CHECK(std::abs(got[i].second) < 1e-6);
        }
    }
}

TEST_CASE("mat::eigenvalues is constexpr-evaluable") {
    // Locks that the Hessenberg + Francis path contains no construct that
    // breaks constant evaluation (design-time eigenvalue computation).
    constexpr auto spectrum_ok = []() consteval {
        Matrix A = {
            {2.0, -1.0, 0.0},
            {-1.0, 2.0, -1.0},
            {0.0, -1.0, 2.0},
        };
        auto r = mat::eigenvalues(A);
        if (!r.success) {
            return false;
        }
        // trace is preserved: sum of eigenvalues == 6
        double s = r.values[0].real() + r.values[1].real() + r.values[2].real();
        return damp::abs(s - 6.0) < 1e-9;
    };
    static_assert(spectrum_ok(), "mat::eigenvalues must work at compile time");
    CHECK(spectrum_ok());
}

TEST_CASE("mat::eigenvalues - 4x4 symmetric matches known spectrum") {
    // Tridiagonal [2 on diag, -1 off-diag] has eigenvalues
    // 2 - 2cos(k·π/5), k=1..4.
    Matrix A = {
        {2.0, -1.0, 0.0, 0.0},
        {-1.0, 2.0, -1.0, 0.0},
        {0.0, -1.0, 2.0, -1.0},
        {0.0, 0.0, -1.0, 2.0},
    };
    auto r = mat::eigenvalues(A);
    REQUIRE(r.success);

    std::array<double, 4> want{};
    for (size_t k = 1; k <= 4; ++k) {
        want[k - 1] = 2.0 - (2.0 * std::cos(static_cast<double>(k) * std::numbers::pi / 5.0));
    }

    auto got = eig_pairs(r);
    std::ranges::sort(want);
    for (size_t i = 0; i < 4; ++i) {
        CHECK(got[i].first == doctest::Approx(want[i]).epsilon(1e-6));
        CHECK(std::abs(got[i].second) < 1e-6); // symmetric => real spectrum
    }
}

TEST_SUITE("mat::eigenvalues balancing") {
    // T = diag(1, 1e6, 1e-6) applied as a similarity leaves the spectrum alone but puts entries
    // of 1e12 next to entries of 1e-12. Without balancing the QR iteration's backward error
    // eps·‖A‖ ≈ 2e-4 lands on eigenvalues of size 1; with it the eigenvalues come back to
    // relative precision, and the first Schur vector is still an eigenvector.
    TEST_CASE("a badly scaled similarity keeps the eigenvalues and the leading eigenvector") {
        const Matrix A0{{2.0, 1.0, 0.0}, {0.0, 3.0, 1.0}, {0.5, 0.0, 5.0}}; // real spectrum
        const double s[3] = {1.0, 1.0e6, 1.0e-6};
        Matrix<3, 3> A{};
        for (size_t i = 0; i < 3; ++i) {
            for (size_t j = 0; j < 3; ++j) {
                A(i, j) = s[i] * A0(i, j) / s[j];
            }
        }
        const auto ref = mat::eigenvalues(A0);
        const auto got = mat::eigenvalues(A);
        REQUIRE(ref.success);
        REQUIRE(got.success);
        for (size_t i = 0; i < 3; ++i) {
            // match each eigenvalue of A to the nearest of A0
            double best = 1e300;
            for (size_t k = 0; k < 3; ++k) {
                best = std::min(best, (got.values[i] - ref.values[k]).abs());
            }
            CHECK(best <= 1e-10 * ref.values[i].abs());
        }
        // The first Schur vector is an eigenvector of A: ‖A v − λ v‖ small relative to ‖A v‖.
        ColVec<3, double> v{got.schur_vectors(0, 0), got.schur_vectors(1, 0), got.schur_vectors(2, 0)};
        const auto        Av = A * v;
        const double      lam = got.values[0].real();
        double            res = 0.0;
        double            scale = 0.0;
        for (size_t i = 0; i < 3; ++i) {
            res = std::max(res, std::fabs(Av[i] - (lam * v[i])));
            scale = std::max(scale, std::fabs(Av[i]));
        }
        CHECK(res <= 1e-9 * scale);
    }
}

TEST_SUITE("Francis QR on the Hessenberg form") {
    // Run the Schur reduction without balancing, so the test sees the iteration itself.
    template<size_t N>
    struct Schur {
        Matrix<N, N>           T{};
        Matrix<N, N>           Z{};
        damp::array<double, N> wr{};
        damp::array<double, N> wi{};
        bool                   converged{false};
    };

    template<size_t N>
    Schur<N> schur(const Matrix<N, N>& A) {
        Schur<N> s;
        s.T = A;
        mat::detail::hessenberg_reduce(s.T, s.Z);
        s.converged = mat::detail::francis_qr(s.T, s.Z, s.wr, s.wi);
        return s;
    }

    // h₃₂ = 1e-16 passes the classic test |h₃₂| ≤ ε(|h₂₂| + |h₃₃|) and used to be zeroed,
    // returning h₃₃ = 1e-20 as an eigenvalue. The eigenvalue is 1e-20 − h₂₃h₃₂/(h₂₂ − h₃₃)
    // ≈ −9e-20: the product h₂₃h₃₂ = 1e-19 is what moves it, and Ahues–Tisseur compares that
    // product, not h₃₂ alone, against ε|h₃₃||h₂₂ − h₃₃|.
    TEST_CASE("a graded Hessenberg matrix keeps its tiny eigenvalue (Ahues–Tisseur)") {
        const Matrix           H{{2.0, 1.0, 1.0}, {0.0, 1.0, 1e-3}, {0.0, 1e-16, 1e-20}};
        auto                   T = H;
        auto                   Z = Matrix<3, 3>::identity();
        damp::array<double, 3> wr{};
        damp::array<double, 3> wi{};
        REQUIRE(mat::detail::francis_qr(T, Z, wr, wi));
        double smallest = wr[0];
        for (const double w : wr) {
            if (std::fabs(w) < std::fabs(smallest)) {
                smallest = w;
            }
        }
        const double exact = 1e-20 - (1e-19 / (1.0 - 1e-20 + 1e-19));
        CHECK(std::fabs(smallest - exact) <= 1e-12 * std::fabs(exact)); // relative: Approx would add an absolute 1e-12
    }

    // A cyclic permutation has all its eigenvalues on the unit circle and stalls the Francis
    // shift; only the exceptional shifts move it. Two cycles take the schedule once per
    // eigenvalue (it passed before the count restarted at each deflation, too).
    TEST_CASE("two permutation cycles converge through exceptional shifts") {
        Matrix<6, 6> P{};
        P(1, 0) = P(2, 1) = P(0, 2) = 1.0; // 3-cycle
        P(4, 3) = P(5, 4) = P(3, 5) = 1.0; // 3-cycle
        const auto s = schur(P);
        REQUIRE(s.converged);
        for (size_t i = 0; i < 6; ++i) {
            CHECK(std::hypot(s.wr[i], s.wi[i]) == doctest::Approx(1.0).epsilon(1e-12));
        }
    }

    // Every 2×2 block left by the iteration is in standard form: a complex pair with equal
    // diagonals and off-diagonals of opposite sign; real pairs are triangular. Zᵀ A Z = T with
    // Z orthogonal, and the returned eigenvalues are the ones T displays.
    TEST_CASE("converged 2×2 blocks are standardized") {
        unsigned seed = 12345U;
        auto     rnd = [&seed]() {
            seed = (seed * 1103515245U) + 12345U;
            return (static_cast<double>((seed >> 8) & 0xFFFFU) / 32768.0) - 1.0;
        };
        for (int trial = 0; trial < 200; ++trial) {
            Matrix<6, 6> A{};
            for (size_t i = 0; i < 6; ++i) {
                for (size_t j = 0; j < 6; ++j) {
                    A(i, j) = rnd();
                }
            }
            const auto s = schur(A);
            REQUIRE(s.converged);
            const Matrix<6, 6> back = s.Z.transpose() * A * s.Z;
            const Matrix<6, 6> ztz = s.Z.transpose() * s.Z;
            for (size_t i = 0; i < 6; ++i) {
                for (size_t j = 0; j < 6; ++j) {
                    CHECK(back(i, j) == doctest::Approx(s.T(i, j)).scale(1.0).epsilon(1e-12));
                    CHECK(ztz(i, j) == doctest::Approx(i == j ? 1.0 : 0.0).scale(1.0).epsilon(1e-13));
                    if (i > j + 1) {
                        CHECK(s.T(i, j) == 0.0);
                    }
                }
            }
            for (size_t i = 0; i + 1 < 6; ++i) {
                if (s.T(i + 1, i) == 0.0) {
                    CHECK(s.wi[i] == 0.0);
                    CHECK(s.wr[i] == s.T(i, i));
                    continue;
                }
                CHECK(s.T(i, i) == s.T(i + 1, i + 1));
                CHECK(s.T(i, i + 1) * s.T(i + 1, i) < 0.0);
                CHECK(s.wr[i] == s.T(i, i));
                CHECK(s.wi[i] == doctest::Approx(std::sqrt(-s.T(i, i + 1) * s.T(i + 1, i))));
                CHECK(s.wi[i + 1] == -s.wi[i]);
                if (i + 2 < 6) {
                    CHECK(s.T(i + 2, i + 1) == 0.0); // blocks never overlap
                }
                ++i;
            }
        }
    }
}

TEST_SUITE("mat::eigenvalues balancing in float") {
    // The similarity diag(1, 1e10, 1e-10) puts entries of 1e20 next to entries of 1e-20. Their
    // squares overflow and underflow float, so a balancing step built on plain sums of squares
    // saw infinite row norms and left the matrix unbalanced: the QR iteration then carried a
    // backward error of ε‖A‖ ≈ 1e14 onto eigenvalues of size 1. Scaled norms balance it.
    TEST_CASE("entries whose squares overflow float are still balanced") {
        const Matrix        A0{{2.0f, 1.0f, 0.0f}, {0.0f, 3.0f, 1.0f}, {0.5f, 0.0f, 5.0f}};
        const float         s[3] = {1.0f, 1.0e10f, 1.0e-10f};
        Matrix<3, 3, float> A{};
        for (size_t i = 0; i < 3; ++i) {
            for (size_t j = 0; j < 3; ++j) {
                A(i, j) = s[i] * A0(i, j) / s[j];
            }
        }
        const auto ref = mat::eigenvalues(A0);
        const auto got = mat::eigenvalues(A);
        REQUIRE(ref.success);
        REQUIRE(got.success);
        for (size_t i = 0; i < 3; ++i) {
            float best = 1e30f;
            for (size_t k = 0; k < 3; ++k) {
                best = damp::min(best, (got.values[i] - ref.values[k]).abs());
            }
            CHECK(best <= 1e-4f * ref.values[i].abs());
        }
    }

    TEST_CASE("a non-finite entry leaves the matrix unbalanced") {
        Matrix A{{1.0, 2.0}, {3.0, 4.0}};
        A(0, 1) = runtime_nan();
        damp::array<int, 2> e{};
        CHECK_FALSE(mat::detail::gebal_log2_scale(A, e));
        CHECK(e[0] == 0);
        CHECK(e[1] == 0);
    }
}

TEST_CASE("2x2 eigenvalues: small eigenvalue keeps relative accuracy") {
    const auto   r = mat::eigenvalues(Matrix{{1e8, 1.0}, {0.0, 1e-8}});
    const double lo = std::fmin(r.values[0].real(), r.values[1].real());
    CHECK(lo == doctest::Approx(1e-8).epsilon(1e-12));

    //! λ² − (1 + 1e-20)λ − 9.9e-19 = 0: the small root beside 1 came from 1 − 1 (#873)
    const auto tiny = mat::eigenvalues(Matrix{{1e-20, 1e-18}, {1.0, 1.0}});
    CHECK(std::fmin(tiny.values[0].real(), tiny.values[1].real()) == doctest::Approx(-9.9e-19).epsilon(1e-12));
    const auto mirrored = mat::eigenvalues(Matrix{{1.0, 1.0}, {1e-18, 1e-20}});
    CHECK(std::fmin(mirrored.values[0].real(), mirrored.values[1].real()) == doctest::Approx(-9.9e-19).epsilon(1e-12));
}

TEST_CASE("a non-finite entry reports converged = false at every size") {
    const double nan = runtime_nan();
    const double inf = runtime_inf();
    CHECK_FALSE(mat::eigenvalues(Matrix<1, 1>{{nan}}).success);
    CHECK_FALSE(mat::eigenvalues(Matrix<2, 2>{{nan, 0.0}, {1.0, 2.0}}).success);
    CHECK_FALSE(mat::eigenvalues(Matrix<3, 3>{{inf, 1.0, 0.0}, {1.0, 2.0, 0.0}, {0.0, 0.0, 3.0}}).success);
    CHECK_FALSE(mat::eigenvalues(Matrix<3, 3>{{nan, 0.0, 0.0}, {0.0, 2.0, 0.0}, {0.0, 0.0, 3.0}}).success);
    CHECK(mat::eigenvalues(Matrix{{1.0, 0.0, 0.0}, {0.0, 2.0, 0.0}, {0.0, 0.0, 3.0}}).success);
}

TEST_CASE("Schur vectors are eigenvectors of symmetric matrices") {
    const Matrix A2{{2.0, 1.0}, {1.0, 2.0}};
    const auto   r2 = mat::eigenvalues(A2);
    for (size_t i = 0; i < 2; ++i) {
        CHECK(eigen_residual<2>(A2, r2, i) <= 64 * kEps * 3.0);
    }
    const Matrix A4{
        {4.0, 1.0, -2.0, 2.0},
        {1.0, 2.0, 0.0, 1.0},
        {-2.0, 0.0, 3.0, -2.0},
        {2.0, 1.0, -2.0, -1.0},
    };
    const auto r4 = mat::eigenvalues(A4);
    REQUIRE(r4.success);
    for (size_t i = 0; i < 4; ++i) {
        CHECK(eigen_residual<4>(A4, r4, i) <= 64 * kEps * 8.0);
    }
}

namespace {

// Every eigenvalue of r is real and the multiset equals want, bit for bit.
template<size_t N, typename T>
bool exact_real_spectrum(const mat::EigenResult<N, T>& r, damp::array<T, N> want) {
    damp::array<T, N> got{};
    for (size_t i = 0; i < N; ++i) {
        if (r.values[i].imag() != T{0}) {
            return false;
        }
        got[i] = r.values[i].real();
    }
    std::sort(got.begin(), got.end());
    std::sort(want.begin(), want.end());
    return got == want;
}

// Distance from s·z to the nearest eigenvalue of r, relative to |s·z|. The eigenvalues are
// divided by s first: under -ffast-math std::abs of a complex squares its parts.
template<size_t N, typename T>
double nearest_relative(const mat::EigenResult<N, T>& r, std::complex<double> z, double s = 1.0) {
    double best = 1e300;
    for (size_t i = 0; i < N; ++i) {
        const double dr = (static_cast<double>(r.values[i].real()) / s) - z.real();
        const double di = (static_cast<double>(r.values[i].imag()) / s) - z.imag();
        best = std::min(best, damp::hypot(dr, di) / damp::hypot(z.real(), z.imag()));
    }
    return best;
}

} // namespace

TEST_SUITE("mat::eigenvalues: eigenvalues a permutation isolates are exact") {
    // Scaling alone mixed a triangular matrix in the Hessenberg reduction: the QR iteration
    // then returned its small eigenvalues with the backward error of the large ones. This one
    // came back with +5.4e-5 among four negative eigenvalues, flipping a stability verdict.
    TEST_CASE_TEMPLATE("a graded lower-triangular matrix returns its diagonal, signs intact", T, float, double) {
        const Matrix<4, 4, T> A{
            {T(-471.36748253258696), T(0), T(0), T(0)},
            {T(-0.87361149115686365), T(-4.9233887939782065e-08), T(0), T(0)},
            {T(-0.0071707893691730362), T(-5910.9650985859535), T(-2.3287070457625161e-08), T(0)},
            {T(2.3610115030470471), T(0.11348600858513481), T(-0.039941256173751209), T(-24384783.994237196)},
        };
        const auto r = mat::eigenvalues(A);
        REQUIRE(r.success);
        CHECK(exact_real_spectrum(r, {A(0, 0), A(1, 1), A(2, 2), A(3, 3)}));
        const auto ut = mat::eigenvalues(A.transpose()); // upper triangular: the column search
        REQUIRE(ut.success);
        CHECK(exact_real_spectrum(ut, {A(0, 0), A(1, 1), A(2, 2), A(3, 3)}));
    }

    TEST_CASE_TEMPLATE("a cascade around a complex pair keeps its isolated poles exact", T, float, double) {
        // A slow pole feeding an oscillator feeding a fast pole: block lower triangular.
        const Matrix<4, 4, T> A{
            {T(-1e-7), T(0), T(0), T(0)},
            {T(1), T(-0.5), T(2), T(0)},
            {T(0), T(-3), T(-0.5), T(0)},
            {T(0), T(0), T(1e4), T(-1e4)},
        };
        const auto r = mat::eigenvalues(A);
        REQUIRE(r.success);
        size_t exact = 0;
        for (const auto& v : r.values) {
            exact += (v.imag() == T{0} && (v.real() == A(0, 0) || v.real() == A(3, 3))) ? 1U : 0U;
        }
        CHECK(exact == 2);
        CHECK(nearest_relative(r, {-0.5, std::sqrt(6.0)}) <= 8.0 * static_cast<double>(eps<T>()));
        CHECK(nearest_relative(r, {-0.5, -std::sqrt(6.0)}) <= 8.0 * static_cast<double>(eps<T>()));
    }

    // [[A_p, 0], [−C, 0]]: the integrator's eigenvalue is 0, not the roundoff of the plant.
    TEST_CASE_TEMPLATE("an integrator appended to a plant has the eigenvalue 0 exactly", T, float, double) {
        const Matrix<4, 4, T> A{
            {T(0), T(1), T(0), T(0)},
            {T(-400), T(-0.2), T(3e3), T(0)},
            {T(0), T(0), T(-1e-3), T(0)},
            {T(-1), T(0), T(0), T(0)},
        };
        const auto r = mat::eigenvalues(A);
        REQUIRE(r.success);
        size_t zero = 0;
        size_t slow = 0;
        for (const auto& v : r.values) {
            zero += (v.real() == T{0} && v.imag() == T{0}) ? 1U : 0U;
            slow += (v.real() == A(2, 2) && v.imag() == T{0}) ? 1U : 0U;
        }
        CHECK(zero == 1);
        CHECK(slow == 1);
        CHECK(nearest_relative(r, {-0.1, std::sqrt(399.99)}) <= 8.0 * static_cast<double>(eps<T>()));
    }

    TEST_CASE_TEMPLATE("an empty matrix has an empty spectrum", T, float, double) {
        // N − 1 wraps for N = 0: the balance and the reduction must not iterate on it.
        CHECK(mat::eigenvalues(Matrix<0, 0, T>{}).success);
        CHECK(mat::detail::real_schur(Matrix<0, 0, T>{}).success);
        damp::array<int, 0> e{};
        Matrix<0, 0, T>     M{};
        CHECK(mat::detail::gebal_log2_scale(M, e));
    }

    TEST_CASE_TEMPLATE("the Schur basis of a permuted matrix still triangularizes it", T, float, double) {
        const Matrix<4, 4, T> A{
            {T(2), T(0), T(5), T(0)},
            {T(1), T(-3), T(4), T(7)},
            {T(0), T(0), T(-1), T(0)},
            {T(0), T(0), T(3), T(6)},
        };
        const auto rs = mat::detail::real_schur(A);
        REQUIRE(rs.success);
        Matrix<4, 4, T> D{};
        Matrix<4, 4, T> Di{};
        for (size_t i = 0; i < 4; ++i) {
            D(i, i) = mat::detail::scale_by_pow2(T{1}, rs.e[i]);
            Di(i, i) = mat::detail::scale_by_pow2(T{1}, -rs.e[i]);
        }
        const Matrix<4, 4, T> ztz = rs.Z.transpose() * rs.Z;
        const Matrix<4, 4, T> back = D * rs.Z * rs.T_form * rs.Z.transpose() * Di;
        for (size_t i = 0; i < 4; ++i) {
            for (size_t j = 0; j < 4; ++j) {
                CHECK(std::fabs(ztz(i, j) - (i == j ? T{1} : T{0})) <= 8 * eps<T>());
                CHECK(std::fabs(back(i, j) - A(i, j)) <= 64 * eps<T>());
                if (i > j) {
                    CHECK(rs.T_form(i, j) == T{0}); // the spectrum is real: T is triangular
                }
            }
        }
    }
}

TEST_SUITE("mat::eigenvalues on several Jordan blocks at one eigenvalue (#543)") {
    // The Hessenberg form of such a matrix splits where its minimal polynomial ends. An iteration
    // that took the roundoff left there for a coupling ran out of sweeps on some of them.
    // Backward stable: A_b·Z = Z·T to roundoff on the balanced A_b. A block of order m spreads its
    // eigenvalue by about the m-th root of that roundoff.
    template<size_t N, typename T>
    void check_schur(const Matrix<N, N, T>& A, size_t m, double lambda) {
        const auto rs = mat::detail::real_schur(A);
        CHECK(rs.success);
        const Matrix<N, N, T> Ab = mat::detail::balanced(A, rs.e);
        const double          size = static_cast<double>(Ab.norm());
        const double          rounding = 200.0 * static_cast<double>(damp::eps<T>()) * size;
        CHECK(static_cast<double>(Matrix<N, N, T>((Ab * rs.Z) - (rs.Z * rs.T_form)).norm()) <= rounding);
        const double spread = 10.0 * size * std::pow(rounding / size, 1.0 / static_cast<double>(m));
        for (size_t i = 0; i < N; ++i) {
            CHECK(std::hypot(static_cast<double>(rs.wr[i]) - lambda, static_cast<double>(rs.wi[i])) <= spread);
        }
    }

    // Placed loops, two blocks of two at 0 with the states' units 10⁶ apart. Each stalled in double
    // under one set of flags: the first two at -O1 -ffast-math, as here, the last at -O2.
    constexpr Matrix kLoop1{
        {0x1.354cee6880218p+0, 0x1.94fe4ed7a740bp-20, -0x1.76cc77d6a525ap-11, -0x1.cb3b13b13b13ap+10},
        {-0x1.0ef821c21c21fp+19, -0x1.3de3de3de3de5p-1, 0x1.54a8ca8ca8c98p+8, 0x1.ca7f4cec4ec48p+29},
        {-0x1.3ed3ed3ed4a4p+1, 0x1.79556ed6501ap-12, 0x1.03dd0a9d76a96p-4, 0x1.2377627627634p+19},
        {0x1.645cb94d6cb57p-12, 0x1.78695c335f8fep-32, -0x1.cde7d80b76b46p-23, -0x1.4d319fe6cb3b6p-1}
    };
    constexpr Matrix kLoop2{
        {0x1.354cee6880219p+0, 0x1.94fe4ed7a740bp-20, -0x1.76cc77d6a5258p-11, -0x1.cb3b13b13b13cp+10},
        {-0x1.0ef821c21c21cp+19, -0x1.3de3de3de3de6p-1, 0x1.54a8ca8ca8cap+8, 0x1.ca7f4cec4ec45p+29},
        {-0x1.3ed3ed3ed3fcp+1, 0x1.79556ed6501c3p-12, 0x1.03dd0a9d76a64p-4, 0x1.237762762762bp+19},
        {0x1.645cb94d6cb28p-12, 0x1.78695c335f8b2p-32, -0x1.cde7d80b76b08p-23, -0x1.4d319fe6cb3a2p-1}
    };
    constexpr Matrix kLoop3{
        {0x1.354cee6880214p+0, 0x1.94fe4ed7a7408p-20, -0x1.76cc77d6a5253p-11, -0x1.cb3b13b13b134p+10},
        {-0x1.0ef821c21c231p+19, -0x1.3de3de3de3dedp-1, 0x1.54a8ca8ca8cb8p+8, 0x1.ca7f4cec4ec67p+29},
        {-0x1.3ed3ed3ed3bp+1, 0x1.79556ed6501bcp-12, 0x1.03dd0a9d76a3ap-4, 0x1.2377627627621p+19},
        {0x1.645cb94d6cb18p-12, 0x1.78695c335f8c4p-32, -0x1.cde7d80b76aep-23, -0x1.4d319fe6cb388p-1}
    };

    TEST_CASE_TEMPLATE("placed loops whose iteration stalled converge", T, float, double) {
        for (const auto& loop : {kLoop1, kLoop2, kLoop3}) {
            CHECK(mat::eigenvalues(damp::as<T>(loop)).success);
            check_schur<4, T>(damp::as<T>(loop), 2, 0.0);
        }
    }

    // Constant evaluation is IEEE whatever the flags, so these, two blocks of two at 0, stalled at
    // compile time on every compiler. Both passes fit g++'s and clang's constexpr budgets.
    TEST_CASE("matrices whose iteration stalled converge at compile time") {
        static constexpr Matrix kFirst{
            {0x1.3220b810dd754p-3, 0x1.91fd9d7fe3eadp-1, 0x1.0d13fbfe5bf9p-6, 0x1.ddb01ead7a3e4p-2},
            {-0x1.833f8067c8fa9p-4, 0x1.3175c765296dcp-4, 0x1.c47ecb16376c4p-5, -0x1.408a9566a17f2p-3},
            {0x1.45435fdbacdb7p-1, 0x1.453e7d8da0662p-3, -0x1.2e6d38eb6c9a4p-2, 0x1.3635e54f4779fp+0},
            {0x1.6bf904746a308p-4, -0x1.87dea6c312ef7p-2, -0x1.67c1a713a8f74p-4, 0x1.23fdac26ce106p-4}
        };
        static constexpr Matrix kSecond{
            {0x1.d947d17f8b2b4p-2, 0x1.56224cc431p+0, 0x1.52f6a1e43bc3p-4, -0x1.70f09458331ap-6},
            {-0x1.9d851dbc7505ep-4, -0x1.cbd4616c53f8ep-2, -0x1.fb4acbf946483p-5, -0x1.55a751e81399bp-3},
            {-0x1.bb35467927895p-1, -0x1.804fefdbdfe87p-4, 0x1.08e320e81fe5fp-1, 0x1.567862c4abfadp+1},
            {0x1.40e6965cb72p-2, 0x1.bd39ca7c096a8p-2, -0x1.34fcaf7044687p-4, -0x1.0f9cd8f1bb7f2p-1}
        };
        static_assert(mat::eigenvalues(kFirst).success);
        static_assert(mat::eigenvalues(kSecond).success);
        check_schur<4, double>(kFirst, 2, 0.0);
        check_schur<4, double>(kSecond, 2, 0.0);
    }

    TEST_CASE_TEMPLATE("random matrices with equal blocks converge", T, float, double) {
        std::mt19937 gen(543);
        for (const double lambda : {0.0, 0.5, -1.0}) {
            CAPTURE(lambda);
            for (int trial = 0; trial < 5000; ++trial) {
                CAPTURE(trial);
                check_schur<4, T>(damp::as<T>(damp::test::repeated_jordan_blocks<4>(gen, 2, lambda)), 2, lambda);
                check_schur<6, T>(damp::as<T>(damp::test::repeated_jordan_blocks<6>(gen, 3, lambda)), 3, lambda);
            }
            for (int trial = 0; trial < 500; ++trial) {
                CAPTURE(trial);
                check_schur<8, T>(damp::as<T>(damp::test::repeated_jordan_blocks<8>(gen, 2, lambda)), 2, lambda);
                check_schur<8, T>(damp::as<T>(damp::test::repeated_jordan_blocks<8>(gen, 3, lambda)), 3, lambda);
            }
        }
    }

    TEST_CASE_TEMPLATE("the states' units, 10⁶ apart, change nothing", T, float, double) {
        std::mt19937 gen(544);
        for (int trial = 0; trial < 2000; ++trial) {
            CAPTURE(trial);
            const Matrix<4, 4> A = damp::test::repeated_jordan_blocks<4>(gen, 2, 0.5);
            const double       units[4] = {1.0, 1e6, 1e3, 1e-3};
            Matrix<4, 4, T>    in_units{};
            for (size_t i = 0; i < 4; ++i) {
                for (size_t j = 0; j < 4; ++j) {
                    in_units(i, j) = static_cast<T>(A(i, j) * units[i] / units[j]);
                }
            }
            check_schur<4, T>(in_units, 2, 0.5);
        }
    }
}

TEST_SUITE("standardize_schur_block") {
    // [[a, 0], [c, d]] has the eigenvalues a and d. The real-root path formed a as
    // d + (a − d), which cancels when |a| ≪ |d|: −1e-3 beside −1e3 came back with a relative
    // error of 2.4e-11. The exact swap G = [[0, −1], [1, 0]] gives [[d, −c], [0, a]].
    TEST_CASE_TEMPLATE("a lower-triangular block is exchanged exactly", T, float, double) {
        const T cases[][3] = {{T(-1e-3), T(1), T(-1e3)}, {T(-1e-5), T(1), T(-1e3)}, {T(-1e-8), T(1), T(-1e4)}, {T(3), T(-2), T(3)}};
        for (const auto& k : cases) {
            Matrix<2, 2, T> H{{k[0], T(0)}, {k[1], k[2]}};
            Matrix<2, 2, T> Z = Matrix<2, 2, T>::identity();
            const auto      ev = mat::detail::standardize_schur_block(H, Z, 0);
            CHECK(ev.wr0 == k[2]);
            CHECK(ev.wr1 == k[0]);
            CHECK(ev.wi0 == T{0});
            CHECK(ev.wi1 == T{0});
            CHECK(H(0, 0) == k[2]);
            CHECK(H(1, 1) == k[0]);
            CHECK(H(0, 1) == -k[1]);
            CHECK(H(1, 0) == T{0});
            CHECK(Z(0, 1) == T{-1});
            CHECK(Z(1, 0) == T{1});
            CHECK(Z(0, 0) == T{0});
            CHECK(Z(1, 1) == T{0});
        }
    }
}

TEST_SUITE("mat::eigenvalues at any scale") {
    // s·A has the eigenvalues s·λ. Unscaled, a 2×2 block's entries were squared: past √max
    // (1.8e19 in float, 1.3e154 in double) the imaginary part came back infinite, below √min a
    // complex pair came back as a double real eigenvalue, both with success = true, and the
    // 3×3 companion did not converge. The block is brought into a safe range first.
    template<typename T>
    void check_scales(std::initializer_list<double> scales) {
        const double tol = 64.0 * static_cast<double>(eps<T>());
        for (const double sd : scales) {
            const T s = static_cast<T>(sd);
            CAPTURE(sd);
            const Matrix<2, 2, T> A{{s, T(2) * s}, {T(-3) * s, T(1.5) * s}};
            const auto            r = mat::eigenvalues(A);
            CHECK(r.success);
            CHECK(nearest_relative(r, std::complex<double>(1.25, std::sqrt(5.9375)), static_cast<double>(s)) <= tol);
            CHECK(nearest_relative(r, std::complex<double>(1.25, -std::sqrt(5.9375)), static_cast<double>(s)) <= tol);
            const Matrix<3, 3, T> C{{T(-5) * s, T(-17) * s, T(-13) * s}, {s, T(0), T(0)}, {T(0), s, T(0)}}; // (λ + 1)(λ² + 4λ + 13)
            const auto            rc = mat::eigenvalues(C);
            CHECK(rc.success);
            CHECK(nearest_relative(rc, std::complex<double>(-1.0, 0.0), static_cast<double>(s)) <= tol);
            CHECK(nearest_relative(rc, std::complex<double>(-2.0, 3.0), static_cast<double>(s)) <= tol);
            CHECK(nearest_relative(rc, std::complex<double>(-2.0, -3.0), static_cast<double>(s)) <= tol);
        }
    }

    TEST_CASE("float, from 1e-30 to 1e30") {
        check_scales<float>({1e-30, 1e-20, 1e-10, 1e10, 1e20, 1e30});
    }

    TEST_CASE("double, from 1e-300 to 1e300") {
        check_scales<double>({1e-300, 1e-160, 1e-80, 1e80, 1e160, 1e300});
    }

    // One prescale cannot bring both blocks of diag(1e19·B, 1e-19·B) near 1 in float; the
    // 2×2 standardization keeps the small one anyway, since it squares nothing.
    TEST_CASE("float blocks 38 decades apart") {
        const float         big = 1e19f;
        const float         small = 1e-19f;
        Matrix<4, 4, float> A{};
        const float         B[2][2] = {{1.0f, 2.0f}, {-3.0f, 1.5f}};
        for (size_t i = 0; i < 2; ++i) {
            for (size_t j = 0; j < 2; ++j) {
                A(i, j) = big * B[i][j];
                A(2 + i, 2 + j) = small * B[i][j];
            }
        }
        const auto r = mat::eigenvalues(A);
        REQUIRE(r.success);
        const double tol = 64.0 * static_cast<double>(eps<float>());
        for (const double s : {static_cast<double>(big), static_cast<double>(small)}) {
            CHECK(nearest_relative(r, std::complex<double>(1.25, std::sqrt(5.9375)), s) <= tol);
            CHECK(nearest_relative(r, std::complex<double>(1.25, -std::sqrt(5.9375)), s) <= tol);
        }
    }

    TEST_CASE("an eigenvalue past the largest float is not a success") {
        const float               m = std::numeric_limits<float>::max();
        const Matrix<2, 2, float> A{{m, m}, {m, m}}; // eigenvalues 0 and 2·max
        CHECK_FALSE(mat::eigenvalues(A).success);
    }
}

TEST_SUITE("mat::eigenvalues on a companion matrix of slow or fast poles (#670)") {
    // The poles below times w = 2^k, in a companion matrix: every entry is exact, and so is each
    // eigenvalue w·p. Its entries run from 1 to w^N, and balancing takes that out: κ(D) = w^(N−1), far
    // past the square of what the norm falls by, so a balance kept only where that pays was dropped,
    // and the eigenvalues came out with an error of ε·‖A‖ and a condition of w^(1−N).
    constexpr double kPairs[4][2] = {{-1.0, 1.0}, {-0.125, 1.0}, {-0.5, 1.5}, {-2.0, 0.5}};
    constexpr double kReal = -3.0;

    /** 2^overall times the companion matrix of the first N poles at rate 2^k, in T; false where an entry leaves T's range. */
    template<size_t N, typename T>
    bool companion(int k, int overall, bool column, Matrix<N, N, T>& A) {
        damp::array<double, N + 1> p{1.0};
        const auto                 times = [&p](double b, double c) { // p·(s² + b·s + c)
            for (size_t i = N + 1; i-- > 0;) {
                p[i] += (i >= 1 ? b * p[i - 1] : 0.0) + (i >= 2 ? c * p[i - 2] : 0.0);
            }
        };
        for (size_t i = 0; i < N / 2; ++i) {
            times(-2.0 * kPairs[i][0], (kPairs[i][0] * kPairs[i][0]) + (kPairs[i][1] * kPairs[i][1]));
        }
        if (N % 2 == 1) {
            times(-kReal, 0.0);
        }
        A = Matrix<N, N, T>{};
        bool inside = true;
        for (size_t j = 0; j < N; ++j) {
            const double c = std::ldexp(-p[j + 1], (k * static_cast<int>(j + 1)) + overall);
            inside = inside && std::fabs(c) <= static_cast<double>(std::numeric_limits<T>::max()) && std::fabs(c) >= static_cast<double>(std::numeric_limits<T>::min());
            if (!inside) {
                return false;
            }
            (column ? A(j, 0) : A(0, j)) = static_cast<T>(c);
            if (j > 0) {
                (column ? A(j - 1, j) : A(j, j - 1)) = static_cast<T>(std::ldexp(1.0, overall));
            }
        }
        return true;
    }

    template<size_t N, typename T>
    void check(int k, int overall) {
        const double w = std::ldexp(1.0, k + overall);
        for (const bool column : {false, true}) {
            Matrix<N, N, T> A{};
            if (!companion(k, overall, column, A)) {
                continue;
            }
            CAPTURE(N);
            CAPTURE(k);
            CAPTURE(overall);
            const auto r = mat::eigenvalues(A);
            REQUIRE(r.success);
            const double tol = 1000.0 * static_cast<double>(eps<T>());
            for (size_t i = 0; i < N / 2; ++i) {
                CHECK(nearest_relative(r, std::complex<double>(kPairs[i][0], kPairs[i][1]), w) <= tol);
                CHECK(nearest_relative(r, std::complex<double>(kPairs[i][0], -kPairs[i][1]), w) <= tol);
            }
            if (N % 2 == 1) {
                CHECK(nearest_relative(r, std::complex<double>(kReal, 0.0), w) <= tol);
            }
        }
    }

    TEST_CASE_TEMPLATE("orders 3 to 8, from 1e-6 to 1e6 rad/s", T, float, double) {
        for (int k = -20; k <= 20; ++k) {
            check<3, T>(k, 0);
            check<4, T>(k, 0);
            check<5, T>(k, 0);
            check<6, T>(k, 0);
            check<7, T>(k, 0);
            check<8, T>(k, 0);
        }
    }

    // The norms of a row and a column near the ends of the range summed past it, or fell below the guard
    // of the balance, which then stopped.
    TEST_CASE("float, up to the ends of the range") {
        for (int overall = -120; overall <= 127; ++overall) {
            check<4, float>(-3, overall);
            check<4, float>(5, overall);
            check<6, float>(8, overall);
            check<6, float>(-8, overall);
        }
    }

    // The matrix of the issue, its poles from the characteristic polynomial in 113 bits: the slowest pair is
    // unstable by 6·10⁻⁹, and came out stable by 1.1·10⁻⁶.
    TEST_CASE("the sign of a real part of 6e-9 in double") {
        const float  a[6] = {-0.00180638547f, -3.14350473e-06f, -3.36125505e-09f, -2.742147e-12f, -1.48156502e-15f, -7.18632854e-19f};
        Matrix<6, 6> A{};
        for (size_t j = 0; j < 6; ++j) {
            A(0, j) = static_cast<double>(a[j]);
            if (j > 0) {
                A(j, j - 1) = 1.0;
            }
        }
        const auto r = mat::eigenvalues(A);
        REQUIRE(r.success);
        double rightmost = r.values[0].real();
        for (const auto& v : r.values) {
            rightmost = std::fmax(rightmost, v.real());
        }
        CHECK(std::fabs(rightmost - 6.008561167e-9) <= 1e-15);
    }
}

TEST_SUITE("symmetric_eigen") {
    TEST_CASE("symmetric_eigenvalues is constexpr: 1 and 3 of [2 1; 1 2]") {
        constexpr auto r = mat::symmetric_eigenvalues(Matrix{{2.0, 1.0}, {1.0, 2.0}});
        static_assert(r.success && damp::abs(r.values[0] - 1.0) < 1e-14 && damp::abs(r.values[1] - 3.0) < 1e-14);
    }

    /** ‖VᴴV − I‖_F and ‖V·diag(λ)·Vᴴ − A‖_F/‖A‖_F, formed in the matrix's own scalar. */
    template<size_t N, typename T>
    void check_decomposition(const Matrix<N, N, T>& A, double tol) {
        const auto r = symmetric_eigen(A);
        const auto v = symmetric_eigenvalues(A);
        REQUIRE(r.success);
        REQUIRE(v.success);
        Matrix<N, N, T> VL = r.vectors;
        for (size_t i = 0; i < N; ++i) {
            CHECK(std::fabs(static_cast<double>(v.values[i] - r.values[i])) <= tol * static_cast<double>(damp::max(damp::abs(r.values[0]), damp::abs(r.values[N - 1]))));
            if (i > 0) {
                CHECK(r.values[i - 1] <= r.values[i]);
            }
            for (size_t k = 0; k < N; ++k) {
                VL(k, i) *= T{r.values[i]};
            }
        }
        CHECK(static_cast<double>(Matrix<N, N, T>(r.vectors.conjugate_transpose() * r.vectors - Matrix<N, N, T>::identity()).norm()) <= tol);
        CHECK(static_cast<double>(Matrix<N, N, T>(VL * r.vectors.conjugate_transpose() - A).norm()) <= tol * static_cast<double>(A.norm()));
    }

    template<typename T>
    void check_shapes() {
        const double tol = 32.0 * static_cast<double>(eps<T>());
        check_decomposition(Matrix<1, 1, T>{{T(-3)}}, tol);
        check_decomposition(Matrix<2, 2, T>{{T(2), T(1)}, {T(1), T(2)}}, tol);
        check_decomposition(Matrix<3, 3, T>{{T(1), T(1), T(1)}, {T(1), T(1), T(1)}, {T(1), T(1), T(1)}}, tol); // 0, 0, 3
        check_decomposition(Matrix<4, 4, T>{{T(0), T(1), T(0), T(0)}, {T(1), T(0), T(1), T(0)}, {T(0), T(1), T(0), T(1)}, {T(0), T(0), T(1), T(0)}}, tol);
        check_decomposition(Matrix<3, 3, T>::identity(), tol);
        const auto zero = symmetric_eigen(Matrix<3, 3, T>{});
        CHECK(zero.success);
        CHECK(zero.values[2] == T(0));
    }

    TEST_CASE("orthonormal vectors, ascending values and reconstruction") {
        check_shapes<double>();
        check_shapes<float>();
        using C = damp::complex<double>;
        check_decomposition(
            Matrix<3, 3, C>{
                {C{2.0, 0.0}, C{1.0, -1.0}, C{0.0, 3.0}},
                {C{1.0, 1.0}, C{-1.0, 0.0}, C{0.5, 0.25}},
                {C{0.0, -3.0}, C{0.5, -0.25}, C{0.5, 0.0}},
            },
            32.0 * kEps
        );
    }

    // Path graph of 4: λ = 2·cos(kπ/5).
    TEST_CASE("known eigenvalues, and only the lower triangle is read") {
        const double       x = 1e3; // not read
        const Matrix<4, 4> P{{0.0, x, x, x}, {1.0, 0.0, x, x}, {0.0, 1.0, 0.0, x}, {0.0, 0.0, 1.0, 0.0}};
        const auto         r = symmetric_eigenvalues(P);
        REQUIRE(r.success);
        for (size_t k = 0; k < 4; ++k) {
            CHECK(std::fabs(r.values[k] - (2.0 * std::cos(static_cast<double>(4 - k) * std::numbers::pi / 5.0))) <= 8.0 * kEps);
        }
    }

    // D·H·D, H well conditioned, D over 12 decades: κ = 10²⁴, far past float's 1/ε. The float
    // eigenvalues match those of the same matrix in double to float's ε, the smallest included.
    TEST_CASE("a positive definite matrix in mixed units keeps its small eigenvalues in float") {
        const Matrix<3, 3, double> H{{1.0, 0.5, -0.25}, {0.5, 1.0, 0.3}, {-0.25, 0.3, 1.0}};
        const double               d[3] = {1e6, 1e-6, 1.0};
        Matrix<3, 3, float>        Af{};
        Matrix<3, 3, double>       Ad{};
        for (size_t i = 0; i < 3; ++i) {
            for (size_t j = 0; j < 3; ++j) {
                Af(i, j) = static_cast<float>(d[i] * H(i, j) * d[j]);
                Ad(i, j) = static_cast<double>(Af(i, j));
            }
        }
        const auto rf = symmetric_eigen(Af);
        const auto rd = symmetric_eigen(Ad);
        REQUIRE(rf.success);
        REQUIRE(rd.success);
        // Products of the eigenvalues are the leading minors to O(1e-12): an independent check.
        const double det2 = (Ad(0, 0) * Ad(2, 2)) - (Ad(0, 2) * Ad(0, 2));
        CHECK(rd.values[2] == doctest::Approx(Ad(0, 0)).epsilon(1e-9));
        CHECK(rd.values[2] * rd.values[1] == doctest::Approx(det2).epsilon(1e-9));
        for (size_t k = 0; k < 3; ++k) {
            CHECK(std::fabs(static_cast<double>(rf.values[k]) - rd.values[k]) <= 1e-6 * rd.values[k]);
        }
    }

    TEST_CASE("any scale in float; a non-finite entry or an overflow is refused") {
        for (const float s : {1e-37f, 1e-20f, 1e19f, 1e37f}) {
            CAPTURE(s);
            const auto r = symmetric_eigen(Matrix<2, 2, float>{{2.0f * s, s}, {s, 2.0f * s}});
            REQUIRE(r.success);
            CHECK(static_cast<double>(r.values[0] / s) == doctest::Approx(1.0).epsilon(1e-6));
            CHECK(static_cast<double>(r.values[1] / s) == doctest::Approx(3.0).epsilon(1e-6));
        }
        const float m = std::numeric_limits<float>::max();
        CHECK_FALSE(symmetric_eigenvalues(Matrix<2, 2, float>{{m, m}, {m, m}}).success);
        const double bad = runtime_nan();
        CHECK_FALSE(symmetric_eigen(Matrix<2, 2>{{1.0, bad}, {bad, 1.0}}).success);
        CHECK_FALSE(symmetric_eigen(Matrix<2, 2>{{runtime_inf(), 0.0}, {0.0, 1.0}}).success);
    }

    TEST_CASE("constexpr, and as<float>()") {
        static constexpr auto r = symmetric_eigen(Matrix{{2.0, 1.0, 0.0}, {1.0, 2.0, 0.0}, {0.0, 0.0, 5.0}});
        static_assert(r.success && damp::abs(r.values[0] - 1.0) < 1e-14 && damp::abs(r.values[1] - 3.0) < 1e-14 && r.values[2] == 5.0);
        static constexpr auto rf = r.as<float>();
        static_assert(rf.success && rf.values[2] == 5.0f && rf.vectors(2, 2) == 1.0f);
    }
}
