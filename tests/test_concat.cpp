// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <cstddef>
#include <type_traits>

#include "damp/control.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"

using namespace damp;

TEST_SUITE("diag / blkdiag / hcat / vcat") {

    TEST_CASE("constexpr diag scalars are the north-star Q") {
        constexpr auto Q = diag(10.0, 0.1, 100.0, 10.0);
        static_assert(Q.rows() == 4);
        static_assert(Q.cols() == 4);
        static_assert(std::is_same_v<decltype(Q)::value_type, double>);
        static_assert(Q(0, 0) == 10.0);
        static_assert(Q(1, 1) == 0.1);
        static_assert(Q(2, 2) == 100.0);
        static_assert(Q(3, 3) == 10.0);
        static_assert(Q(0, 1) == 0.0);
        static_assert(Q(1, 0) == 0.0);
        static_assert(Q(2, 3) == 0.0);

        CHECK(Q(0, 0) == 10.0);
        CHECK(Q(1, 1) == 0.1);
        CHECK(Q(2, 2) == 100.0);
        CHECK(Q(3, 3) == 10.0);
        for (size_t r = 0; r < Q.rows(); ++r) {
            for (size_t c = 0; c < Q.cols(); ++c) {
                if (r != c) {
                    CHECK(Q(r, c) == 0.0);
                }
            }
        }
    }

    TEST_CASE("diag of ints promotes to double") {
        constexpr auto Q = diag(10, 1, 100);
        static_assert(Q.rows() == 3);
        static_assert(Q.cols() == 3);
        static_assert(std::is_same_v<decltype(Q)::value_type, double>);
        static_assert(Q(0, 0) == 10.0);
        static_assert(Q(1, 1) == 1.0);
        static_assert(Q(2, 2) == 100.0);
        CHECK(Q(0, 1) == 0.0);
        CHECK(Q(2, 0) == 0.0);
    }

    TEST_CASE("1x1 diag from a scalar") {
        constexpr auto s = diag(3.0);
        static_assert(s.rows() == 1);
        static_assert(s.cols() == 1);
        static_assert(std::is_same_v<decltype(diag(3.0)), Matrix<1, 1, double>>);
        static_assert(s(0, 0) == 3.0);
        CHECK(s(0, 0) == 3.0);
    }

    TEST_CASE("extract diagonal of a square matrix") {
        constexpr auto d = diag(Matrix{{1.0, 2.0}, {3.0, 4.0}});
        static_assert(std::is_same_v<decltype(diag(Matrix{{1.0, 2.0}, {3.0, 4.0}})), ColVec<2, double>>);
        static_assert(d.rows() == 2);
        static_assert(d.cols() == 1);
        CHECK(d[0] == 1.0);
        CHECK(d[1] == 4.0);
    }

    TEST_CASE("diag from ColVec constructs a square matrix") {
        constexpr ColVec v{1.0, 2.0, 3.0};
        constexpr auto   D = diag(v);
        static_assert(D.rows() == 3);
        static_assert(D.cols() == 3);
        static_assert(std::is_same_v<decltype(D), const Matrix<3, 3, double>>);
        CHECK(D(0, 0) == 1.0);
        CHECK(D(1, 1) == 2.0);
        CHECK(D(2, 2) == 3.0);
        CHECK(D(0, 1) == 0.0);
        CHECK(D(1, 0) == 0.0);
        CHECK(D(2, 0) == 0.0);
    }

    TEST_CASE("1x1 ColVec uses extract, not construct") {
        constexpr ColVec c{3.0};
        constexpr auto   d = diag(c);
        static_assert(std::is_same_v<decltype(diag(ColVec{3.0})), ColVec<1, double>>);
        static_assert(d.rows() == 1);
        static_assert(d.cols() == 1);
        CHECK(d[0] == 3.0);
    }

    TEST_CASE("blkdiag of 2x2, 3x3, 1x1") {
        constexpr Matrix mat1 = {{1, 2}, {3, 4}};
        constexpr Matrix mat2 = {{5, 6, 7}, {8, 9, 10}, {11, 12, 13}};
        constexpr Matrix mat3 = {{14}};

        constexpr auto block_diag = blkdiag(mat1, mat2, mat3);
        static_assert(block_diag.rows() == 6);
        static_assert(block_diag.cols() == 6);

        CHECK(block_diag(0, 0) == 1);
        CHECK(block_diag(0, 1) == 2);
        CHECK(block_diag(1, 0) == 3);
        CHECK(block_diag(1, 1) == 4);

        CHECK(block_diag(2, 2) == 5);
        CHECK(block_diag(2, 3) == 6);
        CHECK(block_diag(2, 4) == 7);
        CHECK(block_diag(3, 2) == 8);
        CHECK(block_diag(3, 3) == 9);
        CHECK(block_diag(3, 4) == 10);
        CHECK(block_diag(4, 2) == 11);
        CHECK(block_diag(4, 3) == 12);
        CHECK(block_diag(4, 4) == 13);

        CHECK(block_diag(5, 5) == 14);

        for (size_t r = 0; r < block_diag.rows(); ++r) {
            for (size_t c = 0; c < block_diag.cols(); ++c) {
                if ((r < 2 && c < 2) || (r >= 2 && r < 5 && c >= 2 && c < 5) || (r == 5 && c == 5)) {
                    continue;
                }
                CHECK(block_diag(r, c) == 0);
            }
        }
    }

    TEST_CASE("blkdiag of Matrix and ColVec") {
        constexpr Matrix A{{1.0, 2.0}, {3.0, 4.0}};
        constexpr ColVec v{5.0, 6.0, 7.0};
        constexpr auto   B = blkdiag(A, v);
        static_assert(B.rows() == 5);
        static_assert(B.cols() == 3);
        CHECK(B(0, 0) == 1.0);
        CHECK(B(0, 1) == 2.0);
        CHECK(B(1, 0) == 3.0);
        CHECK(B(1, 1) == 4.0);
        CHECK(B(2, 2) == 5.0);
        CHECK(B(3, 2) == 6.0);
        CHECK(B(4, 2) == 7.0);
        CHECK(B(0, 2) == 0.0);
        CHECK(B(2, 0) == 0.0);
        CHECK(B(4, 0) == 0.0);
    }

    TEST_CASE("hcat two 2x1 is 2x2") {
        constexpr Matrix a{{1.0}, {2.0}};
        constexpr Matrix b{{3.0}, {4.0}};
        constexpr auto   H = hcat(a, b);
        static_assert(H.rows() == 2);
        static_assert(H.cols() == 2);
        CHECK(H(0, 0) == 1.0);
        CHECK(H(1, 0) == 2.0);
        CHECK(H(0, 1) == 3.0);
        CHECK(H(1, 1) == 4.0);
    }

    TEST_CASE("vcat two 1x2 is 2x2") {
        constexpr Matrix a{{1.0, 2.0}};
        constexpr Matrix b{{3.0, 4.0}};
        constexpr auto   V = vcat(a, b);
        static_assert(V.rows() == 2);
        static_assert(V.cols() == 2);
        CHECK(V(0, 0) == 1.0);
        CHECK(V(0, 1) == 2.0);
        CHECK(V(1, 0) == 3.0);
        CHECK(V(1, 1) == 4.0);
    }

    TEST_CASE("mixed ColVec / Matrix hcat") {
        constexpr ColVec c{1.0, 2.0};
        constexpr Matrix M{{3.0, 4.0}, {5.0, 6.0}};
        constexpr auto   H = hcat(c, M);
        static_assert(H.rows() == 2);
        static_assert(H.cols() == 3);
        CHECK(H(0, 0) == 1.0);
        CHECK(H(1, 0) == 2.0);
        CHECK(H(0, 1) == 3.0);
        CHECK(H(0, 2) == 4.0);
        CHECK(H(1, 1) == 5.0);
        CHECK(H(1, 2) == 6.0);
    }
}

namespace {

template<typename A, typename B>
concept Blkdiags = requires(const A& a, const B& b) { blkdiag(a, b); };
template<typename A, typename B>
concept Hcats = requires(const A& a, const B& b) { hcat(a, b); };
template<typename A, typename B>
concept Vcats = requires(const A& a, const B& b) { vcat(a, b); };
template<typename A, typename B>
concept Krons = requires(const A& a, const B& b) { kron(a, b); };
template<typename A, typename B>
concept Diags = requires(A a, B b) { diag(a, b); };

using F1 = Matrix<1, 1, float>;
using D1 = Matrix<1, 1, double>;
using C1 = Matrix<1, 1, complex<double>>;

} // namespace

TEST_SUITE("diag / blkdiag / hcat / vcat") {
    TEST_CASE("blocks of one scalar mix; float and double do not, as the operators refuse them") {
        static_assert(Blkdiags<D1, D1> && Blkdiags<F1, F1> && !Blkdiags<F1, D1> && !Blkdiags<D1, F1>);
        static_assert(Hcats<F1, F1> && !Hcats<F1, D1>);
        static_assert(Vcats<D1, D1> && !Vcats<D1, F1>);
        static_assert(Krons<F1, F1> && !Krons<F1, D1>);
        static_assert(Diags<float, int> && Diags<int, int> && !Diags<float, double> && !Diags<double, float>);
        static_assert(std::is_same_v<decltype(diag(1.0F, 2))::value_type, float>);
        static_assert(std::is_same_v<decltype(blkdiag(F1{}.as<double>(), D1{}))::value_type, double>); // .as<U>() first
    }

    TEST_CASE("a real block beside a complex one of its precision gives a complex result") {
        static_assert(Blkdiags<D1, C1> && Hcats<C1, D1> && Vcats<D1, C1>);
        const auto M = hcat(Matrix{{2.0}}, Matrix<1, 1, complex<double>>{{complex<double>{0.0, 1.0}}});
        static_assert(std::is_same_v<decltype(M)::value_type, complex<double>>);
        CHECK(M(0, 0) == complex<double>{2.0, 0.0});
        CHECK(M(0, 1) == complex<double>{0.0, 1.0});
        static_assert(std::is_same_v<decltype(blkdiag(D1{}, C1{}, D1{}))::value_type, complex<double>>);
    }
}

TEST_SUITE("kron") {
    TEST_CASE("each entry of A scales a copy of B") {
        constexpr Matrix A{{1.0, 2.0}, {3.0, 4.0}};
        constexpr Matrix B{{0.0, 5.0}, {6.0, 7.0}, {1.0, 1.0}};
        constexpr auto   K = kron(A, B);
        static_assert(K.rows() == 6 && K.cols() == 4);
        for (size_t i = 0; i < 2; ++i) {
            for (size_t j = 0; j < 2; ++j) {
                for (size_t k = 0; k < 3; ++k) {
                    for (size_t l = 0; l < 2; ++l) {
                        CHECK(K((i * 3) + k, (j * 2) + l) == A(i, j) * B(k, l));
                    }
                }
            }
        }
    }

    TEST_CASE("with an identity it repeats a block down the diagonal, in float too") {
        constexpr Matrix A{{1.0F, 2.0F}, {3.0F, 4.0F}};
        constexpr auto   K = kron(Matrix<2, 2, float>::identity(), A);
        static_assert(std::is_same_v<decltype(K), const Matrix<4, 4, float>>);
        static_assert(K == blkdiag(A, A));
        constexpr auto Kv = kron(ColVec{1.0F, -1.0F}, RowVec{2.0F, 3.0F}); // an outer product
        static_assert(Kv == Matrix{{2.0F, 3.0F}, {-2.0F, -3.0F}});
    }
}
