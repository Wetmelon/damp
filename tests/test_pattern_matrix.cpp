// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// PatternMatrix: zeros and ones known at compile time, the other entries runtime values. Every product
// has to be the dense one to rounding, and a filter on it (ESKF, KalmanFilter, EKF) has to be the filter on the
// dense Jacobians. So does a filter on a ConstMatrix, whose entries are all known.

#include <cmath>
#include <cstddef>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/ekf.hpp"
#include "damp/estimation/eskf.hpp"
#include "damp/estimation/ins_eskf.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/estimation/update_status.hpp"
#include "damp/math/geometry.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/pattern_matrix.hpp"
#include "damp/systems/dynamics.hpp"
#include "damp/systems/model_concepts.hpp"
#include "damp/systems/state_space.hpp"
#include "doctest.h"
#include "ulps.hpp"

using namespace damp;

namespace {

/// Deterministic, nothing special about the values: no accidental zeros or ones.
double wiggle(size_t i, size_t j, double seed) {
    return std::sin((1.3 * static_cast<double>(i)) + (0.7 * static_cast<double>(j)) + seed);
}

/// A symmetric positive definite matrix.
template<size_t N>
Matrix<N, N> spd(double seed) {
    Matrix<N, N> a{};
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = 0; j < N; ++j) {
            a(i, j) = wiggle(i, j, seed);
        }
    }
    Matrix<N, N> s = a * a.transpose();
    for (size_t i = 0; i < N; ++i) {
        s(i, i) += 1.0;
        for (size_t j = 0; j < i; ++j) {
            s(i, j) = s(j, i); // A·Aᵀ's two triangles differ in a last bit where multiply-adds fuse
        }
    }
    return s;
}

/// Fill every runtime value of a sparse matrix.
template<typename Sparse>
void fill(Sparse& m, double seed) {
    for (size_t k = 0; k < Sparse::NV; ++k) {
        m.values[k] = 0.1 + (0.05 * std::sin((2.1 * static_cast<double>(k)) + seed));
    }
}

template<size_t R, size_t C>
double gap(const Matrix<R, C>& a, const Matrix<R, C>& b) {
    double w = 0.0;
    for (size_t i = 0; i < R; ++i) {
        for (size_t j = 0; j < C; ++j) {
            w = std::fmax(w, std::abs(a(i, j) - b(i, j)));
        }
    }
    return w;
}

// Shapes that exercise the sandwich's cases.
inline constexpr auto kIns = detail::kInsTransitionPattern;
inline constexpr auto kAllUnit = SparsityPattern<5, 5>::identity();
inline constexpr auto kNoUnit = SparsityPattern<4, 4>{}.values(0, 0, 4, 4);
inline constexpr auto kApartUnits = SparsityPattern<6, 6>::identity().value_diagonal(1, 4, 1).values(3, 0, 1, 6).values_off_diagonal(4, 0, 2);
inline constexpr auto kZeroRow = SparsityPattern<4, 4>{}.unit_diagonal(0, 0, 2).values(3, 1, 1, 2); // row 2 is all zero: F S Fᵀ loses that state
inline constexpr auto kSelector = SparsityPattern<3, 7>{}.unit_diagonal(0, 2, 3);
inline constexpr auto kLever = SparsityPattern<3, 7>{}.unit_diagonal(0, 2, 3).values(0, 5, 3, 2);
inline constexpr auto kMissesState = SparsityPattern<2, 5>{}.values(0, 1, 1, 2).value_diagonal(1, 4, 1);

template<const auto& P>
void check_sandwich(double seed) {
    constexpr size_t         N = PatternMatrix<P, double>::NR;
    PatternMatrix<P, double> F{};
    fill(F, seed);
    const Matrix<N, N> S = spd<N>(seed);
    const Matrix<N, N> dense = F.dense() * S * F.dense().transpose();
    const Matrix<N, N> out = quadratic_form(F, S);
    CHECK(gap(out, dense) <= 1e-12 * (1.0 + dense.norm()));
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = 0; j < N; ++j) {
            CHECK(out(i, j) == out(j, i)); // one value written to both
        }
    }
    Matrix<N, N> in_place = S;
    quadratic_form_in_place(F, in_place);
    CHECK(gap(in_place, out) <= 1e-12 * (1.0 + dense.norm())); // the same arithmetic, which fast-math may order apart
}

} // namespace

TEST_SUITE("SparsityPattern") {
    TEST_CASE("it says what each entry is, at compile time") {
        static constexpr auto p = SparsityPattern<3, 4>{}.unit_diagonal(0, 1, 2).values(2, 0, 1, 2).value_diagonal(0, 3, 1);
        static_assert(p(0, 1) == PatternEntry::one && p(1, 2) == PatternEntry::one);
        static_assert(p(2, 0) == PatternEntry::value && p(2, 1) == PatternEntry::value && p(0, 3) == PatternEntry::value);
        static_assert(p(0, 0) == PatternEntry::zero && p(1, 3) == PatternEntry::zero);
        static_assert(p.value_count() == 3);
        static_assert(detail::nonzero_columns<p, 0>.n == 2 && detail::nonzero_columns<p, 0>.col[1] == 3);
        static_assert(detail::nonzero_columns<p, 1>.n == 1);
        static_assert(detail::pattern_read_columns<p>[1] && detail::pattern_read_columns<p>[3]);
        static constexpr auto sparse_reads = SparsityPattern<1, 3>{}.unit_diagonal(0, 2, 1);
        static_assert(!detail::pattern_read_columns<sparse_reads>[0] && detail::pattern_read_columns<sparse_reads>[2]);
    }

    TEST_CASE("the off-diagonal builder leaves a diagonal one alone; a unit row is exactly eᵣ") {
        static constexpr auto p = SparsityPattern<4, 4>::identity().values_off_diagonal(0, 0, 3);
        static_assert(p(0, 0) == PatternEntry::one && p(0, 1) == PatternEntry::value && p(3, 3) == PatternEntry::one);
        static_assert(p.value_count() == 6);
        static_assert(!p.unit_row(0) && p.unit_row(3));
    }

    TEST_CASE("the INS transition has the shape the filter relies on") {
        static_assert(detail::kInsTransitionPattern.value_count() == 30);
        static_assert(detail::kInsTransitionPattern.unit_row(ins_err::dbg) && detail::kInsTransitionPattern.unit_row(ins_err::dba + 2));
        static_assert(!detail::kInsTransitionPattern.unit_row(ins_err::dp));
        static_assert(sizeof(PatternMatrix<detail::kInsTransitionPattern, float>) == 30 * sizeof(float));
    }
}

TEST_SUITE("PatternMatrix") {
    TEST_CASE("a known entry has no storage, and reads as what the pattern says") {
        static constexpr auto    p = SparsityPattern<2, 3>{}.unit_diagonal(0, 0, 1).values(1, 1, 1, 2);
        PatternMatrix<p, double> m{};
        m.at<1, 1>() = 2.5;
        m.at<1, 2>() = -3.0;
        CHECK(m(0, 0) == 1.0);
        CHECK(m(0, 1) == 0.0);
        CHECK(m(1, 1) == 2.5);
        CHECK(m(1, 2) == -3.0);
        CHECK(m.dense()(1, 2) == -3.0);
        static_assert(std::is_same_v<decltype(m.values), damp::array<double, 2>>);
    }

    TEST_CASE("set_block writes only the runtime values") {
        static constexpr auto    p = SparsityPattern<3, 3>::identity().values_off_diagonal(0, 0, 3);
        PatternMatrix<p, double> m{};
        m.set_block<0, 0>(Matrix{{9.0, 1.0, 2.0}, {3.0, 9.0, 4.0}, {5.0, 6.0, 9.0}});
        CHECK(m(0, 0) == 1.0); // the pattern's one, not the block's 9
        CHECK(m(0, 1) == 1.0);
        CHECK(m(2, 1) == 6.0);
        static_assert([] {
            PatternMatrix<p, double> q{};
            mat::set_block<0, 1>(q, Matrix{{1.5}, {2.5}});
            return q(0, 1) == 1.5 && q(1, 1) == 1.0;
        }());
    }

    TEST_CASE("its products are the dense ones") {
        PatternMatrix<kLever, double> h{};
        fill(h, 0.3);
        const Matrix<3, 7> d = h.dense();
        const ColVec       x{1.0, -2.0, 3.0, 0.5, -0.25, 7.0, 0.1};
        CHECK(gap(Matrix<3, 1>(h * x), Matrix<3, 1>(d * x)) <= 1e-13);
        const Matrix<7, 7> s = spd<7>(0.4);
        CHECK(gap(h * s, d * s) <= 1e-13);
        CHECK(gap(times_transpose(s, h), s * d.transpose()) <= 1e-13);
        CHECK(gap(PatternMatrix<kMissesState, double>{}.dense(), Matrix<2, 5>{}) == 0.0);
    }

    TEST_CASE("an all-zero row of the pattern gives zero, in a product and a sandwich") {
        PatternMatrix<kZeroRow, double> f{};
        fill(f, 0.2);
        const ColVec<4> y = f * ColVec{1.0, 2.0, 3.0, 4.0};
        CHECK(y[2] == 0.0);
        const Matrix<4, 4> out = quadratic_form(f, spd<4>(0.1));
        for (size_t j = 0; j < 4; ++j) {
            CHECK(out(2, j) == 0.0);
            CHECK(out(j, 2) == 0.0);
        }
    }

    TEST_CASE("F S Fᵀ is the dense one, exactly symmetric, in place or not, on every shape") {
        check_sandwich<kIns>(0.1);
        check_sandwich<kAllUnit>(0.2);
        check_sandwich<kNoUnit>(0.3);
        check_sandwich<kApartUnits>(0.4);
        check_sandwich<kZeroRow>(0.5);
    }

    TEST_CASE("the identity leaves S alone: no write, no rounding") {
        const Matrix<5, 5> s = spd<5>(0.6);
        CHECK(gap(quadratic_form(PatternMatrix<kAllUnit, double>{}, s), s) == 0.0);
    }

    TEST_CASE("one from a dense matrix takes its values, and fits() checks the zeros and ones the pattern knows") {
        const Matrix<3, 7>                  d{{0.0, 0.0, 1.0, 0.0, 0.0, 0.5, -0.25}, {0.0, 0.0, 0.0, 1.0, 0.0, 2.0, 0.75}, {0.0, 0.0, 0.0, 0.0, 1.0, -1.5, 3.0}};
        const PatternMatrix<kLever, double> h{d};
        CHECK(gap(h.dense(), d) == 0.0);
        CHECK(h.at<1, 6>() == 0.75);
        CHECK(PatternMatrix<kLever, double>::fits(d));
        Matrix<3, 7> moved_one = d;
        moved_one(0, 2) = 2.0;
        CHECK(!PatternMatrix<kLever, double>::fits(moved_one));
        Matrix<3, 7> off_pattern = d;
        off_pattern(2, 0) = 0.5;
        CHECK(!PatternMatrix<kLever, double>::fits(off_pattern));
        static_assert(!PatternMatrix<kLever, double>::constant);
        static_assert(PatternMatrix<kLever, double>::rows() == 3 && PatternMatrix<kLever, double>::cols() == 7);
    }

    TEST_CASE("its values as constants of the type: the same products, in no storage") {
        static constexpr Matrix kF{{1.0, 0.25, 0.0, 0.0}, {0.0, 1.0, 0.0, 0.0}, {0.5, 0.0, 0.75, 1.0}, {0.0, 0.0, 0.0, 1.0}};
        using Constant = ConstMatrix<kF>;
        static_assert(std::is_empty_v<Constant> && Constant::constant && Constant::NV == 3);
        static_assert(std::is_same_v<Constant::Pattern, SparsityPattern<4, 4>>);
        const PatternMatrix<detail::pattern_of<kF>, double> held{kF};
        const Matrix<4, 4>                                  s = spd<4>(0.8);
        const Matrix<4, 4>                                  dense = kF * s * kF.transpose();
        CHECK(gap(quadratic_form(Constant{}, s), dense) <= 1e-12 * dense.norm());
        CHECK(gap(quadratic_form(Constant{}, s), quadratic_form(held, s)) <= 1e-12 * dense.norm());
        CHECK(gap(Constant{} * s, kF * s) <= 1e-12 * dense.norm());
        CHECK(gap(times_transpose(s, Constant{}), s * kF.transpose()) <= 1e-12 * dense.norm());
        CHECK(gap(Constant{}.dense(), kF) == 0.0);
        static_assert(Constant{}.at<2, 2>() == 0.75);      // a constant expression
        static_assert(Constant{}.times<1, 1>(2.5) == 2.5); // a one: no multiply
    }

    TEST_CASE("it works in constant evaluation") {
        static constexpr auto kP = SparsityPattern<2, 2>::identity().value_diagonal(0, 1, 1);
        static constexpr auto out = [] {
            PatternMatrix<kP, double> f{};
            f.at<0, 1>() = 2.0;
            return quadratic_form(f, Matrix{{1.0, 0.5}, {0.5, 3.0}});
        }();
        static_assert(out(0, 0) == 1.0 + 2.0 + 12.0); // 1 + 2·2·0.5 + 4·3
        static_assert(out(0, 1) == 0.5 + 6.0 && out(1, 0) == 0.5 + 6.0);
        static_assert(out(1, 1) == 3.0);
    }
}

TEST_SUITE("ESKF on sparse Jacobians") {
    constexpr size_t N = 15;

    /// The same run on the sparse and the dense paths, comparing the whole state after every step.
    template<const auto& HPattern, size_t NY>
    void check_run(const Matrix<N, N>& Q) {
        ErrorStateKalmanFilter            sparse{design::KalmanNoise{.Q = Q}, design::InitialCovariance{.P0 = spd<N>(0.7)}};
        ErrorStateKalmanFilter<N, double> dense{sparse};
        double                            worst = 0.0;
        double                            scale = 1.0;
        for (int k = 0; k < 60; ++k) {
            const double                                         seed = 0.1 * static_cast<double>(k);
            PatternMatrix<detail::kInsTransitionPattern, double> F{};
            fill(F, seed);
            sparse.predict(F, 0.01);
            const Matrix<N, N> F_dense = F.dense();
            dense.predict([&](double) { return ErrorStateJacobian<double, N>{F_dense, Matrix<N, N>::identity()}; }, 0.01);
            worst = std::fmax(worst, gap(sparse.covariance(), dense.covariance()));

            PatternMatrix<HPattern, double> H{};
            fill(H, seed + 1.0);
            const Matrix<NY, NY> R = Matrix<NY, NY>::identity() * 0.5;
            ColVec<NY>           innov{};
            for (size_t i = 0; i < NY; ++i) {
                innov[i] = std::cos(seed + static_cast<double>(i));
            }
            const Matrix<NY, N> H_dense = H.dense();
            sparse.update_innovation(innov, H, R);
            REQUIRE(sparse.last_status() == UpdateStatus::ok);
            dense.update_innovation(innov, H_dense, R);
            REQUIRE(dense.last_status() == UpdateStatus::ok);
            worst = std::fmax(worst, gap(sparse.covariance(), dense.covariance()));
            worst = std::fmax(worst, gap(Matrix<N, 1>(sparse.error_state()), Matrix<N, 1>(dense.error_state())));

            PatternMatrix<detail::kInsResetPattern, double> G{};
            fill(G, seed + 2.0);
            sparse.reset_error_state(G);
            dense.reset_error_state(G.dense());
            worst = std::fmax(worst, gap(sparse.covariance(), dense.covariance()));
            scale = std::fmax(scale, dense.covariance().norm());

            const auto& P = sparse.covariance();
            for (size_t i = 0; i < N; ++i) {
                for (size_t j = 0; j < N; ++j) {
                    CHECK(P(i, j) == P(j, i)); // exactly
                }
            }
        }
        CAPTURE(worst);
        CAPTURE(scale);
        CHECK(worst <= 1e-9 * scale);
    }

    TEST_CASE("predict, update and reset are the dense filter's, on selector and runtime measurement shapes") {
        const Matrix<N, N> Q = Matrix<N, N>::identity() * 1e-3;
        check_run<detail::kInsPositionPattern, 3>(Q);
        check_run<detail::kInsVelocityPattern, 3>(Q);
        check_run<detail::kInsOrientationPattern, 3>(Q);
        check_run<detail::kInsHeadingPattern, 1>(Q);
    }

    TEST_CASE("a Q with off-diagonal entries is added whole, and symmetrized") {
        Matrix<N, N> Q = Matrix<N, N>::identity() * 1e-3;
        Q(3, 7) = 2e-4;
        Q(7, 3) = 2e-4;
        check_run<detail::kInsPositionPattern, 3>(Q);

        Matrix<N, N> lopsided = Matrix<N, N>::identity() * 1e-3;
        lopsided(1, 2) = 4e-4; // stored asymmetry: the dense path scrubs it, and so does this one
        ErrorStateKalmanFilter f{design::KalmanNoise{.Q = lopsided}};
        f.predict(PatternMatrix<detail::kInsResetPattern, double>{}, 1.0); // F = I over 1 s: P gains the symmetrized Q_c
        CHECK(f.covariance()(1, 2) == doctest::Approx(2e-4));
        CHECK(f.covariance()(2, 1) == doctest::Approx(2e-4));
    }

    TEST_CASE("a measurement that cannot be solved leaves the filter as it was") {
        static constexpr auto  kP = SparsityPattern<1, N>{}.unit_diagonal(0, 0, 1);
        ErrorStateKalmanFilter f{design::KalmanNoise{.Q = Matrix<N, N>{}}, design::InitialCovariance{.P0 = Matrix<N, N>{}}};
        const ColVec<N>        dx0{};
        const Matrix<N, N>     before = f.covariance();
        f.update_innovation(ColVec{1.0}, PatternMatrix<kP, double>{}, Matrix<1, 1>{}); // S = 0
        CHECK(f.last_status() == UpdateStatus::refused);
        CHECK(gap(f.covariance(), before) == 0.0);
        CHECK(gap(Matrix<N, 1>(f.error_state()), Matrix<N, 1>(dx0)) == 0.0);
    }

    TEST_CASE("the δx not yet injected is carried through F and the update") {
        ErrorStateKalmanFilter<N, double> f{{.Q = Matrix<N, N>{}}, design::InitialCovariance{.P0 = Matrix<N, N>::identity()}};
        ColVec<N>                         dx{};
        dx[ins_err::dv] = 2.0;
        CHECK(f.set_error_state(dx));
        PatternMatrix<detail::kInsTransitionPattern, double> F{};
        F.at<ins_err::dp, ins_err::dv>() = 0.5;
        f.predict(F, 0.01);
        CHECK(f.error_state()[ins_err::dp] == doctest::Approx(1.0));
        CHECK(f.error_state()[ins_err::dv] == doctest::Approx(2.0));
    }
}

TEST_SUITE("Kalman and EKF readings on sparse matrices") {
    constexpr size_t NK = 7;

    /// A 7-state plant with an input, wiggled so that nothing in it is special.
    StateSpace<NK, 1, 3, double, NK, 3> wiggled_plant() {
        StateSpace<NK, 1, 3, double, NK, 3> s{};
        for (size_t i = 0; i < NK; ++i) {
            for (size_t j = 0; j < NK; ++j) {
                s.A(i, j) = 0.15 * wiggle(i, j, 0.3);
            }
            s.B(i, 0) = wiggle(i, 0, 1.1);
        }
        s.Ts = 0.01;
        return s;
    }

    /// The same run with C on its pattern and dense, comparing the whole filter after every reading.
    template<const auto& CPattern, bool WithFeedthrough>
    void check_kalman_run() {
        KalmanFilter       sparse{wiggled_plant(), {.Q = Matrix<NK, NK>::identity() * 1e-3, .R = Matrix<3, 3>::identity()}, design::InitialCovariance{.P0 = spd<NK>(0.4)}};
        auto               dense = sparse;
        const Matrix       D{{0.2}, {-0.1}, {0.4}};
        const Matrix<3, 3> R = Matrix<3, 3>::identity() * 0.5;
        double             worst = 0.0;
        double             scale = 1.0;
        for (int k = 0; k < 40; ++k) {
            const double                    seed = 0.1 * static_cast<double>(k);
            const ColVec<1>                 u{std::cos(3.0 * seed)};
            const ColVec<3>                 y{std::sin(seed), std::cos(seed), std::sin(2.0 * seed)};
            PatternMatrix<CPattern, double> C{};
            fill(C, seed);
            sparse.predict(u);
            dense.predict(u);
            if constexpr (WithFeedthrough) {
                sparse.update(y, C, D, R);
                REQUIRE(sparse.last_status() == UpdateStatus::ok);
                dense.update(y, C.dense(), D, R);
                REQUIRE(dense.last_status() == UpdateStatus::ok);
            } else {
                sparse.update(y, C, R);
                REQUIRE(sparse.last_status() == UpdateStatus::ok);
                dense.update(y, C.dense(), R);
                REQUIRE(dense.last_status() == UpdateStatus::ok);
            }
            worst = std::fmax(worst, gap(sparse.covariance(), dense.covariance()));
            worst = std::fmax(worst, gap(Matrix<NK, 1>(sparse.state()), Matrix<NK, 1>(dense.state())));
            scale = std::fmax(scale, dense.covariance().norm());
            const auto& P = sparse.covariance();
            for (size_t i = 0; i < NK; ++i) {
                for (size_t j = 0; j < NK; ++j) {
                    CHECK(P(i, j) == P(j, i)); // exactly
                }
            }
        }
        CAPTURE(worst);
        CHECK(worst <= 1e-9 * scale);
    }

    TEST_CASE("KalmanFilter: a reading on its pattern is the dense reading, with and without feedthrough") {
        check_kalman_run<kSelector, false>();
        check_kalman_run<kLever, false>();
        check_kalman_run<kLever, true>();
    }

    TEST_CASE("KalmanFilter: a reading on its pattern that cannot be solved leaves the filter as it was") {
        KalmanFilter         f{wiggled_plant(), {.Q = Matrix<NK, NK>{}, .R = Matrix<3, 3>::identity()}, design::InitialCovariance{.P0 = Matrix<NK, NK>{}}};
        const Matrix<NK, NK> before = f.covariance();
        f.update(ColVec{1.0, 1.0, 1.0}, PatternMatrix<kSelector, double>{}, Matrix<3, 3>{}); // S = 0
        CHECK(f.last_status() == UpdateStatus::refused);
        CHECK(gap(f.covariance(), before) == 0.0);
        CHECK(gap(Matrix<NK, 1>(f.state()), Matrix<NK, 1>{}) == 0.0);
    }

    TEST_CASE("KalmanFilter: a filter that is not valid refuses a reading on its pattern too") {
        auto continuous = wiggled_plant();
        continuous.Ts = 0.0;
        KalmanFilter f{continuous, {.Q = Matrix<NK, NK>::identity() * 1e-3, .R = Matrix<3, 3>::identity()}};
        REQUIRE_FALSE(f.valid());
        PatternMatrix<kLever, double> C{};
        fill(C, 0.4);
        const Matrix<NK, NK> before = f.covariance();
        f.update(ColVec{1.0, 1.0, 1.0}, C, Matrix<3, 3>::identity());
        CHECK(f.last_status() == UpdateStatus::refused);
        f.reset();
        f.update(ColVec{1.0, 1.0, 1.0}, C, Matrix{{0.2}, {-0.1}, {0.4}}, Matrix<3, 3>::identity());
        CHECK(f.last_status() == UpdateStatus::refused);
        CHECK(gap(f.covariance(), before) == 0.0);
        CHECK(gap(Matrix<NK, 1>(f.state()), Matrix<NK, 1>{}) == 0.0);
    }

    // A pendulum and a decaying cart: x = [θ, ω, p, v].
    struct PendulumCart {
        ColVec<4> operator()(const ColVec<4>& x, const ColVec<1>& u) const { return ColVec<4>{x[1], -std::sin(x[0]) + u[0], x[3], -0.5 * x[3]}; }
    };

    // y = [θ; p cos θ]: C = [[1, 0, 0, 0], [−p sin θ, 0, cos θ, 0]].
    inline constexpr auto kAngleAndProjection = SparsityPattern<2, 4>{}.unit_diagonal(0, 0, 1).values(1, 0, 1, 1).values(1, 2, 1, 1);

    struct ReadingOnPattern {
        ColVec<2>                                                operator()(const ColVec<4>& x, const ColVec<1>& /*u*/) const { return ColVec<2>{x[0], x[2] * std::cos(x[0])}; }
        [[nodiscard]] PatternMatrix<kAngleAndProjection, double> jacobian(const ColVec<4>& x, const ColVec<1>& /*u*/) const {
            PatternMatrix<kAngleAndProjection, double> C{};
            C.at<1, 0>() = -x[2] * std::sin(x[0]);
            C.at<1, 2>() = std::cos(x[0]);
            return C;
        }
    };

    struct ReadingDense {
        ColVec<2>                                  operator()(const ColVec<4>& x, const ColVec<1>& u) const { return ReadingOnPattern{}(x, u); }
        [[nodiscard]] MeasurementJacobian<4, 1, 2> jacobian(const ColVec<4>& x, const ColVec<1>& u) const { return {.C = ReadingOnPattern{}.jacobian(x, u).dense()}; }
    };

    static_assert(PatternMeasurement<ReadingOnPattern, 4, 1, 2, double>);
    static_assert(!PatternMeasurement<ReadingDense, 4, 1, 2, double>);
    static_assert(!PatternMeasurement<ReadingOnPattern, 4, 1, 2, float>); // its C is double

    TEST_CASE("EKF: a measurement whose Jacobian is on its pattern is the dense filter's") {
        const ColVec         x0{0.3, 0.0, 1.0, 0.2};
        ExtendedKalmanFilter sparse{PendulumCart{}, 0.01, {.Q = Matrix<4, 4>::identity() * 1e-2}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = spd<4>(0.9)}};
        ExtendedKalmanFilter dense{PendulumCart{}, 0.01, {.Q = Matrix<4, 4>::identity() * 1e-2}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = spd<4>(0.9)}};
        const Matrix         R{{1e-2, 0.0}, {0.0, 4e-2}};
        double               worst = 0.0;
        for (int k = 0; k < 50; ++k) {
            const double    seed = 0.1 * static_cast<double>(k);
            const ColVec<1> u{0.2 * std::sin(seed)};
            const ColVec<2> y{0.3 * std::cos(seed), std::sin(0.5 * seed)};
            sparse.update(ReadingOnPattern{}, y, R);
            REQUIRE(sparse.last_status() == UpdateStatus::ok);
            dense.update(ReadingDense{}, y, R);
            REQUIRE(dense.last_status() == UpdateStatus::ok);
            sparse.predict(u);
            dense.predict(u);
            worst = std::fmax(worst, gap(sparse.covariance(), dense.covariance()));
            worst = std::fmax(worst, gap(Matrix<4, 1>(sparse.state()), Matrix<4, 1>(dense.state())));
        }
        CAPTURE(worst);
        CHECK(worst <= 1e-9);
    }

    TEST_CASE("a measurement on its pattern still gives dense Jacobians to the consumers that need them") {
        const ColVec x{0.4, -0.1, 2.0, 0.3};
        const ColVec u{0.5};
        const auto   J = detail::measurement_jacobian<4, 1, 2, double>(ReadingOnPattern{}, x, u, 1e-6);
        CHECK(gap(J.C, ReadingOnPattern{}.jacobian(x, u).dense()) == 0.0);
        CHECK(gap(J.D, Matrix<2, 1>{}) == 0.0); // h does not read u
    }
}

TEST_SUITE("Filters on a ConstMatrix") {
    // Two axes of [position, speed], both driven and both positions read: 12 of Φ's 16 entries are 0 or 1.
    template<typename T>
    inline constexpr T kDt = static_cast<T>(0.01);
    template<typename T>
    inline constexpr Matrix<4, 4, T> kPhi{{T{1}, kDt<T>, T{0}, T{0}}, {T{0}, T{1}, T{0}, T{0}}, {T{0}, T{0}, T{1}, kDt<T>}, {T{0}, T{0}, T{0}, T{1}}};
    template<typename T>
    inline constexpr Matrix<4, 2, T> kB{{T{0}, T{0}}, {kDt<T>, T{0}}, {T{0}, T{0}}, {T{0}, kDt<T>}};
    template<typename T>
    inline constexpr Matrix<2, 4, T> kC{{T{1}, T{0}, T{0}, T{0}}, {T{0}, T{0}, T{1}, T{0}}};
    template<typename T>
    inline constexpr Matrix<2, 2, T> kD{{T{0}, T{0}}, {T{0}, static_cast<T>(0.3)}};
    template<typename T>
    inline constexpr Matrix<4, 4, T> kQ = Matrix<4, 4, T>::identity() * static_cast<T>(0.02);
    template<typename T>
    inline constexpr Matrix<2, 2, T> kR = Matrix<2, 2, T>::identity() * static_cast<T>(0.1);

    template<typename T>
    constexpr ColVec<2, T> reading(int k) {
        return ColVec<2, T>{static_cast<T>(damp::sin(0.3 * k)), static_cast<T>(damp::cos(0.2 * k))};
    }

    /// An ESKF's estimate and covariance after @p n ticks, every matrix dense or every one a ConstMatrix.
    template<typename T>
    constexpr bool eskf_agrees(int n) {
        ErrorStateKalmanFilter<4, T> dense{design::KalmanNoise{.Q = kQ<T>}};
        ErrorStateKalmanFilter<4, T> constant = dense;
        ErrorStateKalmanFilter<4, T> called = dense;
        for (int k = 0; k < n; ++k) {
            dense.predict(kPhi<T>, kDt<T>);
            constant.predict(ConstMatrix<kPhi<T>>{}, kDt<T>);
            called.predict([](T) { return ConstMatrix<kPhi<T>>{}; }, kDt<T>);
            dense.update_innovation(reading<T>(k), kC<T>, kR<T>);
            constant.update_innovation(reading<T>(k), ConstMatrix<kC<T>>{}, kR<T>);
            called.update_innovation(reading<T>(k), ConstMatrix<kC<T>>{}, kR<T>, {.max_nis = T{1000}});
            if (k % 5 == 4) {
                dense.reset_error_state(kPhi<T>);
                constant.reset_error_state(ConstMatrix<kPhi<T>>{});
                called.reset_error_state(ConstMatrix<kPhi<T>>{});
            }
            for (const auto* f : {&constant, &called}) {
                if (f->last_status() != UpdateStatus::ok || !test::within_ulps(f->covariance(), dense.covariance(), T{16})
                    || !test::within_ulps(Matrix<4, 1, T>(f->error_state()), Matrix<4, 1, T>(dense.error_state()), T{16}, T{1})) {
                    return false;
                }
            }
        }
        return true;
    }

    /// The same of a KalmanFilter, with its period's Φ, B, and Q, and a reading with a feedthrough.
    template<typename T>
    constexpr bool kalman_agrees(int n) {
        KalmanFilter dense{StateSpace{.A = kPhi<T>, .B = kB<T>, .C = kC<T>, .Ts = kDt<T>}, {.Q = kQ<T>, .R = kR<T>}};
        auto         constant = dense;
        for (int k = 0; k < n; ++k) {
            const ColVec<2, T> u = reading<T>(k + 3);
            switch (k % 3) {
                case 0:
                    dense.predict(u, kPhi<T>);
                    constant.predict(u, ConstMatrix<kPhi<T>>{});
                    dense.update(reading<T>(k), kC<T>, kR<T>);
                    constant.update(reading<T>(k), ConstMatrix<kC<T>>{}, kR<T>);
                    break;
                case 1:
                    dense.predict(u, kPhi<T>, kQ<T>);
                    constant.predict(u, ConstMatrix<kPhi<T>>{}, kQ<T>);
                    dense.update(reading<T>(k), kC<T>, kD<T>, kR<T>);
                    constant.update(reading<T>(k), ConstMatrix<kC<T>>{}, ConstMatrix<kD<T>>{}, kR<T>);
                    break;
                default:
                    dense.predict(u, kPhi<T>, kB<T>, kQ<T>);
                    constant.predict(u, ConstMatrix<kPhi<T>>{}, ConstMatrix<kB<T>>{}, kQ<T>);
                    dense.update(reading<T>(k), kC<T>, kD<T>, kR<T>, {.max_nis = T{1000}});
                    constant.update(reading<T>(k), ConstMatrix<kC<T>>{}, ConstMatrix<kD<T>>{}, kR<T>, {.max_nis = T{1000}});
                    break;
            }
            if (constant.last_status() != UpdateStatus::ok || !test::within_ulps(constant.covariance(), dense.covariance(), T{16})
                || !test::within_ulps(Matrix<4, 1, T>(constant.state()), Matrix<4, 1, T>(dense.state()), T{16}, T{1})) {
                return false;
            }
        }
        return true;
    }

    static_assert(eskf_agrees<float>(6) && kalman_agrees<float>(6));

    TEST_CASE_TEMPLATE("ESKF and KalmanFilter: every matrix a ConstMatrix gives the dense estimate", T, float, double) {
        CHECK(eskf_agrees<T>(60));
        CHECK(kalman_agrees<T>(60));
    }

    /// A reading of both positions, its Jacobian dense or constant.
    template<typename T, bool Constant>
    struct Positions {
        constexpr ColVec<2, T>       operator()(const ColVec<4, T>& x, const ColVec<2, T>& /*u*/) const { return ColVec<2, T>{x[0], x[2]}; }
        [[nodiscard]] constexpr auto jacobian(const ColVec<4, T>& /*x*/, const ColVec<2, T>& /*u*/) const {
            if constexpr (Constant) {
                return ConstMatrix<kC<T>>{};
            } else {
                return MeasurementJacobian<4, 2, 2, T>{.C = kC<T>};
            }
        }
    };

    TEST_CASE_TEMPLATE("EKF: a measurement whose Jacobian is a ConstMatrix is the dense filter's", T, float, double) {
        static_assert(PatternMeasurement<Positions<T, true>, 4, 2, 2, T>);
        const auto           axes = [](const ColVec<4, T>& x, const ColVec<2, T>& u) { return ColVec<4, T>{x[1], u[0], x[3], u[1]}; };
        ExtendedKalmanFilter dense{axes, kDt<T>, {.Q = kQ<T>}};
        auto                 constant = dense;
        for (int k = 0; k < 40; ++k) {
            dense.predict(reading<T>(k + 3));
            constant.predict(reading<T>(k + 3));
            dense.update(Positions<T, false>{}, reading<T>(k), kR<T>);
            constant.update(Positions<T, true>{}, reading<T>(k), kR<T>);
            REQUIRE(constant.last_status() == UpdateStatus::ok);
            CHECK(test::within_ulps(constant.covariance(), dense.covariance(), T{16}));
            CHECK(test::within_ulps(Matrix<4, 1, T>(constant.state()), Matrix<4, 1, T>(dense.state()), T{16}, T{1}));
        }
    }

    TEST_CASE("a dense matrix may be a row vector, a column vector, a view, or braces") {
        using Row = Matrix<1, 2, float>;
        constexpr StateSpace kCart{.A = Matrix{{1.0F, 0.1F}, {0.0F, 1.0F}}, .B = Matrix{{0.0F}, {0.1F}}, .C = Row{{1.0F, 0.0F}}, .Ts = 0.1F};
        constexpr Matrix     kWalk{{0.1F, 0.0F}, {0.0F, 0.1F}};
        const auto           run = [&](const auto& Phi, const auto& B, const auto& C) {
            KalmanFilter kf{kCart, {.Q = kWalk, .R = Matrix{{1.0F}}}};
            kf.predict(ColVec{0.5F}, Phi, B, kWalk);
            kf.update(ColVec{0.7F}, C, Matrix{{0.2F}});
            REQUIRE(kf.last_status() == UpdateStatus::ok);
            return kf.state();
        };
        const ColVec<2, float> want = run(kCart.A, kCart.B, kCart.C);
        const Matrix           transposed{{1.0F, 0.0F}, {0.1F, 1.0F}};
        CHECK(run(transposed.t(), ColVec{0.0F, 0.1F}, RowVec{1.0F, 0.0F}) == want);

        KalmanFilter kf{kCart, {.Q = kWalk, .R = Matrix{{1.0F}}}};
        kf.predict({0.5F}, {{1.0F, 0.1F}, {0.0F, 1.0F}}, {{0.0F}, {0.1F}}, kWalk);
        kf.update(ColVec{0.7F}, {{1.0F, 0.0F}}, {{0.2F}});
        CHECK(kf.state() == want);
    }

    // The filter's scalar and size, as for a dense matrix: a ConstMatrix of doubles is not a float filter's.
    static_assert(detail::tick_matrix_of<ConstMatrix<kPhi<float>>, 4, 4, float> && detail::tick_matrix_of<Matrix<4, 4, float>, 4, 4, float>);
    static_assert(!detail::tick_matrix_of<ConstMatrix<kPhi<double>>, 4, 4, float> && !detail::tick_matrix_of<Matrix<4, 4, double>, 4, 4, float>);
    static_assert(!detail::tick_matrix_of<ConstMatrix<kC<float>>, 4, 4, float> && !detail::tick_matrix_of<Matrix<2, 4, float>, 4, 4, float>);
}

TEST_SUITE("The INS Jacobians") {
    TEST_CASE("the transition's pattern holds every entry the textbook F has") {
        // The dense F, written out independently: anything the pattern dropped shows up here.
        const Quaternion<double> q = Quaternion<double>::from_axis_angle(Vec3<double>{1.0, 2.0, -1.0}.normalized(), 0.7).value();
        const Vec3<double>       omega{0.3, -0.2, 0.5};
        const Vec3<double>       a{1.1, -0.4, 9.7};
        constexpr double         dt = 0.01;

        const Matrix<3, 3> R = q.to_dcm().matrix();
        const Matrix<3, 3> W{{0.0, -omega[2], omega[1]}, {omega[2], 0.0, -omega[0]}, {-omega[1], omega[0], 0.0}};
        const Matrix<3, 3> A{{0.0, -a[2], a[1]}, {a[2], 0.0, -a[0]}, {-a[1], a[0], 0.0}};
        Matrix<15, 15>     dense = Matrix<15, 15>::identity();
        dense.block<3, 3>(ins_err::dtheta, ins_err::dtheta) = Matrix<3, 3>::identity() - (W * dt);
        dense.block<3, 3>(ins_err::dtheta, ins_err::dbg) = Matrix<3, 3>::identity() * (-dt);
        dense.block<3, 3>(ins_err::dv, ins_err::dtheta) = (R * A) * (-dt);
        dense.block<3, 3>(ins_err::dv, ins_err::dba) = R * (-dt);
        dense.block<3, 3>(ins_err::dp, ins_err::dv) = Matrix<3, 3>::identity() * dt;

        const auto F = detail::ins_error_jacobian(q, omega, a, dt);
        CHECK(gap(F.dense(), dense) <= 1e-14);
    }
}
