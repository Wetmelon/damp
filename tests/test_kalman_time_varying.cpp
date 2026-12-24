// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// KalmanFilter's predict with a period's own transition Φ, input matrix B, and noise Q (#526): the
// model's own matrices against predict(u), a motor's load and inertia against the EKF on the same
// model, a random time-varying plant against the dense covariance recursion in double, and what is
// refused.

#include <cmath>
#include <cstddef>
#include <random>

#include "damp/backend.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/options.hpp"
#include "damp/estimation/ekf.hpp"
#include "damp/estimation/fixed_gain_observer.hpp" // IWYU pragma: keep (defines Law<kRes, T>::Recursive)
#include "damp/estimation/kalman.hpp"
#include "damp/estimation/kalman_filter.hpp"
#include "damp/estimation/update_status.hpp"
#include "damp/law.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/systems/dynamics.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/systems/state_space.hpp"
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_inf;
using damp::test::runtime_nan;
using damp::test::within_ulps;

namespace {

constexpr double kTs = 1e-3;

template<typename T>
T handed_over(T v) {
    volatile T held = v;
    return held;
}

// ---- the filters of one design, and their own model ----------------------------------------

// A cart with drag, x = [position, speed], with a feedthrough, so that an update reads the input held.
constexpr StateSpace          kCart{.A = Matrix{{0.0, 1.0}, {0.0, -2.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}, .D = Matrix{{0.05}}};
constexpr design::KalmanNoise kCartNoise{.Q = Matrix{{1e-4, 0.0}, {0.0, 1e-2}}, .R = 1e-4};

constexpr auto kPlain = design::kalman(kCart, 0.01, kCartNoise);
// A delay state and a disturbance state: [p; v; u(k−1); d].
constexpr auto kFull = design::kalman(kCart, 0.01, kCartNoise, design::InputDelay<1>{0.005}, design::InputDisturbance{.walk = 1e-2});
constexpr auto kPoint = design::kalman(kCart, 0.01, kCartNoise, design::OperatingPoint{.x = {4096.0, 0.0}, .u = {0.0}, .y = {4096.0}});

inline constexpr auto kPlainPattern = SparsityPattern<2, 2>{}.values(0, 0, 2, 2);
inline constexpr auto kFullPattern = SparsityPattern<4, 4>{}.values(0, 0, 2, 4).unit_diagonal(2, 3, 1).unit_diagonal(3, 3, 1); // the delay state takes d with the input

/** @brief Whether two filters hold the same estimate, factor, and innovation, to @p ulps ulps. */
template<typename A, typename B, typename T>
bool agree(const A& a, const B& b, T ulps) {
    return within_ulps(a.state(), b.state(), ulps, T{1}) && within_ulps(a.covariance(), b.covariance(), ulps, T{1}) && within_ulps(a.innovation(), b.innovation(), ulps, T{1});
}

/** @brief Four filters of @p res, one per form of predict, against predict(u). */
template<const auto& Pattern, typename T, typename F, typename Res>
void check_own_model(F plain, const Res& res) {
    F          dense = plain;
    F          masked = plain;
    F          noisy = plain;
    F          whole = plain;
    const auto A = damp::as<T>(res.sys.A);
    const auto B = damp::as<T>(res.sys.B);
    const auto Q = damp::as<T>(res.Q);

    const PatternMatrix<Pattern, T> masked_A{A};
    REQUIRE(PatternMatrix<Pattern, T>::fits(A));
    for (int k = 0; k < 60; ++k) {
        const ColVec u{handed_over(static_cast<T>(0.3 * std::sin(0.2 * k)))};
        const ColVec y{handed_over(static_cast<T>(0.1 * std::cos(0.1 * k)))};
        plain.predict(u);
        dense.predict(u, A);
        masked.predict(u, masked_A);
        noisy.predict(u, A, Q);
        whole.predict(u, masked_A, B, Q);
        INFO("tick ", k);
        CHECK(agree(dense, plain, T{16}));
        CHECK(agree(masked, plain, T{16}));
        CHECK(agree(noisy, plain, T{64})); // Q factored in T, where the design's was in double
        CHECK(agree(whole, plain, T{64}));
        plain.update(y);
        dense.update(y);
        masked.update(y);
        noisy.update(y);
        whole.update(y);
    }
    CHECK(dense.last_status() == UpdateStatus::ok);
    CHECK(within_ulps(dense.model().A, A)); // the filter's own model stays
}

// ---- the motor: x = (θ, ω, a_d, γ), ω̇ = γ·i_q + a_d ----------------------------------------

template<typename T>
struct Motor {
    constexpr ColVec<4, T>              operator()(const ColVec<4, T>& x, const ColVec<1, T>& iq) const { return ColVec{x[1], (x[3] * iq[0]) + x[2], T{0}, T{0}}; }
    constexpr DynamicsJacobian<4, 1, T> jacobian(const ColVec<4, T>& x, const ColVec<1, T>& iq) const {
        DynamicsJacobian<4, 1, T> J{};
        J.A(0, 1) = T{1};
        J.A(1, 2) = T{1};
        J.A(1, 3) = iq[0];
        J.B(1, 0) = x[3];
        return J;
    }
};

template<typename T>
struct Encoder {
    constexpr ColVec<1, T> operator()(const ColVec<4, T>& x, const ColVec<1, T>& /*iq*/) const { return ColVec{x[0]}; }
};

inline constexpr auto kMotorPhi = SparsityPattern<4, 4>::identity().values(0, 1, 1, 3).values(1, 2, 1, 2);

/** @brief Φ = I + A·Ts + A²·Ts²/2, exact: A³ = 0. */
template<typename T>
constexpr PatternMatrix<kMotorPhi, T> motor_transition(T iq) {
    constexpr T                 ts = static_cast<T>(kTs);
    constexpr T                 h = static_cast<T>(0.5 * kTs * kTs);
    PatternMatrix<kMotorPhi, T> Phi;
    mat::set_block<0, 1>(Phi, Matrix{{ts, h, h * iq}});
    mat::set_block<1, 2>(Phi, Matrix{{ts, ts * iq}});
    return Phi;
}

constexpr StateSpace<4, 1, 1> motor_model(double iq) {
    return {.A = motor_transition(iq).dense(), .B = Matrix<4, 1>{}, .C = Matrix{{1.0, 0.0, 0.0, 0.0}}, .Ts = kTs};
}

constexpr double kGammaTrue = 500.0;                                           ///< K_t/J [rad/s²/A]
constexpr double kLoadTrue = -80.0;                                            ///< a_d [rad/s²]
constexpr double kAngleVariance = 1e-8;                                        ///< [rad²]
constexpr Matrix kMotorDensity = Matrix<4, 4>::diagonal({0.0, 1.0, 1e4, 1e2}); ///< On ẋ
constexpr Matrix kMotorP0 = Matrix<4, 4>::diagonal({1e-6, 1.0, 1e4, 1e5});     ///< γ wide
constexpr ColVec kMotorX0{0.0, 0.0, 0.0, 800.0};                               ///< A nameplate inertia well off the joint's

// ---- the oracle: the filter's equations on P itself, in double -----------------------------

template<size_t NX, size_t NY>
struct DenseFilter {
    ColVec<NX, double>     x{};
    Matrix<NX, NX, double> P = Matrix<NX, NX, double>::identity();

    void predict(const Matrix<NX, NX, double>& Phi, const ColVec<NX, double>& Bu, const Matrix<NX, NX, double>& Q) {
        x = (Phi * x) + Bu;
        P = quadratic_form(Phi, P) + Q;
    }
    void update(const ColVec<NY, double>& y, const Matrix<NY, NX, double>& C, const Matrix<NY, NY, double>& R) {
        const Matrix<NY, NY, double> S = quadratic_form(C, P) + R;
        const auto                   Kt = mat::solve(S, Matrix<NY, NX, double>(C * P));
        REQUIRE(Kt.has_value());
        const Matrix<NX, NY, double> K = Kt->transpose();
        x = x + (K * ColVec<NY, double>(y - (C * x)));
        const Matrix<NX, NX, double> I_KC = Matrix<NX, NX, double>::identity() - (K * C);
        P = quadratic_form(I_KC, P) + quadratic_form(K, R);
    }
};

// ---- which filters take a Φ ----------------------------------------------------------------

template<typename F, typename U, typename Phi>
concept takes_transition = requires(F f, U u, Phi phi) { f.predict(u, phi); };
template<typename F, typename U, typename Phi, typename B, typename Q>
concept takes_model = requires(F f, U u, Phi phi, B b, Q q) {
    f.predict(u, phi, q);
    f.predict(u, phi, b, q);
};

/** @brief Whether @p a holds the bits of @p b: estimate, factor, and validity. */
template<typename F>
bool unchanged(const F& a, const F& b) {
    return a.state() == b.state() && a.covariance_factor() == b.covariance_factor() && a.innovation() == b.innovation() && a.valid() == b.valid();
}

} // namespace

TEST_SUITE("KalmanFilter with a time-varying model") {
    TEST_CASE_TEMPLATE("The design's own matrices, given each period, are predict(u)", T, float, double) {
        SUBCASE("on members") { check_own_model<kPlainPattern, T>(KalmanFilter{damp::as<T>(kPlain)}, kPlain); }
        SUBCASE("on Law<kRes, T>::Recursive") { check_own_model<kPlainPattern, T>(typename Law<kPlain, T>::Recursive{}, kPlain); }
        SUBCASE("on every state of the filter, a delay's and a disturbance's included") {
            static_assert(decltype(KalmanFilter{kFull})::NX == 4);
            check_own_model<kFullPattern, T>(KalmanFilter{damp::as<T>(kFull)}, kFull);
            check_own_model<kFullPattern, T>(typename Law<kFull, T>::Recursive{}, kFull);
        }
    }

    TEST_CASE_TEMPLATE("A motor's load and inertia: the EKF's estimate on the same model", T, float, double) {
        const auto Qh = Matrix<4, 4, T>(damp::as<T>(kMotorDensity) * static_cast<T>(0.5 * kTs));
        const auto x0 = damp::as<T>(kMotorX0);
        const auto P0 = damp::as<T>(kMotorP0);
        const T    R = static_cast<T>(kAngleVariance);

        ExtendedKalmanFilter ekf{Motor<T>{}, static_cast<T>(kTs), {.Q = damp::as<T>(kMotorDensity)}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}};
        KalmanFilter         masked{damp::as<T>(motor_model(0.0)), {.Q = Matrix<4, 4, T>(Qh * T{2}), .R = Matrix{{R}}}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}};
        auto                 dense = masked;
        auto                 fixed_noise = masked;

        // Each estimate to a part of its own scale. θ passes 100 rad, where float's ulp is 8e-6: the
        // innovations differ by that, against readings of 1e-4 rad.
        const ColVec<4, T> scale{T{1}, T{10}, T{100}, T{500}};
        const T            tol = damp::is_same_v<T, float> ? static_cast<T>(1e-2) : static_cast<T>(1e-10);

        ColVec<4, double> truth{0.0, 0.0, kLoadTrue, kGammaTrue};
        for (int k = 0; k < 2000; ++k) {
            const double iq = std::sin(0.05 * k) + (0.5 * std::sin(0.013 * k));
            truth = motor_transition(iq) * truth;
            const T    i = handed_over(static_cast<T>(iq));
            const T    y = handed_over(static_cast<T>(truth[0]));
            const auto Phi = motor_transition(i);
            const auto Q = Matrix<4, 4, T>(quadratic_form(Phi, Qh) + Qh); // the EKF's trapezoidal rule
            ekf.predict(ColVec{i});
            masked.predict({}, Phi, Q);
            dense.predict({}, Phi.dense(), Q);
            fixed_noise.predict({}, Phi);
            ekf.update(Encoder<T>{}, ColVec{y}, Matrix{{R}});
            masked.update(ColVec{y});
            dense.update(ColVec{y});
            fixed_noise.update(ColVec{y});
            for (size_t j = 0; j < 4; ++j) {
                REQUIRE(damp::abs(masked.state()[j] - ekf.state()[j]) <= tol * scale[j]);
                REQUIRE(damp::abs(dense.state()[j] - ekf.state()[j]) <= tol * scale[j]);
            }
        }
        CHECK(masked.last_status() == UpdateStatus::ok);
        CHECK(static_cast<double>(masked.state()[3]) == doctest::Approx(kGammaTrue).epsilon(0.02));
        CHECK(static_cast<double>(masked.state()[2]) == doctest::Approx(kLoadTrue).epsilon(0.1));
        CHECK(static_cast<double>(fixed_noise.state()[3]) == doctest::Approx(kGammaTrue).epsilon(0.02));
        for (size_t j = 0; j < 4; ++j) {
            CHECK(masked.covariance()(j, j) == doctest::Approx(ekf.covariance()(j, j)).epsilon(damp::is_same_v<T, float> ? 1e-4 : 1e-10));
        }
    }

    TEST_CASE("The motor at one current has no design: only a current that varies tells the load from the inertia") {
        const design::KalmanNoise noise{.Q = kMotorDensity * kTs, .R = kAngleVariance};
        CHECK_FALSE(design::kalman(motor_model(1.0), noise).success);
        CHECK(KalmanFilter{motor_model(1.0), noise}.valid());
    }

    TEST_CASE_TEMPLATE("A random time-varying plant: the dense covariance recursion", T, float, double) {
        std::mt19937                           rng{526};
        std::uniform_real_distribution<double> uniform{-1.0, 1.0};
        const auto                             fill = [&](auto M, double size) {
            for (size_t i = 0; i < M.rows(); ++i) {
                for (size_t j = 0; j < M.cols(); ++j) {
                    M(i, j) = static_cast<double>(static_cast<float>(size * uniform(rng))); // the same number in float
                }
            }
            return M;
        };
        // Two noise inputs on four states: Q enters through G, 2 × 2, as set_process_noise takes it.
        const Matrix<4, 2>                      G = fill(Matrix<4, 2>{}, 1.0);
        const Matrix<2, 4>                      C = fill(Matrix<2, 4>{}, 1.0);
        const Matrix<2, 2>                      R = Matrix<2, 2>::identity() * 0.25;
        const StateSpace<4, 2, 2, double, 2, 2> plant{.A = Matrix<4, 4>::identity(), .B = Matrix<4, 2>{}, .C = C, .G = G, .H = Matrix<2, 2>::identity(), .Ts = 0.01};

        KalmanFilter      kf{damp::as<T>(plant), {.Q = Matrix<2, 2, T>::identity(), .R = damp::as<T>(R)}};
        DenseFilter<4, 2> oracle{};
        const double      tol = damp::is_same_v<T, float> ? 2e-4 : 1e-11;
        for (int k = 0; k < 300; ++k) {
            const Matrix<4, 4> Phi = Matrix<4, 4>::identity() * 0.5 + fill(Matrix<4, 4>{}, 0.4);
            const Matrix<4, 2> B = fill(Matrix<4, 2>{}, 1.0);
            const Matrix<2, 2> Lq = fill(Matrix<2, 2>{}, 0.5);
            const Matrix<2, 2> Q = quadratic_form(Lq, Matrix<2, 2>::identity());
            const ColVec<2>    u = fill(ColVec<2>{}, 1.0);
            const ColVec<2>    y = fill(ColVec<2>{}, 2.0);
            kf.predict(damp::as<T>(u), damp::as<T>(Phi), damp::as<T>(B), damp::as<T>(Q));
            oracle.predict(Phi, B * u, quadratic_form(G, Q));
            kf.update(damp::as<T>(y));
            oracle.update(y, C, R);
            REQUIRE(kf.last_status() == UpdateStatus::ok);
            const ColVec<4>    x = damp::as<double>(kf.state());
            const Matrix<4, 4> P = damp::as<double>(kf.covariance());
            for (size_t i = 0; i < 4; ++i) {
                REQUIRE(std::abs(x[i] - oracle.x[i]) <= tol * (1.0 + oracle.x.norm()));
                for (size_t j = 0; j < 4; ++j) {
                    REQUIRE(std::abs(P(i, j) - oracle.P(i, j)) <= tol * (1.0 + oracle.P.norm()));
                }
            }
        }
    }

    TEST_CASE_TEMPLATE("A Φ, a B, or a Q that is not usable is refused, with nothing changed", T, float, double) {
        const auto                         A = damp::as<T>(kPlain.sys.A);
        const auto                         B = damp::as<T>(kPlain.sys.B);
        const auto                         Q = damp::as<T>(kPlain.Q);
        const ColVec<1, T>                 u{static_cast<T>(0.3)};
        typename Law<kPlain, T>::Recursive on_constants;
        KalmanFilter                       on_members{damp::as<T>(kPlain)};

        const auto refuses = [&](auto& kf) {
            kf.step(ColVec{static_cast<T>(0.1)}, u);
            const auto refused = [&](const auto&... model) {
                const auto before = kf;
                kf.predict(ColVec{T{5}}, model...);
                CHECK(kf.last_status() == UpdateStatus::refused);
                CHECK(unchanged(kf, before));
                CHECK(kf.valid());
                // The input held is the last one taken: the next reading's D·u says so.
                auto after = before;
                kf.update(ColVec{static_cast<T>(0.2)});
                after.update(ColVec{static_cast<T>(0.2)});
                CHECK(kf.last_status() == UpdateStatus::ok);
                CHECK(within_ulps(kf.state(), after.state(), T{4}, T{1}));
            };
            for (const T bad : {runtime_nan<T>(), runtime_inf<T>()}) {
                for (size_t i = 0; i < 2; ++i) {
                    for (size_t j = 0; j < 2; ++j) {
                        Matrix<2, 2, T> Phi = A;
                        Phi(i, j) = bad;
                        refused(Phi);
                        refused(Phi, Q);
                        refused(Phi, B, Q);
                        PatternMatrix<kPlainPattern, T> masked{A};
                        masked.values[(i * 2) + j] = bad;
                        refused(masked);
                        refused(masked, B, Q);
                        Matrix<2, 2, T> noise = Q;
                        noise(i, j) = bad;
                        refused(A, noise);
                    }
                    Matrix<2, 1, T> gain = B;
                    gain(i, 0) = bad;
                    refused(A, gain, Q);
                }
            }
            Matrix<2, 2, T> negative = Q;
            negative(1, 1) = -negative(1, 1);
            refused(A, negative);
            refused(A, B, negative);
        };
        refuses(on_members);
        refuses(on_constants);

        // A filter that is not valid() takes none, and says so.
        KalmanFilter<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, T> empty;
        empty.predict(u, A);
        CHECK(empty.last_status() == UpdateStatus::refused);
        CHECK(empty.state() == ColVec<2, T>{});
    }

    TEST_CASE("A NaN in Φ against a state known to be 0 is still refused") {
        // 0·NaN folds to 0 under fast-math: the test is on Φ, not on the estimate it gives.
        KalmanFilter        kf{damp::as<float>(kPlain)};
        Matrix<2, 2, float> Phi = damp::as<float>(kPlain.sys.A);
        Phi(0, 1) = runtime_nan<float>();
        kf.predict({}, Phi);
        CHECK(kf.last_status() == UpdateStatus::refused);
        CHECK(kf.covariance_factor() == KalmanFilter{damp::as<float>(kPlain)}.covariance_factor());
    }

    TEST_CASE("A transition is taken in the filter's size and scalar, and not about an operating point") {
        using U = ColVec<1, float>;
        using Phi = Matrix<2, 2, float>;
        using Members = decltype(KalmanFilter{damp::as<float>(kPlain)});
        using MembersAboutPoint = decltype(KalmanFilter{damp::as<float>(kPoint)});
        static_assert(takes_transition<Members, U, Phi> && takes_transition<Members, U, PatternMatrix<kPlainPattern, float>>);
        static_assert(takes_transition<Law<kPlain, float>::Recursive, U, Phi>);
        static_assert(takes_model<Members, U, Phi, Matrix<2, 1, float>, Phi>);
        static_assert(!takes_transition<Members, U, Matrix<3, 3, float>> && !takes_transition<Members, U, Matrix<2, 2, double>>);
        static_assert(!takes_transition<Members, U, PatternMatrix<kFullPattern, float>>);
        static_assert(!takes_transition<MembersAboutPoint, U, Phi> && !takes_transition<Law<kPoint, float>::Recursive, U, Phi>);
        static_assert(!takes_model<MembersAboutPoint, U, Phi, Matrix<2, 1, float>, Phi>);
        CHECK(KalmanFilter{damp::as<float>(kPoint)}.valid());
    }

    TEST_CASE("A time-varying tick runs in a constant expression") {
        constexpr auto x = [] {
            KalmanFilter kf{motor_model(0.0), {.Q = kMotorDensity * kTs, .R = kAngleVariance}, design::InitialEstimate{kMotorX0}, design::InitialCovariance{.P0 = kMotorP0}};
            kf.predict({}, motor_transition(2.0));
            return kf.state();
        }();
        static_assert(damp::abs(x[1] - (800.0 * 2.0 * kTs)) < 1e-12);
        CHECK(x[3] == 800.0);
    }
}
